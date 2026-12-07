#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/ancestral.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/console.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#if !defined(_WIN32) && !defined(__EMSCRIPTEN__)
#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
extern char** environ;
#endif

namespace hyphy::core {

struct ESMModelInfo {
    std::string name;
    std::string hf_id;
    size_t approx_mb = 2500;
};

inline const std::vector<ESMModelInfo>& supported_esm_models() {
    static const std::vector<ESMModelInfo> models = {
        {"esm2_t33_650M_UR50D", "facebook/esm2_t33_650M_UR50D", 2500},
        {"esm2_t30_150M_UR50D", "facebook/esm2_t30_150M_UR50D", 600},
        {"esm2_t36_3B_UR50D",   "facebook/esm2_t36_3B_UR50D",   11000},
        {"esm2_t12_35M_UR50D",  "facebook/esm2_t12_35M_UR50D",  135},
        {"esm2_t6_8M_UR50D",    "facebook/esm2_t6_8M_UR50D",    30},
    };
    return models;
}

inline const ESMModelInfo* find_esm_model_info(const std::string& model_name) {
    for (const auto& m : supported_esm_models()) {
        if (m.name == model_name) return &m;
    }
    return nullptr;
}

/**
 * Slice a full-component Preferences / site_priors object to an alignment,
 * automatically resolving SQUINT orig_col_map subsets when present.
 */
inline Preferences slice_priors_for_alignment(const Preferences& priors, const Alignment& aln) {
    if (priors.num_sites() == aln.num_codons) {
        return priors;
    }
    if (aln.hierarchical_meta != nullptr) {
        const auto& hm = *aln.hierarchical_meta;
        if (hm.orig_col_map.size() == aln.num_codons &&
            hm.num_columns > 0 &&
            priors.num_sites() >= hm.num_columns) {
            return priors.slice_by_col_map(hm.orig_col_map, hm.num_columns);
        }
    }
    throw std::invalid_argument(
        "Site priors length (" + std::to_string(priors.num_sites()) +
        ") does not match alignment codon count (" + std::to_string(aln.num_codons) + ")"
    );
}

struct ESMBridgeOptions {
    std::string model_name = "esm2_t33_650M_UR50D";
    std::string site_priors_path;
    std::string ref_mode = "map_root"; // "map_root", "consensus", or "taxon:<name>"
    std::string device = "auto";       // "auto", "cuda", "mps", "cpu"
    bool allow_download = false;
    bool forbid_download = false;
    bool quiet = false;
    std::string alignment_filepath;
};

namespace esm_detail {

inline std::string env_or(const char* name, const std::string& fallback) {
    const char* v = std::getenv(name);
    return (v && *v) ? std::string(v) : fallback;
}

inline std::string compute_materialized_sha256(const Alignment& aln) {
    crypto::SHA256 hasher;
    for (size_t i = 0; i < aln.sequences.size(); ++i) {
        const std::string& nm = (i < aln.taxon_names.size()) ? aln.taxon_names[i] : aln.sequences[i].name;
        hasher.update(reinterpret_cast<const uint8_t*>(nm.data()), nm.size());
        const char tab = '\t';
        hasher.update(reinterpret_cast<const uint8_t*>(&tab), 1);
        hasher.update(reinterpret_cast<const uint8_t*>(aln.sequences[i].raw_seq.data()),
                      aln.sequences[i].raw_seq.size());
        const char nl = '\n';
        hasher.update(reinterpret_cast<const uint8_t*>(&nl), 1);
    }
    return hasher.finalize();
}

#if !defined(_WIN32) && !defined(__EMSCRIPTEN__)
struct TempDir {
    std::filesystem::path path;
    TempDir() {
        std::string tmpl = (std::filesystem::temp_directory_path() / "hyphy3_esm_XXXXXX").string();
        std::vector<char> buf(tmpl.begin(), tmpl.end());
        buf.push_back('\0');
        if (!mkdtemp(buf.data())) {
            throw std::runtime_error("ESMBridge: could not create temporary directory");
        }
        path = buf.data();
    }
    ~TempDir() {
        std::error_code ec;
        if (!path.empty()) std::filesystem::remove_all(path, ec);
    }
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;
};

inline std::string tail_of_file(const std::filesystem::path& p, size_t max_lines = 15) {
    std::ifstream in(p);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) lines.push_back(line);
    std::ostringstream os;
    size_t start = lines.size() > max_lines ? lines.size() - max_lines : 0;
    for (size_t i = start; i < lines.size(); ++i) os << "    " << lines[i] << "\n";
    return os.str();
}

inline int run_python(const std::string& python, const std::vector<std::string>& args,
                      const std::filesystem::path& log_path) {
    std::vector<std::string> owned;
    owned.push_back(python);
    owned.insert(owned.end(), args.begin(), args.end());
    std::vector<char*> argv;
    for (auto& s : owned) argv.push_back(s.data());
    argv.push_back(nullptr);

    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_addopen(&fa, STDIN_FILENO, "/dev/null", O_RDONLY, 0);
    posix_spawn_file_actions_addopen(&fa, STDOUT_FILENO, log_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
    posix_spawn_file_actions_adddup2(&fa, STDOUT_FILENO, STDERR_FILENO);

    pid_t pid = 0;
    int rc = posix_spawnp(&pid, python.c_str(), &fa, nullptr, argv.data(), environ);
    posix_spawn_file_actions_destroy(&fa);
    if (rc != 0) {
        throw std::runtime_error(
            "ESMBridge: could not start Python interpreter '" + python + "' (" + std::strerror(rc) +
            "). Set HYPHY3_PYTHON to a Python 3 environment with torch and fair-esm/transformers installed.");
    }
    int status = 0;
    while (waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) throw std::runtime_error("ESMBridge: waitpid failed");
    }
    if (WIFEXITED(status)) return WEXITSTATUS(status);
    return 5;
}

inline std::string find_generator_script() {
    std::vector<std::filesystem::path> candidates;
    std::string env_s = env_or("HYPHY_ESM_SCRIPT", "");
    if (env_s.empty()) env_s = env_or("HYPHY3_ESM_SCRIPT", "");
    if (!env_s.empty()) candidates.emplace_back(env_s);

    std::error_code ec;
    auto cwd = std::filesystem::current_path(ec);
    if (!ec) {
        candidates.push_back(cwd / "scripts" / "generate_site_priors.py");
        candidates.push_back(cwd / ".." / "scripts" / "generate_site_priors.py");
        candidates.push_back(cwd / ".." / ".." / "scripts" / "generate_site_priors.py");
    }
#ifdef HYPHY3_SOURCE_DIR
    candidates.push_back(std::filesystem::path(HYPHY3_SOURCE_DIR) / "scripts" / "generate_site_priors.py");
#endif
    // Fallback relative to standard install layout (<prefix>/bin -> <prefix>/share/hyphy3/scripts)
    if (const char* home = std::getenv("HOME")) {
        candidates.push_back(std::filesystem::path(home) / "Development" / "hyphy-3" / "scripts" / "generate_site_priors.py");
    }

    for (const auto& p : candidates) {
        if (std::filesystem::is_regular_file(p, ec)) {
            return p.string();
        }
    }
    throw std::runtime_error(
        "ESMBridge: could not locate scripts/generate_site_priors.py. Set HYPHY_ESM_SCRIPT to its path.");
}

inline bool is_interactive_tty() {
    return isatty(STDIN_FILENO) && isatty(STDERR_FILENO);
}
#endif

} // namespace esm_detail

/**
 * Reconstruct the length-L reference amino-acid sequence directly in C++ from
 * codon Alignment (+ optional Tree + GeneticCode):
 *   - "map_root"  : joint Viterbi MAP codon at tree root (fallback to consensus on gaps/missing tree)
 *   - "consensus" : per-column majority-rule observed sense amino acid ('-' if all gap)
 *   - "taxon:NAME": specified taxon's sense amino acids (with consensus backfill at gaps)
 */
inline std::string reconstruct_esm_reference_aa(
    const Alignment& aln,
    const Tree* tree,
    const GeneticCode& gcode,
    const std::string& ref_mode = "map_root"
) {
    const size_t C = aln.num_codons;
    const size_t N_taxa = aln.sequences.size();
    const int S = gcode.num_sense_codons;
    if (C == 0 || N_taxa == 0) return {};

    std::string raw_consensus(C, '-');
    std::vector<size_t> col_sense_count(C, 0);
    bool has_majority_cols = false;
    for (size_t c = 0; c < C; ++c) {
        std::array<int, 20> counts{};
        for (size_t t = 0; t < N_taxa; ++t) {
            if (c >= aln.sequences[t].codons.size()) continue;
            int8_t st = aln.sequences[t].codons[c];
            if (st >= 0 && st < S) {
                int8_t aa_idx = Preferences::aa_to_index(gcode.sense_codon_aa[static_cast<size_t>(st)]);
                if (aa_idx >= 0 && aa_idx < 20) {
                    counts[static_cast<size_t>(aa_idx)]++;
                    col_sense_count[c]++;
                }
            }
        }
        if (col_sense_count[c] * 2 >= N_taxa) {
            has_majority_cols = true;
        }
        int best_aa = -1;
        int best_cnt = 0;
        for (int a = 0; a < 20; ++a) {
            if (counts[static_cast<size_t>(a)] > best_cnt) {
                best_cnt = counts[static_cast<size_t>(a)];
                best_aa = a;
            }
        }
        if (best_aa >= 0) {
            raw_consensus[c] = Preferences::INDEX_TO_AA[static_cast<size_t>(best_aa)];
        }
    }

    auto col_occupied = [&](size_t c) -> bool {
        return has_majority_cols ? (col_sense_count[c] * 2 >= N_taxa) : (col_sense_count[c] > 0);
    };

    std::string majority_consensus(C, '-');
    for (size_t c = 0; c < C; ++c) {
        if (col_occupied(c)) {
            majority_consensus[c] = raw_consensus[c];
        }
    }

    if (ref_mode == "consensus") {
        return majority_consensus;
    }

    if (ref_mode.rfind("taxon:", 0) == 0) {
        std::string target = ref_mode.substr(6);
        std::string target_low = target;
        std::transform(target_low.begin(), target_low.end(), target_low.begin(),
                       [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
        size_t hit = N_taxa;
        for (size_t t = 0; t < N_taxa; ++t) {
            const std::string& nm = (t < aln.taxon_names.size()) ? aln.taxon_names[t] : aln.sequences[t].name;
            if (nm == target) { hit = t; break; }
            std::string nm_low = nm;
            std::transform(nm_low.begin(), nm_low.end(), nm_low.begin(),
                           [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
            if (hit == N_taxa && nm_low.find(target_low) != std::string::npos) {
                hit = t;
            }
        }
        if (hit >= N_taxa) {
            throw std::runtime_error("ESMBridge: reference taxon '" + target + "' not found in alignment");
        }
        std::string out(C, '-');
        const auto& seq = aln.sequences[hit];
        for (size_t c = 0; c < C; ++c) {
            if (c < seq.codons.size()) {
                int8_t st = seq.codons[c];
                if (st >= 0 && st < S) {
                    char aa = gcode.sense_codon_aa[static_cast<size_t>(st)];
                    if (Preferences::aa_to_index(aa) >= 0) {
                        out[c] = aa;
                        continue;
                    }
                }
            }
            if (3 * c + 3 <= seq.raw_seq.size()) {
                char c0 = seq.raw_seq[3 * c];
                char c1 = seq.raw_seq[3 * c + 1];
                char c2 = seq.raw_seq[3 * c + 2];
                auto is_gap_char = [](char ch) { return ch == '-' || ch == '.' || ch == '?'; };
                if (!is_gap_char(c0) && !is_gap_char(c1) && !is_gap_char(c2) &&
                    !gcode.is_stop_triplet(c0, c1, c2)) {
                    out[c] = raw_consensus[c];
                }
            }
        }
        return out;
    }

    // "map_root" (default): Viterbi MAP root state under neutral MG94 F3x4
    if (tree != nullptr && tree->num_nodes() > 0 && !aln.patterns.empty() &&
        aln.site_to_pattern.size() == C) {
        MG94Parameters mgp;
        mgp.alpha = 1.0;
        mgp.beta = 0.5;
        MG94Matrix mg;
        Vector cf = (aln.codon_frequencies_f3x4.size() == S)
            ? aln.codon_frequencies_f3x4
            : Vector::Constant(S, 1.0 / static_cast<Scalar>(S));
        Eigen::Matrix<Scalar, 3, 4> pos_f = aln.pos_nuc_frequencies;
        if (pos_f.minCoeff() <= 0.0) pos_f.setConstant(0.25);
        mg.update(mgp, pos_f, cf, gcode);
        Scalar bl_conv = (mg.scale_factor > 1e-12) ? (3.0 / mg.scale_factor) : 1.0;

        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(*tree, aln);
        std::vector<Matrix> P_branches(tree->num_nodes(), Matrix::Identity(S, S));
        for (const auto& node : tree->nodes) {
            if (node.id != tree->root_id && node.parent_id != INVALID_INDEX) {
                Scalar tb = std::max<Scalar>(1e-4, node.branch_length) * bl_conv;
                P_branches[static_cast<size_t>(node.id)] = mg.transition_matrix(tb);
            }
        }

        const size_t P = aln.patterns.size();
        std::vector<int8_t> pat_root_codon(P, -1);
        for (size_t p = 0; p < P; ++p) {
            auto vr = ancestral::reconstruct_viterbi_states(
                *tree, aln.patterns[p], leaf_to_taxon, P_branches, mg.pi, S
            );
            pat_root_codon[p] = vr.root_state;
        }

        std::string out = majority_consensus;
        for (size_t c = 0; c < C; ++c) {
            if (!col_occupied(c)) continue;
            size_t pid = aln.site_to_pattern[c];
            int8_t rc = (pid < P) ? pat_root_codon[pid] : -1;
            if (rc >= 0 && rc < S) {
                char aa = gcode.sense_codon_aa[static_cast<size_t>(rc)];
                if (Preferences::aa_to_index(aa) >= 0) {
                    out[c] = aa;
                }
            }
        }
        return out;
    }

    return majority_consensus;
}

class ESMBridge {
public:
    static Preferences resolve_site_priors(
        const Alignment& aln,
        const Tree* tree,
        const GeneticCode& gcode,
        const ESMBridgeOptions& opts
    ) {
        // 1. Explicit precomputed file path (works identically natively & in WASM)
        if (!opts.site_priors_path.empty() && std::filesystem::exists(opts.site_priors_path)) {
            Preferences p = Preferences::load_auto(opts.site_priors_path);
            return slice_priors_for_alignment(p, aln);
        }

        const std::string mat_sha = esm_detail::compute_materialized_sha256(aln);
        const std::string file_sha = (!opts.alignment_filepath.empty() && std::filesystem::exists(opts.alignment_filepath))
            ? crypto::SHA256::hash_file(opts.alignment_filepath)
            : std::string{};

        std::string cache_path = !opts.site_priors_path.empty()
            ? opts.site_priors_path
            : (opts.alignment_filepath.empty() ? std::string{} : (opts.alignment_filepath + ".esm_priors.json"));

        // 2. Cached sibling file check
        if (!cache_path.empty() && std::filesystem::exists(cache_path)) {
            try {
                Preferences cached = Preferences::from_site_priors_json(cache_path);
                const auto& meta = cached.metadata();
                bool model_ok = meta.model_name.empty() || meta.model_name == opts.model_name;
                bool sha_ok = meta.alignment_sha256.empty() ||
                              meta.alignment_sha256 == mat_sha ||
                              (!file_sha.empty() && meta.alignment_sha256 == file_sha);
                if (model_ok && sha_ok) {
                    Preferences sliced = slice_priors_for_alignment(cached, aln);
                    if (!opts.quiet) {
                        std::cout << Console::info("ℹ") << " "
                                  << Console::bold("Loaded cached ESM-2 site priors: ")
                                  << Console::brand(cache_path)
                                  << " (" << meta.model_name << ", " << sliced.num_sites() << " sites)\n";
                    }
                    return sliced;
                }
            } catch (const std::exception&) {
                // Invalid or stale cache file; regenerate below natively
            }
        }

#if defined(__EMSCRIPTEN__) || defined(_WIN32)
        (void)tree;
        (void)gcode;
        throw std::runtime_error(
            "On-the-fly ESM-2 PyTorch inference is unavailable in WebAssembly / Windows builds; "
            "precompute priors via scripts/generate_site_priors.py and pass --site-priors <file.json>.");
#else
        const std::string script_path = esm_detail::find_generator_script();
        std::string python = esm_detail::env_or("HYPHY3_PYTHON", "");
        if (python.empty()) python = esm_detail::env_or("HYPHY_PYTHON", "python3");

        esm_detail::TempDir tmp;
        const auto log_path = tmp.path / "esm_priors.log";
        const auto ref_path = tmp.path / "ref_aa.txt";
        const auto out_tmp_json = tmp.path / "site_priors.json";
        std::string target_out = out_tmp_json.string();
        if (!cache_path.empty()) {
            std::filesystem::path cp(cache_path);
            std::filesystem::path parent = cp.has_parent_path() ? cp.parent_path() : std::filesystem::path(".");
            if (!opts.site_priors_path.empty() || ::access(parent.c_str(), W_OK) == 0) {
                target_out = cache_path;
            }
        }

        // Offline probe (--check --no-download)
        int rc = esm_detail::run_python(
            python,
            {script_path, "--check", "--no-download", "--model", opts.model_name},
            log_path
        );

        bool allow_dl = opts.allow_download;
        {
            std::string env_dl = esm_detail::env_or("HYPHY3_ESM_DOWNLOAD", "");
            if (env_dl == "1" || env_dl == "true" || env_dl == "yes") allow_dl = true;
        }

        if (rc == 3) {
            throw std::runtime_error(
                "ESM-2 site priors requested (--esm) but required Python packages (torch + fair-esm or transformers) "
                "could not be imported by '" + python + "'. Set HYPHY3_PYTHON or supply --site-priors <file.json>. Details:\n" +
                esm_detail::tail_of_file(log_path));
        } else if (rc == 4) {
            const auto* info = find_esm_model_info(opts.model_name);
            const size_t mb = info ? info->approx_mb : 2500;
            if (opts.forbid_download) {
                throw std::runtime_error(
                    "ESM-2 weights for '" + opts.model_name + "' are not cached locally and --no-esm-download is set.\n"
                    "Precompute via: python3 " + script_path + " --alignment <file> --model " + opts.model_name +
                    " --output <priors.json>, then pass --site-priors <priors.json>.");
            }
            if (!allow_dl) {
                if (esm_detail::is_interactive_tty()) {
                    std::cerr << "\nESM-2 weights ('" << opts.model_name << "', ~" << mb
                              << " MB) are not cached on this machine.\n"
                              << "Download now into local PyTorch/HuggingFace cache? [y/N] " << std::flush;
                    std::string ans;
                    if (std::getline(std::cin, ans) && !ans.empty() && (ans[0] == 'y' || ans[0] == 'Y')) {
                        allow_dl = true;
                    }
                }
                if (!allow_dl) {
                    throw std::runtime_error(
                        "ESM-2 weights for '" + opts.model_name + "' (~" + std::to_string(mb) +
                        " MB) are not cached locally and download was not authorized.\n"
                        "Pass --esm-download (or set HYPHY3_ESM_DOWNLOAD=1) to authorize downloading, or supply --site-priors <file.json>.");
                }
            }
        } else if (rc != 0) {
            throw std::runtime_error(
                "ESM-2 bridge availability check failed (exit " + std::to_string(rc) + "). Details:\n" +
                esm_detail::tail_of_file(log_path));
        }

        // Write reference AA sequence + optional FASTA of aligned codons cleanly to temp files
        const std::string ref_aa = reconstruct_esm_reference_aa(aln, tree, gcode, opts.ref_mode);
        {
            std::ofstream rf(ref_path);
            if (!rf.is_open()) {
                throw std::runtime_error("ESMBridge: failed to write temp reference AA file");
            }
            rf << ref_aa << "\n";
        }
        std::string aln_arg = opts.alignment_filepath;
        if (aln_arg.empty() || !std::filesystem::exists(aln_arg)) {
            const auto tmp_fa = tmp.path / "aligned_codons.fna";
            std::ofstream fa(tmp_fa);
            for (size_t t = 0; t < aln.sequences.size(); ++t) {
                const std::string& nm = (t < aln.taxon_names.size()) ? aln.taxon_names[t] : aln.sequences[t].name;
                fa << ">" << nm << "\n" << aln.sequences[t].raw_seq << "\n";
            }
            aln_arg = tmp_fa.string();
        }

        if (!opts.quiet) {
            std::cout << Console::info("ℹ") << " "
                      << Console::bold("Extracting ESM-2 masked-marginal site priors: ")
                      << Console::brand(opts.model_name)
                      << " (ref=" << opts.ref_mode << ", " << aln.num_codons << " sites, device=" << opts.device << ")...\n"
                      << std::flush;
        }

        std::vector<std::string> run_args = {
            script_path,
            "--alignment", aln_arg,
            "--output", target_out,
            "--model", opts.model_name,
            "--ref-aa-file", ref_path.string(),
            "--ref-mode", opts.ref_mode,
            "--alignment-sha256", mat_sha,
            "--device", opts.device
        };
        if (!allow_dl) {
            run_args.push_back("--no-download");
        }

        rc = esm_detail::run_python(python, run_args, log_path);
        if (rc != 0 || !std::filesystem::exists(target_out)) {
            throw std::runtime_error(
                "ESM-2 prior extraction failed (exit " + std::to_string(rc) + "). Details:\n" +
                esm_detail::tail_of_file(log_path));
        }

        Preferences loaded = Preferences::from_site_priors_json(target_out);
        if (!opts.quiet) {
            std::cout << Console::success("✔") << " "
                      << Console::bold("Cached ESM-2 site priors to: ")
                      << Console::brand(target_out)
                      << (loaded.metadata().windowed_inference ? " [sliding-window]" : "") << "\n";
        }
        return slice_priors_for_alignment(loaded, aln);
#endif
    }
};

} // namespace hyphy::core
