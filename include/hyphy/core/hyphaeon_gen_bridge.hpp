#pragma once

#include "hyphy/core/esm_bridge.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/console.hpp"

#include <cctype>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace hyphy::core::hyphaeon_gen {

struct BridgeOptions {
    std::string landscape_path;
    std::string alignment_filepath;
    std::string tree_filepath;
    std::string checkpoint_path;
    std::string device = "auto";      // "auto", "cuda", "mps", "cpu"
    std::string field = "w_r3";       // "w_r3", "w_eff_medoid", "w_r4_unary", "w_esm"
    std::string ref_taxon;            // Optional taxon name for live inference
    std::string gene_id;              // Optional gene label for live inference
    std::string depth_gate_pairs = "off"; // "off", "auto", "on"
    bool quiet = false;
};

namespace detail {

inline bool is_fasta_file_path(const std::string& path) {
    if (path.empty() || !std::filesystem::is_regular_file(path)) return false;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        size_t i = 0;
        while (i < line.size() && std::isspace(static_cast<unsigned char>(line[i]))) ++i;
        if (i < line.size()) return line[i] == '>';
    }
    return false;
}

inline std::string write_alignment_fasta(const Alignment& aln, const std::filesystem::path& out_fa) {
    std::ofstream fa(out_fa);
    if (!fa.is_open()) {
        throw std::runtime_error("hyphaeon_gen_bridge: failed to write temporary FASTA: " + out_fa.string());
    }
    const size_t N = aln.sequences.size();
    for (size_t t = 0; t < N; ++t) {
        const std::string& nm = (t < aln.taxon_names.size()) ? aln.taxon_names[t] : aln.sequences[t].name;
        fa << ">" << nm << "\n" << aln.sequences[t].raw_seq << "\n";
    }
    return out_fa.string();
}

} // namespace detail

/**
 * Resolve a full `LandscapePriors` object (`hyphy3_landscape_v1`):
 *   1. If `opts.landscape_path` is provided, load precomputed JSON natively (100% WASM-safe).
 *   2. Otherwise (native POSIX builds), invoke `$HYPHY3_PYTHON -m hyphaeon_gen.cli analyze --skip-fel --n-bridges 0 --export-hyphy3-json ...`
 *      and load the exported landscape JSON, automatically applying SQUINT D11 component slicing if active.
 */
inline LandscapePriors resolve_landscape(
    const Alignment& aln,
    const Tree* tree,
    const BridgeOptions& opts
) {
    if (!opts.landscape_path.empty()) {
        if (!std::filesystem::exists(opts.landscape_path)) {
            throw std::runtime_error(
                "hyphaeon-gen: landscape JSON file not found: " + opts.landscape_path
            );
        }
        LandscapePriors loaded = LandscapePriors::from_json_file(opts.landscape_path);
        LandscapePriors sliced = loaded.slice_for_alignment(aln);
        sliced.apply_depth_pair_gate(opts.depth_gate_pairs);
        return sliced;
    }

#if defined(__EMSCRIPTEN__) || defined(_WIN32)
    (void)tree;
    throw std::runtime_error(
        "Live hyphaeon-gen subprocess inference is unavailable in WebAssembly / Windows builds; "
        "precompute a hyphy3_landscape_v1 JSON via `hyphaeon-gen analyze --export-hyphy3-json <file.hyphy3.json>` "
        "and pass --landscape <file.hyphy3.json>."
    );
#else
    std::string python = esm_detail::env_or("HYPHY3_PYTHON", "");
    if (python.empty()) python = esm_detail::env_or("HYPHY_PYTHON", "python3");

    esm_detail::TempDir tmp;
    const auto log_path = tmp.path / "hyphaeon_gen.log";
    const auto out_dir = tmp.path / "out";
    const auto out_json = tmp.path / "landscape.hyphy3.json";
    std::filesystem::create_directories(out_dir);

    // Ensure hyphaeon-gen receives clean FASTA (matching aln codon columns when NEXUS/filtered)
    std::string fasta_arg;
    if (aln.hierarchical_meta == nullptr &&
        !opts.alignment_filepath.empty() &&
        detail::is_fasta_file_path(opts.alignment_filepath)) {
        fasta_arg = opts.alignment_filepath;
    } else {
        fasta_arg = detail::write_alignment_fasta(aln, tmp.path / "input.fna");
    }

    std::string tree_arg;
    if (!opts.tree_filepath.empty() && std::filesystem::is_regular_file(opts.tree_filepath)) {
        // If standalone Newick file (not NEXUS), pass directly; else serialize C++ Tree
        std::ifstream tf(opts.tree_filepath);
        std::string head;
        std::getline(tf, head);
        std::string upper = head;
        std::transform(upper.begin(), upper.end(), upper.begin(),
                       [](unsigned char ch) { return static_cast<char>(std::toupper(ch)); });
        if (upper.find("#NEXUS") == std::string::npos) {
            tree_arg = opts.tree_filepath;
        }
    }
    if (tree_arg.empty() && tree != nullptr && !tree->nodes.empty()) {
        const auto tmp_nwk = tmp.path / "input.nwk";
        std::ofstream nf(tmp_nwk);
        if (!nf.is_open()) {
            throw std::runtime_error("hyphaeon_gen_bridge: failed to write temporary Newick tree");
        }
        nf << tree->to_newick(true) << "\n";
        tree_arg = tmp_nwk.string();
    }

    if (!opts.quiet) {
        std::cout << Console::info("ℹ") << " "
                  << Console::bold("Running live HyphAeon-Gen inference via Python bridge ")
                  << "(device=" << opts.device << ")...\n" << std::flush;
    }

    std::vector<std::string> args = {
        "-m", "hyphaeon_gen.cli", "analyze",
        "--fasta", fasta_arg,
        "--out-dir", out_dir.string(),
        "--skip-fel",
        "--n-bridges", "0",
        "--export-hyphy3-json", out_json.string(),
        "--device", opts.device
    };
    if (!tree_arg.empty()) {
        args.push_back("--tree");
        args.push_back(tree_arg);
    }
    if (!opts.checkpoint_path.empty()) {
        args.push_back("--checkpoint");
        args.push_back(opts.checkpoint_path);
    }
    if (!opts.ref_taxon.empty()) {
        args.push_back("--ref-taxon");
        args.push_back(opts.ref_taxon);
    }
    if (!opts.gene_id.empty()) {
        args.push_back("--gene-id");
        args.push_back(opts.gene_id);
    }

    int rc = esm_detail::run_python(python, args, log_path);
    if (rc != 0 || !std::filesystem::exists(out_json)) {
        throw std::runtime_error(
            "HyphAeon-Gen Python bridge failed (exit " + std::to_string(rc) + "). "
            "Ensure `hyphaeon-gen` is installed (`pip install hyphaeon-gen`) in '" + python +
            "' (or set HYPHY3_PYTHON), or supply a precomputed landscape via --landscape <file.hyphy3.json>.\n" +
            esm_detail::tail_of_file(log_path)
        );
    }

    LandscapePriors loaded = LandscapePriors::from_json_file(out_json.string());
    LandscapePriors sliced = loaded.slice_for_alignment(aln);
    sliced.apply_depth_pair_gate(opts.depth_gate_pairs);
    return sliced;
#endif
}

inline LandscapePriors resolve_landscape(
    const Alignment& aln,
    const Tree& tree,
    const BridgeOptions& opts
) {
    return resolve_landscape(aln, tree.nodes.empty() ? nullptr : &tree, opts);
}

/**
 * Convenience converter when downstream site/mixture models need a row-centered `Preferences` object
 * alongside the full `LandscapePriors`.
 */
inline Preferences resolve_landscape_preferences(
    const Alignment& aln,
    const Tree* tree,
    const BridgeOptions& opts,
    LandscapePriors* out_landscape = nullptr
) {
    LandscapePriors land = resolve_landscape(aln, tree, opts);
    Preferences prefs = land.to_preferences(opts.field);
    if (out_landscape != nullptr) {
        *out_landscape = std::move(land);
    }
    return prefs;
}

} // namespace hyphy::core::hyphaeon_gen
