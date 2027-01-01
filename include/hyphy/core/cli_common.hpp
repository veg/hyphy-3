#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/ohmic_network.hpp"
#include "hyphy/core/console.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/esm_bridge.hpp"
#include "hyphy/core/hyphaeon_gen_bridge.hpp"
#if __has_include("hyphy/report/viewer_assets.hpp")
// viewer_assets.hpp is generated into the build tree by hyphy3_viewer_assets and
// is only on the include path of targets linking hyphy3_report. html_report.hpp
// itself is static, so probing it would always succeed even for consumers that
// cannot resolve its generated dependency.
#include "hyphy/report/html_report.hpp"
#define HYPHY3_HAS_HTML_REPORT 1
#endif

#include <chrono>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::core {

class HierarchicalArchive;

/**
 * @brief Shared CLI options across HyPhy 3 analysis executables.
 */
struct CommonCLIOptions {
    std::string alignment_file;
    std::string tree_file;
    std::string output_file;
    std::string html_file;
    std::string code_name = "Universal";
    std::string custom_code_overrides;
    std::string branches = "All";
    std::string branch_regex;
    std::string label_map_file;
    std::string internal_nodes_mode = "All";
    std::string out_tree_file;
    std::string out_msa_file;
    std::string embeddings_file;
    std::string out_poa_file;
    std::string out_stk_file;
    std::string out_enewick_file;

    bool force_unaligned = false;
    bool auto_align = false;
    bool keep_pseudogenes = false;
    Scalar max_msa_expansion_ratio = 2.0;
    Scalar min_homology_z = 3.5;
    Scalar min_cohort_median_z = 4.5;
    bool min_cohort_z_explicit = false;
    Scalar min_edge_aa_identity = 0.18;
    bool divergent_homology_mode = false;
    bool use_ohmic = false;
    bool use_hyphaeon = false;
    bool full_model = true;
    bool all_sites = false;
    bool quiet = false;
    bool show_progress = ProgressBar::is_terminal();
    bool force_progress = false;

    int num_threads = 0;
    Scalar pvalue_threshold = 0.10;
    JSONFormat json_format = JSONFormat::ModernV3;

    // Hierarchical homology archive (.hnex / .hdb) options
    bool code_explicitly_set = false;
    int component_id = -1;
    std::string squint_scale = "all";
    std::string squint_clade;
    std::string squint_region;
    Scalar min_posterior = 0.0;
    bool coding_blocks_only = false;
    bool weight_homology = false;
    std::string nuisance_sharing = "shared";
    std::string partition_branches = "proportional";
    bool include_bubbles = true;

    // ESM-2 protein language model & HyphAeon-Gen landscape options
    bool use_esm = false;
    std::string esm_model = "esm2_t33_650M_UR50D";
    std::string site_priors_file;
    std::string esm_ref_mode = "map_root";
    bool esm_allow_download = false;
    bool esm_forbid_download = false;
    std::string esm_device = "auto";
    Scalar esm_beta_fixed = -1.0;

    bool use_hyphaeon_gen = false;
    std::string landscape_file;
    std::string landscape_field = "w_r3";
    std::string hyphaeon_checkpoint;
    std::string depth_gate_pairs = "off";

    bool esm_requested() const {
        return use_esm || !site_priors_file.empty() || use_hyphaeon_gen || !landscape_file.empty();
    }

    // Populated by parse_common_cli_arg if an invalid --json-format was supplied
    bool has_error = false;
    std::string error_message;
};

/**
 * @brief Result status from `parse_common_cli_arg`.
 * Implicitly converts to `true` when `Handled`, `Error`, or `HelpShown` so both
 * `if (parse_common_cli_arg(...))` and `status == CommonArgParseStatus::...` idioms work.
 */
struct CommonArgParseStatus {
    enum Value {
        Unhandled = 0,
        Handled = 1,
        Error = 2,
        HelpShown = 3
    } value;

    constexpr CommonArgParseStatus(Value v) : value(v) {}
    constexpr operator bool() const { return value != Unhandled; }
    constexpr bool operator==(Value v) const { return value == v; }
    constexpr bool operator!=(Value v) const { return value != v; }
};
using CommonArgResult = CommonArgParseStatus;

/**
 * @brief Parse a signed integer option value, requiring the whole string to be
 *        consumed. std::stoll/std::stod accept leading numeric prefixes
 *        ("2e6" -> 2, "0x14" -> 0), which silently misreads user input.
 */
inline long long parse_ll_full(const char* flag, const std::string& val) {
    size_t pos = 0;
    long long v = 0;
    try {
        v = std::stoll(val, &pos);
    } catch (const std::exception&) {
        pos = 0;
    }
    if (val.empty() || pos != val.size()) {
        throw std::runtime_error(std::string("invalid ") + flag + " value '" + val + "'. Expected an integer.");
    }
    return v;
}

/**
 * @brief Parse a floating-point option value, requiring the whole string to be
 *        consumed and finite (see parse_ll_full).
 */
inline double parse_double_full(const char* flag, const std::string& val) {
    size_t pos = 0;
    double v = 0.0;
    try {
        v = std::stod(val, &pos);
    } catch (const std::exception&) {
        pos = 0;
    }
    if (val.empty() || pos != val.size() || !std::isfinite(v)) {
        throw std::runtime_error(std::string("invalid ") + flag + " value '" + val + "'. Expected a finite number.");
    }
    return v;
}

/**
 * @brief Parse an unsigned integer option value, rejecting negatives.
 *
 * std::stoul/stoull silently wrap negative input (e.g. "-1" -> ~2^64) instead of
 * throwing, and that wrapped value would otherwise feed allocation sizes and
 * loop bounds (rate classes, MCMC lengths, breakpoint counts).
 */
inline unsigned long long parse_nonneg_ull(
    const char* flag, const std::string& val,
    long long max_val = std::numeric_limits<long long>::max(),
    long long min_val = 0)
{
    long long v = parse_ll_full(flag, val);
    if (v < min_val || v > max_val) {
        throw std::runtime_error(std::string("invalid ") + flag + " value '" + val + "'. Expected an integer in [" + std::to_string(min_val) + ", " + std::to_string(max_val) + "].");
    }
    return static_cast<unsigned long long>(v);
}

/**
 * @brief Parse a probability/threshold option value in [0, 1].
 *
 * 0 is meaningful for several flags (--pvalue 0 marks nothing significant,
 * --mutation-rate 0 disables cataclysmic mutation in GARD, --heterogeneity 0
 * disables the directional trigger in dFEL), so it is accepted; out-of-range
 * values otherwise pass silently and make every test significant or
 * insignificant — wrong results with exit 0.
 */
inline double parse_probability(const char* flag, const std::string& val) {
    double v = parse_double_full(flag, val);
    if (!(v >= 0.0 && v <= 1.0)) {
        throw std::runtime_error(std::string("invalid ") + flag + " value '" + val + "'. Expected a number in [0, 1].");
    }
    return v;
}

/**
 * @brief Try to consume a shared CLI flag at index `i`.
 *
 * Returns `CommonArgParseStatus::Handled` if `argv[i]` was recognized and valid,
 * `CommonArgParseStatus::HelpShown` if `--version`/`-v` was printed,
 * `CommonArgParseStatus::Error` if recognized but invalid (printing an error to `std::cerr`
 * and populating `opts.has_error`), or `CommonArgParseStatus::Unhandled` otherwise.
 */
inline CommonArgParseStatus parse_common_cli_arg(int& i, int argc, char* argv[], CommonCLIOptions& opts) {
    std::string arg = argv[i];
    auto require_value = [&]() -> bool {
        if (i + 1 >= argc) {
            opts.has_error = true;
            opts.error_message = "Error: " + arg + " requires a value.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return false;
        }
        return true;
    };

    if (arg == "--version" || arg == "-v") {
        std::cout << "HyPhy 3 v" HYPHY3_VERSION " (commit: " HYPHY3_GIT_COMMIT ", build: " HYPHY3_BUILD_TYPE ")\n";
        return CommonArgResult::HelpShown;
    }
    if (arg == "--alignment" || arg == "-a" || arg == "--msa") {
        if (!require_value()) return CommonArgResult::Error;
        opts.alignment_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--unaligned" || arg == "-u" || arg == "--sequences") {
        if (!require_value()) return CommonArgResult::Error;
        opts.alignment_file = argv[++i];
        opts.force_unaligned = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--auto-align") {
        opts.auto_align = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--out-poa" || arg == "--out-gfa") {
        if (!require_value()) return CommonArgResult::Error;
        opts.out_poa_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--out-stk" || arg == "--out-stockholm") {
        if (!require_value()) return CommonArgResult::Error;
        opts.out_stk_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--out-enewick" || arg == "--out-enwk") {
        if (!require_value()) return CommonArgResult::Error;
        opts.out_enewick_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--out-tree" || arg == "--output-tree") {
        if (!require_value()) return CommonArgResult::Error;
        opts.out_tree_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--out-msa") {
        if (!require_value()) return CommonArgResult::Error;
        opts.out_msa_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--keep-pseudogenes" || arg == "--pseudogenes") {
        opts.keep_pseudogenes = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--max-expansion") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        try {
            double v = parse_double_full("--max-expansion", val);
            if (v < 1.0) {
                throw std::runtime_error("invalid --max-expansion value '" + val + "'. Expected a finite number >= 1.0.");
            }
            opts.max_msa_expansion_ratio = static_cast<Scalar>(v);
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--min-homology-z") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        try {
            double v = parse_double_full("--min-homology-z", val);
            if (v < 0.5) {
                throw std::runtime_error("invalid --min-homology-z value '" + val + "'. Expected a finite number >= 0.5.");
            }
            opts.min_homology_z = static_cast<Scalar>(v);
            if (!opts.min_cohort_z_explicit) {
                opts.min_cohort_median_z = std::min<Scalar>(opts.min_cohort_median_z, static_cast<Scalar>(v + 0.5));
            }
            if (v < 3.5) {
                opts.min_edge_aa_identity = std::min<Scalar>(opts.min_edge_aa_identity, 0.12);
            }
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--min-cohort-z") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        try {
            double v = parse_double_full("--min-cohort-z", val);
            if (v < 0.5) {
                throw std::runtime_error("invalid --min-cohort-z value '" + val + "'. Expected a finite number >= 0.5.");
            }
            opts.min_cohort_median_z = static_cast<Scalar>(v);
            opts.min_cohort_z_explicit = true;
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--divergent") {
        opts.divergent_homology_mode = true;
        opts.min_homology_z = 2.2;
        opts.min_cohort_median_z = 2.8;
        opts.min_cohort_z_explicit = true;
        opts.min_edge_aa_identity = 0.12;
        opts.max_msa_expansion_ratio = std::max<Scalar>(opts.max_msa_expansion_ratio, 3.0);
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--tree" || arg == "-t") {
        if (!require_value()) return CommonArgResult::Error;
        opts.tree_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--labels" || arg == "--label-map" || arg == "--branch-labels" || arg == "--groups") {
        if (!require_value()) return CommonArgResult::Error;
        opts.label_map_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--internal-nodes" || arg == "--label-mode") {
        if (!require_value()) return CommonArgResult::Error;
        opts.internal_nodes_mode = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--ohmic" || arg == "--omhic") {
        opts.use_ohmic = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--hyphaeon") {
        opts.use_ohmic = true;
        opts.use_hyphaeon = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--no-hyphaeon") {
        opts.use_hyphaeon = false;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--embeddings") {
        if (!require_value()) return CommonArgResult::Error;
        opts.use_ohmic = true;
        opts.embeddings_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--code" || arg == "-c") {
        if (!require_value()) return CommonArgResult::Error;
        opts.code_name = argv[++i];
        opts.code_explicitly_set = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--custom-code") {
        if (!require_value()) return CommonArgResult::Error;
        opts.custom_code_overrides = argv[++i];
        opts.code_explicitly_set = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--branches" || arg == "-b" || arg == "--test-branches") {
        if (!require_value()) return CommonArgResult::Error;
        opts.branches = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--branch-regex" || arg == "--test-branch-regex") {
        if (!require_value()) return CommonArgResult::Error;
        opts.branch_regex = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--threads" || arg == "-T") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        try {
            // 0 (the default) means "auto": use the OMP_NUM_THREADS env var or
            // the machine default. Negative values and partial parses like
            // "1e9" are rejected.
            opts.num_threads = static_cast<int>(
                parse_nonneg_ull("--threads", val, std::numeric_limits<int>::max()));
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--output" || arg == "-o") {
        if (!require_value()) return CommonArgResult::Error;
        opts.output_file = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--html") {
        if (i + 1 < argc && argv[i + 1][0] != '-') {
            opts.html_file = argv[++i];
        } else {
            opts.html_file = "__auto__";
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--no-html") {
        opts.html_file.clear();
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--pvalue" || arg == "-p") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        try {
            opts.pvalue_threshold = parse_probability("--pvalue", val);
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--json-format" || arg == "--format") {
        if (!require_value()) return CommonArgResult::Error;
        std::string fmt = argv[++i];
        if (!parse_json_format(fmt, opts.json_format)) {
            opts.has_error = true;
            opts.error_message = "Error: unknown --json-format '" + fmt + "'. Expected 'modern' or 'legacy'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--seed" && i + 1 >= argc) {
        if (!require_value()) return CommonArgResult::Error;
    }
    if (arg == "--legacy-json" || arg == "--legacy") {
        opts.json_format = JSONFormat::Legacy;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--modern-json" || arg == "--modern") {
        opts.json_format = JSONFormat::ModernV3;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--full-model") {
        opts.full_model = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--no-full-model" || arg == "--quick") {
        opts.full_model = false;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--all-sites") {
        opts.all_sites = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--progress") {
        opts.show_progress = true;
        opts.force_progress = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--no-progress") {
        opts.show_progress = false;
        opts.force_progress = false;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--quiet" || arg == "-q") {
        opts.quiet = true;
        opts.show_progress = false;
        opts.force_progress = false;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--component") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        try {
            opts.component_id = static_cast<int>(
                parse_nonneg_ull("--component", val, std::numeric_limits<int>::max()));
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--squint-scale") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        std::string low = val;
        std::transform(low.begin(), low.end(), low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (low != "all" && low != "global-core" && low != "global_core" &&
            low != "global" && low != "core" && low != "clade-local" &&
            low != "clade_local" && low != "clade") {
            opts.has_error = true;
            opts.error_message = "Error: invalid --squint-scale '" + val +
                "'. Expected 'all', 'global-core', or 'clade-local'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.squint_scale = val;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--clade") {
        if (!require_value()) return CommonArgResult::Error;
        opts.squint_clade = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--region") {
        if (!require_value()) return CommonArgResult::Error;
        opts.squint_region = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--min-posterior") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        try {
            opts.min_posterior = parse_probability("--min-posterior", val);
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--coding-blocks" || arg == "--coding-blocks-only") {
        opts.coding_blocks_only = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--weight-homology") {
        opts.weight_homology = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--nuisance-sharing") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        std::string low = val;
        std::transform(low.begin(), low.end(), low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (low != "shared" && low != "joint" && low != "independent") {
            opts.has_error = true;
            opts.error_message = "Error: invalid --nuisance-sharing '" + val +
                "'. Expected 'shared', 'joint', or 'independent'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.nuisance_sharing = low;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--partition-branches") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        std::string low = val;
        std::transform(low.begin(), low.end(), low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (low != "proportional" && low != "fixed" && low != "free") {
            opts.has_error = true;
            opts.error_message = "Error: invalid --partition-branches '" + val +
                "'. Expected 'proportional', 'fixed', or 'free'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.partition_branches = low;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--include-bubbles") {
        opts.include_bubbles = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--no-bubbles") {
        opts.include_bubbles = false;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--esm") {
        opts.use_esm = true;
        if (i + 1 < argc && argv[i + 1] && argv[i + 1][0] != '-') {
            std::string nxt = argv[i + 1];
            if (nxt.rfind("esm2_", 0) == 0) {
                if (!find_esm_model_info(nxt)) {
                    opts.has_error = true;
                    opts.error_message = "Error: unsupported --esm model '" + nxt + "'.";
                    std::cerr << Console::danger(opts.error_message) << "\n";
                    return CommonArgParseStatus::Error;
                }
                opts.esm_model = nxt;
                ++i;
            }
        }
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--esm-model") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        if (!find_esm_model_info(val)) {
            opts.has_error = true;
            opts.error_message = "Error: unsupported --esm-model '" + val +
                "'. Supported: esm2_t33_650M_UR50D, esm2_t30_150M_UR50D, esm2_t36_3B_UR50D, esm2_t12_35M_UR50D, esm2_t6_8M_UR50D.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.use_esm = true;
        opts.esm_model = val;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--site-priors") {
        if (!require_value()) return CommonArgResult::Error;
        opts.site_priors_file = argv[++i];
        opts.use_esm = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--esm-ref" || arg == "--ref-mode") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        if (val != "map_root" && val != "consensus" && val != "k4_dispersed" && val.rfind("taxon:", 0) != 0) {
            opts.has_error = true;
            opts.error_message = "Error: invalid " + arg + " '" + val +
                "'. Expected 'map_root', 'consensus', 'k4_dispersed', or 'taxon:<NAME>'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.esm_ref_mode = val;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--hyphaeon-gen") {
        opts.use_hyphaeon_gen = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--landscape") {
        if (!require_value()) return CommonArgResult::Error;
        opts.landscape_file = argv[++i];
        opts.use_hyphaeon_gen = true;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--landscape-field") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        if (val != "w_r3" && val != "w_eff_medoid" && val != "medoid" &&
            val != "w_r4_unary" && val != "w_esm" && val != "coupled_focal") {
            opts.has_error = true;
            opts.error_message = "Error: invalid --landscape-field '" + val +
                "'. Expected 'w_r3', 'w_eff_medoid', 'w_r4_unary', 'w_esm', or 'coupled_focal'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.landscape_field = val;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--hyphaeon-checkpoint") {
        if (!require_value()) return CommonArgResult::Error;
        opts.hyphaeon_checkpoint = argv[++i];
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--depth-gate-pairs") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        std::string low = val;
        std::transform(low.begin(), low.end(), low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        if (low != "off" && low != "auto" && low != "on") {
            opts.has_error = true;
            opts.error_message = "Error: invalid --depth-gate-pairs '" + val +
                "'. Expected 'off', 'auto', or 'on'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.depth_gate_pairs = low;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--esm-beta") {
        if (!require_value()) return CommonArgResult::Error;
        double v = 0.0;
        try {
            v = parse_double_full("--esm-beta", argv[++i]);
        } catch (const std::exception& e) {
            opts.has_error = true;
            opts.error_message = std::string("Error: ") + e.what();
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        if (v < 0.0) {
            opts.has_error = true;
            opts.error_message = "Error: --esm-beta must be >= 0.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.esm_beta_fixed = static_cast<Scalar>(v);
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--esm-download") {
        opts.esm_allow_download = true;
        opts.esm_forbid_download = false;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--no-esm-download") {
        opts.esm_forbid_download = true;
        opts.esm_allow_download = false;
        return CommonArgParseStatus::Handled;
    }
    if (arg == "--esm-device") {
        if (!require_value()) return CommonArgResult::Error;
        std::string val = argv[++i];
        if (val != "auto" && val != "cuda" && val != "mps" && val != "cpu") {
            opts.has_error = true;
            opts.error_message = "Error: invalid --esm-device '" + val +
                "'. Expected 'auto', 'cuda', 'mps', or 'cpu'.";
            std::cerr << Console::danger(opts.error_message) << "\n";
            return CommonArgParseStatus::Error;
        }
        opts.esm_device = val;
        return CommonArgParseStatus::Handled;
    }
    return CommonArgParseStatus::Unhandled;
}

inline ESMBridgeOptions make_esm_bridge_options(const CommonCLIOptions& opts) {
    ESMBridgeOptions bo;
    bo.model_name = opts.esm_model;
    bo.site_priors_path = opts.site_priors_file;
    bo.ref_mode = opts.esm_ref_mode;
    bo.device = opts.esm_device;
    bo.allow_download = opts.esm_allow_download;
    bo.forbid_download = opts.esm_forbid_download;
    bo.quiet = opts.quiet;
    bo.use_medoid_coupled_field = (opts.landscape_field == "w_eff_medoid" || opts.landscape_field == "medoid");
    bo.alignment_filepath = opts.alignment_file;
    return bo;
}

inline hyphaeon_gen::BridgeOptions make_hyphaeon_bridge_options(const CommonCLIOptions& opts) {
    hyphaeon_gen::BridgeOptions bo;
    bo.landscape_path = opts.landscape_file;
    bo.alignment_filepath = opts.alignment_file;
    bo.tree_filepath = opts.tree_file;
    bo.checkpoint_path = opts.hyphaeon_checkpoint;
    bo.device = opts.esm_device;
    bo.field = (opts.landscape_field == "coupled_focal") ? std::string{"w_eff_medoid"} : opts.landscape_field;
    bo.depth_gate_pairs = opts.depth_gate_pairs;
    bo.quiet = opts.quiet;
    return bo;
}

inline Preferences resolve_cli_site_priors(
    const Alignment& aln,
    const Tree* tree,
    const GeneticCode& gcode,
    const CommonCLIOptions& opts,
    Scalar& inout_beta_fixed,
    LandscapePriors* out_land = nullptr
) {
    Preferences priors;
    const bool from_hyphaeon = opts.use_hyphaeon_gen || !opts.landscape_file.empty();
    if (from_hyphaeon) {
        priors = hyphaeon_gen::resolve_landscape_preferences(
            aln, tree, make_hyphaeon_bridge_options(opts), out_land
        );
    } else {
        priors = ESMBridge::resolve_site_priors(aln, tree, gcode, make_esm_bridge_options(opts));
    }
    if (opts.esm_beta_fixed >= 0.0) {
        inout_beta_fixed = opts.esm_beta_fixed;
    } else if (inout_beta_fixed < 0.0 &&
               (from_hyphaeon || priors.metadata().schema == "hyphy3_landscape_v1")) {
        // Pre-calibrated HyphAeon-Gen landscapes live in evolutionary log-fitness units (beta = 1.0)
        inout_beta_fixed = 1.0;
    }
    return priors;
}

inline std::string invoked_command_label(const char* prog) {
    if (!prog) return {};
    std::string s(prog);
    const auto space = s.find(' ');
    const std::string head = (space == std::string::npos) ? s : s.substr(0, space);
    const auto sep = head.find_last_of("/\\");
    const std::string base = (sep == std::string::npos) ? head : head.substr(sep + 1);
    return (space == std::string::npos) ? base : (base + s.substr(space));
}

inline bool is_esm_subcommand(const char* prog) {
    std::string s = invoked_command_label(prog);
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s.find("esm-busted") != std::string::npos || s.find("esm_busted") != std::string::npos ||
           s.find("esm-fel") != std::string::npos    || s.find("esm_fel") != std::string::npos ||
           s.find("esm-meme") != std::string::npos   || s.find("esm_meme") != std::string::npos ||
           s.find("esm-relax") != std::string::npos  || s.find("esm_relax") != std::string::npos ||
           s.find("esm-contrast-fel") != std::string::npos || s.find("esm_contrast_fel") != std::string::npos ||
           s.find("esm-cfel") != std::string::npos;
}

/**
 * @brief Configure OpenMP threads and default output filenames.
 */
inline void finalize_common_cli_options(CommonCLIOptions& opts, const std::string& default_suffix) {
#ifdef _OPENMP
    if (opts.num_threads > 0) {
        omp_set_num_threads(opts.num_threads);
        LikelihoodEngine::set_user_requested_threads(opts.num_threads);
    } else if (const char* env_t = std::getenv("OMP_NUM_THREADS")) {
        int env_threads = std::atoi(env_t);
        if (env_threads > 0) {
            LikelihoodEngine::set_user_requested_threads(env_threads);
        }
    } else {
        // Default to at most 8 threads unless the user explicitly passed --threads N or OMP_NUM_THREADS
        int hw = omp_get_max_threads();
        omp_set_num_threads(std::min(hw, 8));
        LikelihoodEngine::set_user_requested_threads(0);
    }
#else
    if (opts.num_threads > 0) {
        LikelihoodEngine::set_user_requested_threads(opts.num_threads);
    }
#endif
    if (opts.output_file.empty() && !opts.alignment_file.empty()) {
        opts.output_file = opts.alignment_file + default_suffix;
    }
    if (opts.html_file == "__auto__" && !opts.output_file.empty()) {
        opts.html_file = opts.output_file + ".html";
    }
    if (!opts.custom_code_overrides.empty()) {
        opts.code_name = GeneticCode::combine_code_and_overrides(opts.code_name, opts.custom_code_overrides);
        opts.custom_code_overrides.clear();
        opts.code_explicitly_set = true;
    }
}

/**
 * @brief Bundle of loaded codon alignment, genetic code, resolved phylogeny, and Ohmic network.
 */
struct LoadedCodonDataset {
    std::shared_ptr<const GeneticCode> gcode;
    Alignment aln;
    Tree tree;
    OhmicNetwork ohmic_net;
    std::string tree_source;
};

/**
 * @brief Load GeneticCode, Codon Alignment (or co-infer MSA + Ohmic Tree from unaligned CDS when requested),
 *        and resolve Tree/OhmicNetwork with uniform error reporting.
 */
bool load_codon_dataset(
    const CommonCLIOptions& opts,
    LoadedCodonDataset& out,
    bool capture_ohmic_net = true,
    bool allow_fallback_code = false,
    std::shared_ptr<const HierarchicalArchive>* out_archive = nullptr,
    size_t* out_active_comp_idx = nullptr
);

/**
 * @brief Build a populated `Provenance` block from `CommonCLIOptions` and timing metadata.
 */
Provenance build_cli_provenance(
    const CommonCLIOptions& opts,
    const std::string& cli_cmd,
    const std::string& start_iso,
    double wall_time_seconds,
    const std::map<std::string, std::string>& extra_args = {}
);

/**
 * @brief Render a standalone self-contained HTML report for any supported HyPhy 3 or legacy JSON payload.
 */
std::string render_any_html_report(const std::string& json_text, const std::string& source_name);

/**
 * @brief Write serialized JSON string (and optional self-contained HTML report) with uniform console status output.
 */
bool write_cli_json_and_html(
    const CommonCLIOptions& opts,
    const std::string& json_str
);

/**
 * @brief Write `nlohmann::json` report (and optional self-contained HTML report) with uniform console status output.
 */
bool write_cli_json_and_html(
    const CommonCLIOptions& opts,
    const nlohmann::json& j
);

/**
 * @brief Format percentage `100.0 * n / tot` with 1 decimal place.
 */
inline std::string format_percentage(size_t n, size_t tot) {
    if (tot == 0) return "0.0%";
    double p = (100.0 * static_cast<double>(n)) / static_cast<double>(tot);
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1) << p << "%";
    return ss.str();
}

} // namespace hyphy::core
