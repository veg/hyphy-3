#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/console.hpp"
#include "hyphy/core/neighbor_joining.hpp"
#include "hyphy/core/provenance.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace hyphy::core;
using namespace hyphy::analyses;

static void print_code_scan_banner() {
    Panel::print_banner(
        "CODE-SCAN",
        "Branch-Heterogeneous 64-Codon Genetic Code Reassignment Engine",
        "1H+2H+3H Reversible CTMC • M0/M1/M2/M3 Ladder • 21-AA Screen • Null Controls • Inside-Outside Audits",
        "Authors: Sergei L. Kosakovsky Pond & HyPhy Team • v3.0.0"
    );
}

static void print_code_scan_usage(const char* prog) {
    print_code_scan_banner();
    std::cout << Console::bold("Usage:") << " " << prog << " [OPTIONS]\n\n"
              << Console::bold("Required arguments:") << "\n"
              << "  " << Console::brand("--alignment, -a") << " <file>     Aligned codon FASTA/NEXUS/PHYLIP (preserves stop codons)\n\n"
              << Console::bold("Optional arguments:") << "\n"
              << "  " << Console::brand("--tree, -t") << " <file|auto>     Newick tree (supports {TAG} branch labels; default: embedded or NJ)\n"
              << "  " << Console::brand("--code, -c") << " <name>          Base genetic code (default: Universal; supports BASE+CODON=AA)\n"
              << "  " << Console::brand("--custom-code") << " <spec>       Override base code codons (e.g. TAG=E,TGA=W)\n"
              << "  " << Console::brand("--branches, -b") << " <spec>      Foreground tag or comma-separated tip list when --branch-code omitted\n"
              << "  " << Console::brand("--branch-code") << " <spec>       Regime code mapping, e.g. \"FG:TAG=E\" or \"FG1:TAG=E;FG2:TGC=W\"\n"
              << "  " << Console::brand("--scan") << " <mode>              Focal codon screen: auto, stops, wobble, or all (default: auto)\n"
              << "  " << Console::brand("--focal-codons") << " <csv>       Explicit comma-separated focal codons (e.g. TAG,TGA,TGC)\n"
              << "  " << Console::brand("--terminal-boundary") << " <spec> Release stop penalty at C-terminal boundary (auto, col, or start-end)\n"
              << "  " << Console::brand("--auto-m3 / --no-auto-m3") << "   Auto-promote top focal call into M2/M3 when --branch-code omitted (default: on)\n"
              << "  " << Console::brand("--multi-hit") << "                Fit 2-step (delta) and 3-step (psi) rates in M1/M2/M3\n"
              << "  " << Console::brand("--stop-penalty") << " <float>     Halpern-Bruno stop equilibrium penalty (default: 1e-3)\n"
              << "  " << Console::brand("--null-controls") << " <int>      Sense-codon breakage null controls (default: 14, 0 disables)\n"
              << "  " << Console::brand("--internal-nodes") << " <mode>    Label propagation: All, Parsimony, MRCA, Paraphyletic, Only, None\n"
              << "  " << Console::brand("--threads, -T") << " <int>        OpenMP threads (0 = auto)\n"
              << "  " << Console::brand("--output, -o") << " <file>        Output v3 JSON path (default: <alignment>.CODESCAN.json)\n"
              << "  " << Console::brand("--html") << " <file>              Write standalone HTML report\n"
              << "  " << Console::brand("--quiet, -q") << "                Suppress terminal progress and tables\n"
              << "  " << Console::brand("--version, -v") << "              Show version information\n"
              << "  " << Console::brand("--help, -h") << "                 Show this help message\n\n";
}

int run_code_scan(int argc, char* argv[]) {
    std::string alignment_file;
    std::string tree_file;
    std::string output_file;
    std::string html_file;
    std::string custom_code_overrides;
    CodeScanSettings settings;
    int num_threads = 0;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto need_val = [&](const char* flag) -> bool {
            if (i + 1 >= argc) {
                std::cerr << Console::danger("Error: ") << flag << " requires a value.\n";
                return false;
            }
            return true;
        };
        if (arg == "--help" || arg == "-h") {
            print_code_scan_usage(argv[0]);
            return 0;
        } else if (arg == "--version" || arg == "-v") {
            std::cout << "HyPhy 3 v" HYPHY3_VERSION " (commit: " HYPHY3_GIT_COMMIT ", build: " HYPHY3_BUILD_TYPE ")\n";
            return 0;
        } else if ((arg == "--alignment" || arg == "-a" || arg == "--msa") && need_val("--alignment")) {
            alignment_file = argv[++i];
        } else if ((arg == "--tree" || arg == "-t") && need_val("--tree")) {
            tree_file = argv[++i];
        } else if ((arg == "--code" || arg == "-c") && need_val("--code")) {
            settings.base_code = argv[++i];
        } else if (arg == "--custom-code" && need_val("--custom-code")) {
            custom_code_overrides = argv[++i];
        } else if ((arg == "--branches" || arg == "-b") && need_val("--branches")) {
            settings.branches_spec = argv[++i];
        } else if (arg == "--branch-code" && need_val("--branch-code")) {
            settings.branch_code_spec = argv[++i];
        } else if (arg == "--scan" && need_val("--scan")) {
            settings.scan_mode = argv[++i];
        } else if (arg == "--focal-codons" && need_val("--focal-codons")) {
            settings.focal_codons_csv = argv[++i];
        } else if (arg == "--terminal-boundary") {
            if (i + 1 < argc && argv[i + 1][0] != '-') settings.terminal_boundary_spec = argv[++i];
            else settings.terminal_boundary_spec = "auto";
        } else if (arg == "--auto-m3") {
            settings.auto_promote_m3 = true;
        } else if (arg == "--no-auto-m3") {
            settings.auto_promote_m3 = false;
        } else if (arg == "--multi-hit") {
            settings.multi_hit = true;
        } else if (arg == "--stop-penalty" && need_val("--stop-penalty")) {
            try {
                double sp = parse_double_full("--stop-penalty", argv[++i]);
                if (sp <= 0.0 || sp > 1.0) {
                    throw std::runtime_error("--stop-penalty must lie in (0, 1].");
                }
                settings.stop_penalty = sp;
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
        } else if (arg == "--null-controls" && need_val("--null-controls")) {
            try {
                settings.null_controls = static_cast<int>(parse_nonneg_ull("--null-controls", argv[++i], 64));
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
        } else if ((arg == "--internal-nodes" || arg == "--label-mode") && need_val("--internal-nodes")) {
            settings.internal_nodes_mode = argv[++i];
        } else if ((arg == "--threads" || arg == "-T") && need_val("--threads")) {
            try {
                num_threads = static_cast<int>(parse_nonneg_ull("--threads", argv[++i], std::numeric_limits<int>::max()));
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
        } else if ((arg == "--output" || arg == "-o") && need_val("--output")) {
            output_file = argv[++i];
        } else if (arg == "--html") {
            if (i + 1 < argc && argv[i + 1][0] != '-') html_file = argv[++i];
            else html_file = "__auto__";
        } else if (arg == "--no-html") {
            html_file.clear();
        } else if (arg == "--quiet" || arg == "-q") {
            settings.quiet = true;
        } else {
            std::cerr << Console::danger("Error: unknown or incomplete argument '") << arg << "'. Use --help.\n";
            return 1;
        }
    }

    if (alignment_file.empty()) {
        std::cerr << Console::danger("Error: --alignment is required.\n");
        return 1;
    }

#ifdef _OPENMP
    if (num_threads > 0) {
        omp_set_num_threads(num_threads);
        LikelihoodEngine::set_user_requested_threads(num_threads);
    } else {
        int hw = omp_get_max_threads();
        omp_set_num_threads(std::min(hw, 8));
    }
#endif

    if (output_file.empty()) output_file = alignment_file + ".CODESCAN.json";
    if (html_file == "__auto__") html_file = output_file + ".html";

    if (!custom_code_overrides.empty()) {
        settings.base_code = GeneticCode::combine_code_and_overrides(settings.base_code, custom_code_overrides);
    }

    auto start_iso = Provenance::current_iso8601();
    std::string cli_cmd = join_cli_command(argc, argv);

    try {
        Codon64Alignment aln = Codon64Alignment::from_file(alignment_file);
        Tree tree;
        if (!tree_file.empty() && tree_file != "auto") {
            tree = Tree::from_newick_file(tree_file, /*keep_rooted=*/true);
        } else if (!aln.embedded_tree_newick.empty()) {
            tree = Tree::from_newick(aln.embedded_tree_newick, /*keep_rooted=*/true);
        } else {
            Alignment nuc = aln.to_nucleotide_alignment();
            tree = NeighborJoining::infer(nuc);
        }

        if (!settings.quiet) print_code_scan_banner();

        auto res = CodeScanAnalyzer::run(aln, tree, settings, alignment_file, tree_file);

        CommonCLIOptions pcli;
        pcli.alignment_file = alignment_file;
        pcli.tree_file = tree_file;
        pcli.code_name = settings.base_code;
        pcli.branches = settings.branches_spec;
        pcli.internal_nodes_mode = settings.internal_nodes_mode;
        pcli.num_threads = num_threads;
        pcli.output_file = output_file;
        pcli.html_file = html_file;
        Provenance prov = build_cli_provenance(pcli, cli_cmd, start_iso, res.runtime_seconds);

        nlohmann::json j = res.to_v3_json(prov);
        std::string json_str = j.dump(2);
        write_file_or_throw(output_file, json_str + "\n");
        if (!html_file.empty()) {
            write_file_or_throw(html_file, CodeScanResult::render_standalone_html_from_json_string(json_str));
        }

        if (!settings.quiet) {
            std::vector<std::pair<std::string, std::string>> sum_rows = {
                {"Base Code", settings.base_code},
                {"Taxa / Codons / Branches", std::to_string(res.num_taxa) + " / " + std::to_string(res.num_codons) + " / " + std::to_string(res.num_branches)},
                {"FG / BG Branches", std::to_string(res.foreground_branches) + " / " + std::to_string(res.background_branches)},
                {"dLL (M3 - M1) / (M3 - M2)", std::to_string(res.dll_m3_minus_m1) + " / " + std::to_string(res.dll_m3_minus_m2)},
                {"Exceeds Null Controls", res.exceeds_all_null_controls ? "Yes" : "No"},
                {"JSON Output", output_file}
            };
            if (res.auto_promoted_m3) {
                sum_rows.insert(sum_rows.begin() + 1, {"Promoted Hypothesis", res.promoted_branch_code});
            }
            if (res.terminal_boundary_audit.enabled) {
                const auto& tb = res.terminal_boundary_audit;
                sum_rows.push_back({"Terminal Boundary",
                    "codons " + std::to_string(tb.boundary_start_1based) + "-" + std::to_string(tb.boundary_end_1based) +
                    " (core=" + std::to_string(tb.core_codons) + ", tail=" + std::to_string(tb.post_tail_codons) + ")"});
            }
            Panel::print_summary_card("Code-Scan Summary", sum_rows, "code-scan analysis complete.", true);
            if (res.terminal_boundary_audit.atg_overlap_confounder_warning) {
                std::cout << Console::warning("Warning: >=50% of foreground terminal boundary sites overlap a +1/+2 ATG start codon — check translational coupling.\n");
            }
        }
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error: ") << e.what() << "\n";
        return 1;
    }
    return 0;
}
