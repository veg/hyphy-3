#include "hyphy/analyses/dual_frame.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/console.hpp"
#include "hyphy/core/neighbor_joining.hpp"
#include "hyphy/core/provenance.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace hyphy::core;
using namespace hyphy::analyses;

static void print_dual_frame_banner() {
    Panel::print_banner(
        "DUAL-FRAME",
        "Branch-Context-Conditioned 64-Codon Dual-Frame vs. Cis-RNA Adjudicator",
        "M0_Frame0 • M1_RNA • M2_StopFree • M3_Dual • Odd/Even Conditional Split Diagnostics",
        "Authors: Sergei L. Kosakovsky Pond & HyPhy Team • v3.0.0"
    );
}

static void print_dual_frame_usage(const char* prog) {
    print_dual_frame_banner();
    std::cout << Console::bold("Usage:") << " " << prog << " [OPTIONS]\n\n"
              << Console::bold("Required arguments:") << "\n"
              << "  " << Console::brand("--alignment, -a") << " <file>     Aligned codon FASTA/NEXUS/PHYLIP (in-frame)\n\n"
              << Console::bold("Optional arguments:") << "\n"
              << "  " << Console::brand("--tree, -t") << " <file|auto>     Newick tree (default: embedded or NJ)\n"
              << "  " << Console::brand("--code, -c") << " <name>          Base genetic code (default: Universal)\n"
              << "  " << Console::brand("--custom-code") << " <spec>       Override base code codons (e.g. TGA=W)\n"
              << "  " << Console::brand("--window, -w") << " <spec>        1-based codon range(s) '10-65,120-180' or 'nt:31-195'\n"
              << "  " << Console::brand("--antisense") << "                Also test antisense frames -0, -1, -2 (default: +1, +2 only)\n"
              << "  " << Console::brand("--frames") << " <csv>             Explicit alternative frames (e.g. +2 or +1,+2,-2)\n"
              << "  " << Console::brand("--min-orf-codons") << " <int>     Min conserved stop-free ORF length for auto-scan (default: 40)\n"
              << "  " << Console::brand("--threads, -T") << " <int>        OpenMP threads (0 = auto)\n"
              << "  " << Console::brand("--output, -o") << " <file>        Output v3 JSON path (default: <alignment>.DUALFRAME.json)\n"
              << "  " << Console::brand("--html") << " [file]              Write standalone HTML report\n"
              << "  " << Console::brand("--no-html") << "                  Disable HTML report output\n"
              << "  " << Console::brand("--quiet, -q") << "                Suppress terminal progress and tables\n"
              << "  " << Console::brand("--version, -v") << "              Show version information\n"
              << "  " << Console::brand("--help, -h") << "                 Show this help message\n\n";
}

int run_dual_frame(int argc, char* argv[]) {
    std::string alignment_file;
    std::string tree_file;
    std::string output_file;
    std::string html_file;
    std::string custom_code_overrides;
    DualFrameSettings settings;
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
            print_dual_frame_usage(argv[0]);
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
        } else if ((arg == "--window" || arg == "-w") && need_val("--window")) {
            settings.window_spec = argv[++i];
        } else if (arg == "--antisense") {
            settings.include_antisense = true;
        } else if (arg == "--frames" && need_val("--frames")) {
            std::stringstream ss(argv[++i]);
            std::string tok;
            while (std::getline(ss, tok, ',')) {
                tok = GeneticCode::trim_copy(tok);
                if (!tok.empty()) settings.frames.push_back(tok);
            }
        } else if (arg == "--min-orf-codons" && need_val("--min-orf-codons")) {
            try {
                settings.min_orf_codons = static_cast<size_t>(
                    parse_nonneg_ull("--min-orf-codons", argv[++i], std::numeric_limits<size_t>::max(), 5));
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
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

    if (output_file.empty()) output_file = alignment_file + ".DUALFRAME.json";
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

        if (!settings.quiet) print_dual_frame_banner();

        auto res = DualFrameAnalyzer::run(aln, tree, settings, {}, alignment_file, tree_file);

        CommonCLIOptions pcli;
        pcli.alignment_file = alignment_file;
        pcli.tree_file = tree_file;
        pcli.code_name = settings.base_code;
        pcli.num_threads = num_threads;
        pcli.output_file = output_file;
        pcli.html_file = html_file;
        Provenance prov = build_cli_provenance(pcli, cli_cmd, start_iso, res.runtime_seconds);

        nlohmann::json j = res.to_v3_json(prov);
        std::string json_str = j.dump(2);
        write_file_or_throw(output_file, json_str + "\n");
        if (!html_file.empty()) {
            write_file_or_throw(html_file, DualFrameResult::render_standalone_html_from_json_string(json_str));
        }

        if (!settings.quiet) {
            Table tbl;
            tbl.add_column("Window", Table::Align::Left);
            tbl.add_column("Source", Table::Align::Left);
            tbl.add_column("Frame", Table::Align::Left);
            tbl.add_column("StopFree", Table::Align::Right);
            tbl.add_column("rho_RNA", Table::Align::Right);
            tbl.add_column("omega_alt", Table::Align::Right);
            tbl.add_column("LRT(RNA)", Table::Align::Right);
            tbl.add_column("LRT(D|SF)", Table::Align::Right);
            tbl.add_column("dAICc(R-D)", Table::Align::Right);
            tbl.add_column("Call", Table::Align::Left);
            for (const auto& w : res.windows) {
                std::ostringstream sf, rr, oa, lr, ld, da;
                sf << std::fixed << std::setprecision(2) << w.alt_stop_free_fraction;
                rr << std::fixed << std::setprecision(3) << w.rho_rna;
                oa << std::fixed << std::setprecision(3) << w.omega_alt;
                lr << std::fixed << std::setprecision(2) << w.lrt_rna_vs_f0;
                ld << std::fixed << std::setprecision(2) << w.lrt_dual_vs_stopfree;
                da << std::fixed << std::setprecision(2) << w.delta_aicc_rna_minus_dual;
                tbl.add_row({std::to_string(w.start_codon_1based) + "-" + std::to_string(w.end_codon_1based),
                             w.source, w.best_alt_frame, sf.str(), rr.str(), oa.str(), lr.str(), ld.str(), da.str(), w.call});
            }
            std::cout << "\n";
            tbl.print();
            std::cout << "\n" << Console::success("Saved Dual-Frame v3 JSON to: ") << output_file << "\n";
        }
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error: ") << e.what() << "\n";
        return 1;
    }
    return 0;
}

#ifdef HYPHY3_LEGACY_STANDALONE_MAIN
int main(int argc, char* argv[]) {
    return run_dual_frame(argc, argv);
}
#endif
