#include "hyphy/core/types.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/analyses/toggle.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;
using namespace hyphy::opt;

static void print_toggle_banner() {
    Panel::print_banner(
        "TOGGLE-BS",
        "Closed-Alphabet Super-Toggling Codon Model",
        "Oligo-Allelic Balancing Selection vs. Constrained Neutral Toggling, Shallow ILS & Open Diversification",
        "Calibration: Option C1 Marginalized Mixture over Candidate Repertoires • v3.0.0"
    );
}

static void print_toggle_usage(const char* prog) {
    print_toggle_banner();
    std::cout << Console::bold("Usage:") << " " << prog << " [OPTIONS]\n\n"
              << Console::bold("Input (choose one):") << "\n"
              << "  " << Console::brand("--alignment, -a") << " <file>   Path to in-frame codon alignment (FASTA or NEXUS)\n"
              << "  " << Console::brand("--unaligned, -u") << " <file>   Path to unaligned homologous CDS FASTA (runs JointAlign + Ohmic)\n"
              << "  " << Console::brand("--keep-pseudogenes") << "       Admit pseudogenized sequences when aligning with -u\n"
              << "  " << Console::brand("--max-expansion") << " <float>  Maximum MSA expansion ratio for Gate 4 (default: 2.0)\n\n"
              << Console::bold("Model & Statistical Options:") << "\n"
              << "  " << Console::brand("--tree, -t") << " <file>        Path to Newick tree file or 'auto' (optional)\n"
              << "  " << Console::brand("--code, -c") << " <name>        Genetic code (default: Universal)\n"
              << "  " << Console::brand("--max-alleles") << " <2|3>      Active repertoire size ceiling K_max (default: 2)\n"
              << "  " << Console::brand("--srv") << " [Yes|No]           Synonymous rate variation across sites (default: Yes)\n"
              << "  " << Console::brand("--multihit-in") << "            Allow reversible 2-nt/3-nt transitions inside active set S_i\n"
              << "  " << Console::brand("--min-depth-frac") << " <float> Minimum shared polymorphic depth fraction for LTBS (default: 0.20)\n"
              << "  " << Console::brand("--min-parsimony") << " <int>    Minimum within-set Fitch switches for LTBS (default: 3)\n"
              << "  " << Console::brand("--pvalue, -p") << " <float>     Per-test p-value threshold (default: 0.05)\n"
              << "  " << Console::brand("--fdr") << " <float>            BH FDR threshold (default: 0.10)\n"
              << "  " << Console::brand("--branches") << " <set>         Branches to test: 'All' (default), 'Internal', 'Leaves', regex\n"
              << "  " << Console::brand("--branch-regex") << " <reg>     Regular expression to match tested branches\n"
              << "  " << Console::brand("--quick") << "                  Proportional branch scaling instead of full MG94xREV polish\n\n"
              << Console::bold("Output & Compute Options:") << "\n"
              << "  " << Console::brand("--output, -o") << " <file>      Output JSON path (default: <alignment>.TOGGLE.json)\n"
              << "  " << Console::brand("--modern-json") << "            Emit HyPhy 3.0 Modern JSON schema (default)\n"
              << "  " << Console::brand("--legacy-json") << "            Emit HyPhy 2.5 MLE-table JSON schema\n"
              << "  " << Console::brand("--threads") << " <N>            OpenMP threads (0 = auto)\n"
              << "  " << Console::brand("--all-sites") << "              Display all variable sites in console table\n"
              << "  " << Console::brand("--quiet, -q") << "              Suppress progress banners and tables\n"
              << "  " << Console::brand("--help, -h") << "               Show this help message\n\n"
              << Console::bold("Examples:") << "\n"
              << "  " << prog << " --alignment abo_primates.fa --max-alleles 2 --pvalue 0.05 --output abo.TOGGLE.json\n"
              << "  " << prog << " -u abo_raw.fa --keep-pseudogenes --max-alleles 2 --output abo.TOGGLE.json\n"
              << "  " << prog << " -a mhc_drb1.fa --max-alleles 3 --multihit-in --output drb1.TOGGLE.json\n\n";
}

int run_toggle(int argc, char* argv[]) {
    CommonCLIOptions opts;
    opts.pvalue_threshold = 0.05;
    ToggleSettings tsettings;
    tsettings.p_value_threshold = 0.05;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto status = parse_common_cli_arg(i, argc, argv, opts);
        if (status == CommonArgResult::HelpShown) {
            return 0;
        }
        if (status) {
            if (opts.has_error) return 1;
        } else if (arg == "--max-alleles" && i + 1 < argc) {
            try {
                tsettings.max_alleles = static_cast<size_t>(parse_nonneg_ull("--max-alleles", argv[++i], 3, 2));
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
        } else if (arg == "--srv") {
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                std::string val = argv[++i];
                if (val == "Yes" || val == "yes" || val == "YES" || val == "true" || val == "True" || val == "1") {
                    tsettings.srv = true;
                } else if (val == "No" || val == "no" || val == "NO" || val == "false" || val == "False" || val == "0") {
                    tsettings.srv = false;
                } else {
                    std::cerr << Console::danger("Error: invalid --srv value '") << val << "'. Expected 'Yes' or 'No'.\n";
                    return 1;
                }
            } else {
                tsettings.srv = true;
            }
        } else if (arg == "--no-srv") {
            tsettings.srv = false;
        } else if (arg == "--multihit-in" || arg == "--allow-multihit-in") {
            tsettings.multihit_in = true;
        } else if (arg == "--min-depth-frac" && i + 1 < argc) {
            try {
                tsettings.min_depth_frac = parse_probability("--min-depth-frac", argv[++i]);
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
        } else if (arg == "--min-parsimony" && i + 1 < argc) {
            try {
                tsettings.min_parsimony_in = static_cast<size_t>(parse_nonneg_ull("--min-parsimony", argv[++i], 1000000, 1));
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
        } else if (arg == "--fdr" && i + 1 < argc) {
            try {
                tsettings.fdr_threshold = parse_probability("--fdr", argv[++i]);
            } catch (const std::exception& e) {
                std::cerr << Console::danger("Error: ") << e.what() << "\n";
                return 1;
            }
        } else if (arg == "--help" || arg == "-h") {
            print_toggle_usage(argv[0]);
            return 0;
        } else {
            std::cerr << Console::danger("Error: Unknown or incomplete argument: ") << arg << "\n";
            print_toggle_usage(argv[0]);
            return 1;
        }
    }

    if (opts.alignment_file.empty()) {
        std::cerr << Console::danger("Error: --alignment or --unaligned is required.\n\n");
        print_toggle_usage(argv[0]);
        return 1;
    }

    finalize_common_cli_options(opts, ".TOGGLE.json");
    tsettings.p_value_threshold = opts.pvalue_threshold;
    tsettings.full_model = opts.full_model;
    tsettings.test_branches = opts.branches;
    tsettings.test_branch_regex = opts.branch_regex;

    if (!opts.quiet) {
        print_toggle_banner();
    }

    auto start_time = std::chrono::high_resolution_clock::now();
    std::string start_iso = Provenance::current_iso8601();
    std::string cli_cmd = join_cli_command(argc, argv);

    LoadedCodonDataset data;
    if (!load_codon_dataset(opts, data)) {
        return 1;
    }
    auto& [gcode, aln, tree, ohmic_net, tree_source] = data;

    try {
        (void)tree.select_branches(tsettings.test_branches, tsettings.test_branch_regex);
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error in branch selection: ") << e.what() << "\n";
        return 1;
    }

    if (!opts.quiet) {
        Panel::print_card("Dataset & Phylogeny", {
            {"Alignment File", opts.alignment_file},
            {"Sequences / Taxa", std::to_string(aln.num_taxa)},
            {"Codon Sites", std::to_string(aln.num_codons) + " (" + std::to_string(aln.num_codons * 3) + " nt)"},
            {"Unique Patterns", std::to_string(aln.patterns.size())},
            {"Tree Source", tree_source + " (" + std::to_string(tree.num_nodes()) + " nodes, " + std::to_string(aln.num_taxa) + " leaves)"},
            {"Calibration", "Option C1 Uniform Mixture (K_max=" + std::to_string(tsettings.max_alleles) +
                            (tsettings.multihit_in ? ", multihit-in" : ", 1-step-connected") + ")"}
        });
    }

    ToggleAnalyzer toggle = ToggleAnalyzer::create_and_fit(tree, std::move(aln), tsettings);
    const bool show_pb = (!opts.quiet) && (opts.show_progress || opts.force_progress);
    toggle.run(show_pb);

    auto end_time = std::chrono::high_resolution_clock::now();
    double total_sec = std::chrono::duration<double>(end_time - start_time).count();

    std::unordered_map<std::string, size_t> counts;
    for (const auto& r : toggle.site_results) {
        counts[r.classification]++;
    }

    if (!opts.quiet) {
        Table tab;
        for (const char* col_h : {"Site", "Set", "nAA", "1Step", "alpha", "beta_in", "beta_out",
                                  "omega_in", "omega_out", "p_super", "p_closed", "Sw", "Depth%", "Regime"}) {
            tab.add_column(col_h);
        }
        size_t shown = 0;
        for (const auto& r : toggle.site_results) {
            if (r.invariable) continue;
            bool interesting = (r.classification == "oligo_balancing" ||
                                r.classification == "shallow_ils" ||
                                r.classification == "open_diversifying");
            if (!opts.all_sites && !interesting) continue;
            shown++;
            auto fmt_d = [](double v, int prec = 2) {
                std::ostringstream ss;
                ss << std::fixed << std::setprecision(prec) << v;
                return ss.str();
            };
            auto fmt_p = [](double p) {
                if (p < 1e-4) {
                    std::ostringstream ss;
                    ss << std::scientific << std::setprecision(2) << p;
                    return ss.str();
                }
                std::ostringstream ss;
                ss << std::fixed << std::setprecision(4) << p;
                return ss.str();
            };
            std::string cls_disp = r.classification;
            if (r.classification == "oligo_balancing") cls_disp = Console::success(r.classification);
            else if (r.classification == "open_diversifying") cls_disp = Console::danger(r.classification);
            else if (r.classification == "shallow_ils") cls_disp = Console::warning(r.classification);

            tab.add_row({
                std::to_string(r.site_index + 1),
                r.active_set,
                std::to_string(r.n_aa),
                r.is_1step_connected ? "1" : "0",
                fmt_d(r.alpha),
                fmt_d(r.beta_in),
                fmt_d(r.beta_out, 3),
                fmt_d(r.omega_in),
                fmt_d(r.omega_out, 3),
                fmt_p(r.p_super),
                fmt_p(r.p_closed),
                std::to_string(r.parsimony_in),
                fmt_d(100.0 * r.frac_tree_depth_shared, 0) + "%",
                cls_disp
            });
        }
        if (shown > 0) {
            std::cout << "\n";
            tab.print();
        } else {
            std::cout << Console::muted("  No variable sites matched display filter (use --all-sites to inspect all).\n\n");
        }

        std::vector<std::pair<std::string, std::string>> sum_items = {
            {"Candidate Repertoires (Option C1)", std::to_string(toggle.candidate_masks.size()) + " subsets"},
            {"Oligo-Allelic LTBS (oligo_balancing)", Console::success(std::to_string(counts["oligo_balancing"]))},
            {"Shallow Toggling / ILS (shallow_ils)", std::to_string(counts["shallow_ils"])},
            {"Open-Alphabet Diversifying", std::to_string(counts["open_diversifying"])},
            {"Purifying Selection", std::to_string(counts["purifying"])},
            {"Constrained Neutral", std::to_string(counts["neutral_constrained"])},
            {"Invariable", std::to_string(counts["invariable"])},
            {"JSON Output", opts.output_file},
            {"Runtime", std::to_string(total_sec) + " s"}
        };
        std::string concl = std::to_string(counts["oligo_balancing"]) +
            " oligo-allelic balancing, " + std::to_string(counts["shallow_ils"]) +
            " shallow ILS, and " + std::to_string(counts["open_diversifying"]) +
            " open diversifying site(s)";
        Panel::print_summary_card("TOGGLE-BS Analysis Summary", sum_items, concl, true);
    }

    Provenance prov = build_cli_provenance(opts, cli_cmd, start_iso, total_sec);
    nlohmann::json out_j = (opts.json_format == JSONFormat::Legacy)
        ? toggle.to_legacy_json(opts.alignment_file, "", total_sec)
        : toggle.to_modern_json(opts.alignment_file, "", prov, total_sec);
    if (!write_cli_json_and_html(opts, out_j)) {
        return 1;
    }

    return 0;
}

#ifdef HYPHY3_LEGACY_STANDALONE_MAIN
int main(int argc, char* argv[]) {
    try {
        return run_toggle(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error: ") << e.what() << "\n";
        return 1;
    }
}
#endif
