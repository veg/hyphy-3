#include "hyphy/core/types.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/analyses/relax.hpp"
#include "hyphy/analyses/esm_selection.hpp"
#include "hyphy/analyses/hierarchical_selection.hpp"

#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <chrono>
#include <iomanip>

using namespace hyphy::core;
using namespace hyphy::analyses;

static void print_relax_banner(bool esm_mode = false) {
    if (esm_mode) {
        Panel::print_banner(
            "ESM-RELAX",
            "ESM-2 Informed Test for Selection Relaxation",
            "Landscape-stringency and rate relaxation/intensification across branch sets",
            "Citation: Mol Biol Evol. 32(3): 820-832 (2015) • v3.0.0"
        );
    } else {
        Panel::print_banner(
            "RELAX",
            "Test for Selection Relaxation",
            "Detecting relaxed or intensified selection in a phylogenetic framework",
            "Citation: Mol Biol Evol. 32(3): 820-832 (2015) • v3.0.0"
        );
    }
}

static void print_relax_usage(const char* prog, bool esm_mode = false) {
    print_relax_banner(esm_mode);
    std::cout << Console::bold("Usage:") << " " << prog << " [OPTIONS]\n\n"
              << Console::bold("Required arguments:") << "\n"
              << "  " << Console::brand("--alignment") << " <file>   Path to codon alignment (FASTA or NEXUS)\n\n"
              << Console::bold("Optional arguments:") << "\n"
              << "  " << Console::brand("--tree") << " <file>        Path to Newick tree file or 'auto' (optional; auto-infers ML tree via TreeEngine if omitted or 'auto')\n"
              << "  " << Console::brand("--ohmic, --omhic") << "     Infer Ohmic network & Wheatstone bridges (empirical conductances)\n"
              << "  " << Console::brand("--hyphaeon") << "           Opt-in: HyphAeon 384D transformer conductances (needs Python aeon-core)\n"
              << "  " << Console::brand("--embeddings") << " <file>  Path to precomputed [N x D] taxon embeddings TSV/CSV for Ohmic\n"
              << "  " << Console::brand("--code") << " <name>        Genetic code (default: Universal)\n"
              << "  " << Console::brand("--test, --branches") << " <spec> Test set: tag present in tree (e.g. T, TEST, FG), or comma-separated exact\n"
              << "                       branch names, or 'regex:<pattern>' (default: {TEST}/{T}/{FG} tags)\n"
              << "  " << Console::brand("--reference") << " <spec>   Reference set, same syntax (default: {REFERENCE}/{R}/{BG} tags or complement)\n"
              << "  " << Console::brand("--test-regex") << " <re>    Test set by case-insensitive regex on branch names/tags\n"
              << "  " << Console::brand("--reference-regex") << " <re> Reference set by case-insensitive regex on branch names/tags\n"
              << "  " << Console::brand("--pvalue") << " <threshold> Significance threshold for LRT (default: 0.05)\n"
              << "  " << Console::brand("--threads") << " <N>        Number of OpenMP worker threads (0 = auto)\n"
              << "  " << Console::brand("--output") << " <file>      Path to output JSON file (default: <alignment>.RELAX.json)\n"
              << "  " << Console::brand("--html") << " <file>        Also write a self-contained interactive HTML report\n"
              << "  " << Console::brand("--no-branch-opt") << "      Disable individual branch length refinement (use proportional scaling)\n"
              << "  " << Console::brand("--branch-lengths") << " <m> Branch length optimization: auto, joint, scaled, or fixed (default: auto; scaled for N>=120)\n"
              << "  " << Console::brand("--fast") << "               Alias for --branch-lengths scaled\n"
              << "  " << Console::brand("--joint-cycles") << " <N>   Max alternating (distribution <-> branch length) cycles (default: 15)\n"
              << "  " << Console::brand("--relax-normalization") << " <shared|per-class>  Omega-class rate normalization (default: shared =\n"
              << "                       one synonymous rate per branch, branch length = mixture expectation, as in HyPhy 2.5;\n"
              << "                       per-class = legacy hyphy-3 behavior, for comparison)\n"
              << "  " << Console::brand("--relax-mixture") << " <branch-site|site>  Omega mixture level (default: branch-site =\n"
              << "                       P_b = sum_c w_c exp(Q_c t_b) per branch, as in HyPhy 2.5 BS-REL; site = legacy hyphy-3)\n"
              << "  " << Console::brand("--mode") << " <type>        RELAX test mode (supported: 'Classic mode', default)\n"
              << "  " << Console::brand("--rates") << " <N>          Number of omega rate classes (supported: 3, default)\n"
              << "  " << Console::brand("--srv") << " <Yes|No>       Synonymous rate variation (supported: No in standalone hyphy_relax; use hyphy_busted --phenotype --relax)\n"
              << "  " << Console::brand("--multiple-hits") << " <m>  Multi-hit mode (supported: None in standalone hyphy_relax; use hyphy_busted --phenotype --relax)\n"
              << "  " << Console::brand("--error-sink") << " <Yes|No> Error-sink class (supported: No in standalone hyphy_relax; use hyphy_busted --phenotype --relax)\n"
              << "  " << Console::brand("--grid-size") << " <N>       Number of initial candidate points evaluated for RELAX fits (default: 8 null / 12 alt)\n"
              << "  " << Console::brand("--starting-points") << " <N> Number of top-ranked initial seeds refined via Nelder-Mead (default: 1)\n"
              << "  " << Console::brand("--min-taxon-coverage") << " <f> Abort if any Test/Ref leaf has sense-codon coverage below <f> in [0,1] (default: 0 = warn only)\n"
              << "  " << Console::brand("--domains") << " <spec|file>  Domain-partitioned RELAX (e.g. 'RING:1-110,Core:111-300' or BED/TSV file)\n"
              << "  " << Console::brand("--domains-only") << "       Exclude unannotated remainder codons from domain-partitioned RELAX\n"
              << "  " << Console::brand("--domain-omegas") << " <m>  Domain reference omega support: auto, shared, or independent (default: auto)\n"
              << "  " << Console::brand("--progress") << "           Force interactive progress bar\n"
              << "  " << Console::brand("--no-progress") << "        Disable progress bar\n"
              << "  " << Console::brand("--help, -h") << "           Show this help message\n\n"
              << Console::bold("Examples:") << "\n"
              << "  " << prog << " --alignment data/Fig4E.nex\n"
              << "  " << prog << " --alignment data/cd2.fna --tree auto --output cd2.RELAX.json\n"
              << "  " << prog << " --alignment data/gene.fna --tree data/gene.nwk --test-regex \"PSEUDOGENE\" --threads 8\n\n";
}

static int run_relax_impl(int argc, char* argv[], bool force_esm) {
    CommonCLIOptions cli;
    const bool invoked_as_esm = force_esm || is_esm_subcommand(argc > 0 ? argv[0] : "");
    if (invoked_as_esm) cli.use_esm = true;
    RELAXSettings settings;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];

        // RELAX-specific spellings that the shared parser would otherwise
        // consume into cli.* fields this tool does not read.
        if ((arg == "--test" || arg == "--branches" || arg == "-b" || arg == "--test-branches") && i + 1 < argc) {
            settings.test_branch_regex = argv[++i];
            continue;
        }
        if ((arg == "--pvalue" || arg == "-p") && i + 1 < argc) {
            settings.p_value_threshold = parse_probability("--pvalue", argv[++i]);
            continue;
        }

        auto status = parse_common_cli_arg(i, argc, argv, cli);
        if (status == CommonArgParseStatus::HelpShown) return 0;
        if (status == CommonArgParseStatus::Handled) continue;
        if (status == CommonArgParseStatus::Error) return 1;

        if (arg == "--reference" && i + 1 < argc) {
            settings.reference_branch_regex = argv[++i];
        } else if (arg == "--no-branch-opt" || arg == "--no-refine-branches") {
            settings.refine_branch_lengths = false;
            settings.branch_length_mode = RELAXBranchLengthMode::Fixed;
        } else if (arg == "--fast") {
            settings.refine_branch_lengths = true;
            settings.branch_length_mode = RELAXBranchLengthMode::Scaled;
        } else if (arg == "--branch-lengths" && i + 1 < argc) {
            std::string blm = argv[++i];
            std::transform(blm.begin(), blm.end(), blm.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (blm == "auto") {
                settings.refine_branch_lengths = true;
                settings.branch_length_mode = RELAXBranchLengthMode::Auto;
            } else if (blm == "joint") {
                settings.refine_branch_lengths = true;
                settings.branch_length_mode = RELAXBranchLengthMode::Joint;
            } else if (blm == "scaled" || blm == "fast") {
                settings.refine_branch_lengths = true;
                settings.branch_length_mode = RELAXBranchLengthMode::Scaled;
            } else if (blm == "fixed") {
                settings.refine_branch_lengths = false;
                settings.branch_length_mode = RELAXBranchLengthMode::Fixed;
            } else {
                std::cerr << Console::danger("Error: --branch-lengths must be 'auto', 'joint', 'scaled', or 'fixed' ")
                          << "(got '" << blm << "').\n";
                return 1;
            }
        } else if (arg == "--joint-cycles" && i + 1 < argc) {
            // Must be >= 1: silently clamping "-5" -> 1 cycle would run an
            // unoptimized fit and report success (worse than rejecting it).
            settings.max_joint_cycles = static_cast<int>(parse_nonneg_ull(
                "--joint-cycles", argv[++i], std::numeric_limits<int>::max(), 1));
        } else if (arg == "--test-regex" && i + 1 < argc) {
            settings.test_branch_regex = argv[++i];
            settings.test_is_regex = true;
        } else if (arg == "--reference-regex" && i + 1 < argc) {
            settings.reference_branch_regex = argv[++i];
            settings.reference_is_regex = true;
        } else if (arg == "--relax-normalization" && i + 1 < argc) {
            std::string norm = argv[++i];
            if (norm == "per-class" || norm == "perclass") {
                settings.normalization = RELAXNormalization::PerClass;
            } else if (norm == "shared" || norm == "shared-mixture" || norm == "mixture") {
                settings.normalization = RELAXNormalization::SharedMixture;
            } else {
                std::cerr << Console::danger("Error: --relax-normalization must be 'per-class' or 'shared' ") << "(got '" << norm << "').\n";
                return 1;
            }
        } else if (arg == "--relax-mixture" && i + 1 < argc) {
            std::string lvl = argv[++i];
            if (lvl == "site") {
                settings.mixture_level = RELAXMixtureLevel::Site;
            } else if (lvl == "branch-site" || lvl == "branchsite") {
                settings.mixture_level = RELAXMixtureLevel::BranchSite;
            } else {
                std::cerr << Console::danger("Error: --relax-mixture must be 'site' or 'branch-site' ") << "(got '" << lvl << "').\n";
                return 1;
            }
        } else if (arg == "--mode" && i + 1 < argc) {
            std::string m = argv[++i];
            if (m != "Classic mode" && m != "Classic" && m != "classic") {
                std::cerr << Console::danger("Error: Standalone hyphy_relax implements 'Classic mode' (2-way Test vs Reference) ") << "(got '" << m << "').\n";
                return 1;
            }
        } else if (arg == "--rates" && i + 1 < argc) {
            int r = static_cast<int>(
                parse_nonneg_ull("--rates", argv[++i], std::numeric_limits<int>::max()));
            if (r != 3) {
                std::cerr << Console::danger("Error: Standalone hyphy_relax implements 3 omega classes (--rates 3) ") << "(got --rates " << r
                          << "). Use 'hyphy_busted --phenotype --relax --rates " << r << "' for arbitrary K.\n";
                return 1;
            }
        } else if (arg == "--srv") {
            std::string val = "Yes";
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                val = argv[++i];
            }
            if (val != "No" && val != "no" && val != "false" && val != "0") {
                std::cerr << Console::danger("Error: Synonymous rate variation (--srv) is not supported in standalone hyphy_relax. ")
                          << "Use 'hyphy_busted --phenotype --relax --srv' instead.\n";
                return 1;
            }
        } else if (arg == "--syn-rates" && i + 1 < argc) {
            int sr = static_cast<int>(
                parse_nonneg_ull("--syn-rates", argv[++i], std::numeric_limits<int>::max()));
            if (sr > 1) {
                std::cerr << Console::danger("Error: --syn-rates > 1 is not supported in standalone hyphy_relax. ")
                          << "Use 'hyphy_busted --phenotype --relax --srv --syn-rates " << sr << "' instead.\n";
                return 1;
            }
        } else if (arg == "--multiple-hits" && i + 1 < argc) {
            std::string mh = argv[++i];
            if (mh != "None" && mh != "none" && mh != "No" && mh != "no") {
                std::cerr << Console::danger("Error: Multi-hit substitutions (--multiple-hits " + mh + ") are not supported in standalone hyphy_relax. ")
                          << "Use 'hyphy_busted --phenotype --relax --multiple-hits " << mh << "' instead.\n";
                return 1;
            }
        } else if (arg == "--error-sink") {
            std::string val = "Yes";
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                val = argv[++i];
            }
            if (val != "No" && val != "no" && val != "false" && val != "0") {
                std::cerr << Console::danger("Error: Error-sink mixture component (--error-sink) is not supported in standalone hyphy_relax. ")
                          << "Use 'hyphy_busted --phenotype --relax --error-sink' instead.\n";
                return 1;
            }
        } else if (arg == "--grid-size" && i + 1 < argc) {
            settings.grid_size = static_cast<int>(parse_nonneg_ull(
                "--grid-size", argv[++i], std::numeric_limits<int>::max(), 1));
        } else if (arg == "--starting-points" && i + 1 < argc) {
            settings.starting_points = static_cast<int>(parse_nonneg_ull(
                "--starting-points", argv[++i], std::numeric_limits<int>::max(), 1));
        } else if (arg == "--min-taxon-coverage" && i + 1 < argc) {
            settings.min_taxon_coverage = parse_probability("--min-taxon-coverage", argv[++i]);
        } else if (arg == "--domains" && i + 1 < argc) {
            settings.domains_spec = argv[++i];
        } else if (arg == "--domains-only") {
            settings.domains_only = true;
        } else if (arg == "--domain-omegas" && i + 1 < argc) {
            std::string dm = argv[++i];
            std::transform(dm.begin(), dm.end(), dm.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (dm == "auto") {
                settings.domain_omega_mode = RELAXDomainOmegaMode::Auto;
            } else if (dm == "shared") {
                settings.domain_omega_mode = RELAXDomainOmegaMode::SharedSupport;
            } else if (dm == "independent" || dm == "free") {
                settings.domain_omega_mode = RELAXDomainOmegaMode::Independent;
            } else {
                std::cerr << Console::danger("Error: --domain-omegas must be 'auto', 'shared', or 'independent' ") << "(got '" << dm << "').\n";
                return 1;
            }
        } else if (arg == "--help" || arg == "-h") {
            print_relax_usage(argv[0], invoked_as_esm || cli.use_esm);
            return 0;
        } else {
            std::cerr << Console::danger("Error: Unknown argument: ") << arg << "\n";
            print_relax_usage(argv[0], invoked_as_esm || cli.use_esm);
            return 1;
        }
    }

    // Keep shared option fields in sync with the effective analysis settings so
    // build_cli_provenance records what was actually used.
    cli.branches = settings.test_branch_regex;
    cli.pvalue_threshold = settings.p_value_threshold;

    if (cli.alignment_file.empty()) {
        std::cerr << Console::danger("Error: --alignment is required.\n\n");
        print_relax_usage(argv[0], invoked_as_esm || cli.use_esm);
        return 1;
    }

    finalize_common_cli_options(cli, invoked_as_esm ? ".ESM_RELAX.json" : ".RELAX.json");
    ScopedQuietCout quiet_guard(cli.quiet);
    if (!cli.quiet) print_relax_banner(invoked_as_esm || cli.use_esm);

    auto start_time = std::chrono::high_resolution_clock::now();
    std::string start_iso = Provenance::current_iso8601();
    std::string cli_cmd = join_cli_command(argc, argv);

    LoadedCodonDataset ds;
    std::shared_ptr<const HierarchicalArchive> h_arch;
    size_t h_comp_idx = 0;
    if (!load_codon_dataset(cli, ds, false, false, &h_arch, &h_comp_idx)) {
        return 1;
    }

    if (h_arch && h_arch->components.size() > 1 && cli.component_id < 0) {
        std::shared_ptr<const GeneticCode> explicit_gc =
            cli.code_explicitly_set ? GeneticCode::from_name(cli.code_name) : nullptr;
        auto end_pre = std::chrono::high_resolution_clock::now();
        double pre_sec = std::chrono::duration<double>(end_pre - start_time).count();
        Provenance prov = build_cli_provenance(cli, cli_cmd, start_iso, pre_sec);
        nlohmann::json out_j = run_multi_component_hierarchical(
            *h_arch, cli, explicit_gc, [&](size_t ci, const LoadedCodonDataset& cds) {
                if (should_run_stratified(h_arch.get(), ci, cli)) {
                    return run_hierarchical_relax(*h_arch, ci, cds, cli, settings, prov);
                }
                auto cr = RELAXAnalyzer::create(cds.tree, cds.aln, settings);
                auto cres = cr.run(nullptr, false, false);
                nlohmann::json cj = cres.to_json(cds.tree, cds.aln, cli.json_format, prov);
                if (cli.json_format == JSONFormat::ModernV3 && cds.aln.hierarchical_meta) {
                    attach_hierarchical_json_blocks(cj, *cds.aln.hierarchical_meta, cli.include_bubbles, cds.gcode.get());
                }
                return cj;
            });
        return write_cli_json_and_html(cli, out_j) ? 0 : 1;
    }

    if (cli.esm_requested()) {
        auto relax_part = RELAXAnalyzer::create(ds.tree, ds.aln, settings);
        if (relax_part.test_branch_names.empty() || relax_part.ref_branch_names.empty()) {
            std::cerr << Console::danger("Error: ESM-RELAX requires non-empty Test and Reference branch partitions.\n");
            return 1;
        }
        std::vector<bool> is_test = relax_part.is_test_branch;
        std::vector<bool> is_ref(ds.tree.num_nodes(), false);
        for (size_t nid = 0; nid < relax_part.branch_partition.size() && nid < is_ref.size(); ++nid) {
            if (relax_part.branch_partition[nid] == 0) is_ref[nid] = true;
        }

        ESMSelectionSettings es;
        es.p_value_threshold = settings.p_value_threshold;
        es.refine_branch_lengths = settings.refine_branch_lengths && cli.full_model;
        es.weight_homology = cli.weight_homology;
        es.test_branches = settings.test_branch_regex;
        es.quiet = cli.quiet;
        Preferences priors = resolve_cli_site_priors(
            ds.aln, &ds.tree, *ds.gcode, cli, es.beta_fixed
        );

        ESMSelectionAnalyzer an(ds.tree, ds.aln, std::move(priors), es);
        auto base = an.fit_baseline();
        auto rres = an.run_relax(is_test, is_ref);

        auto end_time = std::chrono::high_resolution_clock::now();
        double total_sec = std::chrono::duration<double>(end_time - start_time).count();
        Provenance prov = build_cli_provenance(cli, cli_cmd, start_iso, total_sec);

        if (!cli.quiet) {
            Panel::print_summary_card("ESM-RELAX Results Summary", {
                {"ESM Model", base.model_name},
                {"Stringency beta_0", std::to_string(base.beta_0)},
                {"Relaxation K", std::to_string(rres.k_relax)},
                {"LRT / p-value", std::to_string(rres.lrt) + " / " + std::to_string(rres.p_value)},
                {"Call", rres.call}
            }, "ESM-RELAX analysis complete.", rres.p_value <= es.p_value_threshold);
        }

        nlohmann::json out_j = ESMSelectionAnalyzer::to_modern_json(
            "esm_relax", base.fitted_tree, ds.aln, base, es, prov, cli.alignment_file, nullptr, nullptr, nullptr, &rres
        );
        if (ds.aln.hierarchical_meta) {
            attach_hierarchical_json_blocks(out_j, *ds.aln.hierarchical_meta, cli.include_bubbles, ds.gcode.get());
        }
        return write_cli_json_and_html(cli, out_j) ? 0 : 1;
    }

    if (should_run_stratified(h_arch.get(), h_comp_idx, cli)) {
        Provenance prov0 = build_cli_provenance(cli, cli_cmd, start_iso, 0.0);
        RELAXResult prim_res;
        nlohmann::json out_j = run_hierarchical_relax(
            *h_arch, h_comp_idx, ds, cli, settings, prov0, &prim_res);
        auto end_time = std::chrono::high_resolution_clock::now();
        double total_sec = std::chrono::duration<double>(end_time - start_time).count();
        if (cli.json_format == JSONFormat::ModernV3 && out_j.contains("provenance")) {
            out_j["provenance"] = build_cli_provenance(cli, cli_cmd, start_iso, total_sec).to_json();
        }
        return write_cli_json_and_html(cli, out_j) ? (prim_res.is_failed ? 1 : 0) : 1;
    }

    auto& code = ds.gcode;
    auto& aln = ds.aln;
    auto& tree = ds.tree;
    const auto& tree_source = ds.tree_source;

    // Initialize and Run RELAX
    auto relax = RELAXAnalyzer::create(tree, aln, settings);

    if (relax.test_branch_names.empty()) {
        std::cerr << Console::danger("Error: No Test branches found! Annotate branches with {TEST}/{T}/{FG} in Newick or pass --test <spec>.\n");
        return 1;
    }

    std::vector<std::pair<std::string, std::string>> card_items = {
        {"Alignment File", cli.alignment_file},
        {"Sequences / Taxa", std::to_string(aln.num_taxa)},
        {"Codon Sites", std::to_string(aln.num_codons) + " (" + std::to_string(aln.num_codons * 3) + " nt)"},
        {"Unique Patterns", std::to_string(aln.patterns.size())},
        {"Tree", tree_source + " (" + std::to_string(tree.num_nodes()) + " nodes, " + std::to_string(tree.num_leaves()) + " leaves)"},
        {"Test Branches", std::to_string(relax.test_branch_names.size()) + " branches"},
        {"Reference Branches", std::to_string(relax.ref_branch_names.size()) + " branches"}
    };
    if (!relax.unclassified_branch_names.empty()) {
        card_items.push_back({"Unclassified Branches", std::to_string(relax.unclassified_branch_names.size()) + " branches"});
    }
    card_items.push_back({"Genetic Code", code->name});
    card_items.push_back({"Omega Mixture",
        std::string(settings.mixture_level == RELAXMixtureLevel::BranchSite ? "branch-site" : "site (legacy)") + ", " +
        (settings.normalization == RELAXNormalization::SharedMixture ? "shared synonymous rate" : "per-class normalization (legacy)")});
    Panel::print_card("Dataset & Phylogeny", card_items);

    Panel::print_step(1, 3, "Fitting Baseline & Separate-Rates Codon Models", "GTR & MG94xREV");

    std::function<void(const std::string&, double)> progress_cb = nullptr;
    if (!cli.show_progress && !cli.force_progress) {
        progress_cb = [](const std::string& stage, double frac) {
            std::cout << "  " << Console::muted("↳ [") << std::setw(3) << static_cast<int>(frac * 100) 
                      << Console::muted("%] ") << stage << std::endl;
        };
    }

    Panel::print_step(2, 3, "Running RELAX Inference Pipeline", 
                      settings.refine_branch_lengths ? "Two-loop L-BFGS branch refinement enabled" : "Proportional branch scaling");

    auto res = relax.run(progress_cb, cli.show_progress, cli.force_progress);

    // Rate distributions
    Table rate_table;
    rate_table.add_column("Class", Table::Align::Center, 5);
    rate_table.add_column("Ref omega", Table::Align::Right, 12);
    rate_table.add_column("Ref Proportion", Table::Align::Right, 14);
    rate_table.add_column("Test omega", Table::Align::Right, 12);
    rate_table.add_column("Test Proportion", Table::Align::Right, 15);

    for (size_t c = 0; c < res.alternative_fit.reference_distribution.omegas.size(); ++c) {
        std::ostringstream w_r_ss, p_r_ss, w_t_ss, p_t_ss;
        w_r_ss << std::fixed << std::setprecision(4) << res.alternative_fit.reference_distribution.omegas[c];
        p_r_ss << std::fixed << std::setprecision(4) << res.alternative_fit.reference_distribution.weights[c];
        w_t_ss << std::fixed << std::setprecision(4) << res.alternative_fit.test_distribution.omegas[c];
        p_t_ss << std::fixed << std::setprecision(4) << res.alternative_fit.test_distribution.weights[c];

        rate_table.add_row({
            std::to_string(c),
            w_r_ss.str(),
            p_r_ss.str(),
            w_t_ss.str(),
            p_t_ss.str()
        });
    }

    if (res.is_failed) {
        std::cerr << Console::danger("Error: RELAX analysis failed to converge or likelihood underflowed: ")
                  << res.error_message << "\n";
        return 1;
    }

    std::ostringstream k_ss, lrt_ss, p_ss, gtr_ss, mg_ss, alt_ss, null_ss, time_ss;
    k_ss << std::fixed << std::setprecision(4) << res.k;
    lrt_ss << std::fixed << std::setprecision(2) << res.lrt;
    p_ss << std::scientific << std::setprecision(4) << res.p_value;
    gtr_ss << std::fixed << std::setprecision(2) << res.gtr_log_likelihood << " (AICc: " << res.gtr_aicc << ")";
    mg_ss << std::fixed << std::setprecision(2) << res.mg94_log_likelihood << " (AICc: " << res.mg94_aicc << ")";
    alt_ss << std::fixed << std::setprecision(2) << res.alternative_fit.log_likelihood << " (AICc: " << res.alternative_fit.aicc << ")";
    null_ss << std::fixed << std::setprecision(2) << res.null_fit.log_likelihood << " (AICc: " << res.null_fit.aicc << ")";
    time_ss << std::fixed << std::setprecision(2) << res.runtime_seconds << " s";

    std::string conclusion;
    if (res.is_significant) {
        if (res.is_relaxed) {
            conclusion = "SIGNIFICANT RELAXATION of selection on Test branches (K = " + k_ss.str() + " < 1, p = " + p_ss.str() + ")";
        } else {
            conclusion = "SIGNIFICANT INTENSIFICATION of selection on Test branches (K = " + k_ss.str() + " > 1, p = " + p_ss.str() + ")";
        }
    } else {
        conclusion = "No significant evidence of relaxation or intensification (p = " + p_ss.str() + " > " + std::to_string(settings.p_value_threshold) + ")";
    }

    std::string json_desc = (cli.json_format == JSONFormat::Legacy) ? " [Legacy]" : " [Modern v3.0]";
    std::vector<std::pair<std::string, std::string>> sum_items = {
        {"Relaxation Parameter (K)", k_ss.str()},
        {"Likelihood Ratio Test (LRT)", lrt_ss.str()},
        {"p-value (asymptotic)", p_ss.str() + " [threshold: " + std::to_string(settings.p_value_threshold) + "]"},
        {"RELAX Alternative Log-L", alt_ss.str()},
        {"RELAX Null (K=1) Log-L", null_ss.str()},
        {"Nucleotide GTR Log-L", gtr_ss.str()},
        {"Separate Rates MG94xREV", mg_ss.str()},
        {"JSON Output File", cli.output_file + json_desc},
        {"Total Execution Time", time_ss.str()}
    };

    auto end_time = std::chrono::high_resolution_clock::now();
    double total_runtime = std::chrono::duration<double>(end_time - start_time).count();

    Provenance prov = build_cli_provenance(cli, cli_cmd, start_iso, total_runtime, {
        {"test", settings.test_branch_regex},
        {"pvalue", std::to_string(settings.p_value_threshold)},
        {"refine_branch_lengths", settings.refine_branch_lengths ? "true" : "false"}
    });

    // Save JSON (and optional HTML) before printing final tables/summary
    try {
        nlohmann::json out_j = res.to_json(tree, aln, cli.json_format, prov);
        if (cli.json_format == JSONFormat::ModernV3 && aln.hierarchical_meta != nullptr) {
            attach_hierarchical_json_blocks(out_j, *aln.hierarchical_meta, cli.include_bubbles, code.get());
        }
        if (!write_cli_json_and_html(cli, out_j)) {
            return 1;
        }
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error: Failed to write output: ") << e.what() << "\n";
        return 1;
    }

    std::cout << "\n" << Console::bold("  Inferred Rate Distributions (Alternative Model):") << "\n\n";
    rate_table.print();
    std::cout << "\n";

    Panel::print_summary_card("RELAX Selection Relaxation Analysis Summary", sum_items, conclusion, res.is_significant);
    if (res.domain_analysis.enabled) {
        std::cout << "\n" << Console::bold("  Domain-Partitioned RELAX (omega_mode=" + res.domain_analysis.omega_mode + "):") << "\n\n";
        Table dom_tbl;
        dom_tbl.add_column("Domain", Table::Align::Left);
        dom_tbl.add_column("Codons", Table::Align::Left);
        dom_tbl.add_column("N", Table::Align::Right);
        dom_tbl.add_column("K_d", Table::Align::Right);
        dom_tbl.add_column("LRT", Table::Align::Right);
        dom_tbl.add_column("p-val", Table::Align::Right);
        dom_tbl.add_column("Holm p", Table::Align::Right);
        dom_tbl.add_column("Cov(T/R)", Table::Align::Right);
        dom_tbl.add_column("Call", Table::Align::Left);
        for (const auto& d : res.domain_analysis.domains) {
            std::ostringstream ks, ls, ps, hps, cs;
            ks << std::fixed << std::setprecision(3) << d.k;
            ls << std::fixed << std::setprecision(2) << d.lrt;
            ps << std::scientific << std::setprecision(2) << d.p_value;
            hps << std::scientific << std::setprecision(2) << d.holm_p_value;
            cs << std::fixed << std::setprecision(2) << d.test_to_ref_coverage_ratio
               << (d.truncation_flag ? " [TRUNC]" : "");
            dom_tbl.add_row({d.name, d.range_1based, std::to_string(d.num_codons),
                             ks.str(), ls.str(), ps.str(), hps.str(), cs.str(), d.call});
        }
        dom_tbl.print();
        std::ostringstream hs;
        hs << std::fixed << std::setprecision(2)
           << "  Heterogeneity LRT (H2 vs H1, df=" << res.domain_analysis.heterogeneity_df
           << "): " << res.domain_analysis.heterogeneity_lrt
           << "  |  p = " << std::scientific << std::setprecision(3) << res.domain_analysis.heterogeneity_p_value
           << (res.domain_analysis.domains_decoupled ? "  [DOMAINS DECOUPLED]" : "  [Shared K adequate]") << "\n";
        std::cout << hs.str();
    }
    for (const auto& w : res.quality_audit.warnings) {
        std::cout << Console::warning("Warning: " + w + "\n");
    }
    if (res.quality_audit.mirage_risk) {
        std::cout << Console::warning("Warning: Significant relaxation (K < 1) coincides with coverage/frameshift/stop flags — verify alignment quality before interpreting.\n");
    }
    return 0;
}

int run_relax(int argc, char* argv[]) {
    return run_relax_impl(argc, argv, false);
}

int run_esm_relax(int argc, char* argv[]) {
    return run_relax_impl(argc, argv, true);
}

#ifdef HYPHY3_LEGACY_STANDALONE_MAIN
int main(int argc, char* argv[]) {
    try {
        return run_relax(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << Console::danger("Error: ") << e.what() << "\n";
        return 1;
    }
}
#endif
