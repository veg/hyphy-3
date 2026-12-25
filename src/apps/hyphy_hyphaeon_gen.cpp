#include "hyphy/core/types.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/neighbor_joining.hpp"
#include "hyphy/core/hyphaeon_gen_bridge.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/analyses/epistatic_landscape.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <filesystem>
#include <fstream>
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

static void print_hyphaeon_gen_banner() {
    Panel::print_banner(
        "HYPHAEON-GEN",
        "Full-Sequence Coupled Epistatic Codon Landscape Engine (v4 Sparse-J)",
        "6-Rung Evolutionary Ladder, OpenMP Hobolth-Stone Path Integral & Epistatic Variants",
        "v3.0.0"
    );
}

static void print_hyphaeon_gen_usage(const char* prog) {
    print_hyphaeon_gen_banner();
    std::cout << Console::bold("Usage:") << " " << prog << " [OPTIONS]\n\n"
              << Console::bold("Required arguments:") << "\n"
              << "  " << Console::brand("--alignment, -a") << " <file>        Aligned in-frame codon FASTA or NEXUS\n\n"
              << Console::bold("Input & Bridge Options:") << "\n"
              << "  " << Console::brand("--tree, -t") << " <file|auto>        Rooted Newick tree (or 'auto' for NJ)\n"
              << "  " << Console::brand("--landscape") << " <file.hyphy3.json>  Precomputed hyphy3_landscape_v1 JSON (WASM-safe)\n"
              << "  " << Console::brand("--checkpoint") << " <file.pt>      Checkpoint for live Python hyphaeon-gen bridge\n"
              << "  " << Console::brand("--device") << " <dev>              PyTorch device: auto, cuda, mps, cpu\n"
              << "  " << Console::brand("--ref-taxon") << " <name>          Reference taxon for live inference\n"
              << "  " << Console::brand("--gene-id") << " <id>              Gene identifier label\n"
              << "  " << Console::brand("--code, -c") << " <name>           Genetic code (default: Universal; supports BASE+CODON=AA)\n"
              << "  " << Console::brand("--custom-code") << " <spec>      Override codon assignments (e.g. TAG=E,TGA=W)\n\n"
              << Console::bold("Analysis Options:") << "\n"
              << "  " << Console::brand("--n-bridges") << " <M>             Hobolth-Stone bridges per pair (0 skips; default: 64)\n"
              << "  " << Console::brand("--skip-fel") << "                  Skip sitewise Rung 1 FEL & Rung 2b ExcessFEL\n"
              << "  " << Console::brand("--include-eb-baseline") << "       Also fit non-neural Rung 2c EB-Dirichlet baseline\n"
              << "  " << Console::brand("--depth-gate-pairs") << " <mode>   Evidence-gate pairwise couplings: off, auto, on (default: off)\n"
              << "  " << Console::brand("--use-landscape-cf3x4") << "       Use JSON CF3x4 equilibrium instead of empirical MSA counts\n"
              << "  " << Console::brand("--mutations") << " <list>          Comma-separated specs (e.g. T196A,T196A:L204A)\n"
              << "  " << Console::brand("--allow-imputed-ref") << "         Allow scoring gapped/imputed reference positions\n"
              << "  " << Console::brand("--allow-unconverged") << "         Record warning instead of throwing on optimizer tolerance\n"
              << "  " << Console::brand("--simulate-replicates") << " <R>   Run R coupled Gillespie tree replicates\n"
              << "  " << Console::brand("--sample-denovo") << " <K>         Draw K coupled stationary MH samples\n"
              << "  " << Console::brand("--mh-steps-per-site") << " <S>     Coupled MH steps per site (default: 40)\n"
              << "  " << Console::brand("--asr") << " <out.asr.json>        Run Epistatic ASR & branch order posteriors (JSON)\n"
              << "  " << Console::brand("--asr-fasta") << " <out.anc.fa>    Run Epistatic ASR & write Rung 4 MAP nucleotide FASTA\n"
              << "  " << Console::brand("--asr-gibbs-sweeps") << " <N>      Coupled Gibbs burn-in sweeps for ASR (default: 12)\n"
              << "  " << Console::brand("--asr-order-bridges") << " <M>     Branch mutation-order bridges (default: 128)\n"
              << "  " << Console::brand("--seed") << " <N>                  RNG seed (default: 42)\n"
              << "  " << Console::brand("--threads, -T") << " <N>           OpenMP thread count (0 = auto)\n\n"
              << Console::bold("Output Options:") << "\n"
              << "  " << Console::brand("--output, -o") << " <file>         Output v3 JSON file (default: <alignment>.HYPHAEON.json)\n"
              << "  " << Console::brand("--html") << " <file>               Also write self-contained HTML report\n"
              << "  " << Console::brand("--quiet, -q") << "                 Suppress terminal summaries\n"
              << "  " << Console::brand("--version, -v") << "               Show version information\n"
              << "  " << Console::brand("--help, -h") << "                  Show this help message\n\n";
}

int run_hyphaeon_gen(int argc, char* argv[]) {
    std::string alignment_file;
    std::string tree_file;
    std::string landscape_file;
    std::string checkpoint_file;
    std::string device = "auto";
    std::string depth_gate_pairs = "off";
    std::string ref_taxon;
    std::string gene_id;
    std::string code_name = "Universal";
    std::string custom_code_overrides;
    std::string output_file;
    std::string html_file;
    std::string asr_json_file;
    std::string asr_fasta_file;
    int num_threads = 0;
    bool quiet = false;
    EpistaticConfig cfg;

    auto split_csv = [](const std::string& raw) -> std::vector<std::string> {
        std::vector<std::string> out;
        std::stringstream ss(raw);
        std::string item;
        while (std::getline(ss, item, ',')) {
            size_t b = 0, e = item.size();
            while (b < e && std::isspace(static_cast<unsigned char>(item[b]))) ++b;
            while (e > b && std::isspace(static_cast<unsigned char>(item[e - 1]))) --e;
            if (e > b) out.push_back(item.substr(b, e - b));
        }
        return out;
    };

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
            print_hyphaeon_gen_usage(argv[0]);
            return 0;
        } else if (arg == "--version" || arg == "-v") {
            std::cout << "HyPhy 3 v" HYPHY3_VERSION " (commit: " HYPHY3_GIT_COMMIT ", build: " HYPHY3_BUILD_TYPE ")\n";
            return 0;
        } else if ((arg == "--alignment" || arg == "-a" || arg == "--msa") && need_val("--alignment")) {
            alignment_file = argv[++i];
        } else if ((arg == "--tree" || arg == "-t") && need_val("--tree")) {
            tree_file = argv[++i];
        } else if (arg == "--landscape" && need_val("--landscape")) {
            landscape_file = argv[++i];
        } else if (arg == "--checkpoint" && need_val("--checkpoint")) {
            checkpoint_file = argv[++i];
        } else if (arg == "--device" && need_val("--device")) {
            device = argv[++i];
        } else if (arg == "--ref-taxon" && need_val("--ref-taxon")) {
            ref_taxon = argv[++i];
        } else if (arg == "--gene-id" && need_val("--gene-id")) {
            gene_id = argv[++i];
        } else if ((arg == "--code" || arg == "-c") && need_val("--code")) {
            code_name = argv[++i];
        } else if (arg == "--custom-code" && need_val("--custom-code")) {
            custom_code_overrides = argv[++i];
        } else if ((arg == "--output" || arg == "-o") && need_val("--output")) {
            output_file = argv[++i];
        } else if (arg == "--html") {
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                html_file = argv[++i];
            } else {
                html_file = "__auto__";
            }
        } else if (arg == "--no-html") {
            html_file.clear();
        } else if (arg == "--n-bridges" && need_val("--n-bridges")) {
            cfg.n_bridges = static_cast<int>(parse_nonneg_ull("--n-bridges", argv[++i], 100000));
        } else if (arg == "--skip-fel") {
            cfg.run_fel = false;
        } else if (arg == "--include-eb-baseline") {
            cfg.include_eb_baseline = true;
        } else if (arg == "--depth-gate-pairs" && need_val("--depth-gate-pairs")) {
            std::string m = argv[++i];
            std::transform(m.begin(), m.end(), m.begin(),
                           [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
            if (m != "off" && m != "auto" && m != "on") {
                std::cerr << Console::danger("Error: ")
                          << "--depth-gate-pairs must be 'off', 'auto', or 'on' (got '" << m << "').\n";
                return 1;
            }
            depth_gate_pairs = m;
        } else if (arg == "--use-landscape-cf3x4") {
            cfg.use_landscape_cf3x4 = true;
        } else if (arg == "--mutations" && need_val("--mutations")) {
            auto specs = split_csv(argv[++i]);
            cfg.mutation_specs.insert(cfg.mutation_specs.end(), specs.begin(), specs.end());
        } else if (arg == "--allow-imputed-ref") {
            cfg.allow_imputed_ref = true;
        } else if (arg == "--allow-unconverged") {
            cfg.allow_unconverged = true;
        } else if (arg == "--simulate-replicates" && need_val("--simulate-replicates")) {
            cfg.simulate_replicates = static_cast<int>(parse_nonneg_ull("--simulate-replicates", argv[++i], 10000));
        } else if (arg == "--sample-denovo" && need_val("--sample-denovo")) {
            cfg.sample_denovo = static_cast<int>(parse_nonneg_ull("--sample-denovo", argv[++i], 10000));
        } else if (arg == "--mh-steps-per-site" && need_val("--mh-steps-per-site")) {
            cfg.mh_steps_per_site = static_cast<int>(parse_nonneg_ull("--mh-steps-per-site", argv[++i], 100000));
        } else if (arg == "--asr" && need_val("--asr")) {
            cfg.run_asr = true;
            asr_json_file = argv[++i];
        } else if (arg == "--asr-fasta" && need_val("--asr-fasta")) {
            cfg.run_asr = true;
            asr_fasta_file = argv[++i];
        } else if (arg == "--asr-gibbs-sweeps" && need_val("--asr-gibbs-sweeps")) {
            cfg.asr_gibbs_sweeps = static_cast<int>(parse_nonneg_ull("--asr-gibbs-sweeps", argv[++i], 10000));
        } else if (arg == "--asr-order-bridges" && need_val("--asr-order-bridges")) {
            cfg.asr_order_bridges = static_cast<int>(parse_nonneg_ull("--asr-order-bridges", argv[++i], 100000));
        } else if (arg == "--seed" && need_val("--seed")) {
            cfg.seed = parse_nonneg_ull("--seed", argv[++i], std::numeric_limits<uint64_t>::max());
        } else if ((arg == "--threads" || arg == "-T") && need_val("--threads")) {
            num_threads = static_cast<int>(parse_nonneg_ull("--threads", argv[++i], std::numeric_limits<int>::max()));
        } else if (arg == "--quiet" || arg == "-q") {
            quiet = true;
        } else {
            if (i + 1 >= argc && (arg == "--alignment" || arg == "-a" || arg == "--msa" || arg == "--tree" || arg == "-t" ||
                                  arg == "--landscape" || arg == "--checkpoint" || arg == "--device" || arg == "--ref-taxon" ||
                                  arg == "--gene-id" || arg == "--code" || arg == "-c" || arg == "--custom-code" || arg == "--output" || arg == "-o" ||
                                  arg == "--depth-gate-pairs" || arg == "--asr" || arg == "--asr-fasta" ||
                                  arg == "--asr-gibbs-sweeps" || arg == "--asr-order-bridges" ||
                                  arg == "--n-bridges" || arg == "--mutations" || arg == "--simulate-replicates" ||
                                  arg == "--sample-denovo" || arg == "--mh-steps-per-site" || arg == "--seed" ||
                                  arg == "--threads" || arg == "-T")) {
                return 1;
            }
            std::cerr << Console::danger("Error: unknown or invalid argument '") << arg << "'. Use --help.\n";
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
    }
#endif

    if (output_file.empty()) output_file = alignment_file + ".HYPHAEON.json";
    if (html_file == "__auto__") html_file = output_file + ".html";

    if (!quiet) print_hyphaeon_gen_banner();

    auto t0 = std::chrono::high_resolution_clock::now();
    if (!custom_code_overrides.empty()) {
        code_name = GeneticCode::combine_code_and_overrides(code_name, custom_code_overrides);
    }
    std::shared_ptr<const GeneticCode> gcode = GeneticCode::from_name(code_name);
    Alignment aln = Alignment::load(alignment_file, gcode);

    Tree tree;
    if (!tree_file.empty() && tree_file != "auto") {
        tree = Tree::from_newick_file(tree_file, /*keep_rooted=*/true);
    } else if (!aln.embedded_tree_newick.empty()) {
        tree = Tree::from_newick(aln.embedded_tree_newick, /*keep_rooted=*/true);
    } else {
        tree = NeighborJoining::infer(aln);
    }
    LikelihoodEngine::reconcile_tree_leaf_names(tree, aln);
    tree.compute_post_order();

    hyphaeon_gen::BridgeOptions bopts;
    bopts.landscape_path = landscape_file;
    bopts.alignment_filepath = alignment_file;
    bopts.tree_filepath = tree_file;
    bopts.checkpoint_path = checkpoint_file;
    bopts.device = device;
    bopts.depth_gate_pairs = depth_gate_pairs;
    bopts.ref_taxon = ref_taxon;
    bopts.gene_id = gene_id;
    bopts.quiet = quiet;

    auto t_land0 = std::chrono::steady_clock::now();
    LandscapePriors land = hyphaeon_gen::resolve_landscape(aln, &tree, bopts);
    auto t_land1 = std::chrono::steady_clock::now();
    const double landscape_load_sec = std::chrono::duration<double>(t_land1 - t_land0).count();

    EpistaticBundle bundle = EpistaticBundle::prepare(aln, tree, &land);
    EpistaticAnalysisResult res = EpistaticLandscape::run(bundle, land, cfg);
    res.stage_timings.landscape_load_or_bridge_sec = landscape_load_sec;
    res.provenance.alignment_path = alignment_file;
    res.provenance.alignment_sha256 = crypto::SHA256::hash_file(alignment_file);
    res.provenance.tree_path = tree_file;
    res.provenance.tree_sha256 =
        (!tree_file.empty() && tree_file != "auto" && std::filesystem::is_regular_file(tree_file))
            ? crypto::SHA256::hash_file(tree_file)
            : crypto::SHA256::hash_string(tree.to_newick(true));
    res.provenance.landscape_path = landscape_file;
    res.provenance.landscape_sha256 =
        (!landscape_file.empty() && std::filesystem::is_regular_file(landscape_file))
            ? crypto::SHA256::hash_file(landscape_file)
            : "";
    res.provenance.ref_taxon_name = !ref_taxon.empty() ? ref_taxon : land.reference_taxon;
    res.provenance.m_max = static_cast<double>(land.m_max);
    res.provenance.depth_gate_pairs_active = land.depth_gate_pairs_active;
    res.provenance.n_bridges = cfg.n_bridges;

    std::string json_str = res.to_v3_json(land, bundle).dump(2) + "\n";

    {
        std::ofstream ofs(output_file);
        if (!ofs.is_open()) {
            std::cerr << Console::danger("Error: unable to write JSON output to ") << output_file << "\n";
            return 1;
        }
        ofs << json_str;
    }

    if (res.asr_result.has_value()) {
        if (!asr_json_file.empty()) {
            std::ofstream afs(asr_json_file);
            if (!afs.is_open()) {
                std::cerr << Console::danger("Error: unable to write ASR JSON output to ") << asr_json_file << "\n";
                return 1;
            }
            afs << res.asr_result->to_json(bundle).dump(2) + "\n";
        }
        if (!asr_fasta_file.empty()) {
            std::ofstream ffs(asr_fasta_file);
            if (!ffs.is_open()) {
                std::cerr << Console::danger("Error: unable to write ASR FASTA output to ") << asr_fasta_file << "\n";
                return 1;
            }
            ffs << res.asr_result->to_fasta();
            ffs.flush();
            if (!ffs) {
                std::cerr << Console::danger("Error: failed while writing ASR FASTA output to ") << asr_fasta_file << "\n";
                return 1;
            }
        }
    }

    if (!html_file.empty()) {
        std::string html_str = EpistaticLandscape::render_standalone_html_from_json_string(json_str);
        std::ofstream hfs(html_file);
        if (!hfs.is_open()) {
            std::cerr << Console::danger("Error: unable to write HTML report to ") << html_file << "\n";
            return 1;
        }
        hfs << html_str;
        hfs.flush();
        if (!hfs) {
            std::cerr << Console::danger("Error: failed while writing HTML report to ") << html_file << "\n";
            return 1;
        }
    }

    auto t1 = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();

    if (!quiet) {
        std::ostringstream ll_r0, ll_r2a, ll_r2c, ll_r3, hs_delta, ess, time_s;
        ll_r0 << std::fixed << std::setprecision(2) << res.ladder.ll_r0;
        ll_r2a << std::fixed << std::setprecision(2) << res.ladder.ll_r2a;
        ll_r2c << std::fixed << std::setprecision(2) << res.ladder.ll_r2c;
        ll_r3 << std::fixed << std::setprecision(2) << res.ladder.ll_r3;
        hs_delta << std::fixed << std::setprecision(2) << res.ladder.hobolth_stone.r4_hobolth_stone_delta_total_nats;
        ess << std::fixed << std::setprecision(1) << res.ladder.hobolth_stone.mean_ESS;
        time_s << std::fixed << std::setprecision(2) << elapsed << " s";

        std::vector<std::pair<std::string, std::string>> rows = {
            {"Gene / Sites / Taxa", (res.gene_id.empty() ? "unknown" : res.gene_id) + " (" +
                                    std::to_string(res.L) + " codons, " + std::to_string(res.N) + " taxa)"},
            {"Rung 0 (MG94-MultiHit)", ll_r0.str()},
            {"Rung 2a (K=4 ESM-2)", ll_r2a.str()}
        };
        if (res.ladder.has_eb_dirichlet) {
            rows.push_back({"Rung 2c (EB-Dirichlet)", ll_r2c.str() + " (c=" + std::to_string(res.ladder.c_r2c) + ")"});
        }
        rows.push_back({"Rung 3 (HyphAeon-Site)", ll_r3.str() + " (c=" + std::to_string(res.ladder.c_r3) + ")"});
        rows.push_back({"Rung 4 Hobolth-Stone dLL", cfg.n_bridges > 0 ? (hs_delta.str() + " nats (ESS=" + ess.str() + ")") : "skipped"});
        rows.push_back({"Depth Pair Gate", land.depth_gate_pairs_active ? ("active (" + depth_gate_pairs + ")") : ("inactive (" + depth_gate_pairs + ")")});
        rows.push_back({"Active Undirected Edges", std::to_string(res.n_active_undir_edges)});
        if (res.asr_result.has_value()) {
            rows.push_back({"Epistatic ASR", std::to_string(res.asr_result->nodes.size()) + " nodes, " +
                                             std::to_string(res.asr_result->clash_sites.size()) + " clashes, " +
                                             std::to_string(res.asr_result->branch_orders.size()) + " branch orders"});
            if (!asr_json_file.empty()) rows.push_back({"ASR JSON Output", asr_json_file});
            if (!asr_fasta_file.empty()) rows.push_back({"ASR FASTA Output", asr_fasta_file});
        }
        rows.push_back({"JSON Output File", output_file});
        rows.push_back({"Runtime", time_s.str()});
        if (!html_file.empty()) rows.push_back({"HTML Report File", html_file});
        Panel::print_summary_card("HyphAeon-Gen Summary", rows, "Coupled epistatic landscape analysis complete.", true);
    }
    return 0;
}
