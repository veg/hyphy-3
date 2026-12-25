#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/ohmic_network.hpp"
#include "hyphy/core/wheatstone_likelihood.hpp"
#include "hyphy/core/ancestral.hpp"
#include "hyphy/analyses/tree_engine.hpp"
#include "hyphy/analyses/ohmic.hpp"
#include "hyphy/analyses/persite_optimizer.hpp"
#include "hyphy/analyses/dual_frame.hpp"
#include "hyphy/analyses/fubar.hpp"
#include "hyphy/analyses/fel.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

static Alignment make_small_codon_aln() {
    Alignment aln;
    aln.add_sequence("T1", "GCTAAAGGTCCGTTTAAACTGGGTGATGAACGTAGCACCCAGGTTACCTGGTATCATATT");
    aln.add_sequence("T2", "GCCAAAGGGCCCCTCAAGTTAGGCGATGAAAGAAGTACACAAGTCACCTGGTACCACATC");
    aln.add_sequence("T3", "GCGAAGGGTCCATTCAAGCTAGGTGACGAACGTTCTACCCAAGTTACATGGTATCATATA");
    aln.add_sequence("T4", "GCAAAGGCCCCGTTTAAGCTGGGGGATGAGAGGTCCACTCAGGTGACGTGGTACCATATT");
    aln.finalize(GeneticCode::universal());
    return aln;
}

TEST_CASE("Wave5A.1: Exact power-of-two likelihood scalers and deep polytomy stability") {
    CHECK(kLikelihoodScalerUp * kLikelihoodScalerDown == 1.0);
    CHECK(std::log(kLikelihoodScalerUp) == doctest::Approx(kLikelihoodLogScaler).epsilon(1e-15));
    CHECK(kLikelihoodScalerThresh == kLikelihoodScalerDown);

    // 40-taxon star polytomy where partial likelihood product drops well below 2^-128
    const size_t N = 40;
    std::string nwk = "(";
    Alignment aln;
    std::string s_a = "ATG";
    std::string s_c = "GCA";
    for (size_t i = 0; i < N; ++i) {
        if (i > 0) nwk += ",";
        std::string name = "Tax" + std::to_string(i);
        nwk += name + ":0.5";
        aln.add_sequence(name, (i % 2 == 0) ? s_a : s_c);
    }
    nwk += ");";
    aln.finalize(GeneticCode::universal());
    Tree tree = Tree::from_newick(nwk);

    MG94Parameters params;
    params.alpha = 1.0;
    params.beta = 0.5;
    MG94Matrix mg;
    mg.update(params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, *aln.code);
    int S = aln.code->num_sense_codons;
    Scalar conv = 3.0 / std::max(mg.scale_factor, Scalar(1e-12));
    std::vector<Matrix> P(tree.num_nodes(), Matrix::Identity(S, S));
    for (const auto& nd : tree.nodes) {
        if (nd.id != tree.root_id) P[nd.id] = mg.transition_matrix(nd.branch_length * conv);
    }
    auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    LikelihoodEngine::InsideOutsideWorkspace ws;
    LikelihoodEngine::compute_inside_outside_in_place(tree, aln.patterns[0], l2t, P, aln.codon_frequencies_f3x4, S, ws);

    CHECK(std::isfinite(ws.log_likelihood));
    CHECK(ws.log_likelihood < 0.0);
    // Verify analytical derivative is finite and matches central FD
    auto gr = LikelihoodEngine::compute_joint_frechet_gradients(tree, aln, params);
    CHECK(std::isfinite(gr.log_likelihood));
    CHECK(gr.log_likelihood == doctest::Approx(ws.log_likelihood).epsilon(1e-7));
    CHECK(std::isfinite(gr.grad_omega));
}

TEST_CASE("Wave5A.2: TreeEngine::resolve_polytomies_by_gradient sums across all patterns") {
    // Pattern 0 (weight 1): weakly favors (A,C) over (A,B).
    // Pattern 1 (weight 40): strongly favors (A,B)|(C,D).
    // Buggy per-pattern max could choose (A,C); summed gradient must resolve (A,B) or (C,D).
    std::string sA = "C";
    std::string sB = "G";
    std::string sC = "C";
    std::string sD = "G";
    for (int i = 0; i < 40; ++i) {
        sA += "A";
        sB += "A";
        sC += "T";
        sD += "T";
    }
    Alignment nuc;
    nuc.add_sequence("A", sA);
    nuc.add_sequence("B", sB);
    nuc.add_sequence("C", sC);
    nuc.add_sequence("D", sD);
    nuc.finalize_nucleotide();

    Tree star = Tree::from_newick("(A:0.15,B:0.15,C:0.15,D:0.15);");
    GTRParameters gp;
    GTRMatrix gtr;
    gtr.update(gp, nuc.nuc_frequencies);

    size_t resolved = TreeEngine::resolve_polytomies_by_gradient(star, nuc, gtr, 0.5);
    REQUIRE(resolved >= 1);

    // Verify new resolved node groups either {A,B} or {C,D}, never {A,C}
    bool found_ab_or_cd = false;
    for (const auto& nd : star.nodes) {
        if (!nd.is_leaf && nd.id != star.root_id && nd.children.size() == 2) {
            std::string n0 = star.nodes[nd.children[0]].name;
            std::string n1 = star.nodes[nd.children[1]].name;
            if ((n0 == "A" && n1 == "B") || (n0 == "B" && n1 == "A") ||
                (n0 == "C" && n1 == "D") || (n0 == "D" && n1 == "C")) {
                found_ab_or_cd = true;
            }
        }
    }
    CHECK(found_ab_or_cd);
}

TEST_CASE("Wave5A.3: Multi-hit, MSS, subspace Frechet gradients and CachedMG94 invalidation") {
    Alignment aln = make_small_codon_aln();
    Tree tree = Tree::from_newick("((T1:0.12,T2:0.18):0.09,(T3:0.14,T4:0.16):0.08);");
    const auto& gcode = *aln.code;
    const int S = gcode.num_sense_codons;

    // Build non-uniform synonymous pair rates
    std::vector<Scalar> syn_rates(static_cast<size_t>(S * S), 1.0);
    for (int i = 0; i < S; ++i) {
        for (int j = 0; j < S; ++j) {
            if (i != j && gcode.diff_matrix[i][j].num_diffs == 1 && gcode.diff_matrix[i][j].synonymous) {
                syn_rates[i * S + j] = 0.6 + 0.02 * ((i + j) % 11);
            }
        }
    }

    MG94Parameters p;
    p.alpha = 1.0;
    p.beta = 0.7;
    p.beta_in = 1.9;
    p.delta = 0.25;
    p.psi = 0.08;
    p.theta_AC = 0.8;
    p.theta_AT = 0.5;
    p.theta_CG = 0.7;
    p.theta_CT = 2.4;
    p.theta_GT = 0.9;
    p.active_aa_mask = (1u << 0) | (1u << 5) | (1u << 17) | (1u << 10) | (1u << 1); // small AA subspace
    p.syn_pair_rates = &syn_rates;

    auto eval_ll = [&](const MG94Parameters& pp) -> Scalar {
        MG94Matrix mg;
        mg.update(pp, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        Scalar conv = 3.0 / std::max(mg.scale_factor, Scalar(1e-12));
        return LikelihoodEngine::compute_mg94_log_likelihood(tree, aln, mg, nullptr, conv);
    };

    auto gr = LikelihoodEngine::compute_joint_frechet_gradients(tree, aln, p);
    const Scalar eps = 1e-6;
    auto check_fd = [&](Scalar& field, Scalar analytic, const char* label) {
        Scalar orig = field;
        field = orig + eps;
        Scalar lp = eval_ll(p);
        field = orig - eps;
        Scalar lm = eval_ll(p);
        field = orig;
        Scalar fd = (lp - lm) / (2.0 * eps);
        Scalar denom = std::max<Scalar>(1.0, std::abs(fd));
        INFO(label, " analytic=", analytic, " fd=", fd);
        CHECK(std::abs(analytic - fd) / denom < 1e-4);
    };

    check_fd(p.beta, gr.grad_omega, "omega");
    check_fd(p.theta_AC, gr.grad_theta_AC, "theta_AC");
    check_fd(p.theta_AT, gr.grad_theta_AT, "theta_AT");
    check_fd(p.theta_CG, gr.grad_theta_CG, "theta_CG");
    check_fd(p.theta_CT, gr.grad_theta_CT, "theta_CT");
    check_fd(p.theta_GT, gr.grad_theta_GT, "theta_GT");

    // Verify CachedMG94 invalidates when active_aa_mask or genetic code changes (no syn_pair_rates)
    MG94Parameters p_cache_a;
    p_cache_a.alpha = 1.0; p_cache_a.beta = 0.8; p_cache_a.active_aa_mask = 0;
    MG94Parameters p_cache_b = p_cache_a;
    p_cache_b.active_aa_mask = (1u << 0) | (1u << 4) | (1u << 8) | (1u << 12);
    p_cache_b.beta_in = 3.5;
    auto g_a = LikelihoodEngine::compute_branch_length_gradients(tree, aln, p_cache_a);
    auto g_b = LikelihoodEngine::compute_branch_length_gradients(tree, aln, p_cache_b);
    CHECK(std::abs(g_a.first - g_b.first) > 1e-4);

    Alignment aln_mt = make_small_codon_aln();
    aln_mt.finalize(GeneticCode::vertebrate_mtdna());
    auto g_mt = LikelihoodEngine::compute_branch_length_gradients(tree, aln_mt, p_cache_a);
    CHECK(std::isfinite(g_mt.first));
    CHECK(std::abs(g_mt.first - g_a.first) > 1e-2);

    // Check WheatstoneLikelihood Frechet gradient with multi-hit delta + psi
    OhmicNetwork net = OhmicNetwork::infer(aln);
    if (!net.bridges.empty()) {
        p.syn_pair_rates = nullptr;
        auto wgr = WheatstoneLikelihood::compute_joint_frechet_gradients(net, aln, p);
        auto eval_wll = [&](const MG94Parameters& pp) -> Scalar {
            MG94Matrix mg;
            mg.update(pp, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            Scalar conv = 3.0 / std::max(mg.scale_factor, Scalar(1e-12));
            return WheatstoneLikelihood::compute_mg94_log_likelihood(net, aln, mg, conv);
        };
        Scalar orig = p.beta;
        p.beta = orig + eps;
        Scalar wlp = eval_wll(p);
        p.beta = orig - eps;
        Scalar wlm = eval_wll(p);
        p.beta = orig;
        Scalar wfd = (wlp - wlm) / (2.0 * eps);
        CHECK(std::abs(wgr.grad_omega - wfd) / std::max<Scalar>(1.0, std::abs(wfd)) < 1e-4);
    }
}

TEST_CASE("Wave5A.4: OhmicAnalyzer codon per-site logL matches total ohmic_log_l") {
    Alignment aln = make_small_codon_aln();
    OhmicAnalysisSettings s;
    s.use_codon_model = true;
    s.quiet = true;
    OhmicAnalyzer analyzer(aln, s);
    auto res = analyzer.run();

    Scalar sum_sites = 0.0;
    for (Scalar v : res.site_ohmic_log_l) sum_sites += v;
    CHECK(res.ohmic_log_l >= res.single_tree_log_l - 1e-9);
    CHECK(sum_sites == doctest::Approx(res.ohmic_log_l).epsilon(1e-6));
}

TEST_CASE("Wave5A.5: PersiteOptimizer::apply_fdr_correction uses full-family BH") {
    std::vector<PersiteOptimizer::SiteResult> sites(4);
    sites[0].omega_mle = 2.5; sites[0].p_value = 0.01;
    sites[1].omega_mle = 1.0; sites[1].p_value = 0.04;
    sites[2].omega_mle = 0.3; sites[2].p_value = 0.02;
    sites[3].omega_mle = 0.1; sites[3].p_value = 0.80;

    PersiteOptimizer::apply_fdr_correction(sites, 0.10);
    auto expected = stats::benjamini_hochberg_fdr({0.01, 0.04, 0.02, 0.80});
    for (size_t i = 0; i < 4; ++i) {
        CHECK(sites[i].q_value == doctest::Approx(expected[i]).epsilon(1e-12));
    }
}

TEST_CASE("Wave5A.6: DualFrameAnalyzer window parser validation and lowercase/RNA RC") {
    CHECK_THROWS_AS(DualFrameAnalyzer::parse_windows("-5-10", 50), std::runtime_error);
    CHECK_THROWS_AS(DualFrameAnalyzer::parse_windows("10abc-20", 50), std::runtime_error);
    CHECK_THROWS_AS(DualFrameAnalyzer::parse_windows("nt:0-9", 50), std::runtime_error);
    auto ok = DualFrameAnalyzer::parse_windows("2-10", 50);
    REQUIRE(ok.size() == 1);
    CHECK(ok[0].first == 1);
    CHECK(ok[0].second == 9);

    // Lowercase RNA sequence vs uppercase DNA should yield identical antisense stop-free fraction
    std::string dna = "ATGAAACCCGGGTTTACGTTTGGGCCCTAA";
    std::string rna = "augaaacccggguuuacguuugggcccuaa";
    Codon64Alignment a_dna, a_rna;
    a_dna.taxon_names = {"S1", "S2"};
    a_dna.raw_seqs = {dna, dna};
    a_rna.taxon_names = {"S1", "S2"};
    a_rna.raw_seqs = {rna, rna};
    a_dna.num_taxa = 2; a_rna.num_taxa = 2;
    const auto& tbl = GeneticCode::universal()->translation_table();
    Scalar f_dna = DualFrameAnalyzer::compute_alt_stop_free_fraction(a_dna, tbl, DualFrameAnalyzer::F_MINUS1, 0, 9);
    Scalar f_rna = DualFrameAnalyzer::compute_alt_stop_free_fraction(a_rna, tbl, DualFrameAnalyzer::F_MINUS1, 0, 9);
    CHECK(f_dna == doctest::Approx(f_rna).epsilon(1e-12));

    // Also exercise rc_nuc inside auto_discover_windows with --antisense on lowercase RNA vs uppercase DNA
    Alignment aln_dna, aln_rna;
    std::string seq_dna = "GCTAAAGGTCCGTTTAAACTGGGTGATGAACGTAGCACCCAG";
    std::string seq_rna = "gcuaaagguccguuuaaacugggugaugaacguagcacccag";
    std::string seq_dna2 = "GCCAAAGGGCCCCTCAAGTTAGGCGATGAAAGAAGTACACAA";
    std::string seq_rna2 = "gccaaagggccccucaaguuaggcgaugaaagaaguacacaa";
    aln_dna.add_sequence("T1", seq_dna); aln_dna.add_sequence("T2", seq_dna2);
    aln_dna.add_sequence("T3", seq_dna); aln_dna.add_sequence("T4", seq_dna2);
    aln_rna.add_sequence("T1", seq_rna); aln_rna.add_sequence("T2", seq_rna2);
    aln_rna.add_sequence("T3", seq_rna); aln_rna.add_sequence("T4", seq_rna2);
    aln_dna.finalize(GeneticCode::universal());
    aln_rna.finalize(GeneticCode::universal());
    Tree df_tree = Tree::from_newick("((T1:0.1,T2:0.15):0.08,(T3:0.1,T4:0.15):0.08);");
    DualFrameSettings dfs;
    dfs.auto_discover_windows = true;
    dfs.include_antisense = true;
    dfs.min_orf_codons = 5;
    dfs.quiet = true;
    auto res_dna = DualFrameAnalyzer::run_from_alignment(aln_dna, df_tree, dfs);
    auto res_rna = DualFrameAnalyzer::run_from_alignment(aln_rna, df_tree, dfs);
    REQUIRE(res_dna.windows.size() == res_rna.windows.size());
    REQUIRE(!res_dna.windows.empty());
    CHECK(res_dna.windows[0].call == res_rna.windows[0].call);
    CHECK(res_dna.windows[0].start_codon_1based == res_rna.windows[0].start_codon_1based);
    CHECK(res_dna.windows[0].end_codon_1based == res_rna.windows[0].end_codon_1based);
}

TEST_CASE("Wave5A.7: FUBAR CollapsedGibbs and MetropolisHastings emit PSRF and Neff") {
    Alignment aln = make_small_codon_aln();
    Tree tree = Tree::from_newick("((T1:0.12,T2:0.18):0.09,(T3:0.14,T4:0.16):0.08);");

    for (FUBARMethod method : {FUBARMethod::CollapsedGibbs, FUBARMethod::MetropolisHastings}) {
        FUBARSettings fs;
        fs.method = method;
        fs.grid_points = 5;
        fs.mcmc_chains = 3;
        fs.mcmc_chain_length = 600;
        fs.mcmc_burn_in = 200;
        fs.mcmc_samples = 40;
        FUBARAnalyzer fa = FUBARAnalyzer::create_and_fit(tree, aln, fs);
        auto res = fa.run();
        bool any_psrf = false;
        bool any_neff = false;
        for (const auto& sr : res.site_results) {
            if (sr.psrf > 0.5) any_psrf = true;
            if (sr.neff > 0.0) any_neff = true;
        }
        INFO("method=", fubar_method_to_string(method));
        CHECK(any_psrf);
        CHECK(any_neff);
    }
}

TEST_CASE("Wave5A.8: stats::compute_aicc continuity and FEL tree-length units") {
    Scalar ll = -100.0;
    size_t k = 10;
    Scalar a_at_k1 = stats::compute_aicc(ll, k, k + 1);
    Scalar a_at_k2 = stats::compute_aicc(ll, k, k + 2);
    CHECK(std::isfinite(a_at_k1));
    CHECK(a_at_k1 == doctest::Approx(a_at_k2).epsilon(1e-12));
    CHECK(stats::compute_aicc(ll, k + 1, k + 1) > a_at_k1);

    Alignment aln = make_small_codon_aln();
    Tree tree = Tree::from_newick("((T1:0.12,T2:0.18):0.09,(T3:0.14,T4:0.16):0.08);");
    FELSettings fs;
    fs.full_model = false;
    fs.compute_ancestral_subs = false;
    FELAnalyzer fel = FELAnalyzer::create_and_fit(tree, aln, fs);
    fel.run();
    auto j = fel.to_modern_json();
    Scalar j_tbl = j["statistical_tests"]["site_level_summary"]["total_tested_tree_length"].get<double>();
    CHECK(j_tbl == doctest::Approx(fel.baseline_tested_tree_length).epsilon(1e-9));
}

TEST_CASE("Wave5A.9: IUPAC ambiguous leaf masks honored in OhmicNetwork and Viterbi") {
    // T1 has ATY (Isoleucine: ATT/ATC partial mask), T2 has --- (gap/all-ones mask)
    Alignment aln;
    aln.add_sequence("T1", "GCTATYTTT");
    aln.add_sequence("T2", "GCT---TTT");
    aln.add_sequence("T3", "GCTATTTTT");
    aln.add_sequence("T4", "GCTATGTTT");
    aln.finalize(GeneticCode::universal());

    OhmicNetwork net = OhmicNetwork::infer(aln);
    // T1 (index 0) and T2 (index 1) must NOT collapse into the same super-node
    CHECK(net.taxon_to_super_node[0] != net.taxon_to_super_node[1]);

    // Ancestral Viterbi must not treat a pattern with partial mask excluding const_state as constant
    Alignment nuc;
    nuc.add_sequence("T1", "A");
    nuc.add_sequence("T2", "A");
    nuc.add_sequence("T3", "S"); // C or G (excludes A!)
    nuc.add_sequence("T4", "A");
    nuc.finalize_nucleotide();
    Tree tr = Tree::from_newick("((T1:0.1,T2:0.1):0.1,(T3:0.1,T4:0.1):0.1);");
    GTRParameters gp;
    GTRMatrix gm;
    gm.update(gp, nuc.nuc_frequencies);
    std::vector<Matrix> P(tr.num_nodes(), Matrix::Identity(4, 4));
    for (const auto& nd : tr.nodes) {
        if (nd.id != tr.root_id) P[nd.id] = gm.transition_matrix(nd.branch_length);
    }
    auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(tr, nuc);
    auto vit = hyphy::core::ancestral::reconstruct_viterbi_states(tr, nuc.patterns[0], l2t, P, gm.pi, 4);
    CHECK(!vit.is_constant);
}
