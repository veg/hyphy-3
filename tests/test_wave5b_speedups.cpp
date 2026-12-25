#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/analyses/dual_frame.hpp"

#include <cmath>
#include <string>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

static Alignment make_ambig_codon_aln() {
    Alignment aln;
    aln.add_sequence("T1", "GCTAAAGGTCCGTTTAAACTGGGTGATGAACGTAGCACCCAG");
    aln.add_sequence("T2", "GCCAAAGGGCCCCTCAAGTTAGGC---GAAAGAAGTACACAA");
    aln.add_sequence("T3", "GCGAAGGGTCCATTCAAGCTAGGTGACGAACGTTCTATYCAA");
    aln.add_sequence("T4", "GCAAAGGCCCCGTTTAAGCTGGGGGATGAGAGGTCCACTCAG");
    aln.add_sequence("T5", "GCTAAAGGACCGTTCAAGCTGGGCGACGAGCGTTCCACTCAG");
    aln.finalize(GeneticCode::universal());
    return aln;
}

TEST_CASE("Wave5B.1: MG94Matrix and ExpCMSiteEigen internal-branch O(S^2) apply_transition_to_vec parity") {
    Alignment aln = make_ambig_codon_aln();
    const auto& gcode = *GeneticCode::universal();
    int S = gcode.num_sense_codons;

    // 1. MG94Matrix across standard and extreme beta
    for (Scalar beta_val : {Scalar(0.25), Scalar(1.0), Scalar(20.0)}) {
        MG94Parameters params;
        params.alpha = 1.0;
        params.beta = beta_val;
        params.theta_AC = 0.7;
        params.theta_AT = 0.4;
        params.theta_CG = 0.5;
        params.theta_CT = 1.8;
        params.theta_GT = 0.6;
        MG94Matrix mg;
        mg.update(params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

        Vector v(S);
        for (int i = 0; i < S; ++i) {
            v(i) = 0.05 + 0.95 * std::abs(std::sin(static_cast<Scalar>(i + 1) * 0.37));
        }
        Vector tmp(S), out(S);

        for (Scalar t : {Scalar(0.0), Scalar(1e-5), Scalar(0.2), Scalar(5.0)}) {
            mg.apply_transition_to_vec(t, v, -1, tmp, out, 0.0);
            Vector ref = (t <= 0.0) ? v : (mg.transition_matrix(t) * v).eval();
            Scalar max_err = (out - ref).cwiseAbs().maxCoeff();
            INFO("MG94 beta=", beta_val, " t=", t, " max_err=", max_err);
            CHECK(max_err < 1e-12);
        }
    }

    // 2. ExpCMSiteEigen across standard and extreme beta
    auto exp_aln = Alignment::from_fasta(HYPHY3_SOURCE_DIR "/tests/data/expcm/alignment.fasta");
    auto prefs = Preferences::from_csv(HYPHY3_SOURCE_DIR "/tests/data/expcm/prefs.csv");
    const auto& topo = ExpCMCodeStructure::get(gcode);
    const int N = topo.N;

    for (Scalar beta_val : {Scalar(0.5), Scalar(3.0), Scalar(20.0)}) {
        ExpCMParameters ep;
        ep.beta = beta_val;
        ep.omega = 0.85;
        ep.kappa = 4.2;
        ep.phi = {0.32, 0.21, 0.24, 0.23};
        ExpCMQMatrix qmat;
        qmat.build(gcode, ep);
        ExpCMSiteEigen eig;
        LikelihoodEngine::build_expcm_site_eigen_from_Q(topo, qmat.Q, prefs, 0, ep.beta, ep.omega, ep.phi, nullptr, eig);

        Vector v(N);
        for (int i = 0; i < N; ++i) {
            v(i) = 0.05 + 0.95 * std::abs(std::cos(static_cast<Scalar>(i + 1) * 0.29));
        }
        Vector tmp(N), out(N);
        Matrix P_ref(N, N);
        for (Scalar t : {Scalar(0.0), Scalar(1e-5), Scalar(0.2), Scalar(5.0)}) {
            eig.apply_transition_to_vec(t, v, -1, tmp, out, 0.0);
            Vector ref;
            if (t <= 0.0) {
                ref = v;
            } else {
                eig.transition_matrix_into(t, P_ref);
                ref = P_ref * v;
            }
            Scalar max_err = (out - ref).cwiseAbs().maxCoeff();
            INFO("ExpCM beta=", beta_val, " t=", t, " max_err=", max_err);
            CHECK(max_err < 1e-12);
        }
    }
}

TEST_CASE("Wave5B.2: compute_joint_frechet_gradients matches central FD with ambiguous/gapped leaves") {
    Alignment aln = make_ambig_codon_aln();
    Tree tree = Tree::from_newick("(((T1:0.12,T2:0.18):0.09,T3:0.14):0.07,(T4:0.16,T5:0.11):0.08);");
    const size_t num_nodes = tree.num_nodes();

    std::vector<bool> is_test(num_nodes, false);
    for (const auto& nd : tree.nodes) {
        if (nd.id != tree.root_id) {
            is_test[nd.id] = (nd.id % 2 == 0);
        }
    }

    MG94Parameters params;
    params.alpha = 1.0;
    params.beta = 1.35;
    params.theta_AC = 0.65;
    params.theta_AT = 0.45;
    params.theta_CG = 0.55;
    params.theta_CT = 1.95;
    params.theta_GT = 0.72;
    const Scalar omega_bg = 0.42;

    std::vector<Scalar> bl(num_nodes, 0.0);
    for (const auto& nd : tree.nodes) bl[nd.id] = nd.branch_length;

    auto g = LikelihoodEngine::compute_joint_frechet_gradients(tree, aln, params, bl, nullptr, &is_test, omega_bg);
    const Scalar eps = 1e-6;

    auto eval_ll = [&](const MG94Parameters& p, const std::vector<Scalar>& b, Scalar obg) -> Scalar {
        return LikelihoodEngine::compute_joint_frechet_gradients(tree, aln, p, b, nullptr, &is_test, obg).log_likelihood;
    };

    // Branch lengths
    for (const auto& nd : tree.nodes) {
        if (nd.id == tree.root_id) continue;
        auto bp = bl, bm = bl;
        bp[nd.id] += eps;
        bm[nd.id] -= eps;
        Scalar fd = (eval_ll(params, bp, omega_bg) - eval_ll(params, bm, omega_bg)) / (2.0 * eps);
        Scalar tol = std::max<Scalar>(1e-5, 1e-5 * std::abs(fd));
        INFO("branch=", nd.id, " ana=", g.grad_branches[nd.id], " fd=", fd);
        CHECK(std::abs(g.grad_branches[nd.id] - fd) < tol);
    }

    // omega_test and omega_bg
    {
        auto pp = params, pm = params;
        pp.beta += eps; pm.beta -= eps;
        Scalar fd = (eval_ll(pp, bl, omega_bg) - eval_ll(pm, bl, omega_bg)) / (2.0 * eps);
        Scalar tol = std::max<Scalar>(1e-5, 1e-5 * std::abs(fd));
        CHECK(std::abs(g.grad_omega - fd) < tol);

        Scalar fd_bg = (eval_ll(params, bl, omega_bg + eps) - eval_ll(params, bl, omega_bg - eps)) / (2.0 * eps);
        Scalar tol_bg = std::max<Scalar>(1e-5, 1e-5 * std::abs(fd_bg));
        CHECK(std::abs(g.grad_omega_bg - fd_bg) < tol_bg);
    }

    // 5 GTR theta parameters
    auto check_theta = [&](Scalar MG94Parameters::* member, Scalar ana, const char* name) {
        auto pp = params, pm = params;
        pp.*member += eps;
        pm.*member -= eps;
        Scalar fd = (eval_ll(pp, bl, omega_bg) - eval_ll(pm, bl, omega_bg)) / (2.0 * eps);
        Scalar tol = std::max<Scalar>(1e-5, 1e-5 * std::abs(fd));
        INFO("param=", name, " ana=", ana, " fd=", fd);
        CHECK(std::abs(ana - fd) < tol);
    };
    check_theta(&MG94Parameters::theta_AC, g.grad_theta_AC, "theta_AC");
    check_theta(&MG94Parameters::theta_AT, g.grad_theta_AT, "theta_AT");
    check_theta(&MG94Parameters::theta_CG, g.grad_theta_CG, "theta_CG");
    check_theta(&MG94Parameters::theta_CT, g.grad_theta_CT, "theta_CT");
    check_theta(&MG94Parameters::theta_GT, g.grad_theta_GT, "theta_GT");
}

TEST_CASE("Wave5B.3: ExpCM joint Frechet and branch gradients match central FD") {
    auto aln = Alignment::from_fasta(HYPHY3_SOURCE_DIR "/tests/data/expcm/alignment.fasta");
    auto tree = Tree::from_newick_file(HYPHY3_SOURCE_DIR "/tests/data/expcm/tree.newick");
    auto prefs = Preferences::from_csv(HYPHY3_SOURCE_DIR "/tests/data/expcm/prefs.csv");
    const auto& gcode = *GeneticCode::universal();
    const auto& topo = ExpCMCodeStructure::get(gcode);

    ExpCMParameters ep;
    ep.beta = 2.15;
    ep.omega = 0.78;
    ep.kappa = 4.6;
    ep.phi = {0.33, 0.20, 0.24, 0.23};
    const Scalar bscale = 1.05;
    const Scalar eps = 1e-6;

    auto g = LikelihoodEngine::compute_expcm_joint_frechet_gradients(tree, aln, gcode, prefs, ep, bscale, false, true);
    auto eval_ll = [&](const ExpCMParameters& p, const Tree& tr) -> Scalar {
        return LikelihoodEngine::compute_expcm_joint_frechet_gradients(tr, aln, gcode, prefs, p, bscale, false, false).log_likelihood;
    };

    {
        auto pp = ep, pm = ep;
        pp.beta += eps; pm.beta -= eps;
        Scalar fd = (eval_ll(pp, tree) - eval_ll(pm, tree)) / (2.0 * eps);
        CHECK(std::abs(g.grad_beta - fd) < std::max<Scalar>(1e-5, 1e-5 * std::abs(fd)));
    }
    {
        auto pp = ep, pm = ep;
        pp.omega += eps; pm.omega -= eps;
        Scalar fd = (eval_ll(pp, tree) - eval_ll(pm, tree)) / (2.0 * eps);
        CHECK(std::abs(g.grad_omega - fd) < std::max<Scalar>(1e-5, 1e-5 * std::abs(fd)));
    }
    {
        auto pp = ep, pm = ep;
        pp.kappa += eps; pm.kappa -= eps;
        Scalar fd = (eval_ll(pp, tree) - eval_ll(pm, tree)) / (2.0 * eps);
        CHECK(std::abs(g.grad_kappa - fd) < std::max<Scalar>(1e-5, 1e-5 * std::abs(fd)));
    }

    // Verify compute_expcm_value_and_branch_gradients agrees with both joint gradients and central FD
    ExpCMQMatrix qmat;
    qmat.build(gcode, ep);
    std::vector<ExpCMSiteEigen> site_eigs(prefs.num_sites());
    for (size_t s = 0; s < prefs.num_sites(); ++s) {
        LikelihoodEngine::build_expcm_site_eigen_from_Q(topo, qmat.Q, prefs, s, ep.beta, ep.omega, ep.phi, nullptr, site_eigs[s]);
    }
    auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    std::vector<Scalar> br_grads;
    Scalar ll_br = LikelihoodEngine::compute_expcm_value_and_branch_gradients(
        tree, aln, topo, qmat.Q, prefs, ep, site_eigs, l2t, bscale, false, br_grads
    );
    CHECK(ll_br == doctest::Approx(g.log_likelihood).epsilon(1e-10));

    int checked = 0;
    for (const auto& nd : tree.nodes) {
        if (nd.id == tree.root_id || nd.parent_id == INVALID_INDEX) continue;
        Tree tp = tree, tm = tree;
        tp.nodes[nd.id].branch_length += eps;
        tm.nodes[nd.id].branch_length -= eps;
        Scalar fd = (eval_ll(ep, tp) - eval_ll(ep, tm)) / (2.0 * eps);
        Scalar tol = std::max<Scalar>(1e-5, 1e-5 * std::abs(fd));
        INFO("branch=", nd.id, " joint=", g.grad_branch_lengths[nd.id], " br_fn=", br_grads[nd.id], " fd=", fd);
        CHECK(std::abs(g.grad_branch_lengths[nd.id] - fd) < tol);
        CHECK(std::abs(br_grads[nd.id] - fd) < tol);
        if (++checked >= 6) break;
    }
}

TEST_CASE("Wave5B.4: DualFrameAnalyzer mask_flank_for_frame invariance and single-window parity") {
    const auto& tbl = GeneticCode::universal()->translation_table();
    const int all_frames[5] = {
        DualFrameAnalyzer::F_PLUS1, DualFrameAnalyzer::F_PLUS2,
        DualFrameAnalyzer::F_MINUS0, DualFrameAnalyzer::F_MINUS1,
        DualFrameAnalyzer::F_MINUS2
    };

    for (int fid : all_frames) {
        DualFrameAnalyzer::FlankCtx c1{{0, 1, 2, 3}};
        DualFrameAnalyzer::FlankCtx c2{{2, 1, 2, 0}};
        if (fid == DualFrameAnalyzer::F_PLUS1 || fid == DualFrameAnalyzer::F_MINUS2) {
            c2 = DualFrameAnalyzer::FlankCtx{{0, 1, 2, 0}}; // differs only in b[3]
        } else if (fid == DualFrameAnalyzer::F_PLUS2 || fid == DualFrameAnalyzer::F_MINUS1) {
            c2 = DualFrameAnalyzer::FlankCtx{{2, 1, 2, 3}}; // differs only in b[0]
        }
        auto m1 = DualFrameAnalyzer::mask_flank_for_frame(fid, c1);
        auto m2 = DualFrameAnalyzer::mask_flank_for_frame(fid, c2);
        CHECK(m1 == m2);
        for (int u = 0; u < 64; ++u) {
            CHECK(DualFrameAnalyzer::alt_has_stop(fid, u, c1, tbl) ==
                  DualFrameAnalyzer::alt_has_stop(fid, u, m1, tbl));
            for (int pos0 = 0; pos0 < 3; ++pos0) {
                CHECK(DualFrameAnalyzer::alt_aa_at_pos(fid, u, c1, pos0, tbl) ==
                      DualFrameAnalyzer::alt_aa_at_pos(fid, u, m1, pos0, tbl));
            }
        }
    }

    // Single-window explicit run parity vs full-gene run containing same explicit window
    // Use small self-contained alignment for fast runtime in CI
    Alignment small;
    small.add_sequence("T1", "GCTAAAGGTCCGTTTAAACTGGGTGATGAACGTAGCACCCAGGTTACCTGGTATCATATT");
    small.add_sequence("T2", "GCCAAAGGGCCCCTCAAGTTAGGCGATGAAAGAAGTACACAAGTCACCTGGTACCACATC");
    small.add_sequence("T3", "GCGAAGGGTCCATTCAAGCTAGGTGACGAACGTTCTACCCAAGTTACATGGTATCATATA");
    small.add_sequence("T4", "GCAAAGGCCCCGTTTAAGCTGGGGGATGAGAGGTCCACTCAGGTGACGTGGTACCATATT");
    small.finalize(GeneticCode::universal());
    Tree tr = Tree::from_newick("((T1:0.12,T2:0.15):0.08,(T3:0.11,T4:0.14):0.07);");

    DualFrameSettings s_win;
    s_win.window_spec = "5-12";
    s_win.auto_discover_windows = false;
    s_win.include_antisense = true;
    s_win.quiet = true;
    auto r_win = DualFrameAnalyzer::run_from_alignment(small, tr, s_win);

    DualFrameSettings s_both = s_win;
    s_both.window_spec = "1-20,5-12";
    auto r_both = DualFrameAnalyzer::run_from_alignment(small, tr, s_both);

    REQUIRE(r_win.windows.size() == 1);
    REQUIRE(r_both.windows.size() == 2);
    const auto& w1 = r_win.windows[0];
    const auto& w2 = r_both.windows[1];
    CHECK(w1.ll_f0 == doctest::Approx(w2.ll_f0).epsilon(1e-9));
    CHECK(w1.ll_rna == doctest::Approx(w2.ll_rna).epsilon(1e-9));
    REQUIRE(w1.frame_fits.size() == w2.frame_fits.size());
    for (size_t i = 0; i < w1.frame_fits.size(); ++i) {
        CHECK(w1.frame_fits[i].ll_stopfree == doctest::Approx(w2.frame_fits[i].ll_stopfree).epsilon(1e-9));
        CHECK(w1.frame_fits[i].ll_dual == doctest::Approx(w2.frame_fits[i].ll_dual).epsilon(1e-9));
    }
}

TEST_CASE("Wave5B.5: HyphAeon 20x20 phi_aa detailed balance and linear-in-omega split equivalence") {
    const auto& gcode = *GeneticCode::universal();
    const auto& topo = ExpCMCodeStructure::get(gcode);
    const int N = topo.N;

    Eigen::Matrix<Scalar, 3, 4> pi_pos;
    pi_pos << 0.28, 0.22, 0.27, 0.23,
              0.30, 0.20, 0.24, 0.26,
              0.24, 0.27, 0.23, 0.26;
    auto cf = compute_hyphaeon_empirical_cf3x4_from_pos(
        Eigen::Matrix<Scalar, 3, 4>(pi_pos * 100.0), gcode
    );
    const std::vector<Scalar>& pi_cf = cf.pi_cf;

    Eigen::Matrix<Scalar, 20, 1> w_aa;
    for (int a = 0; a < 20; ++a) {
        w_aa(a) = -2.5 + 0.35 * std::sin(static_cast<Scalar>(a) * 0.7) * 5.0;
    }
    const Scalar m_max = 12.0;

    for (auto [d2, d3] : std::vector<std::pair<Scalar, Scalar>>{{0.0, 0.0}, {0.03, 0.0}, {0.03, 0.004}}) {
        auto qmut = build_hyphaeon_multihit_qmut(topo, pi_pos, pi_cf, 3.2, d2, d3);
        CHECK(qmut.has_2h == (d2 > 0.0));
        CHECK(qmut.has_3h == (d3 > 0.0));

        SiteHyphAeonLinearSplit split;
        build_site_hyphaeon_linear_split(topo, qmut, w_aa, m_max, split);

        for (Scalar om : {Scalar(0.0), Scalar(0.25), Scalar(1.0), Scalar(3.5)}) {
            HyphAeonSiteEigen e_full, e_split;
            build_hyphaeon_site_eigen(topo, qmut, w_aa, 1.0, om, m_max, e_full);
            split.decompose_for_omega(om, e_split);

            CHECK((e_full.pi - e_split.pi).cwiseAbs().maxCoeff() < 1e-13);
            Scalar eig_scale = std::max<Scalar>(1.0, e_full.eigenvalues.cwiseAbs().maxCoeff());
            CHECK((e_full.eigenvalues - e_split.eigenvalues).cwiseAbs().maxCoeff() < 1e-13 * eig_scale);

            Matrix P_full(N, N), P_split(N, N);
            e_full.transition_matrix_into(0.4, P_full);
            e_split.transition_matrix_into(0.4, P_split);
            CHECK((P_full - P_split).cwiseAbs().maxCoeff() < 1e-13);

            // Detailed balance check: |pi_i P_ij - pi_j P_ji| < 1e-13
            Scalar max_db = 0.0;
            for (int i = 0; i < N; ++i) {
                for (int j = i + 1; j < N; ++j) {
                    Scalar err = std::abs(e_full.pi(i) * P_full(i, j) - e_full.pi(j) * P_full(j, i));
                    if (err > max_db) max_db = err;
                }
            }
            INFO("d2=", d2, " d3=", d3, " om=", om, " max_db=", max_db);
            CHECK(max_db < 1e-13);
        }
    }
}
