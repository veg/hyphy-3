#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/esm_bridge.hpp"
#include "hyphy/analyses/esm_selection.hpp"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

namespace {

Preferences make_prefs_from_rows(
    const std::vector<std::vector<Scalar>>& rows,
    const SitePriorsMetadata& meta = SitePriorsMetadata{}
) {
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> H(
        static_cast<Eigen::Index>(rows.size()), 20
    );
    for (size_t r = 0; r < rows.size(); ++r) {
        for (size_t a = 0; a < 20; ++a) {
            H(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(a)) = rows[r][a];
        }
    }
    return Preferences::from_log_potentials(H, meta);
}

Preferences make_test_priors(size_t L, double peak_strength, uint64_t seed = 1337) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> noise(0.0, 0.35);
    std::vector<std::vector<Scalar>> rows(L, std::vector<Scalar>(20, 0.0));
    for (size_t s = 0; s < L; ++s) {
        size_t pref_aa = (s * 7 + 3) % 20;
        size_t sec_aa = (pref_aa + 5) % 20;
        for (size_t a = 0; a < 20; ++a) {
            double v = -peak_strength + noise(rng);
            if (a == pref_aa) v = peak_strength + 0.5;
            else if (a == sec_aa) v = 0.25 * peak_strength;
            rows[s][a] = v;
        }
    }
    SitePriorsMetadata meta;
    meta.model_name = "esm2_test";
    meta.reference_mode = "map_root";
    meta.reference_sequence_aa = std::string(L, 'A');
    return make_prefs_from_rows(rows, meta);
}

int sample_discrete(const Vector& probs, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double u = u01(rng);
    double acc = 0.0;
    for (int i = 0; i < probs.size(); ++i) {
        acc += std::max<double>(0.0, probs(i));
        if (u <= acc) return i;
    }
    return static_cast<int>(probs.size()) - 1;
}

Alignment simulate_expcm_tree_alignment(
    const Tree& tree,
    const GeneticCode& gcode,
    const Preferences& prefs,
    const GTRParameters& gtr,
    const Eigen::Matrix<Scalar, 3, 4>& pos_freqs,
    const std::vector<Scalar>& site_beta_bg,
    const std::vector<Scalar>& site_omega_bg,
    const std::vector<bool>* fg_mask,
    const std::vector<Scalar>* site_beta_fg,
    const std::vector<Scalar>* site_omega_fg,
    uint64_t seed
) {
    const size_t L = prefs.num_sites();
    const size_t num_nodes = tree.num_nodes();
    std::mt19937_64 rng(seed);

    ExpCMParameters p_neut = ExpCMParameters::from_mg94(gtr, pos_freqs, 0.0, 1.0, 0.0, 1.0);
    ExpCMQMatrix q_raw;
    q_raw.build(gcode, p_neut);
    const Scalar flux = std::max<Scalar>(q_raw.neutral_scale_factor, 1e-12);

    p_neut.neutral_scale = flux;
    ExpCMQMatrix q_bg_mat;
    q_bg_mat.build(gcode, p_neut);

    // Preorder traversal derived from reverse post_order
    std::vector<int32_t> pre_order = tree.post_order;
    std::reverse(pre_order.begin(), pre_order.end());

    std::map<std::string, std::string> leaf_seqs;
    for (const auto& nd : tree.nodes) {
        if (nd.is_leaf) leaf_seqs[nd.name].reserve(3 * L);
    }

    const auto& topo = ExpCMCodeStructure::get(gcode);
    for (size_t s = 0; s < L; ++s) {
        ExpCMParameters ps = p_neut;
        ps.beta = site_beta_bg[s];
        ps.omega = site_omega_bg[s];
        ExpCMSiteEigen eig_bg;
        LikelihoodEngine::build_expcm_site_eigen_from_Q(
            topo, q_bg_mat.Q, prefs, s, ps.beta, ps.omega, ps.phi, q_bg_mat.pi_0.data(), eig_bg, 1.0, ps.delta_2h
        );

        bool has_fg = (fg_mask != nullptr && site_beta_fg != nullptr && site_omega_fg != nullptr);
        ExpCMSiteEigen eig_fg;
        if (has_fg) {
            ExpCMParameters pf = p_neut;
            pf.beta = (*site_beta_fg)[s];
            pf.omega = (*site_omega_fg)[s];
            LikelihoodEngine::build_expcm_site_eigen_from_Q(
                topo, q_bg_mat.Q, prefs, s, pf.beta, pf.omega, pf.phi, q_bg_mat.pi_0.data(), eig_fg, 1.0, pf.delta_2h
            );
        }

        std::vector<int> state(num_nodes, 0);
        state[tree.root_id] = sample_discrete(eig_bg.pi, rng);

        for (int32_t nid : pre_order) {
            if (nid == tree.root_id) continue;
            const auto& nd = tree.nodes[static_cast<size_t>(nid)];
            int pst = state[static_cast<size_t>(nd.parent_id)];
            bool is_fg = has_fg && static_cast<size_t>(nid) < fg_mask->size() && (*fg_mask)[static_cast<size_t>(nid)];
            const ExpCMSiteEigen& eig = is_fg ? eig_fg : eig_bg;
            Matrix P = eig.transition_matrix(nd.branch_length);
            Vector row = P.row(pst).transpose();
            state[static_cast<size_t>(nid)] = sample_discrete(row, rng);
        }

        for (const auto& nd : tree.nodes) {
            if (nd.is_leaf) {
                leaf_seqs[nd.name] += gcode.sense_codons[static_cast<size_t>(state[static_cast<size_t>(nd.id)])];
            }
        }
    }

    Alignment aln;
    for (const auto& nd : tree.nodes) {
        if (nd.is_leaf) {
            aln.add_sequence(nd.name, leaf_seqs[nd.name]);
        }
    }
    aln.finalize(std::make_shared<GeneticCode>(gcode));
    return aln;
}

} // namespace

TEST_CASE("Test 1: Exact beta == 0 reduction to MG94Matrix (Universal 61 & Mold-Protozoan-mtDNA 62)") {
    const std::string nwk = "((A:0.08,B:0.12)N1:0.06,(C:0.09,(D:0.05,E:0.07)N2:0.04)N3:0.05)Root;";
    Tree tree = Tree::from_newick(nwk);

    for (const std::string& code_name : {std::string("Universal"), std::string("Mold-Protozoan-mtDNA")}) {
        auto gcode = GeneticCode::from_name(code_name);
        if (code_name == "Universal") REQUIRE(gcode->num_sense_codons == 61);
        else REQUIRE(gcode->num_sense_codons == 62);

        // Include TGA (sense W in Mold-Protozoan-mtDNA) alongside diverse codons
        std::vector<std::string> col_a = {"ATG", "TTT", "GCT", "CAA", "GGT", "AAA", "CAT", "CGT"};
        std::vector<std::string> col_b = {"ATG", "TTC", "GCC", "CAG", "GGA", "AAG", "CAC", "TGA"};
        std::vector<std::string> col_c = {"GTG", "TTA", "GCA", "CAA", "GGC", "AGA", "CAA", "TGG"};
        std::vector<std::string> col_d = {"ATG", "TTT", "GCT", "CGA", "GGG", "AAA", "CAT", "TGC"};
        std::vector<std::string> col_e = {"CTG", "TTC", "GCG", "CAG", "GGT", "AGG", "CAT", "TGG"};

        if (code_name == "Universal") {
            col_b.back() = "TGG";
        }

        auto join = [](const std::vector<std::string>& v) {
            std::string s;
            for (const auto& c : v) s += c;
            return s;
        };

        Alignment aln;
        aln.add_sequence("A", join(col_a));
        aln.add_sequence("B", join(col_b));
        aln.add_sequence("C", join(col_c));
        aln.add_sequence("D", join(col_d));
        aln.add_sequence("E", join(col_e));
        aln.finalize(gcode);

        // Extreme site priors ranging from -40 to +20 (must be ignored completely when beta == 0)
        std::vector<std::vector<Scalar>> wild_h(aln.num_codons, std::vector<Scalar>(20, 0.0));
        for (size_t r = 0; r < aln.num_codons; ++r) {
            for (size_t a = 0; a < 20; ++a) {
                wild_h[r][a] = -40.0 + 3.15 * static_cast<double>((r * 3 + a) % 20);
            }
        }
        Preferences prefs = make_prefs_from_rows(wild_h);

        GTRParameters gtr;
        gtr.theta_AC = 0.72;
        gtr.theta_AT = 0.55;
        gtr.theta_CG = 0.88;
        gtr.theta_CT = 3.40;
        gtr.theta_GT = 0.49;

        const Scalar omega = 0.63;
        MG94Parameters mg_p;
        mg_p.alpha = 1.0;
        mg_p.beta = omega;
        mg_p.theta_AC = gtr.theta_AC;
        mg_p.theta_AT = gtr.theta_AT;
        mg_p.theta_CG = gtr.theta_CG;
        mg_p.theta_CT = gtr.theta_CT;
        mg_p.theta_GT = gtr.theta_GT;

        MG94Matrix mg;
        mg.update(mg_p, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, *gcode);

        std::vector<size_t> l2t = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
        const Scalar ll_mg94 = LikelihoodEngine::compute_mg94_log_likelihood(tree, aln, mg, &l2t, 1.0);

        ExpCMParameters exp_p = ExpCMParameters::from_mg94(
            gtr, aln.pos_nuc_frequencies, /*beta=*/0.0, omega, /*delta_2h=*/0.0, /*neutral_scale=*/1.0
        );
        const Scalar ll_exp = LikelihoodEngine::compute_expcm_log_likelihood(
            tree, aln, *gcode, prefs, exp_p, 1.0, false
        );

        INFO("Code=" << code_name << " ll_mg94=" << ll_mg94 << " ll_exp=" << ll_exp);
        CHECK(std::isfinite(ll_exp));
        CHECK(std::abs(ll_exp - ll_mg94) < 1e-10);
    }
}

TEST_CASE("Test 2: Extreme steep potential spectral stability and detailed balance") {
    auto gcode = GeneticCode::universal();
    const int N = gcode->num_sense_codons;

    std::vector<std::vector<Scalar>> h(1, std::vector<Scalar>(20, -60.0));
    h[0][0] = 0.0;   // A strongly preferred
    h[0][4] = -5.0;  // F secondary
    h[0][19] = -35.0;
    Preferences prefs = make_prefs_from_rows(h);

    GTRParameters gtr;
    gtr.theta_AC = 0.6;
    gtr.theta_AT = 0.4;
    gtr.theta_CG = 0.7;
    gtr.theta_CT = 3.2;
    gtr.theta_GT = 0.5;

    Eigen::Matrix<Scalar, 3, 4> pf;
    pf << 0.28, 0.22, 0.26, 0.24,
          0.31, 0.19, 0.24, 0.26,
          0.20, 0.30, 0.29, 0.21;

    for (Scalar beta : {0.1, 1.0, 5.0, 25.0}) {
        for (Scalar omega : {0.05, 1.0, 10.0}) {
            ExpCMParameters p = ExpCMParameters::from_mg94(gtr, pf, beta, omega, 0.0, 1.0);
            ExpCMQMatrix qmat;
            qmat.build(*gcode, p);

            const auto& topo = ExpCMCodeStructure::get(*gcode);
            ExpCMSiteEigen eig;
            LikelihoodEngine::build_expcm_site_eigen_from_Q(
                topo, qmat.Q, prefs, 0, p.beta, p.omega, p.phi, qmat.pi_0.data(), eig, 1.0, p.delta_2h
            );

            REQUIRE(eig.pi.allFinite());
            REQUIRE(eig.eigenvalues.allFinite());
            CHECK(std::abs(eig.pi.sum() - 1.0) < 1e-12);

            for (Scalar t : {1e-5, 0.05, 1.0, 10.0}) {
                Matrix P = eig.transition_matrix(t);
                REQUIRE(P.allFinite());
                CHECK(P.minCoeff() >= 0.0);
                for (int r = 0; r < N; ++r) {
                    CHECK(std::abs(P.row(r).sum() - 1.0) < 1e-12);
                }
                Scalar max_db_err = 0.0;
                for (int r = 0; r < N; ++r) {
                    for (int c = r + 1; c < N; ++c) {
                        Scalar diff = std::abs(eig.pi(r) * P(r, c) - eig.pi(c) * P(c, r));
                        max_db_err = std::max(max_db_err, diff);
                    }
                }
                INFO("beta=" << beta << " omega=" << omega << " t=" << t << " db_err=" << max_db_err);
                CHECK(max_db_err < 1e-12);
            }
        }
    }
}

TEST_CASE("Test 3: Analytical Frechet + O(9N) branch/bridge gradients vs central finite differences") {
    auto gcode = GeneticCode::universal();

    // 5-taxon tree with an active WheatstoneBridge at Hub_u (id=5)
    Alignment aln;
    aln.add_sequence("A", "ATGGCTGCAGATTACAAATTCGGC");
    aln.add_sequence("B", "ATGGCTGCGGACTATAAGTTTGGC");
    aln.add_sequence("C", "ATGGCTGCCGATTACAAGTTTGGT");
    aln.add_sequence("D", "ATGACTGCAGAGTACAAATTCGGA");
    aln.add_sequence("O", "ATGGCAGCAGACTATAAATTTGGG");
    aln.finalize(gcode);
    aln.site_homology_posteriors = {1.0, 0.9, 0.75, 0.95, 0.85, 1.0, 0.6, 0.8};

    Tree tree;
    for (int i = 0; i < 5; ++i) {
        TreeNode leaf;
        leaf.id = i;
        leaf.name = aln.taxon_names[static_cast<size_t>(i)];
        leaf.is_leaf = true;
        leaf.branch_length = 0.08 + 0.02 * i;
        tree.nodes.push_back(leaf);
        tree.leaf_name_to_id[leaf.name] = i;
    }
    TreeNode hub;
    hub.id = 5;
    hub.name = "Hub_u";
    hub.is_leaf = false;
    hub.branch_length = 0.07;
    hub.children = {0, 1, 2};
    hub.parent_id = 6;
    tree.nodes[0].parent_id = 5;
    tree.nodes[1].parent_id = 5;
    tree.nodes[2].parent_id = 5;
    tree.nodes.push_back(hub);

    TreeNode root;
    root.id = 6;
    root.name = "Root";
    root.is_leaf = false;
    root.branch_length = 0.0;
    root.children = {5, 3, 4};
    tree.nodes[3].parent_id = 6;
    tree.nodes[4].parent_id = 6;
    tree.nodes.push_back(root);
    tree.root_id = 6;
    tree.compute_post_order();

    WheatstoneBridge wb;
    wb.hub_node_id = 5;
    wb.bridge_node_id = 5;
    wb.children = {0, 1, 2};
    wb.weights = {0.65, 0.25, 0.10};
    wb.branch_lengths = {0.06, 0.09, 0.12};
    tree.bridges = {wb};
    tree.rebuild_bridge_index();

    Preferences prefs = make_test_priors(aln.num_codons, 2.2, 99);

    GTRParameters gtr;
    gtr.theta_AC = 0.82;
    gtr.theta_AT = 0.57;
    gtr.theta_CG = 0.91;
    gtr.theta_CT = 3.15;
    gtr.theta_GT = 0.64;

    ExpCMParameters p = ExpCMParameters::from_mg94(gtr, aln.pos_nuc_frequencies, 1.35, 0.68, 0.0, 1.0);
    auto gr = LikelihoodEngine::compute_expcm_joint_frechet_gradients(
        tree, aln, *gcode, prefs, p, 1.0, /*weight_homology=*/true, /*compute_branch_grads=*/true
    );

    const Scalar eps = 1e-6;
    auto check_rel = [](const std::string& label, Scalar analyt, Scalar fd) {
        Scalar denom = std::max<Scalar>(1.0, std::abs(fd));
        Scalar rel = std::abs(analyt - fd) / denom;
        INFO(label << ": analyt=" << analyt << " fd=" << fd << " rel=" << rel);
        CHECK(rel < 1e-5);
    };

    {
        auto eval_b = [&](Scalar b) {
            ExpCMParameters pb = p;
            pb.beta = b;
            return LikelihoodEngine::compute_expcm_log_likelihood(tree, aln, *gcode, prefs, pb, 1.0, true);
        };
        check_rel("grad_beta", gr.grad_beta, (eval_b(p.beta + eps) - eval_b(p.beta - eps)) / (2.0 * eps));
    }
    {
        auto eval_w = [&](Scalar w) {
            ExpCMParameters pw = p;
            pw.omega = w;
            return LikelihoodEngine::compute_expcm_log_likelihood(tree, aln, *gcode, prefs, pw, 1.0, true);
        };
        check_rel("grad_omega", gr.grad_omega, (eval_w(p.omega + eps) - eval_w(p.omega - eps)) / (2.0 * eps));
    }
    auto check_gtr = [&](const std::string& nm, Scalar GTRParameters::*mem, Scalar analyt) {
        ExpCMParameters pp = p, pm = p;
        pp.gtr.*mem += eps;
        pm.gtr.*mem -= eps;
        Scalar fp = LikelihoodEngine::compute_expcm_log_likelihood(tree, aln, *gcode, prefs, pp, 1.0, true);
        Scalar fm = LikelihoodEngine::compute_expcm_log_likelihood(tree, aln, *gcode, prefs, pm, 1.0, true);
        check_rel(nm, analyt, (fp - fm) / (2.0 * eps));
    };
    check_gtr("grad_theta_AC", &GTRParameters::theta_AC, gr.grad_theta_AC);
    check_gtr("grad_theta_AT", &GTRParameters::theta_AT, gr.grad_theta_AT);
    check_gtr("grad_theta_CG", &GTRParameters::theta_CG, gr.grad_theta_CG);
    check_gtr("grad_theta_CT", &GTRParameters::theta_CT, gr.grad_theta_CT);
    check_gtr("grad_theta_GT", &GTRParameters::theta_GT, gr.grad_theta_GT);

    REQUIRE(gr.grad_branch_lengths.size() == tree.num_nodes());
    for (size_t i = 0; i < tree.num_nodes(); ++i) {
        if (static_cast<int32_t>(i) == tree.root_id) continue;
        Tree tp = tree, tm = tree;
        tp.nodes[i].branch_length += eps;
        tm.nodes[i].branch_length -= eps;
        Scalar fp = LikelihoodEngine::compute_expcm_log_likelihood(tp, aln, *gcode, prefs, p, 1.0, true);
        Scalar fm = LikelihoodEngine::compute_expcm_log_likelihood(tm, aln, *gcode, prefs, p, 1.0, true);
        check_rel("grad_branch_" + std::to_string(i), gr.grad_branch_lengths[i], (fp - fm) / (2.0 * eps));
    }

    REQUIRE(gr.grad_bridge_lengths.size() == 1);
    for (size_t r = 0; r < 3; ++r) {
        Tree tp = tree, tm = tree;
        tp.bridges[0].branch_lengths[r] += eps;
        tm.bridges[0].branch_lengths[r] -= eps;
        Scalar fp = LikelihoodEngine::compute_expcm_log_likelihood(tp, aln, *gcode, prefs, p, 1.0, true);
        Scalar fm = LikelihoodEngine::compute_expcm_log_likelihood(tm, aln, *gcode, prefs, p, 1.0, true);
        check_rel("grad_bridge_0_" + std::to_string(r), gr.grad_bridge_lengths[0][r], (fp - fm) / (2.0 * eps));
    }

    // Also verify fast compute_expcm_value_and_branch_gradients matches identically
    const auto& topo = ExpCMCodeStructure::get(*gcode);
    ExpCMQMatrix qm;
    qm.build(*gcode, p);
    std::vector<ExpCMSiteEigen> se(aln.num_codons);
    for (size_t s = 0; s < aln.num_codons; ++s) {
        LikelihoodEngine::build_expcm_site_eigen_from_Q(
            topo, qm.Q, prefs, s, p.beta, p.omega, p.phi, qm.pi_0.data(), se[s], 1.0, p.delta_2h
        );
    }
    std::vector<size_t> l2t = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    std::vector<Scalar> br_g;
    std::vector<std::array<Scalar, 3>> wb_g;
    Scalar v_fast = LikelihoodEngine::compute_expcm_value_and_branch_gradients(
        tree, aln, topo, qm.Q, prefs, p, se, l2t, 1.0, true, br_g, &wb_g
    );
    CHECK(std::abs(v_fast - gr.log_likelihood) < 1e-10);
    for (size_t i = 0; i < tree.num_nodes(); ++i) {
        check_rel("fast_branch_" + std::to_string(i), br_g[i], gr.grad_branch_lengths[i]);
    }
    for (size_t r = 0; r < 3; ++r) {
        check_rel("fast_bridge_" + std::to_string(r), wb_g[0][r], gr.grad_bridge_lengths[0][r]);
    }
}

TEST_CASE("Test 4: hyphy3_site_priors_v1 parser, gauge invariance, and SQUINT .hnex orig_col_map slicing") {
    auto gcode = GeneticCode::universal();

    nlohmann::json sp = {
        {"schema", "hyphy3_site_priors_v1"},
        {"model", "esm2_t33_650M_UR50D"},
        {"alphabet", "ACDEFGHIKLMNPQRSTVWY"},
        {"n_sites", 3},
        {"reference_mode", "map_root"},
        {"reference_sequence_aa", "MFW"},
        {"alignment_sha256", "deadbeef"},
        {"windowed_inference", false},
        {"log_potentials", {
            {-2.0, -5.0, -5.0, -5.0, -4.0, -5.0, -5.0, -3.0, -5.0, 0.0, 5.0, -5.0, -5.0, -5.0, -5.0, -4.0, -4.0, -1.0, -6.0, -4.0},
            {-3.0, -4.0, -5.0, -5.0, 6.0, -5.0, -2.0, -2.0, -5.0, 1.0, -2.0, -4.0, -5.0, -5.0, -5.0, -4.0, -4.0, -2.0, 2.0, 4.0},
            {-5.0, -5.0, -6.0, -6.0, 1.0, -5.0, -3.0, -4.0, -5.0, -2.0, -3.0, -5.0, -6.0, -5.0, -5.0, -5.0, -5.0, -4.0, 8.0, 1.0}
        }}
    };

    Preferences p1 = Preferences::from_site_priors_json_str(sp.dump());
    CHECK(p1.num_sites() == 3);
    CHECK(p1.has_native_log_potentials());
    CHECK(p1.metadata().model_name == "esm2_t33_650M_UR50D");
    for (size_t s = 0; s < 3; ++s) {
        Scalar row_mean = 0.0;
        for (size_t a = 0; a < 20; ++a) row_mean += p1.log_potential(s, a);
        CHECK(std::abs(row_mean / 20.0) < 1e-12);
    }

    // Gauge invariance under arbitrary site shifts h_r <- h_r + c_r * 1
    nlohmann::json sp_shift = sp;
    const double shifts[3] = {12.5, -27.3, 4.1};
    for (size_t s = 0; s < 3; ++s) {
        for (size_t a = 0; a < 20; ++a) {
            sp_shift["log_potentials"][s][a] = sp["log_potentials"][s][a].get<double>() + shifts[s];
        }
    }
    Preferences p2 = Preferences::from_site_priors_json_str(sp_shift.dump());

    Alignment aln;
    aln.add_sequence("T1", "ATGTTTTGG");
    aln.add_sequence("T2", "ATGTTCTGG");
    aln.add_sequence("T3", "GTGTTTTAC");
    aln.add_sequence("T4", "TTGTTTTGG");
    aln.finalize(gcode);
    Tree tree = Tree::from_newick("((T1:0.1,T2:0.1):0.05,(T3:0.12,T4:0.08):0.05);");

    ExpCMParameters ep = ExpCMParameters::from_mg94(GTRParameters{}, aln.pos_nuc_frequencies, 1.4, 0.7);
    Scalar ll1 = LikelihoodEngine::compute_expcm_log_likelihood(tree, aln, *gcode, p1, ep, 1.0, false);
    Scalar ll2 = LikelihoodEngine::compute_expcm_log_likelihood(tree, aln, *gcode, p2, ep, 1.0, false);
    CHECK(std::abs(ll1 - ll2) < 1e-11);

    // SQUINT .hnex orig_col_map slicing
    const std::string lenti_path = HYPHY3_SOURCE_DIR "/tests/data/squint/lentivirus_vpx_vpu.hnex";
    HierarchicalArchive arch = HierarchicalArchive::from_hnex_file(lenti_path);
    REQUIRE(!arch.components.empty());
    MaterializeOptions mopts;
    mopts.scale_filter = SquintScaleFilter::GlobalCoreOnly;
    Alignment core_aln = arch.materialize_component(0, mopts);
    REQUIRE(core_aln.hierarchical_meta != nullptr);
    const auto& hm = *core_aln.hierarchical_meta;
    REQUIRE(hm.num_columns > 0);
    REQUIRE(hm.orig_col_map.size() == core_aln.num_codons);
    CHECK(core_aln.num_codons < hm.num_columns);

    std::vector<std::vector<Scalar>> full_h(hm.num_columns, std::vector<Scalar>(20, 0.0));
    for (size_t c = 0; c < hm.num_columns; ++c) {
        for (size_t a = 0; a < 20; ++a) {
            full_h[c][a] = 0.03 * static_cast<double>(c) + 0.25 * std::cos(0.4 * static_cast<double>(a + c));
        }
    }
    Preferences full_priors = make_prefs_from_rows(full_h);
    Preferences sliced = slice_priors_for_alignment(full_priors, core_aln);
    REQUIRE(sliced.num_sites() == core_aln.num_codons);
    for (size_t s = 0; s < core_aln.num_codons; ++s) {
        size_t orig = hm.orig_col_map[s];
        for (size_t a = 0; a < 20; ++a) {
            CHECK(std::abs(sliced.log_potential(s, a) - full_priors.log_potential(orig, a)) < 1e-12);
        }
    }
}

TEST_CASE("Test 5: CTMC Null Calibration, 6-fold Invariant-AA Guard, Matched-Landscape MEME & Escape Power") {
    auto gcode = GeneticCode::universal();
    const std::string nwk =
        "(((T1:0.22,T2:0.24)N1:0.16,(T3:0.20,T4:0.23)N2:0.15)N3:0.14,"
        "((T5:0.21,T6:0.25)N4:0.17,(T7:0.19,T8:0.22)N5:0.15)N6:0.14)Root;";
    Tree tree = Tree::from_newick(nwk);

    GTRParameters gtr;
    gtr.theta_AC = 0.85;
    gtr.theta_AT = 0.65;
    gtr.theta_CG = 0.90;
    gtr.theta_CT = 3.20;
    gtr.theta_GT = 0.70;
    Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);

    // 5a: Pure Conserved ESM CTMC null (beta=1.8, omega_e=1.0)
    {
        const size_t L_sim = 55;
        Preferences prefs_sim = make_test_priors(L_sim, 2.5, 42);
        std::vector<Scalar> b_bg(L_sim, 1.8), w_bg(L_sim, 1.0);
        Alignment aln = simulate_expcm_tree_alignment(
            tree, *gcode, prefs_sim, gtr, pf, b_bg, w_bg, nullptr, nullptr, nullptr, 101
        );

        ESMSelectionSettings cfg;
        cfg.quiet = true;
        cfg.srv = true;
        ESMSelectionAnalyzer an(tree, aln, prefs_sim, cfg);
        auto base = an.fit_baseline();
        CHECK(base.beta_0 > 0.8);
        CHECK(base.delta_log_l > 15.0);

        auto busted = an.run_busted(true);
        INFO("CTMC Null ESM-BUSTED-E LRT=" << busted.lrt << " p=" << busted.p_value);
        CHECK(busted.p_value > 0.05);

        auto fel = an.run_fel();
        REQUIRE(fel.sites.size() == L_sim);
        Scalar fpr_div = static_cast<Scalar>(fel.sites_diversifying) / static_cast<Scalar>(L_sim);
        INFO("CTMC Null ESM-FEL diversifying FPR=" << fpr_div);
        CHECK(fpr_div <= 0.12);
    }

    // 5a-guard: 6-fold degenerate invariant-AA Serine column (TCT/AGT switches across short tips)
    {
        const size_t L_tot = 40;
        std::vector<std::vector<Scalar>> rows(L_tot, std::vector<Scalar>(20, -4.0));
        for (size_t s = 0; s < L_tot - 1; ++s) {
            rows[s][(s * 5 + 1) % 20] = 4.0;
        }
        int ser_idx = Preferences::aa_to_index('S');
        rows[L_tot - 1][static_cast<size_t>(ser_idx)] = 6.0; // strong Serine preference => huge penalty for intermediate Thr/Cys
        Preferences prefs_ser = make_prefs_from_rows(rows);

        std::vector<Scalar> b_bg(L_tot - 1, 2.0), w_bg(L_tot - 1, 0.4);
        Preferences p_sub = prefs_ser.slice_by_col_map([&]{
            std::vector<size_t> m(L_tot - 1);
            std::iota(m.begin(), m.end(), 0);
            return m;
        }(), L_tot);
        Alignment sim = simulate_expcm_tree_alignment(
            tree, *gcode, p_sub, gtr, pf, b_bg, w_bg, nullptr, nullptr, nullptr, 777
        );
        const std::map<std::string, std::string> ser_map = {
            {"T1", "TCT"}, {"T2", "AGT"}, {"T3", "TCT"}, {"T4", "AGT"},
            {"T5", "TCT"}, {"T6", "AGT"}, {"T7", "TCT"}, {"T8", "AGT"}
        };
        Alignment aln;
        for (const auto& seq : sim.sequences) {
            aln.add_sequence(seq.name, seq.raw_seq + ser_map.at(seq.name));
        }
        aln.finalize(gcode);

        Tree tree_short = Tree::from_newick(
            "(((T1:0.06,T2:0.06)N1:0.08,(T3:0.06,T4:0.06)N2:0.08)N3:0.08,"
            "((T5:0.06,T6:0.06)N4:0.08,(T7:0.06,T8:0.06)N5:0.08)N6:0.08)Root;"
        );
        ESMSelectionSettings cfg;
        cfg.quiet = true;
        ESMSelectionAnalyzer an(tree_short, aln, prefs_ser, cfg);
        auto fel = an.run_fel();
        const auto& sr = fel.sites[L_tot - 1];
        CHECK(sr.n_unique_codons == 2);
        CHECK(sr.n_unique_aa == 1);
        CHECK(sr.omega_e <= 1.0 + 1e-9);
        CHECK(sr.p_diversifying == doctest::Approx(1.0));
        CHECK(sr.invariant_aa_gated);
    }

    // 5b: Pure neutral relaxation on clade N3 (beta=0, omega=1) should not cause spurious Matched-Landscape MEME calls
    {
        const size_t L = 40;
        Preferences prefs = make_test_priors(L, 3.0, 202);
        auto fg_sel = tree.select_branches("T1", "", {}, false, false);
        std::vector<bool> fg_mask(tree.num_nodes(), false);
        for (const auto& nd : tree.nodes) {
            if (nd.name == "T1" || nd.name == "T2" || nd.name == "T3" || nd.name == "T4" ||
                nd.name == "N1" || nd.name == "N2" || nd.name == "N3") {
                fg_mask[static_cast<size_t>(nd.id)] = true;
            }
        }
        std::vector<Scalar> b_bg(L, 2.2), w_bg(L, 0.4), b_fg(L, 0.0), w_fg(L, 1.0);
        Alignment aln = simulate_expcm_tree_alignment(
            tree, *gcode, prefs, gtr, pf, b_bg, w_bg, &fg_mask, &b_fg, &w_fg, 202
        );

        ESMSelectionSettings cfg;
        cfg.quiet = true;
        ESMSelectionAnalyzer an(tree, aln, prefs, cfg);
        auto meme = an.run_meme();
        REQUIRE(meme.sites.size() == L);
        Scalar meme_fpr = static_cast<Scalar>(meme.sites_episodic) / static_cast<Scalar>(L);
        INFO("Neutral-relaxation Matched-Landscape ESM-MEME rate=" << meme_fpr);
        CHECK(meme_fpr <= 0.20);
    }

    // 5c: Implanted adaptive escape (beta=0, omega_e=7.0) on 20% of sites -> strong ESM-BUSTED-E power
    {
        const std::string nwk_long =
            "(((T1:0.28,T2:0.30)N1:0.22,(T3:0.27,T4:0.29)N2:0.21)N3:0.18,"
            "((T5:0.26,T6:0.31)N4:0.22,(T7:0.25,T8:0.28)N5:0.20)N6:0.18)Root;";
        Tree tree_long = Tree::from_newick(nwk_long);
        const size_t L = 45;
        const size_t n_imp = 9; // last 9 sites = 20%
        Preferences prefs = make_test_priors(L, 2.8, 303);
        std::vector<Scalar> b_bg(L, 2.2), w_bg(L, 0.35);
        for (size_t s = L - n_imp; s < L; ++s) {
            b_bg[s] = 0.0;
            w_bg[s] = 7.0;
        }
        Alignment aln = simulate_expcm_tree_alignment(
            tree_long, *gcode, prefs, gtr, pf, b_bg, w_bg, nullptr, nullptr, nullptr, 303
        );

        ESMSelectionSettings cfg;
        cfg.quiet = true;
        ESMSelectionAnalyzer an(tree_long, aln, prefs, cfg);
        auto busted = an.run_busted(true);
        INFO("Escape Power ESM-BUSTED-E LRT=" << busted.lrt << " p=" << busted.p_value);
        CHECK(busted.has_positive_selection);
        CHECK(busted.p_value < 1e-3);

        std::vector<Scalar> imp_ebf;
        for (size_t s = L - n_imp; s < L; ++s) {
            imp_ebf.push_back(busted.site_ebf_adaptive[s]);
        }
        std::sort(imp_ebf.begin(), imp_ebf.end());
        Scalar median_ebf = imp_ebf[imp_ebf.size() / 2];
        INFO("Median implanted site EBF_adapt=" << median_ebf);
        CHECK(median_ebf > 5.0);
    }
}

TEST_CASE("Test 6: ESM-RELAX landscape flattening (K=0.25) & ESM-Contrast-FEL") {
    auto gcode = GeneticCode::universal();
    const std::string nwk =
        "(((T1:0.25,T2:0.27)N1:0.18,(T3:0.24,T4:0.26)N2:0.17)N3:0.15,"
        "((T5:0.25,T6:0.26)N4:0.18,(T7:0.24,T8:0.27)N5:0.17)N6:0.15)Root;";
    Tree tree = Tree::from_newick(nwk);

    std::vector<bool> is_test(tree.num_nodes(), false);
    std::vector<bool> is_ref(tree.num_nodes(), false);
    for (const auto& nd : tree.nodes) {
        if (nd.id == tree.root_id) continue;
        if (nd.name == "T1" || nd.name == "T2" || nd.name == "T3" || nd.name == "T4" ||
            nd.name == "N1" || nd.name == "N2" || nd.name == "N3") {
            is_test[static_cast<size_t>(nd.id)] = true;
        } else {
            is_ref[static_cast<size_t>(nd.id)] = true;
        }
    }

    GTRParameters gtr;
    gtr.theta_CT = 3.0;
    Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);

    // 6a: Landscape flattening K = 0.25 on Test branches
    {
        const size_t L = 60;
        Preferences prefs = make_test_priors(L, 3.0, 505);
        const Scalar b0 = 2.4;
        const Scalar w0 = 0.30;
        const Scalar K_true = 0.25;
        std::vector<Scalar> b_bg(L, b0), w_bg(L, w0);
        std::vector<Scalar> b_fg(L, K_true * b0), w_fg(L, std::pow(w0, K_true));

        Alignment aln = simulate_expcm_tree_alignment(
            tree, *gcode, prefs, gtr, pf, b_bg, w_bg, &is_test, &b_fg, &w_fg, 505
        );

        ESMSelectionSettings cfg;
        cfg.quiet = true;
        ESMSelectionAnalyzer an(tree, aln, prefs, cfg);
        auto relax = an.run_relax(is_test, is_ref);
        INFO("ESM-RELAX K_hat=" << relax.k_relax << " LRT=" << relax.lrt << " p=" << relax.p_value);
        CHECK(relax.k_relax < 0.75);
        CHECK(relax.p_value < 0.05);
        CHECK(relax.call == "Relaxed");

        auto j = ESMSelectionAnalyzer::to_modern_json("esm_relax", tree, aln, an.baseline(), cfg, Provenance{}, "", nullptr, nullptr, nullptr, &relax, nullptr);
        CHECK(j["analysis"]["id"] == "esm_relax");
        CHECK(j["statistical_tests"]["hypothesis_test"]["call"] == "Relaxed");
    }

    // 6b: ESM-Contrast-FEL differential excess omega across 2 branch sets
    {
        const std::string nwk_c =
            "(((T1:0.35,T2:0.35)N1:0.25,(T3:0.35,T4:0.35)N2:0.25)N3:0.20,"
            "((T5:0.35,T6:0.35)N4:0.25,(T7:0.35,T8:0.35)N5:0.25)N6:0.20)Root;";
        Tree tree_c = Tree::from_newick(nwk_c);
        std::vector<bool> c_test(tree_c.num_nodes(), false), c_ref(tree_c.num_nodes(), false);
        for (const auto& nd : tree_c.nodes) {
            if (nd.id == tree_c.root_id) continue;
            if (nd.name == "T1" || nd.name == "T2" || nd.name == "T3" || nd.name == "T4" ||
                nd.name == "N1" || nd.name == "N2" || nd.name == "N3") {
                c_test[static_cast<size_t>(nd.id)] = true;
            } else {
                c_ref[static_cast<size_t>(nd.id)] = true;
            }
        }
        const size_t L = 40;
        const size_t n_diff = 10;
        Preferences prefs = make_test_priors(L, 1.0, 606);
        std::vector<Scalar> b_bg(L, 1.2), w_bg(L, 0.35);
        std::vector<Scalar> b_fg(L, 1.2), w_fg(L, 0.35);
        for (size_t s = L - n_diff; s < L; ++s) {
            w_bg[s] = 0.05;
            w_fg[s] = 12.0;
        }
        Alignment aln = simulate_expcm_tree_alignment(
            tree_c, *gcode, prefs, gtr, pf, b_bg, w_bg, &c_test, &b_fg, &w_fg, 606
        );

        ESMSelectionSettings cfg;
        cfg.quiet = true;
        ESMSelectionAnalyzer an(tree_c, aln, prefs, cfg);
        std::map<std::string, std::vector<bool>> branch_sets = {
            {"Ref", c_ref},
            {"Test", c_test}
        };
        auto cfel = an.run_contrast_fel(branch_sets);
        REQUIRE(cfel.sites.size() == L);
        size_t diff_hits = 0;
        for (size_t s = L - n_diff; s < L; ++s) {
            if (cfel.sites[s].p_value <= 0.10) diff_hits++;
        }
        INFO("ESM-Contrast-FEL implanted differential hits=" << diff_hits << "/" << n_diff);
        CHECK(diff_hits >= 2);

        auto j = ESMSelectionAnalyzer::to_modern_json("esm_contrast_fel", tree_c, aln, an.baseline(), cfg, Provenance{}, "", nullptr, nullptr, nullptr, nullptr, &cfel);
        CHECK(j["analysis"]["id"] == "esm_contrast_fel");
        CHECK(j["site_results"]["columns"].contains("omega_Ref"));
        CHECK(j["site_results"]["columns"].contains("omega_Test"));
    }
}

TEST_CASE("Test 7: ESM reference sequence reconstruction preserves taxon gaps and filters rare insertions") {
    auto gcode = GeneticCode::universal();
    const std::string nwk = "((Human:0.05,Chimp:0.05)Hominini:0.04,(Mouse:0.12,Dog:0.10)Laurasia:0.05)Root;";
    Tree tree = Tree::from_newick(nwk);

    // 5 codon sites:
    //   Col 1: 4/4 M (ATG)
    //   Col 2: 1/4 rare insertion in Dog (AAG=K), 3/4 gap '---'
    //   Col 3: 4/4 G (GGC), except Human has in-frame ambiguity NNN (backfilled to G)
    //   Col 4: 3/4 E (GAA), Human has deletion '---' (must remain '-')
    //   Col 5: 4/4 Y (TAT)
    Alignment aln;
    aln.add_sequence("Human", "ATG" "---" "NNN" "---" "TAT");
    aln.add_sequence("Chimp", "ATG" "---" "GGC" "GAA" "TAT");
    aln.add_sequence("Mouse", "ATG" "---" "GGC" "GAA" "TAT");
    aln.add_sequence("Dog",   "ATG" "AAG" "GGC" "GAA" "TAT");
    aln.finalize(gcode);

    const std::string ref_human = reconstruct_esm_reference_aa(
        aln, &tree, *gcode, "taxon:Human"
    );
    CHECK(ref_human == "M-G-Y");

    const std::string ref_cons = reconstruct_esm_reference_aa(
        aln, &tree, *gcode, "consensus"
    );
    CHECK(ref_cons == "M-GEY");

    const std::string ref_root = reconstruct_esm_reference_aa(
        aln, &tree, *gcode, "map_root"
    );
    CHECK(ref_root == "M-GEY");
}
