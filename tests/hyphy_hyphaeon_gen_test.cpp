#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/esm_bridge.hpp"
#include "hyphy/analyses/esm_selection.hpp"
#include "hyphy/analyses/forecast.hpp"
#include "hyphy/analyses/characterize.hpp"
#include "hyphy/analyses/epistatic_landscape.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

namespace {

inline std::string data_root() {
    return std::string(HYPHY3_SOURCE_DIR) + "/tests/data/hyphaeon_gen";
}

inline nlohmann::json load_json_file(const std::string& path) {
    std::ifstream ifs(path);
    REQUIRE_MESSAGE(ifs.is_open(), "Failed to open JSON: " << path);
    nlohmann::json j;
    ifs >> j;
    return j;
}

inline int sense_index_for_codon(const ExpCMCodeStructure& cs, const std::string& cod) {
    for (int i = 0; i < cs.N; ++i) {
        if (cs.sense_codons[static_cast<size_t>(i)] == cod) return i;
    }
    return -1;
}

} // namespace

TEST_CASE("HyphAeon-Gen Gate 1: phi_cap / log_phi_cap and LandscapePriors loading") {
    const nlohmann::json tpk1_gold = load_json_file(data_root() + "/tpk1/tpk1_hyphy3_regression_golden.json");
    const double m_max = tpk1_gold.at("m_max").get<double>();
    REQUIRE(m_max == doctest::Approx(15.0).epsilon(1e-12));

    CHECK(phi_cap(0.0, m_max) == doctest::Approx(1.0).epsilon(1e-15));
    CHECK(log_phi_cap(0.0, m_max) == 0.0);

    const auto& uvec = tpk1_gold.at("phi_cap_unit_vectors");
    const auto dE = uvec.at("delta_E").get<std::vector<double>>();
    const auto exp_phi = uvec.at("phi_cap").get<std::vector<double>>();
    const auto exp_log = uvec.at("log_phi_cap").get<std::vector<double>>();
    REQUIRE(dE.size() == exp_phi.size());
    REQUIRE(dE.size() == exp_log.size());

    for (size_t i = 0; i < dE.size(); ++i) {
        const double p = phi_cap(dE[i], m_max);
        const double lp = log_phi_cap(dE[i], m_max);
        if (dE[i] == 0.0) {
            CHECK(p == doctest::Approx(1.0).epsilon(1e-15));
            CHECK(lp == 0.0);
        } else {
            CHECK(std::abs(p - exp_phi[i]) / std::max(std::abs(exp_phi[i]), 1e-300) < 1e-12);
            CHECK(std::abs(lp - exp_log[i]) / std::max(std::abs(exp_log[i]), 1e-15) < 1e-12);
        }
    }

    // Exact Halpern-Bruno detailed-balance ratio phi_cap(d) / phi_cap(-d) == exp(d)
    for (double d : {0.1, 1.0, 5.0, 10.0, 15.0, 20.0}) {
        const double ratio = phi_cap(d, m_max) / phi_cap(-d, m_max);
        CHECK(std::abs(ratio - std::exp(d)) / std::exp(d) < 1e-13);
    }

    // Clamping floor guard matching MIN_REL_LOG_FITNESS = -70.0 in model builder
    const double lp_floor = std::max<double>(HYPHAEON_MIN_REL_LOG_FITNESS, log_phi_cap(-200.0, m_max));
    CHECK(lp_floor == doctest::Approx(-70.0).epsilon(1e-12));

    // LandscapePriors JSON loading & J_ij rank-factor reconstruction invariants
    for (const std::string& gene : {"tpk1", "foxp3"}) {
        const std::string lpath = data_root() + "/" + gene + "/" + gene + "_landscape.hyphy3.json";
        REQUIRE(LandscapePriors::is_landscape_json_file(lpath));
        const LandscapePriors land = LandscapePriors::from_json_file(lpath);
        const nlohmann::json gold = load_json_file(data_root() + "/" + gene + "/" + gene + "_hyphy3_regression_golden.json");

        CHECK(land.num_sites == gold.at("L_codons").get<size_t>());
        CHECK(land.num_taxa == gold.at("N_taxa").get<size_t>());
        CHECK(land.active_edges.size() == gold.at("sparsej_invariants").at("n_active_undir_edges").get<size_t>());
        for (const auto& edge : land.active_edges) {
            CHECK(edge.i < edge.j);
            CHECK(std::abs(edge.J_ij.norm() - edge.frobenius) < 1e-4);
        }
        // Verify undirected Potts adjacency symmetry J_{ji} == J_{ij}^T
        const EpistaticAdjacency adj = build_epistatic_adjacency(land);
        for (size_t i = 0; i < land.num_sites; ++i) {
            for (const auto& nb : adj[i]) {
                bool found_rev = false;
                for (const auto& rnb : adj[static_cast<size_t>(nb.nbr)]) {
                    if (rnb.nbr == static_cast<int>(i)) {
                        found_rev = true;
                        CHECK((nb.J_self_nbr - rnb.J_self_nbr.transpose()).cwiseAbs().maxCoeff() < 1e-12);
                    }
                }
                CHECK(found_rev);
            }
        }
    }
}

TEST_CASE("HyphAeon-Gen Gate 2: CF3x4 and Reversible 1H+2H+3H Q_mut Parity (TPK1 & FOXP3)") {
    auto gcode = GeneticCode::universal();
    const ExpCMCodeStructure& cs = ExpCMCodeStructure::get(*gcode);
    const int idx_ttt = sense_index_for_codon(cs, "TTT");
    REQUIRE(idx_ttt >= 0);

    // ACGT (0=A,1=C,2=G,3=T) -> TCAG columns
    const int acgt_for_tcag[4] = {3, 1, 0, 2};

    for (const std::string& gene : {"tpk1", "foxp3"}) {
        const std::string gdir = data_root() + "/" + gene + "/";
        const Alignment aln = Alignment::from_fasta(gdir + gene + "_64mammals.fasta", gcode);
        const LandscapePriors land = LandscapePriors::from_json_file(gdir + gene + "_landscape.hyphy3.json");
        const nlohmann::json gold = load_json_file(gdir + gene + "_hyphy3_regression_golden.json");

        const HyphAeonEmpiricalCF3x4 cf = compute_hyphaeon_empirical_cf3x4_from_alignment(aln, 1e-3);
        const auto& cf_gold = gold.at("cf3x4");
        const auto pi_pos_gold = cf_gold.at("pi_pos_3x4_T_C_A_G").get<std::vector<std::vector<double>>>();
        for (int p = 0; p < 3; ++p) {
            for (int b_tcag = 0; b_tcag < 4; ++b_tcag) {
                CHECK(std::abs(cf.pi_pos_tcag(p, b_tcag) - pi_pos_gold[p][b_tcag]) < 1e-8);
                CHECK(std::abs(cf.pi_pos_acgt(p, acgt_for_tcag[b_tcag]) - pi_pos_gold[p][b_tcag]) < 1e-8);
            }
        }

        const double pi_cf_sum = std::accumulate(cf.pi_cf.begin(), cf.pi_cf.end(), 0.0);
        CHECK(std::abs(pi_cf_sum - cf_gold.at("pi_cf_sum").get<double>()) < 1e-12);

        const auto pi_cf_first10 = cf_gold.at("pi_cf_first10").get<std::vector<double>>();
        REQUIRE(land.sense_codons_json.size() == 61);
        for (size_t k = 0; k < pi_cf_first10.size(); ++k) {
            const int gidx = sense_index_for_codon(cs, land.sense_codons_json[k]);
            REQUIRE(gidx >= 0);
            CHECK(std::abs(cf.pi_cf[static_cast<size_t>(gidx)] - pi_cf_first10[k]) < 1e-7);
        }

        const HyphAeonMultiHitQMut qmut = build_hyphaeon_multihit_qmut(
            cs, cf.pi_pos_acgt, cf.pi_cf, land.calib.kappa_0, land.calib.delta_2h, land.calib.delta_3h
        );
        CHECK(qmut.db_err < 1e-15);

        // Verify expected off-diagonal neutral codon flux == 3.0
        double neutral_flux = 0.0;
        for (int u = 0; u < cs.N; ++u) {
            double row_off = 0.0;
            for (int v = 0; v < cs.N; ++v) {
                if (v != u) row_off += qmut.Q_mut(u, v);
            }
            neutral_flux += qmut.pi_cf(u) * row_off;
        }
        CHECK(std::abs(neutral_flux - 3.0) < 1e-12);

        // Golden row0 corresponds to TCAG codon 0 ("TTT")
        double q_syn_off = 0.0;
        double q_nsyn_off = 0.0;
        for (int v = 0; v < cs.N; ++v) {
            if (v == idx_ttt) continue;
            q_syn_off += qmut.Q_syn(idx_ttt, v);
            q_nsyn_off += qmut.Q_nsyn(idx_ttt, v);
        }
        CHECK(std::abs(q_syn_off - cf_gold.at("q_syn_row0_sum_offdiag").get<double>()) < 1e-11);
        CHECK(std::abs(q_nsyn_off - cf_gold.at("q_nsyn_row0_sum_offdiag").get<double>()) < 1e-11);
    }
}

TEST_CASE("HyphAeon-Gen Gate 3: blake2b_64_le, K=4 MaxMin Medoids, ACL Weights & Permutation Invariance") {
    auto gcode = GeneticCode::universal();

    // Verify RFC 7693 blake2b_64_le determinism and distinct outputs
    const uint64_t h_empty = hyphaeon_sel::blake2b_64_le(nullptr, 0);
    const std::string s1 = "hg38", s2 = "HLcepBan1";
    const uint64_t h1 = hyphaeon_sel::blake2b_64_le(reinterpret_cast<const uint8_t*>(s1.data()), s1.size());
    const uint64_t h2 = hyphaeon_sel::blake2b_64_le(reinterpret_cast<const uint8_t*>(s2.data()), s2.size());
    CHECK(h_empty != 0ULL);
    CHECK(h_empty != h1);
    CHECK(h1 != h2);

    for (const std::string& gene : {"tpk1", "foxp3"}) {
        const std::string gdir = data_root() + "/" + gene + "/";
        const Alignment aln = Alignment::from_fasta(gdir + gene + "_64mammals.fasta", gcode);
        const Tree tree = Tree::from_newick_file(gdir + gene + "_64mammals.nwk", true);
        const nlohmann::json gold = load_json_file(gdir + gene + "_hyphy3_regression_golden.json");

        const EpistaticBundle bundle = EpistaticBundle::prepare(aln, tree, nullptr);
        const auto med_idxs = hyphaeon_sel::select_k_dispersed_medoids(bundle.dist_mat, bundle.enc_tcag, 4);
        const auto& k4_gold = gold.at("k4_medoids");
        const auto exp_idxs = k4_gold.at("medoid_indices").get<std::vector<size_t>>();
        const auto exp_names = k4_gold.at("medoid_taxon_names").get<std::vector<std::string>>();
        const auto exp_w = k4_gold.at("global_acl_weights").get<std::vector<double>>();

        REQUIRE(med_idxs.size() == 4);
        for (size_t k = 0; k < 4; ++k) {
            CHECK(med_idxs[k] == exp_idxs[k]);
            CHECK(bundle.taxa[med_idxs[k]] == exp_names[k]);
        }

        Eigen::MatrixXd sub_d = Eigen::MatrixXd::Zero(4, 4);
        std::vector<std::vector<int64_t>> sub_enc(bundle.L, std::vector<int64_t>(4, hyphaeon_sel::TCAG_GAP_INDEX));
        for (size_t a = 0; a < 4; ++a) {
            for (size_t b = 0; b < 4; ++b) {
                sub_d(static_cast<Eigen::Index>(a), static_cast<Eigen::Index>(b)) =
                    bundle.dist_mat(static_cast<Eigen::Index>(med_idxs[a]), static_cast<Eigen::Index>(med_idxs[b]));
            }
            for (size_t i = 0; i < bundle.L; ++i) sub_enc[i][a] = bundle.enc_tcag[i][med_idxs[a]];
        }
        const auto acl_w = hyphaeon_sel::compute_global_acl_tree_weights(sub_d, 0.02, &sub_enc);
        REQUIRE(acl_w.size() == 4);
        for (size_t k = 0; k < 4; ++k) {
            CHECK(std::abs(acl_w[k] - exp_w[k]) < 1e-7);
        }

        // Permutation invariance check on TPK1: reverse taxon order in Alignment
        if (gene == "tpk1") {
            Alignment perm_aln;
            for (auto it = aln.sequences.rbegin(); it != aln.sequences.rend(); ++it) {
                perm_aln.add_sequence(it->name, it->raw_seq);
            }
            perm_aln.finalize(gcode);
            const EpistaticBundle perm_bundle = EpistaticBundle::prepare(perm_aln, tree, nullptr);
            const auto perm_med = hyphaeon_sel::select_k_dispersed_medoids(perm_bundle.dist_mat, perm_bundle.enc_tcag, 4);
            REQUIRE(perm_med.size() == 4);
            for (size_t k = 0; k < 4; ++k) {
                CHECK(perm_bundle.taxa[perm_med[k]] == exp_names[k]);
            }
        }
    }
}

TEST_CASE("HyphAeon-Gen Gate 4: Float64 Felsenstein & Variant Scorer Parity (TPK1 & FOXP3)") {
    auto gcode = GeneticCode::universal();

    for (const std::string& gene : {"tpk1", "foxp3"}) {
        const std::string gdir = data_root() + "/" + gene + "/";
        const Alignment aln = Alignment::from_fasta(gdir + gene + "_64mammals.fasta", gcode);
        const Tree tree = Tree::from_newick_file(gdir + gene + "_64mammals.nwk", true);
        const LandscapePriors land = LandscapePriors::from_json_file(gdir + gene + "_landscape.hyphy3.json");
        const nlohmann::json gold = load_json_file(gdir + gene + "_hyphy3_regression_golden.json");

        const EpistaticBundle bundle = EpistaticBundle::prepare(aln, tree, &land);
        const auto& fel_par = gold.at("deterministic_felsenstein_parity_at_calib_c_tree");
        const double c_fixed = fel_par.at("c_tree_fixed").get<double>();
        const std::vector<Scalar> site_lls = EpistaticLandscape::eval_rung3_site_log_likelihoods(
            bundle, land, c_fixed, /*use_landscape_cf3x4=*/false
        );
        REQUIRE(site_lls.size() == bundle.L);

        const double total_ll = std::accumulate(site_lls.begin(), site_lls.end(), 0.0);
        CHECK(std::abs(total_ll - fel_par.at("r3_total_log_l").get<double>()) < 5e-3);

        const auto f10 = fel_par.at("r3_first10_site_log_l").get<std::vector<double>>();
        for (size_t i = 0; i < f10.size(); ++i) {
            CHECK(std::abs(site_lls[i] - f10[i]) < 1e-4);
        }
        const auto l5 = fel_par.at("r3_last5_site_log_l").get<std::vector<double>>();
        for (size_t k = 0; k < l5.size(); ++k) {
            CHECK(std::abs(site_lls[bundle.L - l5.size() + k] - l5[k]) < 1e-4);
        }

        // Variant delta_E / ddE scorer parity
        const EpistaticAdjacency adj = build_epistatic_adjacency(land);
        const std::vector<int8_t> ref_aa = EpistaticLandscape::resolve_reference_aa_indices(bundle, land);
        const auto& var_gold = gold.at("variant_delta_E_parity");
        std::vector<std::string> specs;
        specs.reserve(var_gold.size());
        for (const auto& row : var_gold) specs.push_back(row.at("mutation").get<std::string>());

        const auto scored = EpistaticLandscape::score_mutation_specs(bundle, land, adj, ref_aa, specs, false);
        REQUIRE(scored.size() == var_gold.size());
        for (size_t k = 0; k < scored.size(); ++k) {
            const auto& g = var_gold[k];
            const auto& s = scored[k];
            CHECK(s.mutation == g.at("mutation").get<std::string>());
            CHECK(s.depth == g.at("depth").get<int>());
            CHECK(std::abs(s.delta_E_rung3 - g.at("delta_E_rung3").get<double>()) < 1e-4);
            CHECK(std::abs(s.delta_E_rung4_sparsej - g.at("delta_E_rung4_sparsej").get<double>()) < 1e-4);
            CHECK(std::abs(s.sum_single_delta_E_rung4 - g.at("sum_single_delta_E_rung4").get<double>()) < 1e-4);
            CHECK(std::abs(s.epistatic_ddE_rung4 - g.at("epistatic_ddE_rung4").get<double>()) < 1e-4);
            CHECK(std::abs(s.predicted_damage_score - g.at("predicted_damage_score").get<double>()) < 1e-4);
        }
    }
}

TEST_CASE("HyphAeon-Gen Gates 5, 6, 7 & 8: Full Ladder, 61^L DB, Rooted Fitch, Hobolth-Stone, Simulator & Sampler") {
    auto gcode = GeneticCode::universal();

    // Exact observed sense-codon counts verified directly from FASTA fixtures
    const std::unordered_map<std::string, size_t> expected_n_obs = {
        {"tpk1", 15530},
        {"foxp3", 27365}
    };

    for (const std::string& gene : {"tpk1", "foxp3"}) {
        const std::string gdir = data_root() + "/" + gene + "/";
        const Alignment aln = Alignment::from_fasta(gdir + gene + "_64mammals.fasta", gcode);
        const Tree tree = Tree::from_newick_file(gdir + gene + "_64mammals.nwk", true);
        const LandscapePriors land = LandscapePriors::from_json_file(gdir + gene + "_landscape.hyphy3.json");
        const nlohmann::json gold = load_json_file(gdir + gene + "_hyphy3_regression_golden.json");

        const EpistaticBundle bundle = EpistaticBundle::prepare(aln, tree, &land);
        CHECK(bundle.n_obs == expected_n_obs.at(gene));

        EpistaticConfig cfg;
        cfg.run_fel = (gene == "tpk1");
        cfg.n_bridges = 64;
        cfg.simulate_replicates = (gene == "tpk1") ? 1 : 0;
        cfg.sample_denovo = (gene == "tpk1") ? 4 : 0;
        cfg.mh_steps_per_site = 20;
        cfg.seed = 42ULL;

        const EpistaticAnalysisResult res = EpistaticLandscape::run(bundle, land, cfg);
        const auto& lad_g = gold.at("fitted_ladder");

        // Gate 5: Ladder Rungs 0..4
        const auto& r0_g = lad_g.at("Rung0_MG94_CF3x4_MultiHit");
        CHECK(res.ladder.r0_status == "converged");
        CHECK(std::abs(res.ladder.ll_r0 - r0_g.at("tree_total_ll").get<double>()) < 0.05);
        CHECK(std::abs(res.ladder.c_r0 - r0_g.at("c_tree").get<double>()) < 1e-3);
        CHECK(std::abs(res.ladder.omega_r0 - r0_g.at("omega_0").get<double>()) < 1e-3);

        if (gene == "tpk1") {
            const auto& r1_g = lad_g.at("Rung1_Sitewise_FEL");
            REQUIRE(res.ladder.has_fel);
            CHECK(std::abs(res.ladder.fel.total_ll - r1_g.at("tree_total_ll").get<double>()) < 1.0);
        }

        // Converged Rung 2a intentionally beats the legacy 90-iter stalled snapshot
        const auto& r2a_g = lad_g.at("Rung2a_Dispersed_K4_ESM2");
        CHECK(res.ladder.r2a_status == "converged");
        CHECK(res.ladder.ll_r2a > r2a_g.at("tree_total_ll").get<double>() + 50.0);
        if (gene == "tpk1") {
            const double fel_ll = lad_g.at("Rung1_Sitewise_FEL").at("tree_total_ll").get<double>();
            CHECK(res.ladder.ll_r2a > fel_ll + 90.0);
        }

        const auto& r3_g = lad_g.at("Rung3_HyphAeon_Site");
        CHECK(res.ladder.r3_status == "converged");
        CHECK(std::abs(res.ladder.ll_r3 - r3_g.at("tree_total_ll").get<double>()) < 0.05);
        CHECK(std::abs(res.ladder.c_r3 - r3_g.at("c_tree").get<double>()) < 1e-3);
        CHECK(res.ladder.n_sites_omega_e_gt_1_05 == r3_g.at("n_sites_omega_e_gt_1_05").get<int>());

        // Report v2: Rung 4 full tree_total_ll is null / unsupported
        const nlohmann::json doc = res.to_v3_json(land, bundle);
        CHECK(doc.at("$schema").get<std::string>() ==
              "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/hyphaeon_gen.v3.schema.json");
        CHECK(doc.at("analysis").at("id").get<std::string>() == "hyphaeon-gen");
        const auto& r4_j = doc.at("fits").at("ladder_rungs").at("Rung4_HyphAeon_SparseJ");
        CHECK(r4_j.at("tree_likelihood_status").get<std::string>() == "unsupported");
        CHECK(r4_j.at("tree_total_ll").is_null());
        CHECK(r4_j.at("aic").is_null());
        CHECK(r4_j.at("bic").is_null());

        // Gate 6: 61^L detailed balance, E_wt_ref, Top-5 Epistatic Pairs + Rooted Fitch Co-mutation
        const auto& sp_inv = gold.at("sparsej_invariants");
        CHECK(res.db_61L_max_error < 1e-12);
        CHECK(std::abs(res.e_wt_ref - sp_inv.at("e_wt_ref").get<double>()) < 1e-3);
        CHECK(res.n_active_undir_edges == sp_inv.at("n_active_undir_edges").get<size_t>());
        CHECK(std::abs(res.mean_rho_all - sp_inv.at("mean_rho_all").get<double>()) < 1e-4);
        CHECK(std::abs(res.mean_rho_coupled - sp_inv.at("mean_rho_coupled").get<double>()) < 1e-4);

        const auto& top5_g = gold.at("top_5_epistatic_pairs");
        REQUIRE(res.epistatic_pairs.size() >= top5_g.size());
        for (size_t k = 0; k < top5_g.size(); ++k) {
            const auto& eg = top5_g[k];
            const auto& ep = res.epistatic_pairs[k];
            CHECK(ep.idx_i_0based == eg.at("idx_i_0based").get<int>());
            CHECK(ep.idx_j_0based == eg.at("idx_j_0based").get<int>());
            CHECK(ep.codon_i_1based == eg.at("codon_i_1based").get<int>());
            CHECK(ep.codon_j_1based == eg.at("codon_j_1based").get<int>());
            CHECK(std::string(1, ep.ref_aa_i) == eg.at("ref_aa_i").get<std::string>());
            CHECK(std::string(1, ep.ref_aa_j) == eg.at("ref_aa_j").get<std::string>());
            CHECK(std::abs(ep.J_frobenius - eg.at("J_frobenius").get<double>()) < 1e-4);
            CHECK(std::abs(ep.J_ref_pair - eg.at("J_ref_pair").get<double>()) < 1e-4);
            CHECK(ep.n_branches_total == 126);
            CHECK(ep.n_branches_mut_i == eg.at("n_branches_mut_i").get<int>());
            CHECK(ep.n_branches_mut_j == eg.at("n_branches_mut_j").get<int>());
            CHECK(ep.n_same_branch_co_mut == eg.at("n_same_branch_co_mut").get<int>());
            CHECK(ep.n_same_or_parent_child_co_mut == eg.at("n_same_or_parent_child_co_mut").get<int>());
            CHECK(std::abs(ep.branch_co_mut_fisher_p - eg.at("branch_co_mut_fisher_p").get<double>()) < 1e-4);
        }

        // Gate 7: Hobolth-Stone bridge integral bounds & ESS
        const auto& hs = res.ladder.hobolth_stone;
        CHECK(hs.status == "ok");
        CHECK(hs.n_pairs_selected == 16);
        CHECK(hs.mean_ESS > 15.0);
        if (gene == "tpk1") {
            CHECK(hs.r4_hobolth_stone_delta_total_nats >= 125.0);
            CHECK(hs.r4_hobolth_stone_delta_total_nats <= 165.0);

            // Check exact dlam identity & zero-coupling collapse
            const ExpCMCodeStructure& cs = ExpCMCodeStructure::get(*gcode);
            const HyphAeonMultiHitQMut qmut = EpistaticLandscape::build_qmut_from_landscape(bundle, land, cs, false);
            const EpistaticAdjacency adj = build_epistatic_adjacency(land);
            const HobolthStoneResult hs_drift = EpistaticLandscape::eval_hobolth_stone_sparsej(
                bundle, cs, qmut, land, adj, res.ladder.c_r3, 16, /*check_dlam_drift=*/true
            );
            CHECK(hs_drift.max_dlam_drift < 1e-9);

            LandscapePriors land_zero = land;
            land_zero.w_r4_unary = land_zero.w_r3;
            land_zero.active_edges.clear();
            land_zero.num_active_undir_edges = 0;
            const EpistaticAdjacency adj_zero = build_epistatic_adjacency(land_zero);
            const HobolthStoneResult hs_zero = EpistaticLandscape::eval_hobolth_stone_sparsej(
                bundle, cs, qmut, land_zero, adj_zero, res.ladder.c_r3, 16, false
            );
            CHECK(std::abs(hs_zero.r4_hobolth_stone_delta_total_nats) < 1e-12);
            CHECK(std::abs(hs_zero.mean_ESS - 16.0) < 1e-12);
        } else {
            CHECK(hs.r4_hobolth_stone_delta_total_nats >= 300.0);
            CHECK(hs.r4_hobolth_stone_delta_total_nats <= 450.0);
            CHECK(hs.r4_hobolth_stone_delta_per_codon > 0.04);
            const ExpCMCodeStructure& cs = ExpCMCodeStructure::get(*gcode);
            const HyphAeonMultiHitQMut qmut = EpistaticLandscape::build_qmut_from_landscape(bundle, land, cs, false);
            const EpistaticAdjacency adj = build_epistatic_adjacency(land);
            const HobolthStoneResult hs_drift = EpistaticLandscape::eval_hobolth_stone_sparsej(
                bundle, cs, qmut, land, adj, res.ladder.c_r3, 16, /*check_dlam_drift=*/true
            );
            CHECK(hs_drift.max_dlam_drift < 1e-9);
        }

        // Gate 8: Coupled Gillespie tree simulator & stationary MH sampler
        if (gene == "tpk1") {
            REQUIRE(res.simulations.size() == 1);
            const auto& sim = res.simulations[0];
            CHECK(sim.sim_codons.size() == 243);
            for (const auto& col : sim.sim_codons) {
                CHECK(col.size() == 64);
                for (int8_t c : col) {
                    CHECK(c >= 0);
                    CHECK(c < 61);
                }
            }
            CHECK(sim.mean_site_jsd < 0.15);
            CHECK(sim.n_synonymous_jumps > 0);
            CHECK(sim.n_nonsynonymous_jumps > 0);

            REQUIRE(res.denovo_samples.size() == 4);
            for (const auto& ds : res.denovo_samples) {
                CHECK(ds.aa_seq.size() == 243);
                CHECK(ds.nt_seq.size() == 729);
                CHECK(ds.acc_rate > 0.0);
                CHECK(ds.incremental_energy_drift < 1e-7);
            }

            // Standalone HTML report smoke check
            const std::string html = EpistaticLandscape::render_standalone_html_from_json_string(doc.dump());
            CHECK(html.find("HyphAeon-Gen") != std::string::npos);
            CHECK(html.find("TPK1") != std::string::npos);
            CHECK(html.find("Hobolth") != std::string::npos);
        }
    }
}

TEST_CASE("HyphAeon-Gen Integration: Preferences, SQUINT D11 Slicing, ESMSelection, Forecast & Stage 5 WALRUS") {
    auto gcode = GeneticCode::universal();
    const std::string gdir = data_root() + "/tpk1/";
    const std::string lpath = gdir + "tpk1_landscape.hyphy3.json";
    const LandscapePriors tpk1_land = LandscapePriors::from_json_file(lpath);
    const Alignment full_aln = Alignment::from_fasta(gdir + "tpk1_64mammals.fasta", gcode);

    // 1. Preferences field selector: w_r3 vs w_eff_medoid
    const Preferences p_r3 = Preferences::from_site_priors_json(lpath, false);
    const Preferences p_med = Preferences::from_site_priors_json(lpath, true);
    CHECK(p_r3.num_sites() == 243);
    CHECK(p_med.num_sites() == 243);
    CHECK(p_r3.metadata().reference_mode == "hyphaeon_gen_w_r3");
    CHECK(p_med.metadata().reference_mode == "hyphaeon_gen_w_eff_medoid");
    double max_field_diff = 0.0;
    for (size_t s = 0; s < 243; ++s) {
        for (size_t a = 0; a < 20; ++a) {
            max_field_diff = std::max(max_field_diff, std::abs(p_r3.log_potential(s, a) - p_med.log_potential(s, a)));
        }
    }
    CHECK(max_field_diff > 1e-2);

    // 2. SQUINT D11 edge-preserving slicing & J_ij transpose on reversed order
    const LandscapePriors sub_fwd = tpk1_land.slice_by_col_map({195, 203, 118, 45}, 243);
    CHECK(sub_fwd.num_sites == 4);
    bool found_195_203 = false;
    bool found_118_any = false;
    for (const auto& e : sub_fwd.active_edges) {
        if (e.i == 0 && e.j == 1) found_195_203 = true;
        if (e.i == 2 || e.j == 2) {
            // site 118 might couple with 195/203/45 if present, never with omitted site 136
            CHECK(e.codon_j_1based != 137);
            CHECK(e.codon_i_1based != 137);
        }
        if ((e.i == 2 && e.codon_j_1based == 137) || (e.j == 2 && e.codon_i_1based == 137)) {
            found_118_any = true;
        }
    }
    CHECK(found_195_203);
    CHECK(!found_118_any);

    const LandscapePriors sub_rev = tpk1_land.slice_by_col_map({203, 195}, 243);
    REQUIRE(sub_rev.active_edges.size() == 1);
    CHECK(sub_rev.active_edges[0].i == 0);
    CHECK(sub_rev.active_edges[0].j == 1);
    CHECK((sub_rev.active_edges[0].J_ij - sub_fwd.active_edges[0].J_ij.transpose()).cwiseAbs().maxCoeff() < 1e-12);

    // HierarchicalComponentMeta slice_for_alignment integration
    Alignment core_aln;
    for (size_t t = 0; t < 6; ++t) {
        std::string sub_seq;
        for (size_t col = 190; col < 210; ++col) {
            sub_seq += full_aln.sequences[t].raw_seq.substr(col * 3, 3);
        }
        core_aln.add_sequence(full_aln.taxon_names[t], sub_seq);
    }
    core_aln.finalize(gcode);
    auto meta = std::make_shared<HierarchicalComponentMeta>();
    meta->num_columns = 243;
    for (size_t col = 190; col < 210; ++col) meta->orig_col_map.push_back(col);
    core_aln.hierarchical_meta = meta;

    const LandscapePriors auto_sliced = tpk1_land.slice_for_alignment(core_aln);
    CHECK(auto_sliced.num_sites == 20);
    bool has_remapped_5_13 = false;
    for (const auto& e : auto_sliced.active_edges) {
        if (e.i == 5 && e.j == 13) has_remapped_5_13 = true;
    }
    CHECK(has_remapped_5_13);

    const std::string sub_nwk =
        "((hg38:0.05,HLtenEcau2A:0.05):0.04,(HLtalEur1B:0.06,HLeleMaxInd3A:0.06):0.04,(HLmolNig2B:0.07,HLeriEur3:0.07):0.03);";
    const Tree sub_tree = Tree::from_newick(sub_nwk, true);

    // 3. ESMSelectionAnalyzer with beta_fixed == 1.0 from landscape
    {
        ESMSelectionSettings esm_set;
        esm_set.beta_fixed = 1.0;
        esm_set.quiet = true;
        ESMSelectionAnalyzer esm_an(sub_tree, core_aln, auto_sliced.to_preferences("w_r3"), esm_set);
        const ESMBaselineFit fit = esm_an.fit_baseline();
        CHECK(fit.beta_0 == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(std::isfinite(fit.esm_log_l));
        const ESMFelResult fel_res = esm_an.run_fel();
        CHECK(fel_res.sites.size() == 20);
    }

    // 4. ForecastAnalyzer with identical SitePattern columns + distinct landscape priors
    {
        Alignment dup_aln;
        // Sites 0 and 1 have identical codon columns across all 6 taxa
        const std::vector<std::string> col_codons = {"ACT", "ACT", "GCT", "ACT", "ACT", "TCT"};
        for (size_t t = 0; t < 6; ++t) {
            const std::string& nm = full_aln.taxon_names[t];
            std::string seq = col_codons[t] + col_codons[t] +
                              full_aln.sequences[t].raw_seq.substr(192 * 3, 4 * 3);
            dup_aln.add_sequence(nm, seq);
        }
        dup_aln.finalize(gcode);
        REQUIRE(dup_aln.site_to_pattern[0] == dup_aln.site_to_pattern[1]);

        // Slice 6 sites, then sharply differentiate site 0 vs site 1 potentials
        LandscapePriors dup_land = tpk1_land.slice_by_col_map({195, 203, 196, 197, 198, 199}, 243);
        dup_land.w_r3.row(0).setZero();
        dup_land.w_r3.row(1).setZero();
        dup_land.w_r3(0, Preferences::aa_to_index('W')) = 6.0;
        dup_land.w_r3(1, Preferences::aa_to_index('K')) = 6.0;
        dup_land.w_r4_unary = dup_land.w_r3;
        dup_land.w_eff_medoid = dup_land.w_r3;

        ForecastSettings fset;
        fset.landscape_priors = dup_land;
        fset.landscape_field = "coupled_focal";
        ForecastAnalyzer fan(sub_tree, dup_aln, fset);
        const ForecastResult fres = fan.run(false, false);

        REQUIRE(static_cast<size_t>(fres.aa_stationary_matrix.rows()) == 6);
        for (size_t s = 0; s < 6; ++s) {
            CHECK(std::abs(fres.aa_stationary_matrix.row(s).sum() - 1.0) < 1e-8);
        }
        // Identical SitePattern sites 0 and 1 MUST receive distinct per-site stationary distributions
        const double row_diff = (fres.aa_stationary_matrix.row(0) - fres.aa_stationary_matrix.row(1)).cwiseAbs().maxCoeff();
        CHECK(row_diff > 0.2);
    }

    // 5. Stage 5 CharacterizeEngine / WALRUS integration with preloaded_landscape
    {
        CharacterizeSettings cs;
        cs.quiet = true;
        cs.max_coev_pairs = 50;
        cs.preloaded_landscape = auto_sliced;
        CharacterizeEngine eng(cs);
        const CharacterizeResult cres = eng.run_from_alignment(core_aln, sub_tree);
        CHECK(cres.coevolution_pairs.size() == auto_sliced.active_edges.size());
        bool found_remapped_edge = false;
        for (const auto& cp : cres.coevolution_pairs) {
            if (cp.site_i == 5 && cp.site_j == 13) found_remapped_edge = true;
        }
        CHECK(found_remapped_edge);
        CHECK(cres.esm_baseline.beta_0 == doctest::Approx(1.0).epsilon(1e-12));
        CHECK(std::isfinite(cres.esm_baseline.esm_log_l));

        const nlohmann::json cj = nlohmann::json::parse(CharacterizeEngine::to_json(cres));
        CHECK(cj.contains("coevolution_pairs"));
        CHECK(cj.contains("esm_baseline"));
    }
}

TEST_CASE("HyphAeon-Gen Gate 9: Rung 4 Decomposition, W_cherry Invariance, EB-Dirichlet, Depth Gate & Epistatic ASR") {
    auto gcode = GeneticCode::universal();
    const ExpCMCodeStructure& cs = ExpCMCodeStructure::get(*gcode);

    const std::string tpk1_dir = data_root() + "/tpk1/";
    const Alignment tpk1_aln = Alignment::from_fasta(tpk1_dir + "tpk1_64mammals.fasta", gcode);
    const Tree tpk1_tree = Tree::from_newick_file(tpk1_dir + "tpk1_64mammals.nwk", true);
    const LandscapePriors tpk1_land = LandscapePriors::from_json_file(tpk1_dir + "tpk1_landscape.hyphy3.json");
    const EpistaticBundle tpk1_bundle = EpistaticBundle::prepare(tpk1_aln, tpk1_tree, &tpk1_land);

    // Gate 9.1: Rung 4 1-body decomposition, stratum ESS accounting, and 1-body-invariant W_cherry
    EpistaticConfig cfg_tpk1;
    cfg_tpk1.run_fel = true;
    cfg_tpk1.include_eb_baseline = true;
    cfg_tpk1.n_bridges = 32;
    cfg_tpk1.seed = 42ULL;
    const EpistaticAnalysisResult res_tpk1 = EpistaticLandscape::run(tpk1_bundle, tpk1_land, cfg_tpk1);
    const auto& hs = res_tpk1.ladder.hobolth_stone;
    REQUIRE(hs.status == "ok");
    CHECK(std::abs((hs.onebody_mf_rho_delta_nats + hs.pure_dynamic_epistasis_delta_nats) -
                   hs.r4_hobolth_stone_delta_total_nats) < 1e-12);
    CHECK(std::abs((hs.onebody_medoid_delta_nats + hs.pure_dynamic_over_medoid_delta_nats) -
                   hs.r4_hobolth_stone_delta_total_nats) < 1e-12);
    CHECK(hs.shallow.n_pairs + hs.medium.n_pairs + hs.deep.n_pairs == hs.n_pairs_contributing);

    {
        const auto cherry_pairs = EpistaticLandscape::select_stratified_tip_pairs(
            tpk1_bundle, static_cast<double>(res_tpk1.ladder.c_r3)
        );
        const auto cw_before = EpistaticLandscape::compute_cherry_chimera_work(tpk1_bundle, tpk1_land, cherry_pairs);
        LandscapePriors pert_land = tpk1_land;
        std::mt19937_64 rng(9911ULL);
        std::normal_distribution<double> ndist(0.0, 1.5);
        for (auto& e : pert_land.active_edges) {
            std::array<double, 20> u{}, v{};
            for (int a = 0; a < 20; ++a) {
                u[static_cast<size_t>(a)] = ndist(rng);
                v[static_cast<size_t>(a)] = ndist(rng);
            }
            for (int a = 0; a < 20; ++a) {
                for (int b = 0; b < 20; ++b) {
                    e.J_ij(a, b) += u[static_cast<size_t>(a)] + v[static_cast<size_t>(b)];
                }
            }
        }
        const auto cw_after = EpistaticLandscape::compute_cherry_chimera_work(tpk1_bundle, pert_land, cherry_pairs);
        CHECK(cw_before.n_sampled_events == cw_after.n_sampled_events);
        CHECK(cw_before.n_sister_events == cw_after.n_sister_events);
        if (cw_before.sampled_mean_W.has_value()) {
            REQUIRE(cw_after.sampled_mean_W.has_value());
            CHECK(std::abs(*cw_before.sampled_mean_W - *cw_after.sampled_mean_W) < 1e-13);
        }
        if (cw_before.sister_mean_W.has_value()) {
            REQUIRE(cw_after.sister_mean_W.has_value());
            CHECK(std::abs(*cw_before.sister_mean_W - *cw_after.sister_mean_W) < 1e-13);
        }
        REQUIRE(cw_before.per_edge_mean_W.size() == cw_after.per_edge_mean_W.size());
        for (size_t ei = 0; ei < cw_before.per_edge_mean_W.size(); ++ei) {
            CHECK(cw_before.per_edge_events[ei] == cw_after.per_edge_events[ei]);
            CHECK(cw_before.per_edge_mean_W[ei].has_value() == cw_after.per_edge_mean_W[ei].has_value());
            if (cw_before.per_edge_mean_W[ei].has_value()) {
                CHECK(std::abs(*cw_before.per_edge_mean_W[ei] - *cw_after.per_edge_mean_W[ei]) < 1e-13);
            }
        }
    }

    // Gate 9.2: EB-Dirichlet T_eff=0 limit, likelihood ordering (TPK1 & FOXP3), and depth pair gate
    {
        const HyphAeonMultiHitQMut qmut_tpk1 = EpistaticLandscape::build_qmut_from_landscape(
            tpk1_bundle, tpk1_land, cs, false
        );
        const std::vector<double> zero_teff(tpk1_bundle.L, 0.0);
        const auto w_eb0 = EpistaticLandscape::build_eb_dirichlet_w_site(
            tpk1_bundle, cs, qmut_tpk1, tpk1_land, &zero_teff
        );
        REQUIRE(static_cast<size_t>(w_eb0.rows()) == tpk1_bundle.L);
        const double beta0 = static_cast<double>(tpk1_land.calib.beta_0);
        double max_zero_teff_err = 0.0;
        for (Eigen::Index r = 0; r < static_cast<Eigen::Index>(tpk1_bundle.L); ++r) {
            Eigen::Matrix<double, 1, 20> eb_row = w_eb0.row(r);
            eb_row.array() -= eb_row.mean();
            Eigen::Matrix<double, 1, 20> esm_row = beta0 * tpk1_land.w_esm.row(r);
            esm_row.array() -= esm_row.mean();
            max_zero_teff_err = std::max(max_zero_teff_err, (eb_row - esm_row).cwiseAbs().maxCoeff());
        }
        CHECK(max_zero_teff_err < 1e-12);

        REQUIRE(res_tpk1.ladder.has_eb_dirichlet);
        REQUIRE(res_tpk1.ladder.has_fel);
        CHECK(res_tpk1.ladder.fel.total_ll < res_tpk1.ladder.ll_r2c);
        CHECK(res_tpk1.ladder.ll_r2c < res_tpk1.ladder.ll_r3);

        const std::string fox_dir = data_root() + "/foxp3/";
        const Alignment fox_aln = Alignment::from_fasta(fox_dir + "foxp3_64mammals.fasta", gcode);
        const Tree fox_tree = Tree::from_newick_file(fox_dir + "foxp3_64mammals.nwk", true);
        const LandscapePriors fox_land = LandscapePriors::from_json_file(fox_dir + "foxp3_landscape.hyphy3.json");
        const EpistaticBundle fox_bundle = EpistaticBundle::prepare(fox_aln, fox_tree, &fox_land);
        EpistaticConfig cfg_fox;
        cfg_fox.run_fel = false;
        cfg_fox.include_eb_baseline = true;
        cfg_fox.n_bridges = 0;
        const EpistaticAnalysisResult res_fox = EpistaticLandscape::run(fox_bundle, fox_land, cfg_fox);
        REQUIRE(res_fox.ladder.has_eb_dirichlet);
        CHECK(res_fox.ladder.ll_r2a < res_fox.ladder.ll_r2c);
        CHECK(res_fox.ladder.ll_r2c < res_fox.ladder.ll_r3);

        LandscapePriors gate_auto_norm = tpk1_land;
        CHECK(!gate_auto_norm.apply_depth_pair_gate("auto"));
        CHECK(!gate_auto_norm.depth_gate_pairs_active);
        REQUIRE(!gate_auto_norm.active_edges.empty());
        CHECK((gate_auto_norm.active_edges[0].J_ij - tpk1_land.active_edges[0].J_ij).cwiseAbs().maxCoeff() == 0.0);

        LandscapePriors gate_auto_shallow = tpk1_land;
        gate_auto_shallow.eta_evidence_gate.assign(gate_auto_shallow.num_sites, 0.10);
        CHECK(gate_auto_shallow.apply_depth_pair_gate("auto"));
        CHECK(gate_auto_shallow.depth_gate_pairs_active);
        CHECK((gate_auto_shallow.active_edges[0].J_ij - 0.01 * tpk1_land.active_edges[0].J_ij).cwiseAbs().maxCoeff() < 1e-12);
        CHECK(std::abs(gate_auto_shallow.active_edges[0].frobenius - 0.01 * tpk1_land.active_edges[0].frobenius) < 1e-12);

        LandscapePriors gate_zero = tpk1_land;
        gate_zero.eta_evidence_gate.assign(gate_zero.num_sites, 0.0);
        CHECK(gate_zero.apply_depth_pair_gate("on"));
        CHECK(gate_zero.depth_gate_pairs_active);
        CHECK(gate_zero.active_edges[0].J_ij.cwiseAbs().maxCoeff() < 1e-12);
        for (size_t s = 0; s < gate_zero.num_sites; ++s) {
            CHECK(std::abs(gate_zero.rho_i[s] - 1.0) < 1e-12);
        }
        CHECK((gate_zero.w_r4_unary - gate_zero.w_r3).cwiseAbs().maxCoeff() < 1e-12);
    }

    // Gate 9.3: Epistatic ASR normalization, zero-coupling exactness, and 2-site branch order
    {
        const EpistaticASRResult asr = EpistaticLandscape::run_epistatic_asr(
            tpk1_bundle, tpk1_land, res_tpk1.ladder.c_r3, 8, 32, false, 42ULL
        );
        CHECK(asr.nodes.size() == 63);
        CHECK(asr.max_r3_codon_norm_err < 1e-12);
        for (const auto& nd : asr.nodes) {
            REQUIRE(nd.p_r3_aa.size() == tpk1_bundle.L);
            REQUIRE(nd.p_r4_aa.size() == tpk1_bundle.L);
            for (size_t s = 0; s < tpk1_bundle.L; ++s) {
                double s3 = std::accumulate(nd.p_r3_aa[s].begin(), nd.p_r3_aa[s].end(), 0.0);
                double s4 = std::accumulate(nd.p_r4_aa[s].begin(), nd.p_r4_aa[s].end(), 0.0);
                CHECK(std::abs(s3 - 1.0) < 1e-12);
                CHECK(std::abs(s4 - 1.0) < 1e-12);
            }
        }
        const std::string asr_fa = asr.to_fasta();
        CHECK(!asr_fa.empty());
        const nlohmann::json asr_j = asr.to_json(tpk1_bundle);
        CHECK(asr_j.at("schema") == "hyphy3_hyphaeon_asr_v1");
        CHECK(asr_j.at("nodes").size() == 63);

        LandscapePriors zero_land = tpk1_land;
        for (auto& e : zero_land.active_edges) {
            e.J_ij.setZero();
            e.frobenius = 0.0;
            std::fill(e.alpha_sym.begin(), e.alpha_sym.end(), 0.0);
        }
        std::fill(zero_land.rho_i.begin(), zero_land.rho_i.end(), 1.0);
        zero_land.w_r4_unary = zero_land.w_r3;
        const EpistaticASRResult asr_zero = EpistaticLandscape::run_epistatic_asr(
            tpk1_bundle, zero_land, res_tpk1.ladder.c_r3, 8, 0, false, 42ULL
        );
        CHECK(asr_zero.n_total_icm_codon_diffs == 0);
        CHECK(asr_zero.clash_sites.empty());

        // 2-site synthetic branch ordering: GCT(A) -> GTT(V)
        const int c_gct = sense_index_for_codon(cs, "GCT");
        const int c_gtt = sense_index_for_codon(cs, "GTT");
        REQUIRE(c_gct >= 0);
        REQUIRE(c_gtt >= 0);
        const int aa_A = Preferences::aa_to_index('A');
        const int aa_V = Preferences::aa_to_index('V');
        REQUIRE(aa_A >= 0);
        REQUIRE(aa_V >= 0);

        LandscapePriors syn_land;
        syn_land.num_sites = 2;
        syn_land.m_max = 15.0;
        syn_land.calib.kappa_0 = 1.0;
        syn_land.calib.delta_2h = 0.0;
        syn_land.calib.delta_3h = 0.0;
        syn_land.orig_codon_pos_1based = {1, 2};
        syn_land.alpha_r3 = {1.0, 1.0};
        syn_land.omega_r3 = {1.0, 1.0};
        syn_land.rho_i = {1.0, 1.0};
        syn_land.w_r3 = Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(2, 20);
        syn_land.w_r4_unary = syn_land.w_r3;
        syn_land.w_eff_medoid = syn_land.w_r3;
        syn_land.pi_pos_tcag = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);

        LandscapeEdge edge;
        edge.i = 0;
        edge.j = 1;
        edge.codon_i_1based = 1;
        edge.codon_j_1based = 2;
        edge.J_ij = Eigen::Matrix<Scalar, 20, 20>::Zero();
        edge.J_ij(aa_V, aa_A) = 2.5;
        edge.J_ij(aa_A, aa_V) = -6.5;
        edge.frobenius = edge.J_ij.norm();
        syn_land.active_edges.push_back(edge);
        syn_land.num_active_undir_edges = 1;

        const Eigen::Matrix<Scalar, 3, 4> pi_pos_acgt = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
        const std::vector<Scalar> pi_cf(static_cast<size_t>(cs.N), Scalar(1.0) / static_cast<Scalar>(cs.N));
        const HyphAeonMultiHitQMut syn_qmut = build_hyphaeon_multihit_qmut(
            cs, pi_pos_acgt, pi_cf, 1.0, 0.0, 0.0
        );
        const EpistaticAdjacency syn_adj = build_epistatic_adjacency(syn_land);
        const std::vector<int8_t> c_start = {static_cast<int8_t>(c_gct), static_cast<int8_t>(c_gct)};
        const std::vector<int8_t> c_end = {static_cast<int8_t>(c_gtt), static_cast<int8_t>(c_gtt)};

        const BranchMutationOrderRow ord = EpistaticLandscape::eval_branch_mutation_order(
            cs, syn_qmut, syn_land, syn_adj, c_start, c_end,
            0.25, 0, 1, 256, 2027ULL, 0, 1, "u", "v"
        );
        CHECK(ord.prob_i_before_j_r3_proposal >= 0.40);
        CHECK(ord.prob_i_before_j_r3_proposal <= 0.60);
        CHECK(ord.prob_i_before_j_r4 > 0.88);
        CHECK(std::abs((ord.prob_i_before_j_r4 + ord.prob_j_before_i_r4 + ord.prob_tie_r4) - 1.0) < 1e-12);
    }
}
