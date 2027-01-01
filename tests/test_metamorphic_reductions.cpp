#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/alignment.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/analyses/absrel.hpp"
#include "hyphy/analyses/busted.hpp"
#include "hyphy/analyses/dual_frame.hpp"
#include "hyphy/analyses/esm_selection.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/meme.hpp"
#include "hyphy/analyses/prime.hpp"
#include "hyphy/analyses/relax.hpp"

#include <cmath>
#include <string>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

namespace {

Alignment make_compact_aln() {
    Alignment aln;
    aln.add_sequence("T1", "ATGGCTGTTTACAAACTGGGTGATGAACGTAGCACCCAGGTTACCTGGTATCAT");
    aln.add_sequence("T2", "ATGGCCGTCTATAAATTAGGCGATGAAAGAAGTACACAAGTCACCTGGTACCAC");
    aln.add_sequence("T3", "ATGGCGGTATTCAAACTAGGTGACGAACGTTCTACCCAAGTTACATGGTATCAT");
    aln.add_sequence("T4", "ATGGCGATCTTCAAACTGGGGGATGAGAGGTCCACTCAGGTGACGTGGTACCAT");
    aln.add_sequence("T5", "ATGAAAGTCGAAAAACTGGGTGACGAACGTTCTACACAGGTCACATGGTATCAT");
    aln.add_sequence("T6", "ATGAAGGTTGAGAAATTAGGCGATGAAAGAAGTACCCAAGTTACCTGGTACCAC");
    aln.finalize(GeneticCode::universal());
    return aln;
}

Alignment permute_aln_reverse(const Alignment& src) {
    Alignment out;
    for (auto it = src.sequences.rbegin(); it != src.sequences.rend(); ++it) {
        out.add_sequence(it->name, it->raw_seq);
    }
    out.finalize(src.code);
    return out;
}

} // namespace

TEST_CASE("Metamorphic: ExpCM at beta=0 and ESM baseline with uniform priors / beta=0 collapse to MG94") {
    Alignment aln = make_compact_aln();
    Tree tree = Tree::from_newick("(((T1:0.08,T2:0.09):0.05,(T3:0.07,T4:0.10):0.04):0.06,(T5:0.11,T6:0.08):0.05);", false);
    auto gcode = GeneticCode::universal();
    Preferences unif = Preferences::uniform(aln.num_codons);

    // 1. Exact ExpCM(beta=0) == MG94 log-likelihood parity
    GTRParameters gtr;
    gtr.theta_AC = 0.8; gtr.theta_AT = 0.5; gtr.theta_CG = 0.7; gtr.theta_CT = 1.6; gtr.theta_GT = 0.6;
    MG94Parameters mg_p;
    mg_p.alpha = 1.0; mg_p.beta = 0.45;
    mg_p.theta_AC = gtr.theta_AC; mg_p.theta_AT = gtr.theta_AT;
    mg_p.theta_CG = gtr.theta_CG; mg_p.theta_CT = gtr.theta_CT;
    mg_p.theta_GT = gtr.theta_GT;
    MG94Matrix mg_m;
    mg_m.update(mg_p, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, *gcode);
    Scalar conv = 3.0 / mg_m.scale_factor;
    Tree raw_tree = tree;
    for (auto& nd : raw_tree.nodes) {
        if (nd.id != raw_tree.root_id) nd.branch_length *= conv;
    }
    Scalar ll_mg = LikelihoodEngine::compute_mg94_log_likelihood(raw_tree, aln, mg_m);
    ExpCMParameters ep = ExpCMParameters::from_mg94(gtr, aln.pos_nuc_frequencies, 0.0, 0.45, 0.0, 1.0);
    Scalar ll_expcm = LikelihoodEngine::compute_expcm_log_likelihood(raw_tree, aln, *gcode, unif, ep, 1.0, false);
    CHECK(std::abs(ll_expcm - ll_mg) < 1e-8);

    // 2. ESMSelectionAnalyzer with uniform priors collapses beta_0 to 0 and delta_log_l to 0
    ESMSelectionSettings es;
    es.refine_branch_lengths = false;
    ESMSelectionAnalyzer esm_unif(tree, aln, unif, es);
    const auto& bf_u = esm_unif.fit_baseline();
    CHECK(std::abs(bf_u.esm_log_l - bf_u.mg94_log_l) < 1e-6);
    CHECK(std::abs(bf_u.beta_0) < 1e-9);

    // 3. ESMSelectionAnalyzer with --fix-beta 0 on peaked priors matches MG94
    Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> H(static_cast<Eigen::Index>(aln.num_codons), 20);
    H.setZero();
    for (size_t s = 0; s < aln.num_codons; ++s) H(static_cast<Eigen::Index>(s), static_cast<Eigen::Index>(s % 20)) = 2.0;
    Preferences peaked = Preferences::from_log_potentials(H);
    ESMSelectionSettings es_fix0;
    es_fix0.refine_branch_lengths = false;
    es_fix0.beta_fixed = 0.0;
    ESMSelectionAnalyzer esm_b0(tree, aln, peaked, es_fix0);
    const auto& bf_0 = esm_b0.fit_baseline();
    CHECK(std::abs(bf_0.esm_log_l - bf_0.mg94_log_l) < 1e-6);
    CHECK(bf_0.beta_0 == 0.0);
}

TEST_CASE("Metamorphic: PRIME lambda=0 matches MG94/FEL with consistent codon units") {
    Alignment aln = make_compact_aln();
    Tree tree = Tree::from_newick("(((T1:0.08,T2:0.09):0.05,(T3:0.07,T4:0.10):0.04):0.06,(T5:0.11,T6:0.08):0.05);", false);
    PRIMESettings ps;
    ps.property_set = "5PROP";
    ps.shrinkage_lambda = 0.0;
    ps.fit_global = true;
    auto prime = PRIMEAnalyzer::create_and_fit(tree, aln, ps);

    // G-PRIME likelihood at fitted global lambdas must be >= MG94 log-L at base_params on scaled tree
    MG94Matrix mg_m;
    mg_m.update(prime.base_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, *aln.code);
    Scalar g_conv = 3.0 / mg_m.scale_factor;
    Tree scaled_tree = prime.tree;
    for (auto& nd : scaled_tree.nodes) {
        if (nd.id != scaled_tree.root_id) nd.branch_length *= g_conv;
    }
    Scalar ll_mg = LikelihoodEngine::compute_mg94_log_likelihood(scaled_tree, aln, mg_m);
    CHECK(prime.global_fit.log_likelihood >= ll_mg - 1e-6);

    // S-PRIME log_l_alt must always dominate nested FEL log_l_alt (log_l_null >= log_l_fel)
    auto pres = prime.run(nullptr, false, false);
    FELSettings fs;
    fs.srv = true;
    fs.full_model = ps.full_model;
    FELAnalyzer fel(prime.tree, aln, prime.base_params, fs);
    auto fres = fel.run(false, false);
    REQUIRE(pres.site_results.size() == fres.size());
    for (size_t c = 0; c < fres.size(); ++c) {
        CHECK(pres.site_results[c].log_l_alt >= fres[c].log_l_alt - 1e-5);
        CHECK(pres.site_results[c].omnibus_lrt >= 0.0);
        // On variable sites with fel.beta > 1e-4, alpha stays in FEL codon units (not 3x inflated)
        if (fres[c].beta > 1e-4 && pres.site_results[c].omnibus_lrt < 1e-4) {
            CHECK(std::abs(pres.site_results[c].alpha - fres[c].alpha) <= std::max<Scalar>(0.5, 0.5 * fres[c].alpha));
        }
    }
}

TEST_CASE("Metamorphic: MEME nests FEL and RELAX alt >= null") {
    Alignment aln = make_compact_aln();
    Tree tree = Tree::from_newick("(((T1:0.08,T2:0.09){Test}:0.05,(T3:0.07,T4:0.10):0.04):0.06,(T5:0.11,T6:0.08):0.05);", false);

    // MEME >= FEL
    auto meme = MEMEAnalyzer::create_and_fit(tree, aln, 0.10, nullptr, false);
    auto mres = meme.run(false, false);
    for (const auto& r : mres) {
        CHECK(r.log_l_meme >= r.log_l_fel - 1e-5);
        if (r.beta_plus <= r.alpha || r.lrt <= 1e-9) {
            const Scalar expected_p = (r.alpha == 0.0 && r.beta1 == 0.0 && r.beta_plus == 0.0) ? Scalar(1.0) : Scalar(2.0 / 3.0);
            CHECK(r.p_value == doctest::Approx(expected_p).epsilon(1e-12));
        }
    }

    // RELAX alt >= null
    RELAXSettings rs;
    rs.refine_branch_lengths = false;
    auto relax = RELAXAnalyzer::create(tree, aln, rs);
    auto rres = relax.run(nullptr, false, false);
    CHECK(rres.alternative_fit.log_likelihood >= rres.null_fit.log_likelihood - 1e-6);
    CHECK(rres.p_value >= 0.0);
    CHECK(rres.p_value <= 1.0);
}

TEST_CASE("Metamorphic: Taxon permutation and unrooted rerooting invariance") {
    Alignment aln = make_compact_aln();
    Alignment aln_perm = permute_aln_reverse(aln);

    Tree t1 = Tree::from_newick("(((T1:0.08,T2:0.09):0.05,(T3:0.07,T4:0.10):0.04):0.06,T5:0.11,T6:0.08);", false);
    // Rerooted unrooted version of the exact same split topology
    Tree t2 = Tree::from_newick("(T1:0.08,T2:0.09,((T3:0.07,T4:0.10):0.04,(T5:0.11,T6:0.08):0.06):0.05);", false);

    MG94Parameters mp;
    mp.alpha = 1.0; mp.beta = 0.5;
    mp.theta_AC = 0.8; mp.theta_AT = 0.5; mp.theta_CG = 0.7; mp.theta_CT = 1.5; mp.theta_GT = 0.6;
    MG94Matrix mg_m;
    mg_m.update(mp, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, *aln.code);
    Scalar ll_t1 = LikelihoodEngine::compute_mg94_log_likelihood(t1, aln, mg_m);
    Scalar ll_perm = LikelihoodEngine::compute_mg94_log_likelihood(t1, aln_perm, mg_m);
    Scalar ll_t2 = LikelihoodEngine::compute_mg94_log_likelihood(t2, aln, mg_m);
    CHECK(std::abs(ll_t1 - ll_perm) < 1e-6);
    CHECK(std::abs(ll_t1 - ll_t2) < 1e-6);

    // DualFrame constant-context M0/M1/M2/M3 rerooting invariance (Pulley Principle across all 5 frames)
    std::vector<std::pair<std::string, std::string>> raw_seqs = {
        {"T1", "ATGGTTGCTGAAGGTCAGACC"},
        {"T2", "ATGGTCGCTGAGGGTCAAACC"},
        {"T3", "ATGGTAGCTGATGGTAAGACC"},
        {"T4", "ATGATCGCTGACGGTAAAACC"},
        {"T5", "ATGGTCGCTGAAGGTCAGACC"},
        {"T6", "ATGGTTGCTGAGGGTCAAACC"},
    };
    auto c64 = Codon64Alignment::from_raw_sequences(raw_seqs, t1.to_newick(true));
    DualFrameSettings ds;
    ds.quiet = true;
    ds.include_antisense = true;
    GTRParameters df_gtr;
    df_gtr.theta_AC = 0.8; df_gtr.theta_AT = 0.5; df_gtr.theta_CG = 0.7; df_gtr.theta_CT = 1.5; df_gtr.theta_GT = 0.6;
    ds.prefit_gtr = df_gtr;
    ds.prefit_global_omega = 0.35;
    auto df1 = DualFrameAnalyzer::run(c64, t1, ds, {{1, 1, "c1"}, {3, 3, "c3"}, {5, 5, "c5"}});
    auto df2 = DualFrameAnalyzer::run(c64, t2, ds, {{1, 1, "c1"}, {3, 3, "c3"}, {5, 5, "c5"}});
    REQUIRE(df1.windows.size() == 3);
    REQUIRE(df2.windows.size() == 3);
    for (size_t w = 0; w < 3; ++w) {
        CHECK(std::abs(df1.windows[w].ll_f0 - df2.windows[w].ll_f0) < 1e-6);
        CHECK(std::abs(df1.windows[w].ll_rna - df2.windows[w].ll_rna) < 1e-6);
        REQUIRE(df1.windows[w].frame_fits.size() == 5);
        REQUIRE(df2.windows[w].frame_fits.size() == 5);
        for (size_t f = 0; f < 5; ++f) {
            CHECK(df1.windows[w].frame_fits[f].db_max_error < 1e-10);
            CHECK(std::abs(df1.windows[w].frame_fits[f].ll_stopfree - df2.windows[w].frame_fits[f].ll_stopfree) < 1e-6);
            CHECK(std::abs(df1.windows[w].frame_fits[f].ll_dual - df2.windows[w].frame_fits[f].ll_dual) < 1e-6);
        }
    }
}
