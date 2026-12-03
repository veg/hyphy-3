#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/toggle.hpp"
#include "hyphy/analyses/characterize.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

namespace {

std::string make_24taxon_newick() {
    return "(((((T1:0.08,T2:0.09):0.07,(T3:0.10,T4:0.08):0.08):0.09,"
           "((T5:0.09,T6:0.11):0.07,(T7:0.08,T8:0.09):0.08):0.09):0.11,"
           "((T9:0.10,T10:0.09):0.08,(T11:0.11,T12:0.08):0.09):0.10):0.12,"
           "((((T13:0.09,T14:0.10):0.08,(T15:0.08,T16:0.11):0.07):0.09,"
           "(T17:0.12,(T18:0.11,(T19:0.10,T20:0.09):0.08):0.08):0.08):0.10,"
           "((T21:0.10,T22:0.09):0.09,(T23:0.11,T24:0.08):0.09):0.11):0.12);";
}

std::string make_16taxon_newick() {
    return "((((A1:0.10,A2:0.11):0.09,(A3:0.12,A4:0.10):0.08):0.12,"
           "((A5:0.11,A6:0.09):0.10,(A7:0.10,A8:0.12):0.09):0.11):0.14,"
           "(((B1:0.11,B2:0.10):0.09,(B3:0.10,B4:0.11):0.08):0.12,"
           "((B5:0.09,B6:0.12):0.10,(B7:0.11,B8:0.10):0.09):0.11):0.14);";
}

std::string make_40taxon_newick() {
    return "(((((L1:0.09,L2:0.10):0.08,(L3:0.11,L4:0.09):0.09):0.09,"
           "((L5:0.10,L6:0.09):0.08,(L7:0.09,L8:0.11):0.08):0.09):0.10,"
           "((((L9:0.10,L10:0.09):0.08,(L11:0.09,L12:0.11):0.08):0.09,"
           "((L13:0.09,L14:0.10):0.08,(L15:0.11,L16:0.09):0.09):0.09):0.10,"
           "((L17:0.10,L18:0.09):0.09,(L19:0.11,L20:0.10):0.09):0.10):0.10):0.12,"
           "((((L21:0.10,L22:0.09):0.08,(L23:0.09,L24:0.11):0.09):0.09,"
           "((L25:0.11,L26:0.09):0.08,(L27:0.09,L28:0.10):0.09):0.09):0.10,"
           "(((L29:0.10,L30:0.11):0.08,(L31:0.09,L32:0.10):0.09):0.10,"
           "(L33:0.12,(L34:0.11,(L35:0.10,(L36:0.11,(L37:0.10,(L38:0.09,(L39:0.10,L40:0.09):0.08):0.08):0.08):0.08):0.08):0.09):0.10):0.10):0.12);";
}

struct SimSiteSpec {
    Scalar alpha = 1.0;
    Scalar beta_in = 1.0;
    Scalar beta_out = 1.0;
    uint32_t mask = 0;       // active AA bitmask (0 => full MG94)
    uint32_t root_mask = 0;  // constrain root sample to these AAs if non-zero
    size_t count = 1;
};

int sample_cdf(const Vector& probs, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double u = u01(rng);
    double acc = 0.0;
    const int S = static_cast<int>(probs.size());
    for (int i = 0; i < S - 1; ++i) {
        acc += std::max<double>(0.0, probs(i));
        if (u <= acc) return i;
    }
    return S - 1;
}

int sample_row_cdf(const Matrix& P, int row, std::mt19937_64& rng) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double u = u01(rng);
    double acc = 0.0;
    const int S = static_cast<int>(P.cols());
    for (int j = 0; j < S - 1; ++j) {
        acc += std::max<double>(0.0, P(row, j));
        if (u <= acc) return j;
    }
    return S - 1;
}

Alignment simulate_codon_alignment(
    const Tree& tree,
    const MG94Parameters& base_params,
    const std::vector<SimSiteSpec>& specs,
    uint64_t seed
) {
    auto gcode = GeneticCode::universal();
    const int S = gcode->num_sense_codons;

    // Balanced, realistic empirical positional base frequencies (avoid degenerate 0s)
    Eigen::Matrix<Scalar, 3, 4> pos_nuc;
    pos_nuc << 0.27, 0.23, 0.26, 0.24,
               0.26, 0.24, 0.22, 0.28,
               0.25, 0.25, 0.25, 0.25;

    // F3x4 sense codon stationary frequencies
    Vector codon_pi = Vector::Zero(S);
    for (int i = 0; i < S; ++i) {
        const std::string& cod = gcode->sense_codons[i];
        int8_t n0 = char_to_nuc(cod[0]);
        int8_t n1 = char_to_nuc(cod[1]);
        int8_t n2 = char_to_nuc(cod[2]);
        codon_pi(i) = pos_nuc(0, n0) * pos_nuc(1, n1) * pos_nuc(2, n2);
    }
    codon_pi /= codon_pi.sum();

    MG94Matrix base_mg;
    MG94Parameters p_unit = base_params;
    p_unit.alpha = 1.0;
    p_unit.beta = base_params.beta;
    p_unit.active_aa_mask = 0;
    p_unit.multihit_in_only = false;
    base_mg.update(p_unit, pos_nuc, codon_pi, *gcode);
    const Scalar conv = (base_mg.scale_factor > 1e-12) ? (3.0 / base_mg.scale_factor) : 1.0;

    std::vector<int32_t> pre_order;
    pre_order.reserve(tree.num_nodes());
    std::vector<int32_t> stack = {tree.root_id};
    while (!stack.empty()) {
        int32_t nid = stack.back();
        stack.pop_back();
        pre_order.push_back(nid);
        for (int i = static_cast<int>(tree.nodes[nid].children.size()) - 1; i >= 0; --i) {
            stack.push_back(tree.nodes[nid].children[i]);
        }
    }

    std::vector<std::pair<int32_t, std::string>> leaves;
    for (const auto& nd : tree.nodes) {
        if (nd.is_leaf) leaves.push_back({nd.id, nd.name});
    }
    std::sort(leaves.begin(), leaves.end(), [](const auto& a, const auto& b) { return a.second < b.second; });

    std::vector<std::string> seq_strs(leaves.size());
    size_t total_codons = 0;
    for (const auto& sp : specs) total_codons += sp.count;
    for (auto& s : seq_strs) s.reserve(total_codons * 3);

    std::mt19937_64 rng(seed);
    std::vector<int> node_state(tree.num_nodes(), 0);
    std::vector<Matrix> P_br(tree.num_nodes(), Matrix::Identity(S, S));

    for (const auto& sp : specs) {
        MG94Parameters p_site = base_params;
        const Scalar a_s = std::max<Scalar>(1e-9, sp.alpha);
        const Scalar bin_s = std::max<Scalar>(0.0, sp.beta_in);
        const Scalar bout_s = std::max<Scalar>(0.0, sp.beta_out);
        const Scalar sc = std::max<Scalar>(1e-9, a_s + bin_s + bout_s);
        p_site.alpha = a_s / sc;
        p_site.beta = bout_s / sc;
        p_site.beta_in = bin_s / sc;
        p_site.active_aa_mask = sp.mask;
        p_site.multihit_in_only = false;

        MG94Matrix mg;
        mg.update(p_site, pos_nuc, codon_pi, *gcode);

        for (const auto& nd : tree.nodes) {
            if (nd.id != tree.root_id) {
                mg.transition_matrix_into(sc * conv * nd.branch_length, P_br[nd.id]);
            }
        }

        Vector root_probs = mg.pi;
        if (sp.root_mask != 0) {
            for (int c = 0; c < S; ++c) {
                int ai = canonical_aa_bit_index(gcode->sense_codon_aa[c]);
                if (ai < 0 || !((sp.root_mask >> static_cast<uint32_t>(ai)) & 1u)) {
                    root_probs(c) = 0.0;
                }
            }
            Scalar rs = root_probs.sum();
            if (rs > 0.0) root_probs /= rs;
            else root_probs = mg.pi;
        }

        for (size_t rep = 0; rep < sp.count; ++rep) {
            for (int32_t nid : pre_order) {
                if (nid == tree.root_id) {
                    node_state[nid] = sample_cdf(root_probs, rng);
                } else {
                    int p_st = node_state[tree.nodes[nid].parent_id];
                    node_state[nid] = sample_row_cdf(P_br[nid], p_st, rng);
                }
            }
            for (size_t li = 0; li < leaves.size(); ++li) {
                seq_strs[li] += gcode->sense_codons[node_state[leaves[li].first]];
            }
        }
    }

    Alignment aln;
    for (size_t li = 0; li < leaves.size(); ++li) {
        aln.add_sequence(leaves[li].second, seq_strs[li]);
    }
    aln.finalize(gcode);
    return aln;
}

constexpr uint32_t aa_mask_2(char a, char b) {
    return (1u << static_cast<uint32_t>(canonical_aa_bit_index(a))) |
           (1u << static_cast<uint32_t>(canonical_aa_bit_index(b)));
}

} // namespace

TEST_CASE("TOGGLE-BS 1 & 3: MG94/FEL Log-Likelihood Equivalence and Nesting Monotonicity on CD2.nex") {
    auto aln = Alignment::load(HYPHY3_SOURCE_DIR "/tests/data/CD2.nex");
    auto tree = Tree::from_newick(aln.embedded_tree_newick);

    GTRFitter gtr(tree, aln);
    auto gtr_res = gtr.fit();
    MG94Parameters base_p;
    base_p.theta_AC = gtr_res.params.theta_AC;
    base_p.theta_AT = gtr_res.params.theta_AT;
    base_p.theta_CG = gtr_res.params.theta_CG;
    base_p.theta_CT = gtr_res.params.theta_CT;
    base_p.theta_GT = gtr_res.params.theta_GT;

    MG94Fitter mgf(gtr_res.tree, aln);
    auto mg_res = mgf.fit_full_model(1.0, base_p);
    base_p = mg_res.params;

    FELAnalyzer fel(mg_res.tree, aln, base_p);
    auto fel_results = fel.run(false, false);

    ToggleSettings ts;
    ts.max_alleles = 2;
    ts.srv = true;
    ts.multihit_in = false;
    ToggleAnalyzer tog(mg_res.tree, aln, base_p, ts);
    tog.run(false);

    REQUIRE(tog.site_results.size() == fel_results.size());
    Scalar max_ll_diff = 0.0;
    size_t aa_variable = 0;
    for (size_t i = 0; i < tog.site_results.size(); ++i) {
        const auto& tr = tog.site_results[i];
        const auto& fr = fel_results[i];
        CHECK(tr.log_l_toggle >= std::max(tr.log_l_null_neut, tr.log_l_mg94) - 1e-7);
        CHECK(tr.lrt_super >= 0.0);
        CHECK(tr.lrt_closed >= 0.0);
        if (!tr.invariable) {
            aa_variable++;
            Scalar diff = std::abs(tr.log_l_mg94 - fr.log_l_alt);
            max_ll_diff = std::max(max_ll_diff, diff);
            CHECK(diff < 1e-8);
        }
    }
    REQUIRE(aa_variable > 50);
    std::cout << "[TOGGLE Test 1] CD2.nex AA-variable sites=" << aa_variable
              << " max |logL_MG94(TOGGLE) - logL_alt(FEL)| = " << max_ll_diff << "\n";
}

TEST_CASE("TOGGLE-BS 2: Time-Reversibility and Mixture Degeneracy Identity (multihit_in false & true)") {
    auto gcode = GeneticCode::universal();
    const int S = gcode->num_sense_codons;

    Eigen::Matrix<Scalar, 3, 4> pos_nuc;
    pos_nuc << 0.29, 0.21, 0.24, 0.26,
               0.25, 0.22, 0.26, 0.27,
               0.19, 0.31, 0.29, 0.21;
    Vector pi_f3x4 = Vector::Zero(S);
    for (int i = 0; i < S; ++i) {
        const std::string& cod = gcode->sense_codons[i];
        pi_f3x4(i) = pos_nuc(0, char_to_nuc(cod[0])) *
                     pos_nuc(1, char_to_nuc(cod[1])) *
                     pos_nuc(2, char_to_nuc(cod[2]));
    }
    pi_f3x4 /= pi_f3x4.sum();

    uint32_t m2 = aa_mask_2('L', 'M');
    uint32_t m3 = aa_mask_2('S', 'R') | (1u << static_cast<uint32_t>(canonical_aa_bit_index('T')));

    MG94Matrix q_mg;
    MG94Parameters p_mg;
    p_mg.theta_AC = 0.7; p_mg.theta_AT = 0.4; p_mg.theta_CG = 0.5; p_mg.theta_CT = 2.3; p_mg.theta_GT = 0.6;
    p_mg.alpha = 1.25; p_mg.beta = 0.80; p_mg.beta_in = 0.80; p_mg.active_aa_mask = 0; p_mg.multihit_in_only = false;
    q_mg.update(p_mg, pos_nuc, pi_f3x4, *gcode);

    for (uint32_t mask : {m2, m3}) {
        for (bool mh : {false, true}) {
            // Equal-rate subspace reduction identity: beta_in == beta_out => Q_sub == Q_MG94 to <1e-12
            MG94Parameters p_eq = p_mg;
            p_eq.active_aa_mask = mask;
            p_eq.multihit_in_only = mh;
            MG94Matrix q_eq;
            q_eq.update(p_eq, pos_nuc, pi_f3x4, *gcode);
            Scalar q_diff = (q_eq.Q - q_mg.Q).cwiseAbs().maxCoeff();
            CHECK(q_diff < 1e-12);

            // Asymmetric rates detailed balance: pi_i * Q_ij == pi_j * Q_ji and row sums == 0
            MG94Parameters p_asym = p_eq;
            p_asym.beta_in = 9.5;
            p_asym.beta = 0.04;
            MG94Matrix q_asym;
            q_asym.update(p_asym, pos_nuc, pi_f3x4, *gcode);

            Scalar max_db_err = 0.0;
            Scalar max_row_sum = 0.0;
            for (int i = 0; i < S; ++i) {
                max_row_sum = std::max(max_row_sum, std::abs(q_asym.Q.row(i).sum()));
                for (int j = i + 1; j < S; ++j) {
                    Scalar flux_ij = q_asym.pi(i) * q_asym.Q(i, j);
                    Scalar flux_ji = q_asym.pi(j) * q_asym.Q(j, i);
                    max_db_err = std::max(max_db_err, std::abs(flux_ij - flux_ji));
                }
            }
            CHECK(max_row_sum < 1e-12);
            CHECK(max_db_err < 1e-12);
        }
    }
    std::cout << "[TOGGLE Test 2] Detailed balance & Q_sub(a,b,b)==Q_MG94(a,b) verified (<1e-12) for K=2,3 and multihit_in.\n";
}

TEST_CASE("TOGGLE-BS 4: Post-Selection Option C1 Calibration Check Across 4 Null Regimes (FPR <= 0.06)") {
    Tree tree = Tree::from_newick(make_24taxon_newick());
    MG94Parameters base_p;
    base_p.theta_AC = 0.55;
    base_p.theta_AT = 0.35;
    base_p.theta_CG = 0.45;
    base_p.theta_CT = 2.10;
    base_p.theta_GT = 0.50;
    base_p.alpha = 1.0;
    base_p.beta = 0.6;

    struct NullCase {
        std::string label;
        std::vector<SimSiteSpec> specs;
        size_t eval_start;
        size_t eval_end;
        uint64_t seed;
        bool check_p_super_le_06;
        bool check_p_closed_le_06;
    };

    const uint32_t vi_mask = aa_mask_2('V', 'I');
    std::vector<NullCase> cases = {
        {"Strict Neutral MG94 (w=1.0)",      {{1.0, 1.0, 1.0, 0, 0, 500}},                                        0,   500, 20260401ULL, true,  true},
        {"Mid-Purifying MG94 (w=0.5)",       {{1.0, 0.5, 0.5, 0, 0, 500}},                                        0,   500, 20260402ULL, true,  true},
        {"Purifying MG94 (w=0.2)",           {{1.0, 0.2, 0.2, 0, 0, 500}},                                        0,   500, 20260403ULL, true,  true},
        {"Constrained Neutral V<->I (1,0)",  {{1.0, 0.3, 0.3, 0, 0, 300}, {1.0, 1.0, 0.0, vi_mask, vi_mask, 500}}, 300, 800, 20260404ULL, true,  false}
    };

    for (const auto& nc : cases) {
        Alignment aln = simulate_codon_alignment(tree, base_p, nc.specs, nc.seed);

        ToggleSettings ts;
        ts.max_alleles = 2;
        ts.srv = true;
        ts.multihit_in = false;
        ts.p_value_threshold = 0.05;
        ToggleAnalyzer tog(tree, aln, base_p, ts);
        tog.run(false);

        size_t n_eval = nc.eval_end - nc.eval_start;
        size_t rej_super = 0, rej_closed = 0, rej_joint = 0, called_bal = 0;
        for (size_t i = nc.eval_start; i < nc.eval_end; ++i) {
            const auto& r = tog.site_results[i];
            CHECK(r.log_l_toggle >= std::max(r.log_l_null_neut, r.log_l_mg94) - 1e-7);
            if (r.p_super < 0.05 && r.omega_in > 1.0) rej_super++;
            if (r.p_closed < 0.05 && r.omega_out < 1.0 && r.beta_in > r.beta_out) rej_closed++;
            if (r.p_joint < 0.05) rej_joint++;
            if (r.classification == "oligo_balancing") called_bal++;
        }

        double fpr_super = static_cast<double>(rej_super) / static_cast<double>(n_eval);
        double fpr_closed = static_cast<double>(rej_closed) / static_cast<double>(n_eval);
        double fpr_joint = static_cast<double>(rej_joint) / static_cast<double>(n_eval);
        double fpr_bal = static_cast<double>(called_bal) / static_cast<double>(n_eval);

        std::cout << "[TOGGLE Calibration] " << nc.label
                  << " | FPR p_super<0.05=" << fpr_super
                  << ", p_closed<0.05=" << fpr_closed
                  << ", p_joint<0.05=" << fpr_joint
                  << ", oligo_balancing=" << fpr_bal << "\n";

        if (nc.check_p_super_le_06) CHECK(fpr_super <= 0.06);
        if (nc.check_p_closed_le_06) CHECK(fpr_closed <= 0.06);
        CHECK(fpr_joint <= 0.06);
        CHECK(fpr_bal <= 0.06);
    }
}

TEST_CASE("TOGGLE-BS 5: Parametric Power on Closed-Alphabet LTBS vs Standard FEL Dilution") {
    MG94Parameters base_p;
    base_p.theta_AC = 0.55;
    base_p.theta_AT = 0.35;
    base_p.theta_CG = 0.45;
    base_p.theta_CT = 2.10;
    base_p.theta_GT = 0.50;
    base_p.alpha = 1.0;
    base_p.beta = 0.5;

    struct PowerCase {
        std::string label;
        std::string nwk;
        uint32_t mask;
        Scalar omega_in;
        uint64_t seed;
    };

    const std::vector<PowerCase> pcases = {
        {"24-taxon G<->A (w_in=12, w_out=0.03)", make_24taxon_newick(), aa_mask_2('G', 'A'), 12.0, 20260405ULL},
        {"40-taxon L<->M (w_in=20, w_out=0.03)", make_40taxon_newick(), aa_mask_2('L', 'M'), 20.0, 20260407ULL}
    };

    for (const auto& pc : pcases) {
        Tree tree = Tree::from_newick(pc.nwk);
        Alignment aln = simulate_codon_alignment(
            tree, base_p,
            {
                {1.0, 0.2, 0.2, 0, 0, 250},
                {1.0, pc.omega_in, 0.03, pc.mask, pc.mask, 150}
            },
            pc.seed
        );

        ToggleSettings ts;
        ts.max_alleles = 2;
        ts.srv = true;
        ts.p_value_threshold = 0.05;
        ToggleAnalyzer tog(tree, aln, base_p, ts);
        tog.run(false);

        FELAnalyzer fel(tree, aln, base_p);
        auto fel_res = fel.run(false, false);

        size_t tp_joint = 0, tp_bal = 0, tp_fel = 0;
        const size_t n_ltbs = 150;
        for (size_t i = 250; i < 400; ++i) {
            if (tog.site_results[i].p_joint < 0.05) tp_joint++;
            if (tog.site_results[i].classification == "oligo_balancing") tp_bal++;
            if (fel_res[i].p_value < 0.05 && fel_res[i].beta > fel_res[i].alpha) tp_fel++;
        }

        double pow_joint = static_cast<double>(tp_joint) / static_cast<double>(n_ltbs);
        double pow_bal = static_cast<double>(tp_bal) / static_cast<double>(n_ltbs);
        double pow_fel = static_cast<double>(tp_fel) / static_cast<double>(n_ltbs);

        std::cout << "[TOGGLE Power " << pc.label << "]"
                  << " Toggle p_joint<0.05=" << pow_joint
                  << ", oligo_balancing=" << pow_bal
                  << ", FEL p<0.05(b>a)=" << pow_fel << "\n";

        CHECK(pow_joint >= 0.70);
        CHECK(pow_bal >= 0.60);
        CHECK(pow_bal > pow_fel + 0.50);
    }
}

TEST_CASE("TOGGLE-BS 6: JSON Output Contract & Always-On WALRUS Integration Smoke Check") {
    Tree tree = Tree::from_newick(make_16taxon_newick());
    MG94Parameters base_p;
    base_p.theta_AC = 0.55;
    base_p.theta_AT = 0.35;
    base_p.theta_CG = 0.45;
    base_p.theta_CT = 2.10;
    base_p.theta_GT = 0.50;
    base_p.alpha = 1.0;
    base_p.beta = 0.5;

    const uint32_t vi_mask = aa_mask_2('V', 'I');
    const uint32_t ga_mask = aa_mask_2('G', 'A');
    Alignment aln = simulate_codon_alignment(
        tree, base_p,
        {
            {1.0, 0.2, 0.2, 0, 0, 30},
            {1.0, 1.0, 0.0, vi_mask, vi_mask, 15},
            {1.0, 15.0, 0.02, ga_mask, ga_mask, 15}
        },
        20260406ULL
    );

    // 1. Modern + Legacy JSON check
    ToggleSettings ts;
    ts.max_alleles = 2;
    ToggleAnalyzer tog(tree, aln, base_p, ts);
    tog.run(false);
    auto j_mod = tog.to_modern_json("sim.fa", "", Provenance{}, 0.1);
    auto j_leg = tog.to_legacy_json("sim.fa", "", 0.1);
    CHECK(j_mod["analysis"]["id"] == "toggle");
    CHECK(j_mod["site_results"]["data"]["site"].size() == 60);
    CHECK(j_mod["site_results"]["data"]["omega_in"].size() == 60);
    CHECK(j_leg["MLE"]["content"]["0"].size() == 60);

    // 2. Always-on WALRUS integration check
    CharacterizeSettings cs;
    cs.quiet = true;
    cs.p_value_threshold = 0.05;
    cs.fdr_threshold = 0.10;
    CharacterizeEngine engine(cs);
    CharacterizeResult cres = engine.run_from_alignment(aln, tree);

    CHECK(cres.sites_oligo_balancing >= 3);
    size_t vi_false_bal = 0, vi_false_exch_driver = 0, ga_true_bal = 0, constrained_toggles_checked = 0;
    for (size_t c = 0; c < cres.site_atlas.size(); ++c) {
        const auto& sa = cres.site_atlas[c];
        if (sa.exchangeability_mode.rfind("Constrained Toggle", 0) == 0) {
            constrained_toggles_checked++;
            CHECK(sa.key_property_driver.empty());
            CHECK(sa.classification != "Toggle / Convergent");
            CHECK(sa.classification != "Purifying (Toggle/Convergent)");
        }
    }
    for (size_t c = 30; c < 45; ++c) {
        if (cres.site_atlas[c].classification == "Oligo-Allelic Balancing") vi_false_bal++;
        if (cres.site_atlas[c].exchangeability_mode.rfind("Toggle (", 0) == 0 &&
            !cres.site_atlas[c].key_property_driver.empty()) {
            vi_false_exch_driver++;
        }
    }
    for (size_t c = 45; c < 60; ++c) {
        if (cres.site_atlas[c].classification == "Oligo-Allelic Balancing") ga_true_bal++;
    }
    CHECK(vi_false_bal == 0);
    CHECK(vi_false_exch_driver == 0);
    CHECK(ga_true_bal >= 3);

    nlohmann::json wj = nlohmann::json::parse(CharacterizeEngine::to_json(cres));
    CHECK(wj["summary_counts"]["sites_oligo_balancing"].get<size_t>() == cres.sites_oligo_balancing);
    CHECK(wj["site_atlas"][45].contains("toggle_omega_in"));
    std::string html = CharacterizeEngine::render_standalone_html(cres, "toggle_smoke");
    CHECK(html.find("OLIGO_BAL") != std::string::npos);

    // 3. Low-alpha / zero-escape --multihit-in boundary check
    Tree tree24 = Tree::from_newick(make_24taxon_newick());
    Alignment aln_mh = simulate_codon_alignment(
        tree24, base_p,
        {
            {1.0, 0.2, 0.2, 0, 0, 20},
            {1e-6, 18.0, 0.0, ga_mask, ga_mask, 12}
        },
        20260407ULL
    );
    ToggleSettings ts_mh;
    ts_mh.max_alleles = 2;
    ts_mh.multihit_in = true;
    ToggleAnalyzer tog_mh(tree24, aln_mh, base_p, ts_mh);
    tog_mh.run(false);
    size_t mh_ga_bal = 0, mh_zero_escape_false_open = 0;
    for (size_t c = 20; c < 32; ++c) {
        const auto& r = tog_mh.site_results[c];
        if (r.p_super < 0.05 && r.p_closed < 0.05 &&
            r.parsimony_in >= 3 && r.frac_tree_depth_shared >= 0.20) {
            CHECK(r.omega_out < 1.0);
            CHECK(r.classification == "oligo_balancing");
            mh_ga_bal++;
        }
        if (r.n_aa == 2 && r.active_set == "AG" && r.p_super < 0.05 && r.classification == "open_diversifying") {
            mh_zero_escape_false_open++;
        }
    }
    CHECK(mh_ga_bal >= 3);
    CHECK(mh_zero_escape_false_open == 0);

    std::cout << "[TOGGLE Test 6] WALRUS smoke: sites_oligo_balancing=" << cres.sites_oligo_balancing
              << " (GA TP=" << ga_true_bal << "/15, VI false_bal=" << vi_false_bal
              << ", constrained_toggles=" << constrained_toggles_checked
              << ", K2MH zero-escape GA=" << mh_ga_bal << "/12)\n";
}
