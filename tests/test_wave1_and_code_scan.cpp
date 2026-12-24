#include "hyphy/analyses/characterize.hpp"
#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/relax.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/tree.hpp"

#include <cassert>
#include <cmath>
#include <functional>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

static int g_tests_passed = 0;

static void check(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << "\n";
        std::exit(1);
    }
}

static bool throws_exception(const std::function<void()>& fn) {
    try {
        fn();
    } catch (const std::exception&) {
        return true;
    }
    return false;
}

// Simulate a codon alignment forward along a rooted tree under exact 64-codon CTMC matrices.
static Codon64Alignment simulate_codon64_tree(
    const Tree& tree,
    const std::vector<int>& branch_regime,
    const std::vector<Codon64RegimeEigen>& regimes,
    size_t num_codons,
    uint64_t seed,
    const std::vector<std::pair<size_t, int>>& force_fg_substitution = {},
    int force_bg_codon = -1,
    int force_fg_codon = -1
) {
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    auto sample_cat = [&](const Eigen::Matrix<double, 64, 1>& probs) -> int {
        double u = uni(rng);
        double acc = 0.0;
        for (int s = 0; s < 64; ++s) {
            acc += probs(s);
            if (u <= acc) return s;
        }
        return 63;
    };

    const size_t N_nodes = tree.num_nodes();
    std::vector<Eigen::Matrix<double, 64, 64>> P_mats(N_nodes);
    for (size_t nid = 0; nid < N_nodes; ++nid) {
        if (static_cast<int32_t>(nid) == tree.root_id) continue;
        int rid = std::clamp(branch_regime[nid], 0, static_cast<int>(regimes.size()) - 1);
        P_mats[nid] = regimes[rid].transition_matrix(std::max(0.0, static_cast<double>(tree.nodes[nid].branch_length)));
    }

    // Build pre-order traversal
    std::vector<int32_t> preorder;
    for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
        preorder.push_back(tree.post_order[i]);
    }

    std::vector<std::vector<int>> states(N_nodes, std::vector<int>(num_codons, 0));
    for (size_t c = 0; c < num_codons; ++c) {
        states[tree.root_id][c] = sample_cat(regimes[0].pi);
        for (int32_t nid : preorder) {
            if (nid == tree.root_id) continue;
            int p = tree.nodes[nid].parent_id;
            int ps = states[p][c];
            Eigen::Matrix<double, 64, 1> row = P_mats[nid].row(ps).transpose();
            states[nid][c] = sample_cat(row);
        }
    }

    // Optionally plant conserved focal reassignment sites (authentic mechanistic test cases)
    for (const auto& [site, bg_c64] : force_fg_substitution) {
        if (site >= num_codons) continue;
        for (size_t nid = 0; nid < N_nodes; ++nid) {
            if (!tree.nodes[nid].is_leaf) continue;
            if (branch_regime[nid] > 0 && force_fg_codon >= 0) {
                states[nid][site] = force_fg_codon;
            } else if (branch_regime[nid] == 0 && force_bg_codon >= 0) {
                states[nid][site] = bg_c64;
            }
        }
    }

    std::vector<std::pair<std::string, std::string>> seqs;
    for (size_t nid = 0; nid < N_nodes; ++nid) {
        if (!tree.nodes[nid].is_leaf) continue;
        std::string s;
        s.reserve(num_codons * 3);
        for (size_t c = 0; c < num_codons; ++c) {
            s += codon64_to_str(states[nid][c]);
        }
        seqs.emplace_back(tree.nodes[nid].name, std::move(s));
    }
    return Codon64Alignment::from_raw_sequences(seqs, tree.to_newick(true));
}

static void test_wave1_1_numeric_support_labels() {
    std::string nwk = "(((A:0.1,B:0.1)1.000:0.05,(C:0.1,D:0.1)0.875:0.05)96.5/100:0.04,"
                      "((E:0.1,F:0.1)0.99{FG}:0.04,(G:0.1,H:0.1)0.95:0.02{FG})'1.000':0.02);";
    Tree t = Tree::from_newick(nwk, /*keep_rooted=*/true);

    size_t saw_1000 = 0, saw_0875 = 0, saw_965_100 = 0, saw_099_fg = 0, saw_095_fg = 0, saw_quoted = 0;
    std::unordered_set<std::string> names;
    for (const auto& nd : t.nodes) {
        check(names.insert(nd.name).second, "Duplicate node name detected: " + nd.name);
        if (!nd.is_leaf) {
            if (nd.support_label == "1.000") {
                saw_1000++;
                check(nd.name.rfind("Node", 0) == 0, "Unquoted 1.000 should get auto Node name, got: " + nd.name);
            } else if (nd.support_label == "0.875") {
                saw_0875++;
            } else if (nd.support_label == "96.5/100") {
                saw_965_100++;
            } else if (nd.support_label == "0.99") {
                saw_099_fg++;
                check(nd.model_tag == "FG", ")0.99{FG}:0.04 must retain model_tag FG, got: " + nd.model_tag);
            } else if (nd.support_label == "0.95") {
                saw_095_fg++;
                check(nd.model_tag == "FG", ")0.95:0.02{FG} must retain model_tag FG, got: " + nd.model_tag);
            } else if (nd.name == "1.000") {
                saw_quoted++;
                check(nd.support_label.empty(), "Quoted '1.000' must stay in name, not support_label");
            }
        }
    }
    check(saw_1000 == 1 && saw_0875 == 1 && saw_965_100 == 1 && saw_099_fg == 1 && saw_095_fg == 1 && saw_quoted == 1,
          "Unexpected numeric support label extraction counts");
    std::cout << "[PASS] Wave 1.1: Newick numeric internal support label extraction\n";
    g_tests_passed++;
}

static void test_wave1_2_walrus_tagged_tree_and_strict_branches() {
    auto gc = GeneticCode::universal();
    std::string nwk = "(((A1:0.15,A2:0.15){FG}:0.08,(B1:0.15,B2:0.15):0.08):0.06,"
                      "((C1:0.15,C2:0.15){FG}:0.08,(D1:0.15,D2:0.15):0.08):0.06);";
    Tree t = Tree::from_newick(nwk, /*keep_rooted=*/true);
    std::vector<int> br(t.num_nodes(), 0);
    for (const auto& nd : t.nodes) {
        if (nd.id != t.root_id && nd.model_tag == "FG") br[nd.id] = 1;
    }
    // Propagate FG down into leaves for simulation realism
    for (const auto& nd : t.nodes) {
        if (nd.parent_id >= 0 && br[nd.parent_id] == 1) br[nd.id] = 1;
    }
    Codon64RegimeEigen bg;
    Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    std::array<Scalar, 64> pi64;
    pi64.fill(1.0 / 64.0);
    bg.update(gc->translation_table(), pf, pi64, Codon64RegimeParams{});
    auto c64 = simulate_codon64_tree(t, br, {bg}, 40, 101ULL);

    Alignment aln;
    for (size_t i = 0; i < c64.num_taxa; ++i) {
        aln.add_sequence(c64.taxon_names[i], c64.raw_seqs[i]);
    }
    aln.finalize(gc);

    // 1. Polyphyletic 2-clade {FG} preservation with default enable_coupled_spr=true
    {
        CharacterizeSettings cs;
        cs.enable_coupled_spr = true;
        cs.quiet = true;
        CharacterizeEngine eng(cs);
        auto res = eng.run_from_alignment(aln, t);
        check(res.clade_macro_regime.partition_source == "User {Foreground} Tags",
              "Expected User {Foreground} Tags, got: " + res.clade_macro_regime.partition_source);
        size_t tagged_fg = 0;
        for (const auto& nd : res.joint_align.optimized_tree.nodes) {
            if (nd.id != res.joint_align.optimized_tree.root_id && nd.model_tag == "FG") tagged_fg++;
        }
        check(tagged_fg == 2, "Expected both polyphyletic {FG} clade tags preserved, got " + std::to_string(tagged_fg));
    }

    // 2. --branches T must NOT substring-match unrelated taxa (e.g. A1/B1/C1/D1 or Rat/Cat)
    {
        std::string nwk_plain = "(((Rat:0.1,Cat:0.1):0.05,(Bat:0.1,Cow:0.1):0.05):0.05,"
                                "((Dog:0.1,Fox:0.1):0.05,(Pig:0.1,Yak:0.1):0.05):0.05);";
        Tree tp = Tree::from_newick(nwk_plain, true);
        Alignment ap;
        const std::vector<std::string> nm = {"Rat", "Cat", "Bat", "Cow", "Dog", "Fox", "Pig", "Yak"};
        for (size_t i = 0; i < nm.size(); ++i) {
            ap.add_sequence(nm[i], c64.raw_seqs[i]);
        }
        ap.finalize(gc);

        CharacterizeSettings cs_bad_sub;
        cs_bad_sub.foreground_tag = "T";
        cs_bad_sub.quiet = true;
        CharacterizeEngine eng_sub(cs_bad_sub);
        check(throws_exception([&]() { (void)eng_sub.run_from_alignment(ap, tp); }),
              "--branches T must throw instead of substring-matching Rat/Cat/Bat");

        CharacterizeSettings cs_missing;
        cs_missing.foreground_tag = "NO_SUCH_TAG";
        cs_missing.quiet = true;
        CharacterizeEngine eng_miss(cs_missing);
        check(throws_exception([&]() { (void)eng_miss.run_from_alignment(ap, tp); }),
              "--branches NO_SUCH_TAG must throw instead of silently falling back");
    }

    std::cout << "[PASS] Wave 1.2: WALRUS tagged-tree protection & strict --branches matching\n";
    g_tests_passed++;
}

static void test_wave1_3_relax_scaled_mode() {
    auto gc = GeneticCode::universal();
    Alignment aln = Alignment::load(std::string(HYPHY3_SOURCE_DIR) + "/tests/data/Fig4E.nex", gc);
    Tree tree = Tree::from_newick(aln.embedded_tree_newick, /*keep_rooted=*/false);
    RELAXSettings rs;
    rs.branch_length_mode = RELAXBranchLengthMode::Scaled;
    rs.refine_branch_lengths = true;
    auto analyzer = RELAXAnalyzer::create(tree, aln, rs);
    auto res = analyzer.run(nullptr, false, false);
    check(res.alternative_fit.log_likelihood >= res.null_fit.log_likelihood - 1e-6,
          "RELAX Scaled mode violated alt >= null");
    check(res.alternative_fit.k < 0.05,
          "RELAX Scaled mode expected K < 0.05 on Fig4E.nex, got " + std::to_string(res.alternative_fit.k));
    check(res.is_relaxed && res.p_value < 1e-12,
          "RELAX Scaled mode expected strong relaxation (p < 1e-12) on Fig4E.nex, got p=" + std::to_string(res.p_value));
    std::cout << "[PASS] Wave 1.3: RELAX Scaled mode on Fig4E.nex (K=" << res.alternative_fit.k
              << ", LRT=" << res.lrt << ", p=" << res.p_value << ")\n";
    g_tests_passed++;
}

static void test_wave2_1_custom_genetic_codes() {
    auto g1 = GeneticCode::from_name("Universal+TAG=E");
    check(g1->num_sense_codons == 62, "Universal+TAG=E should have 62 sense codons");
    check(g1->codon_aa[3][0][2] == 'E' && !g1->is_stop[3][0][2], "TAG must encode E");

    auto g2 = GeneticCode::from_name("4+UGU=C,UGC=W");
    check(g2->num_sense_codons == 62, "4+UGU=C,UGC=W should have 62 sense codons (TGA=W inherited)");
    check(g2->codon_aa[3][2][0] == 'W', "TGA must remain W from code 4");
    check(g2->codon_aa[3][2][3] == 'C', "UGU/TGT must encode C");
    check(g2->codon_aa[3][2][1] == 'W', "UGC/TGC must encode W");

    auto g3 = GeneticCode::from_name("Universal+TCA=*");
    check(g3->num_sense_codons == 60, "Universal+TCA=* should have 60 sense codons");
    check(g3->is_stop[3][1][0], "TCA must be stop");

    check(throws_exception([]() { (void)GeneticCode::from_name("Universal+INVALID=E"); }), "Invalid codon must throw");
    check(throws_exception([]() { (void)GeneticCode::from_name("Universal+TAG=ZZ"); }), "Invalid AA must throw");
    check(throws_exception([]() { (void)GeneticCode::from_name("Universal+TAG"); }), "Missing '=' must throw");

    // Verify FEL runs cleanly on an alignment with in-frame TAG under Universal+TAG=E
    std::string nwk = "((A:0.1,B:0.1):0.05,(C:0.1,D:0.1):0.05);";
    Tree t = Tree::from_newick(nwk, false);
    Alignment aln;
    aln.add_sequence("A", "ATGTAGAAAGGGTTTGCC");
    aln.add_sequence("B", "ATGGAAAAAGGGTTTGCC");
    aln.add_sequence("C", "ATGTAGAAAGGGTTTGCC");
    aln.add_sequence("D", "ATGGAGAAAGGGTTTGCT");
    aln.finalize(g1);
    check(aln.sequences[0].codons[1] >= 0, "In-frame TAG must be recognized as a sense codon under Universal+TAG=E");

    FELSettings fs;
    FELAnalyzer fel(t, aln, MG94Parameters{}, fs);
    auto fres = fel.run(false, false);
    check(fres.size() == 6 && std::isfinite(fres[1].alpha), "FEL must run cleanly on TAG codon under Universal+TAG=E");
    std::cout << "[PASS] Wave 2.1: Arbitrary custom genetic codes & FEL TAG=E integration\n";
    g_tests_passed++;
}

static void test_wave2_2_code_scan_engine() {
    auto univ = GeneticCode::universal();
    Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    std::array<Scalar, 64> pi64;
    pi64.fill(1.0 / 64.0);

    // 1. Detailed balance & row sums for 1H+2H+3H with delta=0.15, psi=0.03
    {
        Codon64RegimeParams p;
        p.gtr.theta_AC = 0.8; p.gtr.theta_AT = 0.6; p.gtr.theta_CG = 1.2; p.gtr.theta_CT = 2.5; p.gtr.theta_GT = 0.9;
        p.omega = 0.35;
        p.delta_2h = 0.15;
        p.psi_3h = 0.03;
        p.stop_penalty = 1e-3;
        Codon64RegimeEigen re;
        re.update(univ->translation_table(), pf, pi64, p);
        check(re.db_max_error < 1e-14, "64-codon detailed balance violated: " + std::to_string(re.db_max_error));
        auto P = re.transition_matrix(0.25);
        double max_row_err = 0.0;
        for (int r = 0; r < 64; ++r) {
            max_row_err = std::max(max_row_err, std::abs(P.row(r).sum() - 1.0));
        }
        check(max_row_err < 1e-12, "64-codon P(t) row sum violated: " + std::to_string(max_row_err));
    }

    // Build 12-taxon balanced tree with 6 FG taxa (clade {FG}) and 6 BG taxa
    std::string nwk12 = "((((F1:0.06,F2:0.06):0.05,(F3:0.06,F4:0.06):0.05):0.05,(F5:0.08,F6:0.08):0.06){FG}:0.08,"
                        "(((B1:0.08,B2:0.08):0.06,(B3:0.08,B4:0.08):0.06):0.06,(B5:0.10,B6:0.10):0.06):0.08);";
    Tree t12 = Tree::from_newick(nwk12, /*keep_rooted=*/true);
    std::vector<int> br12(t12.num_nodes(), 0);
    for (const auto& nd : t12.nodes) {
        if (nd.id != t12.root_id && nd.model_tag == "FG") br12[nd.id] = 1;
    }
    for (int iter = 0; iter < 5; ++iter) {
        for (const auto& nd : t12.nodes) {
            if (nd.parent_id >= 0 && br12[nd.parent_id] == 1) br12[nd.id] = 1;
        }
    }

    // 2. Simulated #291 case: BG=Universal, FG=Universal+TAG=E
    {
        auto fg_gc = GeneticCode::from_name("Universal+TAG=E");
        Codon64RegimeParams rp;
        rp.omega = 0.25; rp.stop_penalty = 1e-3;
        Codon64RegimeEigen bg_r, fg_r;
        bg_r.update(univ->translation_table(), pf, pi64, rp);
        fg_r.update(fg_gc->translation_table(), pf, pi64, rp);

        // Plant 10 conserved Glu (GAA=32, GAG=34) columns reassigned to TAG=50 in FG
        std::vector<std::pair<size_t, int>> planted;
        for (size_t k = 0; k < 10; ++k) planted.emplace_back(k * 5, (k % 2 == 0) ? 32 : 34);
        auto sim_aln = simulate_codon64_tree(t12, br12, {bg_r, fg_r}, 180, 291ULL, planted, 32, 50);

        CodeScanSettings cs;
        cs.base_code = "Universal";
        cs.branch_code_spec = "FG:TAG=E";
        cs.scan_mode = "auto";
        cs.null_controls = 10;
        cs.quiet = true;
        auto res = CodeScanAnalyzer::run(sim_aln, t12, cs);

        check(!res.focal_codons.empty(), "Expected TAG in focal codons");
        const auto* tag_fc = &res.focal_codons[0];
        for (const auto& fc : res.focal_codons) {
            if (fc.codon == "TAG") { tag_fc = &fc; break; }
        }
        check(tag_fc->codon == "TAG", "TAG missing from focal codons");
        check(tag_fc->best_aa == 'E', "Expected TAG->E ranked #1, got " + std::string(1, tag_fc->best_aa));
        check(tag_fc->best_akaike_weight > 0.99, "Expected w_AIC > 0.99 for TAG->E, got " + std::to_string(tag_fc->best_akaike_weight));
        check(res.dll_m3_minus_m1 > 25.0, "Expected dLL(M3-M1) > 25, got " + std::to_string(res.dll_m3_minus_m1));
        check(res.exceeds_all_null_controls, "Expected M3-M1 to exceed all deliberate sense-codon breakage null controls");
        check(!res.site_audits.empty(), "Expected ancestral site audits at FG MRCA");
        bool saw_e_mrca = false;
        for (const auto& sa : res.site_audits) {
            if (sa.is_foreground_mrca && sa.codon == "TAG" && sa.map_aa_alt == 'E') {
                saw_e_mrca = true;
                break;
            }
        }
        check(saw_e_mrca, "Expected FG MRCA ancestral audit to reconstruct TAG/E as 'E'");
    }

    // 3. Simulated #89 case: BG=4 (Mold-Protozoan-mtDNA), FG=4+TGC=W
    {
        auto code4 = GeneticCode::from_name("4");
        auto fg_gc = GeneticCode::from_name("4+TGC=W");
        Codon64RegimeParams rp;
        rp.omega = 0.25; rp.stop_penalty = 1e-3;
        Codon64RegimeEigen bg_r, fg_r;
        bg_r.update(code4->translation_table(), pf, pi64, rp);
        fg_r.update(fg_gc->translation_table(), pf, pi64, rp);

        // Plant 20 conserved Trp (TGG=58) columns reassigned to TGC=57 in FG
        std::vector<std::pair<size_t, int>> planted;
        for (size_t k = 0; k < 20; ++k) planted.emplace_back(k * 5, 58);
        auto sim_aln = simulate_codon64_tree(t12, br12, {bg_r, fg_r}, 120, 89ULL, planted, 58, 57);

        CodeScanSettings cs;
        cs.base_code = "4";
        cs.branch_code_spec = "FG:TGC=W";
        cs.scan_mode = "auto";
        cs.null_controls = 8;
        cs.quiet = true;
        auto res = CodeScanAnalyzer::run(sim_aln, t12, cs);

        check(!res.focal_codons.empty(), "Expected TGC in focal codons");
        const auto* tgc_fc = &res.focal_codons[0];
        for (const auto& fc : res.focal_codons) {
            if (fc.codon == "TGC") { tgc_fc = &fc; break; }
        }
        check(tgc_fc->codon == "TGC" && tgc_fc->best_aa == 'W',
              "Expected TGC->W ranked #1, got " + std::string(1, tgc_fc->best_aa));
        check(res.dll_m3_minus_m1 > 15.0,
              "Expected dLL(M3-M1) > 15 for TGC->W, got " + std::to_string(res.dll_m3_minus_m1));
    }

    // 4. Two-step #11 guardrail: TAG <-> GCN (Ala, GCA=32? wait A=0,C=1,G=2,T=3 => GCA=32? NO: G=2,C=1,A=0 => 2*16+1*4+0=36!)
    {
        // GCA = 36, GCC = 37, GCG = 38, GCT = 39 (all encode Ala 'A', Hamming distance >= 2 from TAG = 50)
        Codon64RegimeParams rp;
        rp.omega = 0.25; rp.stop_penalty = 1e-3;
        Codon64RegimeEigen bg_r;
        bg_r.update(univ->translation_table(), pf, pi64, rp);
        std::vector<std::pair<size_t, int>> planted;
        for (size_t k = 0; k < 10; ++k) planted.emplace_back(k * 5, 36 + static_cast<int>(k % 4));
        auto sim_aln = simulate_codon64_tree(t12, br12, {bg_r}, 90, 11ULL, planted, 36, 50);

        CodeScanSettings cs;
        cs.base_code = "Universal";
        cs.branch_code_spec = "FG:TAG=A";
        cs.scan_mode = "auto";
        cs.null_controls = 4;
        cs.quiet = true;
        auto res = CodeScanAnalyzer::run(sim_aln, t12, cs);

        const CodeScanFocalCodonResult* tag_fc = nullptr;
        for (const auto& fc : res.focal_codons) {
            if (fc.codon == "TAG") { tag_fc = &fc; break; }
        }
        check(tag_fc != nullptr, "TAG missing from two-step #11 focal codons");
        check(tag_fc->consensus_bg_aa == 'A',
              "Expected BG consensus 'A' for TAG<->GCN, got " + std::string(1, tag_fc->consensus_bg_aa));
        check(tag_fc->min_hamming_to_bg_consensus >= 2,
              "Expected d_min >= 2 for TAG<->GCN, got " + std::to_string(tag_fc->min_hamming_to_bg_consensus));
        check(tag_fc->two_step_or_contamination_warning,
              "Expected two_step_or_contamination_warning == true for TAG<->GCN");
        check(tag_fc->best_aa_multihit == 'A',
              "Expected multi-hit to rank 'A' #1 for TAG<->GCN, got " + std::string(1, tag_fc->best_aa_multihit));
    }

    std::cout << "[PASS] Wave 2.2: 64-codon CTMC detailed balance, #291 TAG->E, #89 TGC->W, and #11 2-step guardrail\n";
    g_tests_passed++;
}

int main() {
    test_wave1_1_numeric_support_labels();
    test_wave1_2_walrus_tagged_tree_and_strict_branches();
    test_wave1_3_relax_scaled_mode();
    test_wave2_1_custom_genetic_codes();
    test_wave2_2_code_scan_engine();
    std::cout << "\nAll " << g_tests_passed << "/5 Wave 1 + Code-Scan tests PASSED!\n";
    return 0;
}
