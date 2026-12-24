#include "hyphy/analyses/characterize.hpp"
#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/dual_frame.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/relax.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/tree.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

static int g_passed = 0;

static void check(bool cond, const std::string& msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << "\n";
        std::exit(1);
    }
}

static Alignment simulate_codon_tree(
    const Tree& tree,
    const std::vector<int>& branch_regime,
    const std::vector<const MG94Matrix*>& models,
    const Vector& root_pi,
    const std::shared_ptr<const GeneticCode>& gc,
    size_t num_codons,
    uint64_t seed
) {
    const int S = gc->num_sense_codons;
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    auto sample_vec = [&](const Vector& probs) -> int {
        double u = uni(rng);
        double acc = 0.0;
        for (int s = 0; s < S; ++s) {
            acc += std::max(0.0, static_cast<double>(probs(s)));
            if (u <= acc) return s;
        }
        return S - 1;
    };

    const size_t N_nodes = tree.num_nodes();
    std::vector<Matrix> P_mats(N_nodes);
    for (size_t nid = 0; nid < N_nodes; ++nid) {
        if (static_cast<int32_t>(nid) == tree.root_id) continue;
        int rid = std::clamp(branch_regime[nid], 0, static_cast<int>(models.size()) - 1);
        const MG94Matrix* mm = models[static_cast<size_t>(rid)];
        Scalar conv = (mm->scale_factor > 1e-12) ? (3.0 / mm->scale_factor) : 1.0;
        P_mats[nid] = mm->transition_matrix(tree.nodes[nid].branch_length * conv);
        for (int r = 0; r < S; ++r) {
            Scalar rs = 0.0;
            for (int c = 0; c < S; ++c) {
                P_mats[nid](r, c) = std::max<Scalar>(0.0, P_mats[nid](r, c));
                rs += P_mats[nid](r, c);
            }
            if (rs > 0.0) P_mats[nid].row(r) /= rs;
        }
    }

    std::vector<int32_t> preorder;
    for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
        preorder.push_back(tree.post_order[static_cast<size_t>(i)]);
    }

    std::vector<std::vector<int>> states(N_nodes, std::vector<int>(num_codons, 0));
    for (size_t c = 0; c < num_codons; ++c) {
        states[static_cast<size_t>(tree.root_id)][c] = sample_vec(root_pi);
        for (int32_t nid : preorder) {
            if (nid == tree.root_id) continue;
            int32_t pid = tree.nodes[nid].parent_id;
            int pst = states[static_cast<size_t>(pid)][c];
            states[static_cast<size_t>(nid)][c] = sample_vec(P_mats[static_cast<size_t>(nid)].row(pst).transpose());
        }
    }

    Alignment aln;
    for (const auto& nd : tree.nodes) {
        if (!nd.is_leaf) continue;
        std::string seq;
        seq.reserve(num_codons * 3);
        for (size_t c = 0; c < num_codons; ++c) {
            seq += gc->sense_codons[static_cast<size_t>(states[static_cast<size_t>(nd.id)][c])];
        }
        aln.add_sequence(nd.name, seq);
    }
    aln.finalize(gc);
    return aln;
}

static Alignment simulate_mixture_codon_tree(
    const Tree& tree,
    const std::vector<int>& branch_regime,
    const std::vector<MG94Matrix>& ref_mats,
    const std::vector<MG94Matrix>& test_mats,
    const std::vector<double>& weights,
    const Vector& root_pi,
    const std::shared_ptr<const GeneticCode>& gc,
    size_t num_codons,
    uint64_t seed
) {
    const int S = gc->num_sense_codons;
    const size_t K = weights.size();
    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    auto sample_vec = [&](const Vector& probs) -> int {
        double u = uni(rng);
        double acc = 0.0;
        for (int s = 0; s < S; ++s) {
            acc += std::max(0.0, static_cast<double>(probs(s)));
            if (u <= acc) return s;
        }
        return S - 1;
    };

    const size_t N_nodes = tree.num_nodes();
    std::vector<Matrix> P_mats(N_nodes);
    double mu_ref = 0.0, mu_test = 0.0;
    for (size_t k = 0; k < K; ++k) {
        mu_ref += weights[k] * ref_mats[k].scale_factor;
        mu_test += weights[k] * test_mats[k].scale_factor;
    }
    double conv_ref = (mu_ref > 1e-12) ? (3.0 / mu_ref) : 1.0;
    double conv_test = (mu_test > 1e-12) ? (3.0 / mu_test) : 1.0;
    for (size_t nid = 0; nid < N_nodes; ++nid) {
        if (static_cast<int32_t>(nid) == tree.root_id) continue;
        bool is_test = (branch_regime[nid] == 1);
        const auto& mats = is_test ? test_mats : ref_mats;
        double conv = is_test ? conv_test : conv_ref;
        Matrix Pm = Matrix::Zero(S, S);
        for (size_t k = 0; k < K; ++k) {
            Pm += weights[k] * mats[k].transition_matrix(tree.nodes[nid].branch_length * conv);
        }
        for (int r = 0; r < S; ++r) {
            Scalar rs = 0.0;
            for (int c = 0; c < S; ++c) {
                Pm(r, c) = std::max<Scalar>(0.0, Pm(r, c));
                rs += Pm(r, c);
            }
            if (rs > 0.0) Pm.row(r) /= rs;
        }
        P_mats[nid] = std::move(Pm);
    }

    std::vector<int32_t> preorder;
    for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
        preorder.push_back(tree.post_order[static_cast<size_t>(i)]);
    }

    std::vector<std::vector<int>> states(N_nodes, std::vector<int>(num_codons, 0));
    for (size_t c = 0; c < num_codons; ++c) {
        states[static_cast<size_t>(tree.root_id)][c] = sample_vec(root_pi);
        for (int32_t nid : preorder) {
            if (nid == tree.root_id) continue;
            int32_t pid = tree.nodes[nid].parent_id;
            int pst = states[static_cast<size_t>(pid)][c];
            states[static_cast<size_t>(nid)][c] = sample_vec(P_mats[static_cast<size_t>(nid)].row(pst).transpose());
        }
    }

    Alignment aln;
    for (const auto& nd : tree.nodes) {
        if (!nd.is_leaf) continue;
        std::string seq;
        seq.reserve(num_codons * 3);
        for (size_t c = 0; c < num_codons; ++c) {
            seq += gc->sense_codons[static_cast<size_t>(states[static_cast<size_t>(nd.id)][c])];
        }
        aln.add_sequence(nd.name, seq);
    }
    aln.finalize(gc);
    return aln;
}

static Alignment concat_alignments(const Alignment& a, const Alignment& b, const std::shared_ptr<const GeneticCode>& gc) {
    check(a.num_taxa == b.num_taxa, "concat_alignments taxon count mismatch");
    Alignment out;
    for (size_t t = 0; t < a.num_taxa; ++t) {
        out.add_sequence(a.sequences[t].name, a.sequences[t].raw_seq + b.sequences[t].raw_seq);
    }
    out.finalize(gc);
    return out;
}

static std::vector<int> mark_tagged_branches(const Tree& tree, const std::string& tag) {
    std::vector<int> reg(tree.num_nodes(), 0);
    for (const auto& nd : tree.nodes) {
        if (nd.id != tree.root_id && nd.model_tag.find(tag) != std::string::npos) {
            reg[static_cast<size_t>(nd.id)] = 1;
        }
    }
    return reg;
}

static void make_uniform_f3x4(
    const std::shared_ptr<const GeneticCode>& gc,
    Eigen::Matrix<Scalar, 3, 4>& pos_freqs,
    Vector& pi_sense
) {
    pos_freqs.setConstant(0.25);
    pi_sense = Vector::Constant(gc->num_sense_codons, 1.0 / static_cast<Scalar>(gc->num_sense_codons));
}

// ---------------------------------------------------------------------------
// 4E-1: RELAX K=50 upper-bound ridge stabilization
// ---------------------------------------------------------------------------
static void test_4e1_relax_k50_ridge_stabilization() {
    auto gc = GeneticCode::universal();
    Tree tree = Tree::from_newick(
        "(((T1{FG}:0.24,T2{FG}:0.24){FG}:0.18,(T3{FG}:0.24,T4{FG}:0.24){FG}:0.18){FG}:0.14,"
        "((R1:0.24,R2:0.24):0.18,(R3:0.24,R4:0.24):0.18):0.14);"
    );
    tree.compute_post_order();
    auto br_reg = mark_tagged_branches(tree, "FG");

    Eigen::Matrix<Scalar, 3, 4> pos_freqs;
    Vector pi_sense;
    make_uniform_f3x4(gc, pos_freqs, pi_sense);

    std::vector<double> w_r = {0.15, 0.98, 2.20};
    std::vector<double> wt = {0.45, 0.35, 0.20};
    double K_true = 3.0;
    std::vector<MG94Matrix> ref_m(3), tst_m(3);
    for (int k = 0; k < 3; ++k) {
        MG94Parameters pr;
        pr.alpha = 1.0; pr.beta = w_r[k]; pr.theta_CT = 1.0; pr.theta_AC = 0.5;
        pr.theta_AT = 0.5; pr.theta_CG = 0.5; pr.theta_GT = 0.5;
        ref_m[k].update(pr, pos_freqs, pi_sense, *gc);
        MG94Parameters pt = pr;
        pt.beta = std::pow(w_r[k], K_true);
        tst_m[k].update(pt, pos_freqs, pi_sense, *gc);
    }

    Alignment aln = simulate_mixture_codon_tree(tree, br_reg, ref_m, tst_m, wt, pi_sense, gc, 160, 4041ULL);
    RELAXSettings rset;
    rset.test_branch_regex = "FG";
    rset.branch_length_mode = RELAXBranchLengthMode::Joint;
    rset.verbose = false;
    RELAXAnalyzer ran(tree, aln, rset);
    auto res = ran.run();

    std::cout << "  [4E-1] K=" << res.k << ", converged=" << res.alternative_fit.converged
              << ", cycles=" << res.alternative_fit.realized_cycles
              << ", LRT=" << res.lrt << ", p=" << res.p_value << "\n";
    check(res.alternative_fit.converged, "4E-1: RELAX alternative fit should converge cleanly");
    check(res.k > 1.2 && res.k < 25.0, "4E-1: RELAX recovers intensification without K=50 ridge saturation");
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4E-2: FASTA header _{FG} / _{BG} branch-tag reconciliation
// ---------------------------------------------------------------------------
static void test_4e2_fasta_header_branch_tag_reconciliation() {
    auto gc = GeneticCode::universal();
    const std::string seq = "ATGGAAGCTTTCGCTGGC";
    Alignment aln;
    aln.add_sequence("TaxA_{FG}", seq);
    aln.add_sequence("TaxB_{FG}", seq);
    aln.add_sequence("TaxC_{BG}", seq);
    aln.add_sequence("TaxD", seq);
    aln.finalize(gc);

    check(aln.sequences[0].name == "TaxA", "4E-2: TaxA header suffix stripped");
    check(aln.sequences[2].name == "TaxC", "4E-2: TaxC header suffix stripped");
    check(aln.header_branch_tags.at("TaxA") == "FG", "4E-2: TaxA tag captured as FG");
    check(aln.header_branch_tags.at("TaxC") == "BG", "4E-2: TaxC tag captured as BG");

    Tree tree = Tree::from_newick("(TaxA:0.1,TaxB:0.1,(TaxC:0.1,TaxD:0.1):0.1);");
    LikelihoodEngine::reconcile_tree_leaf_names(tree, aln);
    auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    size_t fg_cnt = 0, bg_cnt = 0;
    for (const auto& nd : tree.nodes) {
        if (!nd.is_leaf) continue;
        check(l2t[nd.id] < aln.num_taxa, "4E-2: leaf reconciled to valid taxon");
        if (nd.model_tag == "FG") fg_cnt++;
        if (nd.model_tag == "BG") bg_cnt++;
    }
    check(fg_cnt == 2 && bg_cnt == 1, "4E-2: header tags propagated onto tree nodes");

    Codon64Alignment c64 = Codon64Alignment::from_raw_sequences({
        {"TaxA_{FG}", seq}, {"TaxB_{FG}", seq}, {"TaxC_{BG}", seq}, {"TaxD", seq}
    });
    check(c64.taxon_names[0] == "TaxA" && c64.header_branch_tags.at("TaxA") == "FG",
          "4E-2: Codon64Alignment normalizes header branch tags");
    std::cout << "  [4E-2] Reconciled FG=" << fg_cnt << ", BG=" << bg_cnt << "\n";
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4E-3: Short diverged uORF fallback in WALRUS
// ---------------------------------------------------------------------------
static void test_4e3_short_diverged_uorf_walrus() {
    auto gc = GeneticCode::universal();
    Tree tree = Tree::from_newick("((U1:0.16,U2:0.16):0.10,((U3:0.16,U4:0.16):0.10,(U5:0.16,U6:0.16):0.10):0.08);");
    tree.compute_post_order();
    Eigen::Matrix<Scalar, 3, 4> pos_freqs;
    Vector pi_sense;
    make_uniform_f3x4(gc, pos_freqs, pi_sense);
    MG94Parameters mp;
    mp.alpha = 1.0; mp.beta = 0.35; mp.theta_CT = 1.0; mp.theta_AC = 0.5;
    mp.theta_AT = 0.5; mp.theta_CG = 0.5; mp.theta_GT = 0.5;
    MG94Matrix mm;
    mm.update(mp, pos_freqs, pi_sense, *gc);
    std::vector<int> br_reg(tree.num_nodes(), 0);
    Alignment aln = simulate_codon_tree(tree, br_reg, {&mm}, pi_sense, gc, 12, 4043ULL);

    std::vector<Sequence> unaligned;
    for (const auto& s : aln.sequences) {
        Sequence u;
        u.name = s.name;
        u.raw_seq = s.raw_seq;
        unaligned.push_back(std::move(u));
    }

    CharacterizeSettings cs;
    cs.quiet = true;
    CharacterizeEngine eng(cs);
    auto res = eng.run_from_unaligned(unaligned, gc);
    auto j = nlohmann::json::parse(CharacterizeEngine::to_json(res));

    std::cout << "  [4E-3] admitted=" << res.joint_align.map_alignment.num_taxa
              << ", codons=" << res.joint_align.map_alignment.num_codons << "\n";
    check(res.joint_align.map_alignment.num_taxa == 6, "4E-3: all 6 short uORF taxa admitted");
    check(res.joint_align.map_alignment.num_codons == 12, "4E-3: 12-codon uORF preserved");
    check(j.contains("genetic_code_audit") && j.contains("site_atlas"),
          "4E-3: walrus.json emits cleanly with Wave 4 schema blocks");

    // Negative control: 6 unrelated random 12-codon sequences must still be rejected by Gate 3
    std::vector<Sequence> rand_uorfs;
    const char* sense_pool[] = {
        "GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTT",
        "ATG", "AAT", "CCT", "CAA", "CGT", "TCT", "ACT", "GTT", "TGG", "TAT"
    };
    uint32_t lcg = 2026u;
    for (int u = 0; u < 6; ++u) {
        Sequence r;
        r.name = "Rand" + std::to_string(u + 1);
        for (int c = 0; c < 12; ++c) {
            lcg = lcg * 1664525u + 1013904223u;
            r.raw_seq += sense_pool[lcg % 20];
        }
        rand_uorfs.push_back(std::move(r));
    }
    bool caught_gate3 = false;
    try {
        JointAlignSettings js;
        js.quiet = true;
        (void)JointAlignEngine::triage_and_admit_unaligned_sequences(rand_uorfs, gc, js);
    } catch (const std::exception& e) {
        caught_gate3 = (std::string(e.what()).find("Gate 3") != std::string::npos);
    }
    check(caught_gate3, "4E-3: unrelated random 12-codon sequences still rejected at Gate 3");
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4E-4: Short CLI flag -b alias for --branches
// ---------------------------------------------------------------------------
static void test_4e4_short_cli_flags() {
    CommonCLIOptions o1, o2;
    char a0[] = "hyphy3", a1[] = "-b", a2[] = "FG";
    char* argv1[] = {a0, a1, a2};
    int i1 = 1;
    auto s1 = parse_common_cli_arg(i1, 3, argv1, o1);

    char b0[] = "hyphy3", b1[] = "--branches", b2[] = "FG";
    char* argv2[] = {b0, b1, b2};
    int i2 = 1;
    auto s2 = parse_common_cli_arg(i2, 3, argv2, o2);

    check(s1 == CommonArgParseStatus::Handled && o1.branches == "FG", "4E-4: -b FG handled");
    check(s2 == CommonArgParseStatus::Handled && o2.branches == "FG", "4E-4: --branches FG handled");
    check(o1.branches == o2.branches, "4E-4: -b and --branches produce identical option");
    std::cout << "  [4E-4] -b and --branches match ('" << o1.branches << "')\n";
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4A: Domain-partitioned RELAX heterogeneity test
// ---------------------------------------------------------------------------
static void test_4a_domain_partitioned_relax() {
    auto gc = GeneticCode::universal();
    Tree tree = Tree::from_newick(
        "(((F1{FG}:0.30,F2{FG}:0.30){FG}:0.22,(F3{FG}:0.30,F4{FG}:0.30){FG}:0.22){FG}:0.16,"
        "(((B1:0.30,B2:0.30):0.20,(B3:0.30,B4:0.30):0.20):0.18,(B5:0.32,B6:0.32):0.20):0.16);"
    );
    tree.compute_post_order();
    auto br_reg = mark_tagged_branches(tree, "FG");

    Eigen::Matrix<Scalar, 3, 4> pos_freqs;
    Vector pi_sense;
    make_uniform_f3x4(gc, pos_freqs, pi_sense);

    auto make_mix = [&](const std::vector<double>& om_r, double K_val,
                        std::vector<MG94Matrix>& rm, std::vector<MG94Matrix>& tm) {
        rm.resize(3); tm.resize(3);
        for (int k = 0; k < 3; ++k) {
            MG94Parameters pr;
            pr.alpha = 1.0; pr.beta = om_r[k]; pr.theta_CT = 1.0; pr.theta_AC = 0.5;
            pr.theta_AT = 0.5; pr.theta_CG = 0.5; pr.theta_GT = 0.5;
            rm[k].update(pr, pos_freqs, pi_sense, *gc);
            MG94Parameters pt = pr;
            pt.beta = std::pow(om_r[k], K_val);
            tm[k].update(pt, pos_freqs, pi_sense, *gc);
        }
    };

    std::vector<MG94Matrix> r1, t1, r2, t2;
    make_mix({0.05, 0.20, 0.90}, 0.15, r1, t1);
    make_mix({0.08, 0.40, 2.20}, 3.00, r2, t2);
    Alignment d1 = simulate_mixture_codon_tree(tree, br_reg, r1, t1, {0.45, 0.45, 0.10}, pi_sense, gc, 70, 4101ULL);
    Alignment d2 = simulate_mixture_codon_tree(tree, br_reg, r2, t2, {0.40, 0.40, 0.20}, pi_sense, gc, 70, 4102ULL);
    Alignment full = concat_alignments(d1, d2, gc);

    RELAXSettings rset;
    rset.test_branch_regex = "FG";
    rset.domains_spec = "N_term:1-70,C_term:71-140";
    rset.branch_length_mode = RELAXBranchLengthMode::Scaled;
    rset.verbose = false;
    RELAXAnalyzer ran(tree, full, rset);
    auto res = ran.run();
    const auto& da = res.domain_analysis;

    std::cout << "  [4A] enabled=" << da.enabled << ", K_N=" << (da.domains.size() > 0 ? da.domains[0].k : -1.0)
              << ", K_C=" << (da.domains.size() > 1 ? da.domains[1].k : -1.0)
              << ", het_LRT=" << da.heterogeneity_lrt << ", het_p=" << da.heterogeneity_p_value << "\n";
    check(da.enabled && da.num_domains == 2, "4A: domain analysis enabled with 2 domains");
    check(da.domains[0].k < 0.65, "4A: N_term domain detects relaxation (K < 0.65)");
    check(da.domains[1].k > 1.35, "4A: C_term domain detects intensification (K > 1.35)");
    check(da.heterogeneity_lrt > 6.63 && da.domains_decoupled, "4A: heterogeneity LRT > 6.63 detects decoupling");
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4B-1: code-scan --terminal-boundary auto & +2 ATG overlap audit
// ---------------------------------------------------------------------------
static void test_4b1_code_scan_terminal_boundary() {
    auto gc = GeneticCode::universal();
    Tree tree = Tree::from_newick(
        "(((F1{FG}:0.12,F2{FG}:0.12){FG}:0.10,(F3{FG}:0.12,F4{FG}:0.12){FG}:0.10){FG}:0.08,"
        "((B1:0.12,B2:0.12):0.10,(B3:0.12,B4:0.12):0.10):0.08);"
    );
    tree.compute_post_order();
    auto br_reg = mark_tagged_branches(tree, "FG");
    Eigen::Matrix<Scalar, 3, 4> pos_freqs;
    Vector pi_sense;
    make_uniform_f3x4(gc, pos_freqs, pi_sense);
    MG94Parameters mp;
    mp.alpha = 1.0; mp.beta = 0.25; mp.theta_CT = 1.0; mp.theta_AC = 0.5;
    mp.theta_AT = 0.5; mp.theta_CG = 0.5; mp.theta_GT = 0.5;
    MG94Matrix mm;
    mm.update(mp, pos_freqs, pi_sense, *gc);
    Alignment core = simulate_codon_tree(tree, br_reg, {&mm}, pi_sense, gc, 60, 4201ULL);

    std::vector<std::pair<std::string, std::string>> seqs;
    for (const auto& s : core.sequences) {
        std::string full = s.raw_seq;
        if (!s.name.empty() && s.name[0] == 'F') {
            full += "TGATGAGCGTTTAGA"; // col 61=TGA overlapping +2 ATG (A+TG), 4 post-tail codons
        } else {
            full += "TAA------------"; // col 61=canonical TAA, 4 post-tail gap codons
        }
        seqs.emplace_back(s.name, full);
    }
    Codon64Alignment c64 = Codon64Alignment::from_raw_sequences(seqs);
    CodeScanSettings css;
    css.base_code = "Universal";
    css.branch_code_spec = "FG:TGA=W";
    css.terminal_boundary_spec = "auto";
    css.null_controls = 0;
    css.quiet = true;
    auto res = CodeScanAnalyzer::run(c64, tree, css);
    const auto& tb = res.terminal_boundary_audit;

    std::cout << "  [4B-1] enabled=" << tb.enabled << ", bnd=" << tb.boundary_start_1based
              << "-" << tb.boundary_end_1based << ", post_tail=" << tb.post_tail_codons
              << ", +2_ATG=" << tb.plus2_atg_overlap_count << "\n";
    check(tb.enabled, "4B-1: terminal boundary audit enabled");
    check(tb.boundary_start_1based <= 61 && tb.boundary_end_1based >= 61,
          "4B-1: terminal boundary covers column 61");
    check(tb.post_tail_codons == 4, "4B-1: 4 post-tail codons excluded");
    check(tb.plus2_atg_overlap_count > 0, "4B-1: +2 ATG overlap detected");
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4B-3: WALRUS Stage-0 genetic-code pre-gate (Peritrich TAA/TAG=E)
// ---------------------------------------------------------------------------
static void test_4b3_walrus_stage0_genetic_code_gate() {
    auto peritrich = GeneticCode::from_name("Peritrich-Nuclear");
    Tree tree = Tree::from_newick(
        "(((P1:0.25,P2:0.25):0.18,(P3:0.25,P4:0.25):0.18):0.14,"
        "((P5:0.25,P6:0.25):0.18,(P7:0.25,P8:0.25):0.18):0.14);"
    );
    tree.compute_post_order();
    Eigen::Matrix<Scalar, 3, 4> pos_freqs;
    Vector pi_sense;
    make_uniform_f3x4(peritrich, pos_freqs, pi_sense);
    MG94Parameters mp;
    mp.alpha = 1.0; mp.beta = 0.15; mp.theta_CT = 1.0; mp.theta_AC = 0.5;
    mp.theta_AT = 0.5; mp.theta_CG = 0.5; mp.theta_GT = 0.5;
    MG94Matrix mm;
    mm.update(mp, pos_freqs, pi_sense, *peritrich);
    std::vector<int> br_reg(tree.num_nodes(), 0);
    // Bias root state distribution on first 22 codons toward Peritrich Glu codons (TAA/TAG/GAA/GAG)
    Vector pi_glu = Vector::Constant(peritrich->num_sense_codons, 1e-4);
    for (int s = 0; s < peritrich->num_sense_codons; ++s) {
        if (peritrich->sense_codon_aa[s] == 'E') pi_glu(s) = 0.25;
    }
    pi_glu /= pi_glu.sum();

    Alignment glu_part = simulate_codon_tree(tree, br_reg, {&mm}, pi_glu, peritrich, 24, 4301ULL);
    Alignment rest_part = simulate_codon_tree(tree, br_reg, {&mm}, pi_sense, peritrich, 66, 4302ULL);
    Alignment aln = concat_alignments(glu_part, rest_part, peritrich);

    std::vector<std::pair<std::string, std::string>> raw_pairs;
    for (const auto& s : aln.sequences) raw_pairs.emplace_back(s.name, s.raw_seq);

    auto aud_univ = CodeScanAnalyzer::run_stage0_genetic_code_audit(
        raw_pairs, GeneticCode::universal(), tree, false);
    auto aud_cil = CodeScanAnalyzer::run_stage0_genetic_code_audit(
        raw_pairs, GeneticCode::from_name("Ciliate-Nuclear"), tree, false);
    std::cout << "  [4B-3] vs Univ: rec=" << aud_univ.recommended_code << " dBIC=" << aud_univ.delta_bic
              << " | vs Ciliate: rec=" << aud_cil.recommended_code << " dBIC=" << aud_cil.delta_bic << "\n";
    check(aud_univ.conflict_detected && aud_univ.recommended_code == "Peritrich-Nuclear" && aud_univ.delta_bic >= 20.0,
          "4B-3: Universal audit flags Peritrich-Nuclear with dBIC >= 20");
    check(aud_cil.conflict_detected && aud_cil.recommended_code == "Peritrich-Nuclear" && aud_cil.delta_bic >= 20.0,
          "4B-3: Ciliate-Nuclear audit resolves plastic TAA/TAG conflict to Peritrich-Nuclear");

    Alignment aln_wrong;
    for (const auto& s : aln.sequences) aln_wrong.add_sequence(s.name, s.raw_seq);
    aln_wrong.finalize(GeneticCode::universal());
    CharacterizeSettings cs;
    cs.auto_genetic_code = true;
    cs.quiet = true;
    CharacterizeEngine eng(cs);
    auto res = eng.run_from_alignment(aln_wrong, tree);
    check(res.genetic_code_audit.auto_switched, "4B-3: WALRUS --auto-code auto-switched genetic code");
    check(res.genetic_code_name == "Peritrich-Nuclear", "4B-3: WALRUS active genetic code is Peritrich-Nuclear");
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4D-1: FEL invariant-site & synonymous-island cross-annotation
// ---------------------------------------------------------------------------
static void test_4d1_invariant_site_and_island_flag() {
    auto gc = GeneticCode::universal();
    Tree tree = Tree::from_newick(
        "(((A1:0.45,A2:0.45):0.35,(A3:0.45,A4:0.45):0.35):0.30,"
        "(((B1:0.45,B2:0.45):0.35,(B3:0.45,B4:0.45):0.35):0.30,(C1:0.50,C2:0.50):0.35):0.25);"
    );
    tree.compute_post_order();
    Eigen::Matrix<Scalar, 3, 4> pos_freqs;
    Vector pi_sense;
    make_uniform_f3x4(gc, pos_freqs, pi_sense);
    MG94Parameters mp;
    mp.alpha = 1.0; mp.beta = 0.20; mp.theta_CT = 1.0; mp.theta_AC = 0.5;
    mp.theta_AT = 0.5; mp.theta_CG = 0.5; mp.theta_GT = 0.5;
    MG94Matrix mm;
    mm.update(mp, pos_freqs, pi_sense, *gc);
    std::vector<int> br_reg(tree.num_nodes(), 0);
    Alignment base = simulate_codon_tree(tree, br_reg, {&mm}, pi_sense, gc, 90, 4401ULL);

    Alignment aln;
    for (const auto& s : base.sequences) {
        std::string seq = s.raw_seq;
        for (size_t c = 25; c <= 40; ++c) {
            seq[3 * c] = 'G';
            seq[3 * c + 1] = 'C';
            seq[3 * c + 2] = 'T';
        }
        aln.add_sequence(s.name, seq);
    }
    aln.finalize(gc);

    auto fel = FELAnalyzer::create_and_fit(tree, aln);
    fel.run(false, false);

    size_t inv_island_hits = 0;
    for (size_t c = 25; c <= 40; ++c) {
        const auto& sr = fel.site_results[c];
        check(sr.invariant_aa_zero_ds, "4D-1: site inside invariant block flagged invariant_aa_zero_ds");
        check(sr.in_synonymous_island, "4D-1: site inside invariant block flagged in_synonymous_island");
        check(sr.expected_neutral_nonsyn > 3.0, "4D-1: expected_neutral_nonsyn > 3.0 on deep tree");
        inv_island_hits++;
    }
    std::cout << "  [4D-1] flagged=" << inv_island_hits << "/16, E[N_neu]="
              << fel.site_results[30].expected_neutral_nonsyn
              << ", diag='" << fel.site_results[30].invariant_diagnostic << "'\n";
    g_passed++;
}

// ---------------------------------------------------------------------------
// 4D-2: Exact 64x64 Dual-Frame vs Cis-RNA Adjudicator
// ---------------------------------------------------------------------------
static std::string gillespie_evolve_dual_segment(
    const std::string& start_nt,
    double branch_len_subs_per_codon,
    const std::array<int8_t, 64>& tbl,
    double omega0,
    double omega_p1,
    double eps0,
    double eps_p1,
    std::mt19937_64& rng
) {
    // 1D coupled nucleotide CTMC with JC69 neutral mutation rate = 1/3 per nt per unit branch_len
    std::string seq = start_nt;
    const size_t L = seq.size();
    const size_t n_cod = L / 3;
    std::uniform_real_distribution<double> uni(0.0, 1.0);
    auto nt_idx = [](char c) -> int {
        switch (c) {
            case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3;
            default: return 0;
        }
    };
    static constexpr char NUCS[4] = {'A', 'C', 'G', 'T'};
    auto cod_at = [&](const std::string& s, size_t start_pos) -> int {
        return (nt_idx(s[start_pos]) << 4) | (nt_idx(s[start_pos + 1]) << 2) | nt_idx(s[start_pos + 2]);
    };

    double t = 0.0;
    const double base_rate = 1.0 / 3.0; // 3 nt per codon * (1/3) = 1 neutral sub per codon per unit t
    std::vector<double> mut_rates(L * 3, 0.0);
    while (t < branch_len_subs_per_codon) {
        double total_r = 0.0;
        for (size_t pos = 0; pos < L; ++pos) {
            int cur_b = nt_idx(seq[pos]);
            size_t f0_s = (pos / 3) * 3;
            int c0_old = cod_at(seq, f0_s);
            bool has_p1 = (pos >= 1 && ((pos - 1) / 3) * 3 + 3 < L);
            size_t p1_s = has_p1 ? (1 + ((pos - 1) / 3) * 3) : 0;
            int c1_old = has_p1 ? cod_at(seq, p1_s) : -1;

            int slot = 0;
            for (int nb = 0; nb < 4; ++nb) {
                if (nb == cur_b) continue;
                seq[pos] = NUCS[nb];
                int c0_new = cod_at(seq, f0_s);
                double rate = base_rate;
                bool s0_old = (tbl[c0_old] == 10), s0_new = (tbl[c0_new] == 10);
                if (!s0_old && s0_new) rate *= eps0;
                else if (!s0_old && !s0_new && tbl[c0_old] != tbl[c0_new]) rate *= omega0;
                if (has_p1) {
                    int c1_new = cod_at(seq, p1_s);
                    bool s1_old = (tbl[c1_old] == 10), s1_new = (tbl[c1_new] == 10);
                    if (!s1_old && s1_new) rate *= eps_p1;
                    else if (!s1_old && !s1_new && tbl[c1_old] != tbl[c1_new]) rate *= omega_p1;
                }
                mut_rates[pos * 3 + static_cast<size_t>(slot)] = rate;
                total_r += rate;
                slot++;
            }
            seq[pos] = NUCS[cur_b];
        }
        if (total_r <= 1e-12) break;
        double u1 = std::max(1e-15, uni(rng));
        double dt = -std::log(u1) / total_r;
        if (t + dt > branch_len_subs_per_codon) break;
        t += dt;

        double target = uni(rng) * total_r;
        double acc = 0.0;
        bool done = false;
        for (size_t pos = 0; pos < L && !done; ++pos) {
            int cur_b = nt_idx(seq[pos]);
            int slot = 0;
            for (int nb = 0; nb < 4; ++nb) {
                if (nb == cur_b) continue;
                acc += mut_rates[pos * 3 + static_cast<size_t>(slot)];
                if (acc >= target) {
                    seq[pos] = NUCS[nb];
                    done = true;
                    break;
                }
                slot++;
            }
        }
    }
    (void)n_cod;
    return seq;
}

static void test_4d2_dual_frame_vs_cis_rna_adjudicator() {
    auto gc = GeneticCode::universal();
    const auto& tbl = gc->translation_table();
    Tree tree = Tree::from_newick(
        "(((D1:0.35,D2:0.35):0.28,(D3:0.35,D4:0.35):0.28):0.22,"
        "(((D5:0.35,D6:0.35):0.28,(D7:0.35,D8:0.35):0.28):0.22,(D9:0.38,D10:0.38):0.28):0.20);"
    );
    tree.compute_post_order();
    std::vector<int32_t> preorder;
    for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
        preorder.push_back(tree.post_order[static_cast<size_t>(i)]);
    }

    Eigen::Matrix<Scalar, 3, 4> pos_freqs;
    Vector pi_sense;
    make_uniform_f3x4(gc, pos_freqs, pi_sense);
    std::array<Scalar, 64> pi_f3x4{};
    pi_f3x4.fill(1.0 / 64.0);

    // Helper: simulate 75-codon background with Frame-0 omega=0.30, and override window [19..54] (1-based 20-55)
    auto make_bg_codons = [&](uint64_t seed) {
        MG94Parameters mp;
        mp.alpha = 1.0; mp.beta = 0.30;
        MG94Matrix mm;
        mm.update(mp, pos_freqs, pi_sense, *gc);
        std::vector<int> br_reg(tree.num_nodes(), 0);
        return simulate_codon_tree(tree, br_reg, {&mm}, pi_sense, gc, 75, seed);
    };

    // Case 1: Cis-RNA (rho_nt = 0.08, no alt-frame constraint, multiple internal +1/+2 stops)
    {
        Alignment bg = make_bg_codons(4501ULL);
        MG94Parameters mp_rna;
        mp_rna.alpha = 1.0; mp_rna.beta = 0.30;
        MG94Matrix mm_rna;
        mm_rna.update(mp_rna, pos_freqs, pi_sense, *gc);
        Tree rna_tree = tree;
        for (auto& nd : rna_tree.nodes) nd.branch_length *= 0.08;
        std::vector<int> br_reg(rna_tree.num_nodes(), 0);
        // Root codons rich in +1/+2 stop-inducing motifs (e.g. ATA, CTA, TTA followed by A/G)
        Vector pi_stop_alt = Vector::Constant(gc->num_sense_codons, 1e-4);
        for (int s = 0; s < gc->num_sense_codons; ++s) {
            const std::string& cs = gc->sense_codons[static_cast<size_t>(s)];
            if (cs == "TTA" || cs == "CTA" || cs == "ATA" || cs == "GTA" || cs == "AAA" || cs == "GAA") {
                pi_stop_alt(s) = 1.0;
            }
        }
        pi_stop_alt /= pi_stop_alt.sum();
        Alignment rna_seg = simulate_codon_tree(rna_tree, br_reg, {&mm_rna}, pi_stop_alt, gc, 36, 4502ULL);

        Alignment aln;
        for (size_t t = 0; t < bg.num_taxa; ++t) {
            std::string seq = bg.sequences[t].raw_seq;
            seq.replace(19 * 3, 36 * 3, rna_seg.sequences[t].raw_seq);
            aln.add_sequence(bg.sequences[t].name, seq);
        }
        aln.finalize(gc);

        DualFrameSettings dfs;
        dfs.window_spec = "20-55";
        dfs.quiet = true;
        auto res = DualFrameAnalyzer::run_from_alignment(aln, tree, dfs);
        check(res.windows.size() == 1, "4D-2 Cis-RNA: 1 window evaluated");
        const auto& w = res.windows[0];
        std::cout << "  [4D-2 Cis-RNA] call='" << w.call << "', rho=" << w.rho_rna
                  << ", LRT_rna=" << w.lrt_rna_vs_f0 << ", dLL(Dual-RNA)=" << w.dll_dual_minus_rna
                  << ", alt_sf=" << w.alt_stop_free_fraction << "\n";
        check(w.lrt_rna_vs_f0 > 6.63, "4D-2 Cis-RNA: strong RNA vs Frame-0 signal");
        check(w.dll_dual_minus_rna <= 1.0, "4D-2 Cis-RNA: Dual model does not beat Cis-RNA");
        check(w.call == "Cis-RNA / Regulatory Element", "4D-2 Cis-RNA: exact Cis-RNA classification");
    }

    // Case 2: True +1 dual-coding segment evolved with coupled 1D Gillespie CTMC (omega0=0.35, omega_+1=0.06)
    {
        Alignment bg = make_bg_codons(4510ULL);
        std::mt19937_64 rng(4511ULL);
        // Build a stop-free root nucleotide segment of 36*3 = 108 nt in BOTH Frame 0 and Frame +1
        static constexpr const char* SAFE_PAIR_CODONS[] = {"GCT", "GCC", "GGT", "GGC", "ACC", "TCC", "CCT", "CCC", "CAG", "GAG"};
        std::string root_seg;
        std::uniform_int_distribution<size_t> pick(0, 9);
        for (size_t c = 0; c < 36; ++c) {
            root_seg += SAFE_PAIR_CODONS[pick(rng)];
        }
        std::vector<std::string> node_seg(tree.num_nodes());
        node_seg[static_cast<size_t>(tree.root_id)] = root_seg;
        for (int32_t nid : preorder) {
            if (nid == tree.root_id) continue;
            int32_t pid = tree.nodes[nid].parent_id;
            node_seg[static_cast<size_t>(nid)] = gillespie_evolve_dual_segment(
                node_seg[static_cast<size_t>(pid)],
                tree.nodes[nid].branch_length * 1.4,
                tbl, 0.35, 0.06, 1e-4, 1e-4, rng);
        }

        Alignment aln;
        for (size_t t = 0; t < bg.num_taxa; ++t) {
            std::string nm = bg.sequences[t].name;
            std::string seq = bg.sequences[t].raw_seq;
            for (const auto& nd : tree.nodes) {
                if (nd.is_leaf && nd.name == nm) {
                    seq.replace(19 * 3, 36 * 3, node_seg[static_cast<size_t>(nd.id)]);
                    break;
                }
            }
            aln.add_sequence(nm, seq);
        }
        aln.finalize(gc);

        DualFrameSettings dfs;
        dfs.window_spec = "20-55";
        dfs.quiet = true;
        auto res = DualFrameAnalyzer::run_from_alignment(aln, tree, dfs);
        check(res.windows.size() == 1, "4D-2 Dual: 1 window evaluated");
        const auto& w = res.windows[0];
        std::cout << "  [4D-2 Dual +1] call='" << w.call << "', frame=" << w.best_alt_frame
                  << ", w_alt=" << w.omega_alt << ", LRT_sf=" << w.lrt_dual_vs_stopfree
                  << ", dAICc(RNA-Dual)=" << w.delta_aicc_rna_minus_dual
                  << ", odd=" << w.dll_odd_dual_minus_rna << ", even=" << w.dll_even_dual_minus_rna << "\n";
        check(w.best_alt_frame == "+1", "4D-2 Dual: selects +1 frame");
        check(w.omega_alt < 0.5, "4D-2 Dual: recovers purifying +1 omega < 0.5");
        check(w.lrt_dual_vs_stopfree > 3.84, "4D-2 Dual: rejects M2_StopFree");
        check(w.delta_aicc_rna_minus_dual > 4.0, "4D-2 Dual: beats Cis-RNA by dAICc > 4");
        check(w.call == "Dual-Coding (+1)", "4D-2 Dual: exact Dual-Coding (+1) call");
    }
    g_passed++;
}

int main() {
    std::cout << "Running Wave 4 Extensions Verification Suite...\n";
    test_4e1_relax_k50_ridge_stabilization();
    test_4e2_fasta_header_branch_tag_reconciliation();
    test_4e3_short_diverged_uorf_walrus();
    test_4e4_short_cli_flags();
    test_4a_domain_partitioned_relax();
    test_4b1_code_scan_terminal_boundary();
    test_4b3_walrus_stage0_genetic_code_gate();
    test_4d1_invariant_site_and_island_flag();
    test_4d2_dual_frame_vs_cis_rna_adjudicator();
    std::cout << "ALL " << g_passed << "/9 WAVE 4 TESTS PASSED.\n";
    return 0;
}
