#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/joint_align.hpp"
#include "hyphy/analyses/mss.hpp"
#include "hyphy/analyses/prime.hpp"
#include "hyphy/analyses/relax.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/genetic_code.hpp"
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

static bool throws_containing(const std::function<void()>& fn, const std::string& needle = "") {
    try {
        fn();
    } catch (const std::exception& e) {
        if (needle.empty()) return true;
        return std::string(e.what()).find(needle) != std::string::npos;
    }
    return false;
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
            int32_t pid = tree.nodes[static_cast<size_t>(nid)].parent_id;
            int ps = states[static_cast<size_t>(pid)][c];
            Vector row = P_mats[static_cast<size_t>(nid)].row(ps).transpose();
            states[static_cast<size_t>(nid)][c] = sample_vec(row);
        }
    }

    Alignment aln;
    for (size_t nid = 0; nid < N_nodes; ++nid) {
        if (!tree.nodes[nid].is_leaf) continue;
        std::string seq;
        seq.reserve(num_codons * 3);
        for (size_t c = 0; c < num_codons; ++c) {
            seq += gc->sense_codons[static_cast<size_t>(states[nid][c])];
        }
        aln.add_sequence(tree.nodes[nid].name, seq);
    }
    aln.finalize(gc);
    return aln;
}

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
        P_mats[nid] = regimes[static_cast<size_t>(rid)].transition_matrix(
            std::max(0.0, static_cast<double>(tree.nodes[nid].branch_length)));
    }

    std::vector<int32_t> preorder;
    for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
        preorder.push_back(tree.post_order[static_cast<size_t>(i)]);
    }

    std::vector<std::vector<int>> states(N_nodes, std::vector<int>(num_codons, 0));
    for (size_t c = 0; c < num_codons; ++c) {
        states[static_cast<size_t>(tree.root_id)][c] = sample_cat(regimes[0].pi);
        for (int32_t nid : preorder) {
            if (nid == tree.root_id) continue;
            int32_t pid = tree.nodes[static_cast<size_t>(nid)].parent_id;
            int ps = states[static_cast<size_t>(pid)][c];
            Eigen::Matrix<double, 64, 1> row = P_mats[static_cast<size_t>(nid)].row(ps).transpose();
            states[static_cast<size_t>(nid)][c] = sample_cat(row);
        }
    }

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

static void test_1_prime_branches_fg() {
    auto gc = GeneticCode::universal();
    const int S = gc->num_sense_codons;
    std::string nwk =
        "((((F1:0.25,F2:0.25){FG}:0.20,F3:0.25){FG}:0.20,((F4:0.25,F5:0.25){FG}:0.20,F6:0.25){FG}:0.20){FG}:0.15,"
        "(((B1:0.25,B2:0.25):0.20,B3:0.25):0.20,((B4:0.25,B5:0.25):0.20,B6:0.25):0.20):0.15);";
    Tree tree = Tree::from_newick(nwk, /*keep_rooted=*/true);
    std::vector<int> br(tree.num_nodes(), 0);
    for (const auto& nd : tree.nodes) {
        if (nd.id != tree.root_id && nd.model_tag == "FG") br[static_cast<size_t>(nd.id)] = 1;
    }
    // Propagate FG down into unlabeled tips under tagged clades for simulation
    for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
        int32_t nid = tree.post_order[static_cast<size_t>(i)];
        if (br[static_cast<size_t>(nid)] == 1) {
            for (int32_t ch : tree.nodes[static_cast<size_t>(nid)].children) {
                br[static_cast<size_t>(ch)] = 1;
            }
        }
    }
    // Re-tag all FG leaves explicitly in a fresh tree copy so test_branches="FG" matches them cleanly
    for (auto& nd : tree.nodes) {
        if (nd.id != tree.root_id && br[static_cast<size_t>(nd.id)] == 1) nd.model_tag = "FG";
    }

    auto props = PropertyDatabase::get_predefined_properties("5PROP");
    const size_t K = props.size();
    std::vector<Matrix> diffs(K, Matrix::Zero(S, S));
    for (size_t k = 0; k < K; ++k) {
        for (int u = 0; u < S; ++u) {
            int iu = aa_char_to_index(gc->sense_codon_aa[static_cast<size_t>(u)]);
            for (int v = 0; v < S; ++v) {
                int iv = aa_char_to_index(gc->sense_codon_aa[static_cast<size_t>(v)]);
                if (iu >= 0 && iv >= 0) {
                    diffs[k](u, v) = std::abs(props[k].z_scores[static_cast<size_t>(iu)] -
                                              props[k].z_scores[static_cast<size_t>(iv)]);
                }
            }
        }
    }
    GTRParameters gtr;
    Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    Vector pi = Vector::Constant(S, 1.0 / static_cast<Scalar>(S));

    PRIMEMatrix pm_bg, pm_fg;
    std::vector<Scalar> lam_bg(K, 0.0);
    std::vector<Scalar> lam_fg(K, 0.0);
    lam_fg[2] = -3.5; // strong diversifying Hydrophobicity turnover on FG
    pm_bg.update(1.0, 0.8, lam_bg, diffs, gtr, pf, pi, *gc, 8.0);
    pm_fg.update(1.0, 2.5, lam_fg, diffs, gtr, pf, pi, *gc, 8.0);

    Alignment aln = simulate_codon_tree(tree, br, {&pm_bg, &pm_fg}, pi, gc, 80, 2026ULL);

    PRIMESettings ps;
    ps.property_set = "5PROP";
    ps.shrinkage_lambda = 0.2;
    ps.test_branches = "FG";
    auto pa = PRIMEAnalyzer::create_and_fit(tree, aln, ps);
    check(pa.num_tested > 0 && pa.num_background > 0,
          "PRIME --branches FG must select non-empty FG and BG partitions");
    auto res = pa.run(nullptr, false, false);

    Scalar max_abs_lam = 0.0;
    size_t pos_lrt_sites = 0;
    for (const auto& sr : res.site_results) {
        check(sr.log_l_alt >= sr.log_l_fel - 1e-6, "PRIME violated log_l_alt >= log_l_fel");
        if (sr.omnibus_lrt > 1e-4) pos_lrt_sites++;
        for (const auto& p : sr.properties) {
            max_abs_lam = std::max(max_abs_lam, std::abs(p.lambda));
        }
    }
    check(max_abs_lam > 0.2, "PRIME --branches FG lambdas collapsed (max |lambda|=" + std::to_string(max_abs_lam) + ")");
    check(pos_lrt_sites > 10, "PRIME --branches FG produced too few positive-LRT sites: " + std::to_string(pos_lrt_sites));

    PRIMESettings ps_bad = ps;
    ps_bad.test_branches = "NO_SUCH_TAG";
    check(throws_containing([&]() { (void)PRIMEAnalyzer(tree, aln, MG94Parameters{}, ps_bad); }, "No branches matched"),
          "PRIME must throw on unmatched --branches tag");

    PRIMESettings ps_all = ps;
    ps_all.test_branches = "All-Branches";
    PRIMEAnalyzer pa_all(tree, aln, MG94Parameters{}, ps_all);
    check(pa_all.num_background == 0 && pa_all.num_tested == tree.num_nodes() - 1,
          "PRIME --branches All-Branches must select all branches even on {FG}-tagged trees");

    std::cout << "[PASS] Wave 3.1: PRIME --branches FG selection & non-zero inference (tested="
              << pa.num_tested << ", bg=" << pa.num_background << ", max|lambda|=" << max_abs_lam
              << ", pos_LRT_sites=" << pos_lrt_sites << ")\n";
    g_passed++;
}

static void test_2_mss_small_clade_convergence() {
    auto gc = GeneticCode::universal();
    const int S = gc->num_sense_codons;
    std::string nwk = "(((T1:0.25,T2:0.25):0.18,T3:0.30):0.15,((T4:0.25,T5:0.25):0.18,T6:0.30):0.15);";
    Tree tree = Tree::from_newick(nwk, /*keep_rooted=*/true);
    std::vector<int> br(tree.num_nodes(), 0);

    MSSPartition synrev_part = MSSPartition::build("SynREV", *gc);
    std::vector<Scalar> true_rates(synrev_part.num_classes(), 1.0);
    for (size_t k = 0; k < synrev_part.num_classes(); ++k) {
        if (synrev_part.class_names[k] == "AA_L") true_rates[k] = 0.2;
        else if (synrev_part.class_names[k] == "AA_S") true_rates[k] = 2.8;
        else if (synrev_part.class_names[k] == "AA_G") true_rates[k] = 0.25;
        else if (synrev_part.class_names[k] == "AA_V") true_rates[k] = 2.5;
    }
    auto pair_mat = synrev_part.expand_to_matrix(S, true_rates);

    MG94Parameters mg_p;
    mg_p.alpha = 1.0;
    mg_p.beta = 0.25;
    mg_p.syn_pair_rates = &pair_mat;
    Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    Vector pi = Vector::Constant(S, 1.0 / static_cast<Scalar>(S));
    MG94Matrix mg;
    mg.update(mg_p, pf, pi, *gc);
    Alignment aln = simulate_codon_tree(tree, br, {&mg}, pi, gc, 500, 199ULL);

    {
        MSSAnalyzer ma(gc);
        ma.add_dataset("sim_n6_synrev", tree, aln, false);
        MSSSettings ms;
        ms.model_type = "SynREV";
        auto res = ma.run(ms);
        Scalar max_dev = 0.0;
        bool all_se_10 = true;
        for (const auto& r : res.rates) {
            max_dev = std::max(max_dev, std::abs(r.rate - 1.0));
            if (std::abs(r.std_error - 10.0) > 1e-6) all_se_10 = false;
        }
        check(res.mss_log_l > res.baseline_log_l + 3.0,
              "MSS SynREV failed to improve logL on N=6 biased alignment (dLL=" +
              std::to_string(res.mss_log_l - res.baseline_log_l) + ")");
        check(max_dev > 0.25, "MSS SynREV rates froze near 1.0 (max_dev=" + std::to_string(max_dev) + ")");
        check(!all_se_10, "MSS SynREV SEs are uniformly stuck at 10.0");
        std::cout << "[PASS] Wave 3.2a: MSS SynREV N=6 convergence (dLL="
                  << (res.mss_log_l - res.baseline_log_l) << ", max|r-1|=" << max_dev << ")\n";
    }
    {
        MSSAnalyzer ma_c(gc);
        ma_c.add_dataset("sim_n6_synrevcodon", tree, aln, false);
        MSSSettings ms_c;
        ms_c.model_type = "SynREVCodon";
        ms_c.compute_ci = false;
        ms_c.compute_lrt = false;
        auto res_c = ma_c.run(ms_c);
        Scalar max_dev = 0.0;
        for (const auto& r : res_c.rates) max_dev = std::max(max_dev, std::abs(r.rate - 1.0));
        check(res_c.mss_log_l > res_c.baseline_log_l + 3.0,
              "MSS SynREVCodon failed to improve logL on N=6 alignment (dLL=" +
              std::to_string(res_c.mss_log_l - res_c.baseline_log_l) + ")");
        check(max_dev > 0.2, "MSS SynREVCodon rates froze near 1.0");
        std::cout << "[PASS] Wave 3.2b: MSS SynREVCodon N=6 convergence (dLL="
                  << (res_c.mss_log_l - res_c.baseline_log_l) << ", max|r-1|=" << max_dev << ")\n";
    }
    {
        std::string nwk_sh = "(((S1:0.01,S2:0.01):0.01,S3:0.01):0.01,(S4:0.01,S5:0.01):0.01);";
        Tree t_sh = Tree::from_newick(nwk_sh, true);
        std::vector<int> br_sh(t_sh.num_nodes(), 0);
        Alignment aln_sh = simulate_codon_tree(t_sh, br_sh, {&mg}, pi, gc, 40, 200ULL);
        MSSAnalyzer ma_sh(gc);
        ma_sh.add_dataset("shallow_n5", t_sh, aln_sh, false);
        MSSSettings ms_sh;
        ms_sh.model_type = "SynREVCodon";
        ms_sh.compute_ci = false;
        ms_sh.compute_lrt = false;
        auto res_sh = ma_sh.run(ms_sh);
        check(res_sh.low_synonymous_power_warning,
              "Expected low_synonymous_power_warning == true on shallow N=5 SynREVCodon alignment");
        std::cout << "[PASS] Wave 3.2c: MSS low synonymous depth warning (syn_subs="
                  << res_sh.total_synonymous_substitutions << ", per_class=" << res_sh.syn_subs_per_free_class << ")\n";
    }
    g_passed++;
}

static void test_3_no_html_cli_parity() {
    CommonCLIOptions opts;
    const char* argv_c[] = {"hyphy3", "--html", "foo.html", "--no-html"};
    int argc = 4;
    for (int i = 1; i < argc; ++i) {
        auto st = parse_common_cli_arg(i, argc, const_cast<char**>(argv_c), opts);
        check(st == CommonArgParseStatus::Handled, "parse_common_cli_arg failed to handle --html/--no-html");
    }
    check(opts.html_file.empty(), "--no-html must clear opts.html_file");
    std::cout << "[PASS] Wave 3.3: Universal --no-html CLI parsing\n";
    g_passed++;
}

static void test_4_exact_alignment_diagnostics() {
    auto gc = GeneticCode::universal();
    {
        Alignment aln;
        aln.add_sequence("TaxonA", "ATGAAATGCGGG");
        aln.add_sequence("TaxonBadLen", "ATGAAATGC");
        check(throws_containing([&]() { aln.finalize(gc); }, "unequal lengths") &&
              throws_containing([&]() { aln.finalize(gc); }, "TaxonBadLen") &&
              throws_containing([&]() { aln.finalize(gc); }, "9"),
              "Alignment::finalize unequal-length error must include taxon name, length, and 'unequal lengths'");
    }
    {
        Alignment aln;
        aln.add_sequence("Seq1", std::string(32, 'A'));
        aln.add_sequence("Seq2", std::string(32, 'A'));
        check(throws_containing([&]() { aln.finalize(gc); }, "multiple of 3") &&
              throws_containing([&]() { aln.finalize(gc); }, "remainder 2 mod 3"),
              "Alignment::finalize modulo-3 error must include 'multiple of 3' and 'remainder 2 mod 3'");
    }
    std::cout << "[PASS] Wave 3.4: Exact taxon/length/mod-3 alignment error messages\n";
    g_passed++;
}

static void test_5_relax_ref_bg_and_quality_audit() {
    auto gc = GeneticCode::universal();
    std::string nwk = "((F1{FG}:0.1,F2{FG}:0.1){FG}:0.05,((R1:0.1,R2:0.1):0.05,R3:0.1):0.05);";
    Tree tree = Tree::from_newick(nwk, /*keep_rooted=*/true);

    // 20-codon conserved alignment
    const std::string base_cds =
        "ATGAAAGCTGACTTTGGTCACATCAAGCTGAACCCTCGTTCTACCGTTTGGTACGTGGAATTC"; // 63 nt = 21 codons
    // Create a +1 frameshifted 14-codon stretch in F2 by inserting 1 nt and dropping 1 nt 42 nt later
    std::string f2_fs = base_cds;
    f2_fs.replace(6, 42, "A" + base_cds.substr(6, 41));
    // Ensure no stop codons in the frameshifted window; replace any stop triplet in F2 with "GCT"
    for (size_t c = 0; c < f2_fs.size() / 3; ++c) {
        if (gc->is_stop_triplet(f2_fs[3 * c], f2_fs[3 * c + 1], f2_fs[3 * c + 2])) {
            f2_fs.replace(3 * c, 3, "GCT");
        }
    }
    // Truncate F1 to < 35% coverage (keep first 6 codons, gap remaining 15)
    std::string f1_trunc = base_cds.substr(0, 18) + std::string(45, '-');

    Alignment aln;
    aln.add_sequence("F1", f1_trunc);
    aln.add_sequence("F2", f2_fs);
    aln.add_sequence("R1", base_cds);
    aln.add_sequence("R2", base_cds);
    aln.add_sequence("R3", base_cds);
    aln.finalize(gc);

    RELAXSettings rs;
    rs.reference_branch_regex = "BG";
    auto an = RELAXAnalyzer::create(tree, aln, rs);
    check(!an.test_branch_names.empty() && an.ref_branch_names.size() >= 3,
          "RELAX --reference BG must fall back to untagged complement on {FG}-only trees");

    auto qa = an.audit_alignment_quality();
    check(std::find(qa.low_coverage_test_taxa.begin(), qa.low_coverage_test_taxa.end(), "F1") !=
              qa.low_coverage_test_taxa.end(),
          "RELAX quality_audit must flag truncated Test taxon F1");
    check(std::find(qa.suspect_frameshift_test_taxa.begin(), qa.suspect_frameshift_test_taxa.end(), "F2") !=
              qa.suspect_frameshift_test_taxa.end(),
          "RELAX quality_audit must flag frameshifted Test taxon F2");

    RELAXSettings rs_strict = rs;
    rs_strict.min_taxon_coverage = 0.50;
    auto an_strict = RELAXAnalyzer::create(tree, aln, rs_strict);
    check(throws_containing([&]() { (void)an_strict.audit_alignment_quality(); }, "--min-taxon-coverage"),
          "RELAX --min-taxon-coverage must throw on low-coverage taxon F1");

    std::cout << "[PASS] Wave 3.5: RELAX --reference BG complement fallback & mirage quality audit\n";
    g_passed++;
}

static void test_6_code_scan_auto_promote_m3() {
    auto univ = GeneticCode::universal();
    auto fg_gc = GeneticCode::from_name("Universal+TAG=E");
    std::string nwk12 =
        "((((F1:0.15,F2:0.15){FG}:0.12,F3:0.18){FG}:0.12,((F4:0.15,F5:0.15){FG}:0.12,F6:0.18){FG}:0.12){FG}:0.20,"
        "(((B1:0.15,B2:0.15):0.12,B3:0.18):0.12,((B4:0.15,B5:0.15):0.12,B6:0.18):0.12):0.20);";
    Tree t12 = Tree::from_newick(nwk12, true);
    std::vector<int> br12(t12.num_nodes(), 0);
    for (const auto& nd : t12.nodes) {
        if (nd.id != t12.root_id && nd.model_tag == "FG") br12[static_cast<size_t>(nd.id)] = 1;
    }
    for (int i = static_cast<int>(t12.post_order.size()) - 1; i >= 0; --i) {
        int32_t nid = t12.post_order[static_cast<size_t>(i)];
        if (br12[static_cast<size_t>(nid)] == 1) {
            for (int32_t ch : t12.nodes[static_cast<size_t>(nid)].children) br12[static_cast<size_t>(ch)] = 1;
        }
    }

    Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    std::array<Scalar, 64> pi64;
    pi64.fill(1.0 / 64.0);
    Codon64RegimeParams rp;
    rp.omega = 0.25;
    rp.stop_penalty = 1e-3;
    Codon64RegimeEigen bg_r, fg_r;
    bg_r.update(univ->translation_table(), pf, pi64, rp);
    fg_r.update(fg_gc->translation_table(), pf, pi64, rp);

    // GAA = 32 (Glu), GAG = 34 (Glu), TAG = 50 (stop in Universal, Glu in FG)
    std::vector<std::pair<size_t, int>> planted;
    for (size_t k = 0; k < 12; ++k) planted.emplace_back(k * 6, (k % 2 == 0) ? 32 : 34);
    auto sim_aln = simulate_codon64_tree(t12, br12, {bg_r, fg_r}, 100, 291ULL, planted, 32, 50);

    CodeScanSettings cs;
    cs.base_code = "Universal";
    cs.branch_code_spec = ""; // discovery-only (no --branch-code)
    cs.scan_mode = "stops";
    cs.null_controls = 6;
    cs.quiet = true;
    auto res = CodeScanAnalyzer::run(sim_aln, t12, cs);

    check(res.auto_promoted_m3, "code-scan discovery mode must auto-promote top focal hit into M2/M3");
    check(res.promoted_branch_code == "FG:TAG=E",
          "Expected promoted_branch_code 'FG:TAG=E', got '" + res.promoted_branch_code + "'");
    check(res.dll_m3_minus_m1 > 15.0,
          "Expected dLL(M3-M1) > 15.0 after auto-promotion, got " + std::to_string(res.dll_m3_minus_m1));
    check(res.exceeds_all_null_controls, "Promoted TAG=E must exceed all sense-breakage null controls");
    bool saw_e_audit = false;
    for (const auto& sa : res.site_audits) {
        if (sa.map_aa_alt == 'E') { saw_e_audit = true; break; }
    }
    check(saw_e_audit, "Expected site_audits to reconstruct map_aa_alt == 'E' under promoted M3");

    std::cout << "[PASS] Wave 3.6: code-scan auto-M2/M3 discovery promotion ("
              << res.promoted_branch_code << ", dLL=" << res.dll_m3_minus_m1 << ")\n";
    g_passed++;
}

static void test_7_walrus_gate3_divergent_and_gate4_tandem() {
    auto gc = GeneticCode::universal();
    const int S = gc->num_sense_codons;

    // 7a. Deeply divergent homologs (~18-26% AA identity) blocked by default Gate 3, admitted under --divergent
    {
        MG94Parameters mg_p;
        mg_p.alpha = 1.0;
        mg_p.beta = 0.5;
        Eigen::Matrix<Scalar, 3, 4> pf = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
        Vector pi = Vector::Constant(S, 1.0 / static_cast<Scalar>(S));
        MG94Matrix mg;
        mg.update(mg_p, pf, pi, *gc);

        bool found_twilight = false;
        std::string last_diag;
        // Sweep realistic deep-divergence branch scales to hit the Gate 3 twilight zone (Z in [2.8, 4.5))
        for (double bl : {0.20, 0.24, 0.28, 0.32, 0.36, 0.40, 0.45}) {
            if (found_twilight) break;
            std::ostringstream nwk_ss;
            nwk_ss << "(((D1:" << bl << ",D2:" << bl << "):" << (bl * 0.7) << ",D3:" << (bl * 1.1) << "):" << (bl * 0.6)
                   << ",((D4:" << bl << ",D5:" << bl << "):" << (bl * 0.7) << ",D6:" << (bl * 1.1) << "):" << (bl * 0.6) << ");";
            Tree tree = Tree::from_newick(nwk_ss.str(), true);
            std::vector<int> br(tree.num_nodes(), 0);
            for (uint64_t seed = 310; seed < 322; ++seed) {
                Alignment a = simulate_codon_tree(tree, br, {&mg}, pi, gc, 120, seed);
                std::vector<Sequence> cand = a.sequences;
                JointAlignSettings js_def;
                js_def.quiet = true;
                bool threw_def = false;
                std::string def_msg;
                try {
                    auto [adm0, rep0] = JointAlignEngine::triage_and_admit_unaligned_sequences(cand, gc, js_def);
                    def_msg = "admitted_def=" + std::to_string(rep0.admitted_sequences) +
                              " Z=" + std::to_string(rep0.median_pairwise_z) +
                              " ID=" + std::to_string(rep0.median_aa_identity);
                } catch (const std::exception& e) {
                    def_msg = e.what();
                    if (def_msg.find("--divergent") != std::string::npos) threw_def = true;
                }
                if (threw_def) {
                    JointAlignSettings js_div;
                    js_div.quiet = true;
                    js_div.divergent_homology_mode = true;
                    js_div.min_homology_z = 2.2;
                    js_div.min_cohort_median_z = 2.8;
                    js_div.min_edge_aa_identity = 0.12;
                    js_div.max_msa_expansion_ratio = 3.0;
                    try {
                        auto [adm, rep] = JointAlignEngine::triage_and_admit_unaligned_sequences(cand, gc, js_div);
                        if (rep.admitted_sequences >= 4) {
                            found_twilight = true;
                            std::cout << "[PASS] Wave 3.7a: WALRUS Gate 3 --divergent rescued deep homologs (bl="
                                      << bl << ", seed=" << seed << ", admitted=" << rep.admitted_sequences
                                      << "/6, median_Z=" << rep.median_pairwise_z
                                      << ", median_ID=" << rep.median_aa_identity << ")\n";
                            break;
                        }
                        last_diag = "bl=" + std::to_string(bl) + " div_admitted=" + std::to_string(rep.admitted_sequences) +
                                    " Z=" + std::to_string(rep.median_pairwise_z) + " ID=" + std::to_string(rep.median_aa_identity);
                    } catch (const std::exception& e) {
                        last_diag = "bl=" + std::to_string(bl) + " div_err=" + e.what();
                    }
                } else {
                    last_diag = "bl=" + std::to_string(bl) + " def=" + def_msg;
                }
            }
        }
        check(found_twilight, "Failed to verify Gate 3 --divergent rescue across deep-homolog simulation seeds; last: " + last_diag);
    }

    // 7b. Genuine self-homologous tandem domain duplication (A + A') admitted automatically at Gate 4
    {
        std::string cd2_path = std::string(HYPHY3_SOURCE_DIR) + "/benchmarks/data/cd2.fna";
        auto full_cohort = JointAlignEngine::load_unaligned_fasta(cd2_path, gc);
        check(full_cohort.size() >= 6, "cd2.fna needs >= 6 sequences");
        std::vector<Sequence> tandem(full_cohort.begin(), full_cohort.begin() + 6);
        // Duplicate the core CDS on 2 taxa with light synonymous/conservative substitutions (genuine tandem repeat)
        for (size_t idx : {size_t(4), size_t(5)}) {
            std::string copy = tandem[idx].raw_seq;
            for (size_t pos = 2; pos < copy.size(); pos += 30) {
                copy[pos] = (copy[pos] == 'A') ? 'G' : 'A';
            }
            tandem[idx].raw_seq += copy;
        }
        JointAlignSettings js_def;
        js_def.quiet = true;
        js_def.em_iterations = 1;
        js_def.enable_coupled_topology_search = false;
        JointAlignEngine eng(js_def);
        auto res = eng.run_from_unaligned(tandem);
        check(res.admission_report.admitted_sequences == 6,
              "Gate 4 self-tandem duplication should admit all 6 taxa under default max_msa_expansion_ratio=2.0");
        check(res.map_alignment.num_codons > 200,
              "Expected expanded tandem alignment (> 200 codons)");
        std::cout << "[PASS] Wave 3.7b: WALRUS Gate 4 admitted genuine self-homologous tandem duplication ("
                  << res.map_alignment.num_codons << " codons, admitted=6/6)\n";
    }
    g_passed++;
}

int main() {
    test_1_prime_branches_fg();
    test_2_mss_small_clade_convergence();
    test_3_no_html_cli_parity();
    test_4_exact_alignment_diagnostics();
    test_5_relax_ref_bg_and_quality_audit();
    test_6_code_scan_auto_promote_m3();
    test_7_walrus_gate3_divergent_and_gate4_tandem();
    std::cout << "\nAll " << g_passed << "/7 Wave 3 Audit Fix tests PASSED!\n";
    return 0;
}
