#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/analyses/forecast.hpp"

#include <cmath>
#include <fstream>
#include <cstdio>
#include <algorithm>
#include <sstream>
#include <vector>
#include <string>

using namespace hyphy::core;
using namespace hyphy::analyses;

inline std::string resolve_test_path(const std::string& path) {
    if (std::ifstream(path).good()) return path;
    if (std::ifstream("../" + path).good()) return "../" + path;
    if (std::ifstream("../../" + path).good()) return "../../" + path;
    return path;
}

TEST_CASE("FORECAST: Exact Detailed Balance, Stationary Convergence, & Row-Stochasticity") {
    auto code = GeneticCode::universal();
    const int S = code->num_sense_codons;

    Eigen::Matrix<Scalar, 3, 4> pos_nuc_freqs;
    pos_nuc_freqs << 0.30, 0.20, 0.28, 0.22,
                     0.26, 0.24, 0.19, 0.31,
                     0.18, 0.32, 0.30, 0.20;

    Vector codon_freqs(S);
    Scalar csum = 0.0;
    for (int u = 0; u < S; ++u) {
        const auto& s = code->sense_codons[u];
        auto nuc_i = [](char c) {
            return (c == 'A') ? 0 : (c == 'C') ? 1 : (c == 'G') ? 2 : 3;
        };
        codon_freqs(u) = pos_nuc_freqs(0, nuc_i(s[0])) *
                         pos_nuc_freqs(1, nuc_i(s[1])) *
                         pos_nuc_freqs(2, nuc_i(s[2]));
        csum += codon_freqs(u);
    }
    codon_freqs /= csum;

    GTRParameters gtr;
    gtr.theta_AC = 0.75;
    gtr.theta_AT = 0.45;
    gtr.theta_CG = 0.60;
    gtr.theta_CT = 1.35;
    gtr.theta_GT = 0.55;

    // Non-uniform symmetric SynREVCodon matrix
    MSSPartition part = MSSPartition::build("SynREVCodon", *code);
    std::vector<Scalar> syn_rates(part.num_classes(), 1.0);
    for (size_t k = 0; k < syn_rates.size(); ++k) {
        syn_rates[k] = 0.4 + 0.025 * static_cast<Scalar>(k % 40);
    }
    std::vector<Scalar> flat = part.expand_to_matrix(S, syn_rates);
    Matrix syn_mat(S, S);
    for (int u = 0; u < S; ++u) {
        for (int v = 0; v < S; ++v) syn_mat(u, v) = flat[u * S + v];
    }

    auto props = PropertyDatabase::get_3prop_properties();
    const size_t K = props.size();
    std::vector<Matrix> prop_diffs(K, Matrix::Zero(S, S));
    for (size_t k = 0; k < K; ++k) {
        for (int u = 0; u < S; ++u) {
            int au = aa_char_to_index(code->sense_codon_aa[u]);
            for (int v = 0; v < S; ++v) {
                int av = aa_char_to_index(code->sense_codon_aa[v]);
                prop_diffs[k](u, v) = std::abs(props[k].z_scores[au] - props[k].z_scores[av]);
            }
        }
    }

    // Non-uniform directional AA preference tilt phi_aa
    std::array<Scalar, 20> phi_aa{};
    for (int a = 0; a < 20; ++a) {
        phi_aa[a] = 0.25 + 0.15 * static_cast<Scalar>((a * 7 + 3) % 13);
    }

    std::vector<Scalar> site_lambdas = {1.8, -0.9, 1.2};
    Matrix Q, P_short, P_long;
    Vector pi_star;

    ForecastAnalyzer::build_reversible_site_codon_model(
        S, *code, gtr, pos_nuc_freqs, codon_freqs, syn_mat, prop_diffs,
        1.1, 0.35, site_lambdas, phi_aa, 8.0, 0.10, Q, pi_star, P_short
    );

    // 1. Exact Detailed Balance pi_star(u)*Q(u,v) == pi_star(v)*Q(v,u) across ALL 61x61 pairs
    CHECK(std::abs(pi_star.sum() - 1.0) < 1e-13);
    Scalar max_db_err = 0.0;
    for (int u = 0; u < S; ++u) {
        CHECK(std::abs(Q.row(u).sum()) < 1e-13);
        CHECK(std::abs(P_short.row(u).sum() - 1.0) < 1e-13);
        for (int v = 0; v < S; ++v) {
            Scalar f_uv = pi_star(u) * Q(u, v);
            Scalar f_vu = pi_star(v) * Q(v, u);
            max_db_err = std::max(max_db_err, std::abs(f_uv - f_vu));
            CHECK(P_short(u, v) >= 0.0);
        }
    }
    CHECK(max_db_err < 1e-13);

    // 2. Stationary invariance pi_star^T * P(Delta_t) == pi_star^T
    Vector pushed = P_short.transpose() * pi_star;
    CHECK((pushed - pi_star).cwiseAbs().maxCoeff() < 1e-12);

    // 3. Long-time ergodic convergence P(t -> inf) rows -> pi_star^T
    Matrix Q2;
    Vector pi_star2;
    ForecastAnalyzer::build_reversible_site_codon_model(
        S, *code, gtr, pos_nuc_freqs, codon_freqs, syn_mat, prop_diffs,
        1.1, 0.35, site_lambdas, phi_aa, 8.0, 2000.0, Q2, pi_star2, P_long
    );
    for (int u = 0; u < S; ++u) {
        CHECK((P_long.row(u).transpose() - pi_star).cwiseAbs().maxCoeff() < 1e-10);
    }
}

TEST_CASE("FORECAST: End-to-End DMS & Codon Trajectory Forecasting on cd2.fna") {
    std::string aln_path = resolve_test_path("benchmarks/data/cd2.fna");
    std::string tree_path = resolve_test_path("benchmarks/data/cd2.nwk");

    Alignment aln = Alignment::from_fasta(aln_path);
    Tree tree = Tree::from_newick_file(tree_path);

    ForecastSettings settings;
    settings.branches = "Internal";
    settings.property_set = "3PROP";
    settings.shrinkage_prior = "global";
    settings.shrinkage_lambda = 0.5;
    settings.syn_model = "SynREV";
    settings.ancestral_exponent = 0.5;
    settings.horizon = 0.05;
    settings.reference_taxon = aln.taxon_names.front();

    ForecastAnalyzer analyzer(tree, aln, settings);
    ForecastResult res = analyzer.run(false, false);

    const size_t L = aln.num_codons;
    const int S = static_cast<int>(res.num_sense_codons);
    REQUIRE(res.total_sites == L);
    REQUIRE(res.aa_dms_matrix.rows() == static_cast<Eigen::Index>(L));
    REQUIRE(res.aa_dms_matrix.cols() == 20);
    REQUIRE(res.aa_stationary_matrix.rows() == static_cast<Eigen::Index>(L));
    REQUIRE(res.aa_stationary_matrix.cols() == 20);
    REQUIRE(res.ancestral_aa_matrix.rows() == static_cast<Eigen::Index>(L));
    REQUIRE(res.ancestral_aa_matrix.cols() == 20);
    REQUIRE(res.codon_rate_matrix.rows() == static_cast<Eigen::Index>(L));
    REQUIRE(res.codon_rate_matrix.cols() == S);
    REQUIRE(res.codon_log_prob_matrix.rows() == static_cast<Eigen::Index>(L));
    REQUIRE(res.codon_log_prob_matrix.cols() == S);

    CHECK(res.effective_branches == "Internal");
    CHECK(res.effective_syn_model == "SynREV");
    CHECK(res.global_omega > 0.0);
    CHECK(res.global_lambdas.size() == 3);

    size_t invariant_sites_with_nonconstant_dms = 0;
    size_t sites_with_multistep_prob = 0;

    for (size_t s = 0; s < L; ++s) {
        const auto& sr = res.site_results[s];
        int focal_a = aa_char_to_index(sr.focal_aa);
        REQUIRE(focal_a >= 0);

        // Focal AA DMS shift is identically 0.0
        CHECK(std::abs(res.aa_dms_matrix(s, focal_a)) < 1e-12);

        // Stationary and ancestral AA distributions sum to 1.0
        CHECK(std::abs(res.aa_stationary_matrix.row(s).sum() - 1.0) < 1e-10);
        CHECK(std::abs(res.ancestral_aa_matrix.row(s).sum() - 1.0) < 1e-10);

        // Horizon codon transition probabilities sum to 1.0
        Scalar prob_sum = 0.0;
        for (int c = 0; c < S; ++c) {
            CHECK(std::isfinite(res.codon_log_prob_matrix(s, c)));
            prob_sum += std::exp(res.codon_log_prob_matrix(s, c));
        }
        CHECK(std::abs(prob_sum - 1.0) < 1e-9);

        // Check that invariant sites still receive non-constant within-site 20-AA DMS rankings
        // via hierarchical G-PRIME Empirical Bayes prior inheritance!
        if (sr.beta <= 1e-4) {
            Scalar min_dms = 1e30, max_dms = -1e30;
            for (int a = 0; a < 20; ++a) {
                if (a == focal_a) continue;
                min_dms = std::min(min_dms, res.aa_dms_matrix(s, a));
                max_dms = std::max(max_dms, res.aa_dms_matrix(s, a));
            }
            if (max_dms - min_dms > 1e-3) {
                invariant_sites_with_nonconstant_dms++;
            }
        }

        // Check 2-nt / 3-nt multi-step codons have strictly positive finite-horizon probability
        for (int c = 0; c < S; ++c) {
            if (aln.code->diff_matrix[sr.focal_codon_index][c].num_diffs >= 2) {
                if (res.codon_log_prob_matrix(s, c) > -50.0) {
                    sites_with_multistep_prob++;
                    break;
                }
            }
        }
    }

    CHECK(invariant_sites_with_nonconstant_dms > 0);
    CHECK(sites_with_multistep_prob == L);

    // JSON v3 & TSV serialization check
    nlohmann::json mj = res.to_modern_json(analyzer.tree, aln, Provenance{}, aln_path);
    CHECK(mj["schema_version"] == "3.0.0");
    CHECK(mj["analysis"]["id"] == "forecast");
    CHECK(mj["site_results"]["row_count"] == static_cast<int>(L));
    CHECK(mj["method_results"]["aa_dms_matrix"].size() == L);
    CHECK(mj["method_results"]["codon_log_prob_matrix"].size() == L);

    std::string tmp_dms = "/tmp/hyphy3_test_forecast_dms.tsv";
    std::string tmp_cod = "/tmp/hyphy3_test_forecast_codon.tsv";
    res.write_dms_tsv(tmp_dms);
    res.write_codon_tsv(tmp_cod);
    CHECK(std::ifstream(tmp_dms).good());
    CHECK(std::ifstream(tmp_cod).good());
    std::remove(tmp_dms.c_str());
    std::remove(tmp_cod.c_str());
}

namespace {

std::string read_file_to_str(const std::string& path) {
    std::ifstream ifs(path);
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

double pearson_corr(const std::vector<double>& x, const std::vector<double>& y) {
    if (x.size() != y.size() || x.size() < 2) return 0.0;
    const double n = static_cast<double>(x.size());
    double sx = 0.0, sy = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        sx += x[i];
        sy += y[i];
    }
    const double mx = sx / n;
    const double my = sy / n;
    double num = 0.0, dx2 = 0.0, dy2 = 0.0;
    for (size_t i = 0; i < x.size(); ++i) {
        const double dx = x[i] - mx;
        const double dy = y[i] - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    const double denom = std::sqrt(dx2 * dy2);
    return (denom > 1e-15) ? (num / denom) : 0.0;
}

std::string build_ladder_comb_newick(const std::vector<std::string>& names, double bl) {
    if (names.empty()) return "";
    if (names.size() == 1) {
        std::ostringstream oss;
        oss << names[0] << ":" << bl;
        return oss.str();
    }
    std::ostringstream cur;
    cur << names.back() << ":" << bl;
    std::string acc = cur.str();
    for (size_t i = names.size() - 1; i > 0; --i) {
        std::ostringstream oss;
        oss << "(" << names[i - 1] << ":" << bl << "," << acc << "):" << bl;
        acc = oss.str();
    }
    return acc;
}

std::string extract_fasta_seq(const std::string& fasta_path, const std::string& target_taxon) {
    std::ifstream ifs(fasta_path);
    std::string line, cur_name, seq;
    bool match = false;
    while (std::getline(ifs, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (match && !seq.empty()) return seq;
            cur_name = line.substr(1);
            const size_t sp = cur_name.find_first_of(" \t");
            if (sp != std::string::npos) cur_name = cur_name.substr(0, sp);
            match = (cur_name == target_taxon);
            seq.clear();
        } else if (match) {
            seq += line;
        }
    }
    return match ? seq : std::string();
}

} // namespace

TEST_CASE("FORECAST: Default Settings (MG94, residence_time, exact, aa_horizon_prob_matrix)") {
    std::string aln_path = resolve_test_path("benchmarks/data/cd2.fna");
    std::string tree_path = resolve_test_path("benchmarks/data/cd2.nwk");

    Alignment aln = Alignment::from_fasta(aln_path);
    Tree tree = Tree::from_newick_file(tree_path);

    ForecastSettings settings; // Defaults: syn_model="None", ancestral_weighting="residence_time", compress_identical_tips=true, mode="auto"
    ForecastAnalyzer analyzer(tree, aln, settings);
    ForecastResult res = analyzer.run(false, false);

    CHECK(res.effective_syn_model == "MG94");
    CHECK(res.mss_num_classes == 1);
    CHECK((res.syn_pair_matrix - Matrix::Ones(res.num_sense_codons, res.num_sense_codons)).cwiseAbs().maxCoeff() < 1e-12);
    CHECK(res.effective_ancestral_weighting == "residence_time");
    CHECK(res.effective_mode == "exact");
    CHECK(res.original_taxa_count == aln.num_taxa);
    CHECK(res.compressed_taxa_count == aln.num_taxa);

    Matrix aa_h = res.aa_horizon_prob_matrix();
    CHECK(aa_h.rows() == static_cast<Eigen::Index>(aln.num_codons));
    CHECK(aa_h.cols() == 20);

    std::vector<int> cod_to_aa(res.num_sense_codons, -1);
    for (size_t c = 0; c < res.num_sense_codons; ++c) {
        if (!res.sense_codon_aa[c].empty()) {
            cod_to_aa[c] = aa_char_to_index(res.sense_codon_aa[c][0]);
        }
    }
    for (Eigen::Index s = 0; s < aa_h.rows(); ++s) {
        CHECK(aa_h.row(s).sum() == doctest::Approx(1.0).epsilon(1e-10));
        Eigen::RowVectorXd manual = Eigen::RowVectorXd::Zero(20);
        for (size_t c = 0; c < res.num_sense_codons; ++c) {
            const int a = cod_to_aa[c];
            if (a >= 0 && a < 20) manual(a) += std::exp(res.codon_log_prob_matrix(s, static_cast<Eigen::Index>(c)));
        }
        manual /= manual.sum();
        CHECK((aa_h.row(s) - manual).cwiseAbs().maxCoeff() < 1e-10);
    }
}

TEST_CASE("FORECAST: Opt-In SynREVCodon + Fast Mode Simplex & Detailed Balance Sums") {
    std::string aln_path = resolve_test_path("benchmarks/data/cd2.fna");
    std::string tree_path = resolve_test_path("benchmarks/data/cd2.nwk");

    Alignment aln = Alignment::from_fasta(aln_path);
    Tree tree = Tree::from_newick_file(tree_path);

    ForecastSettings settings;
    settings.syn_model = "SynREVCodon";
    settings.mode = "fast";
    settings.ancestral_weighting = "residence_time";
    settings.branches = "Internal";

    ForecastAnalyzer analyzer(tree, aln, settings);
    ForecastResult res = analyzer.run(false, false);

    CHECK(res.effective_syn_model == "SynREVCodon");
    CHECK(res.mss_num_classes == 67);
    CHECK(res.effective_mode == "fast");
    CHECK((res.syn_pair_matrix - res.syn_pair_matrix.transpose()).cwiseAbs().maxCoeff() < 1e-12);

    CHECK(res.aa_dms_matrix.allFinite());
    CHECK(res.aa_stationary_matrix.allFinite());
    CHECK(res.ancestral_aa_matrix.allFinite());
    CHECK(res.codon_rate_matrix.allFinite());
    CHECK(res.codon_log_prob_matrix.allFinite());

    Matrix aa_h = res.aa_horizon_prob_matrix();
    CHECK(aa_h.allFinite());
    for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(res.total_sites); ++s) {
        CHECK(res.aa_stationary_matrix.row(s).sum() == doctest::Approx(1.0).epsilon(1e-10));
        CHECK(res.ancestral_aa_matrix.row(s).sum() == doctest::Approx(1.0).epsilon(1e-10));
        CHECK(aa_h.row(s).sum() == doctest::Approx(1.0).epsilon(1e-10));
    }
}

TEST_CASE("FORECAST: Test 4A Isolated Stage 5/6 AncAA Comb Invariance (compress_identical_tips=false)") {
    std::string aln_path = resolve_test_path("benchmarks/data/cd2.fna");
    std::string tree_path = resolve_test_path("benchmarks/data/cd2.nwk");

    Alignment orig_aln = Alignment::from_fasta(aln_path);
    Tree orig_tree = Tree::from_newick_file(tree_path);
    for (auto& nd : orig_tree.nodes) {
        nd.model_tag.clear();
        if (nd.id != orig_tree.root_id) {
            nd.branch_length = 0.05 + 0.01 * static_cast<double>(nd.id % 5);
        }
    }
    const std::string base_nwk = orig_tree.to_newick(true);
    orig_tree = Tree::from_newick(base_nwk);

    // Build a 50-leaf zero-length binary comb of ambiguous NNN sequences attached at an internal node
    std::vector<std::string> comb_names;
    for (int i = 0; i < 50; ++i) comb_names.push_back("nnn_comb_" + std::to_string(i));
    const std::string comb_sub = build_ladder_comb_newick(comb_names, 0.0);

    // Find first internal closing paren followed by optional internal label and ':' (excluding root)
    size_t close_pos = base_nwk.find(')');
    REQUIRE(close_pos != std::string::npos);
    size_t colon_pos = base_nwk.find(':', close_pos);
    REQUIRE(colon_pos != std::string::npos);
    int depth = 0;
    size_t open_pos = close_pos;
    for (size_t i = close_pos + 1; i-- > 0;) {
        if (base_nwk[i] == ')') depth++;
        else if (base_nwk[i] == '(') {
            depth--;
            if (depth == 0) {
                open_pos = i;
                break;
            }
        }
    }
    size_t bl_start = colon_pos + 1;
    size_t bl_end = base_nwk.find_first_of(",)", bl_start);
    REQUIRE(bl_end != std::string::npos);
    const std::string inside = base_nwk.substr(open_pos, colon_pos - open_pos);
    const std::string bl_str = base_nwk.substr(bl_start, bl_end - bl_start);
    std::string comb_nwk = base_nwk.substr(0, open_pos) + "(" + inside + ":0.0," + comb_sub + "):" + bl_str + base_nwk.substr(bl_end);

    const std::string tmp_comb_fna = "/tmp/hyphy3_test_4a_comb.fna";
    {
        std::ofstream ofs(tmp_comb_fna);
        ofs << read_file_to_str(aln_path);
        const std::string nnn_seq(3 * orig_aln.num_codons, 'N');
        for (const auto& nm : comb_names) {
            ofs << "\n>" << nm << "\n" << nnn_seq << "\n";
        }
    }
    Alignment comb_aln = Alignment::from_fasta(tmp_comb_fna);
    std::remove(tmp_comb_fna.c_str());
    Tree comb_tree = Tree::from_newick(comb_nwk);

    REQUIRE(comb_tree.num_leaves() == orig_tree.num_leaves() + 50);

    // Shared fixed GTR, CF3x4, PRIME parameters, and Internal branch partition
    const auto& code = *(orig_aln.code ? orig_aln.code : GeneticCode::universal());
    const int S = code.num_sense_codons;
    const size_t L = orig_aln.num_codons;
    std::vector<AminoAcidProperty> props = PropertyDatabase::get_predefined_properties("3PROP");
    const size_t K = props.size();
    std::vector<Matrix> prop_diffs(K, Matrix::Zero(S, S));
    for (size_t k = 0; k < K; ++k) {
        for (int u = 0; u < S; ++u) {
            int au = aa_char_to_index(code.sense_codon_aa[u]);
            for (int v = 0; v < S; ++v) {
                int av = aa_char_to_index(code.sense_codon_aa[v]);
                if (au >= 0 && av >= 0) prop_diffs[k](u, v) = std::abs(props[k].z_scores[au] - props[k].z_scores[av]);
            }
        }
    }

    GTRParameters gtr;
    std::vector<ForecastAnalyzer::PatternSiteStats> site_stats(L);
    std::vector<double> q_vals(L, 0.5);
    for (size_t s = 0; s < L; ++s) {
        site_stats[s].alpha = 1.0 + 0.1 * static_cast<double>(s % 5);
        site_stats[s].beta = 0.4 + 0.05 * static_cast<double>(s % 4);
        site_stats[s].beta_bg = 0.35;
        site_stats[s].lambdas = {0.6, -0.4, 0.2};
    }

    auto make_internal_mask = [](const Tree& t) {
        std::vector<bool> mask(t.num_nodes(), false);
        for (const auto& nd : t.nodes) {
            if (!nd.is_leaf && nd.id != t.root_id) mask[nd.id] = true;
        }
        return mask;
    };
    const auto orig_mask = make_internal_mask(orig_tree);
    const auto comb_mask = make_internal_mask(comb_tree);

    ForecastSettings fs;
    fs.compress_identical_tips = false;
    fs.branches = "Internal";
    fs.property_set = "3PROP";
    fs.syn_model = "None";
    fs.reference_taxon = orig_aln.taxon_names[0];

    const std::vector<double> g_lams = {0.3, -0.2, 0.1};
    const Matrix syn_mat = Matrix::Ones(S, S);

    auto run_stage56 = [&](const Tree& t, const Alignment& a, const std::vector<bool>& mask, const std::string& weighting) {
        std::vector<Vector> pat_cod;
        std::vector<std::array<double, 20>> pat_aa;
        std::vector<int> pat_root;
        ForecastAnalyzer::compute_exact_inside_outside_anc_aa(
            t, a, gtr, prop_diffs, site_stats, mask, true, 0.5, fs.max_bound,
            weighting, pat_cod, pat_aa, pat_root
        );
        int ref_idx = 0;
        return ForecastAnalyzer::assemble_forecast_outputs(
            t, a, fs, "Internal", "MG94", weighting, "exact",
            a.num_taxa, a.num_taxa, ref_idx, fs.reference_taxon,
            gtr, -100.0, -100.0, 200.0, 0.5, g_lams, props, prop_diffs, syn_mat,
            0.0, 0.0, 0.0, 1.0, 1, {"NEUTRAL"}, {1.0},
            site_stats, q_vals, pat_cod, pat_aa, pat_root
        );
    };

    ForecastResult res_orig_rt = run_stage56(orig_tree, orig_aln, orig_mask, "residence_time");
    ForecastResult res_comb_rt = run_stage56(comb_tree, comb_aln, comb_mask, "residence_time");

    CHECK((res_orig_rt.ancestral_aa_matrix - res_comb_rt.ancestral_aa_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((res_orig_rt.aa_dms_matrix - res_comb_rt.aa_dms_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((res_orig_rt.codon_log_prob_matrix - res_comb_rt.codon_log_prob_matrix).cwiseAbs().maxCoeff() < 1e-12);

    ForecastResult res_orig_un = run_stage56(orig_tree, orig_aln, orig_mask, "uniform_nodes");
    ForecastResult res_comb_un = run_stage56(comb_tree, comb_aln, comb_mask, "uniform_nodes");
    double unif_shift = (res_orig_un.ancestral_aa_matrix - res_comb_un.ancestral_aa_matrix).cwiseAbs().maxCoeff();
    CHECK(unif_shift > 0.1);
}

TEST_CASE("FORECAST: Test 4B End-to-End Identical-Tip Comb Invariance (compress_identical_tips=true)") {
    std::string aln_path = resolve_test_path("benchmarks/data/cd2.fna");
    std::string tree_path = resolve_test_path("benchmarks/data/cd2.nwk");

    Alignment orig_aln = Alignment::from_fasta(aln_path);
    Tree orig_tree = Tree::from_newick_file(tree_path);
    for (auto& nd : orig_tree.nodes) nd.model_tag.clear();
    const std::string base_nwk = orig_tree.to_newick(true);
    orig_tree = Tree::from_newick(base_nwk);

    const std::string ref_name = orig_aln.taxon_names[0];
    const std::string ref_seq = extract_fasta_seq(aln_path, ref_name);
    REQUIRE(!ref_seq.empty());

    // Replace ref_name:orig_bl in base_nwk with a 51-tip (ref + 50 clones) 1e-6 binary ladder retaining orig_bl on stem
    size_t pos = base_nwk.find(ref_name + ":");
    REQUIRE(pos != std::string::npos);
    size_t bl_start = pos + ref_name.size() + 1;
    size_t bl_end = base_nwk.find_first_of(",)", bl_start);
    REQUIRE(bl_end != std::string::npos);
    const std::string orig_bl = base_nwk.substr(bl_start, bl_end - bl_start);

    std::vector<std::string> clone_names;
    clone_names.push_back(ref_name);
    for (int i = 0; i < 50; ++i) clone_names.push_back("dup_" + std::to_string(i));
    std::string ladder = build_ladder_comb_newick(clone_names, 1e-6);
    // Replace the outermost trailing ":1e-6" of the ladder with ":orig_bl"
    size_t last_colon = ladder.rfind(':');
    REQUIRE(last_colon != std::string::npos);
    ladder = ladder.substr(0, last_colon + 1) + orig_bl;

    std::string cloned_nwk = base_nwk.substr(0, pos) + ladder + base_nwk.substr(bl_end);
    const std::string tmp_cloned_fna = "/tmp/hyphy3_test_4b_cloned.fna";
    {
        std::ofstream ofs(tmp_cloned_fna);
        ofs << read_file_to_str(aln_path);
        for (int i = 0; i < 50; ++i) {
            ofs << "\n>" << clone_names[static_cast<size_t>(i + 1)] << "\n" << ref_seq << "\n";
        }
    }
    Alignment cloned_aln = Alignment::from_fasta(tmp_cloned_fna);
    std::remove(tmp_cloned_fna.c_str());
    Tree cloned_tree = Tree::from_newick(cloned_nwk);

    ForecastSettings settings;
    settings.compress_identical_tips = true;
    settings.ancestral_weighting = "residence_time";
    settings.syn_model = "None";
    settings.reference_taxon = ref_name;

    ForecastAnalyzer orig_analyzer(orig_tree, orig_aln, settings);
    ForecastResult orig_res = orig_analyzer.run(false, false);

    ForecastAnalyzer cloned_analyzer(cloned_tree, cloned_aln, settings);
    ForecastResult cloned_res = cloned_analyzer.run(false, false);

    CHECK(cloned_res.original_taxa_count == 60);
    CHECK(cloned_res.compressed_taxa_count == 10);
    CHECK(cloned_analyzer.tree.num_leaves() == 60);
    CHECK(cloned_res.resolved_reference_taxon == ref_name);

    nlohmann::json mj = cloned_res.to_modern_json(cloned_analyzer.tree, cloned_aln, Provenance{}, "");
    CHECK(mj["dataset"]["original_taxa_count"] == 60);
    CHECK(mj["dataset"]["compressed_taxa_count"] == 10);

    CHECK((orig_res.aa_dms_matrix - cloned_res.aa_dms_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((orig_res.aa_stationary_matrix - cloned_res.aa_stationary_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((orig_res.ancestral_aa_matrix - cloned_res.ancestral_aa_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((orig_res.site_lambda_matrix - cloned_res.site_lambda_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((orig_res.codon_rate_matrix - cloned_res.codon_rate_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((orig_res.codon_log_prob_matrix - cloned_res.codon_log_prob_matrix).cwiseAbs().maxCoeff() < 1e-12);
    CHECK((orig_res.aa_horizon_prob_matrix() - cloned_res.aa_horizon_prob_matrix()).cwiseAbs().maxCoeff() < 1e-12);
}

TEST_CASE("FORECAST: Zero-Length Uncertain-Branch & Pure Met/Trp Regression in Fast Mode") {
    // 6-taxon synthetic alignment: sites 0-1 invariant ATG (Met) and TGG (Trp),
    // sites 2-7 variable codons, plus a zero-length internal edge above ambiguous/polymorphic tips.
    const std::string tmp_fna = "/tmp/hyphy3_test_met_trp_fast.fna";
    {
        std::ofstream ofs(tmp_fna);
        ofs << ">T1\nATGTGGGCTGTTGACGCTTCTGGTAAGGTT\n"
            << ">T2\nATGTGGGCTGTTGACGCTTCTGGTAAGGTT\n"
            << ">T3\nATGTGGGCTTTCGATGAATTCGGTAAACGT\n"
            << ">T4\nATGTGGGCTTTCGACGCTTCTGGCAAACGT\n"
            << ">T5\nATGTGGNNNTTTGAAGCTTCCGGGAAACGT\n"
            << ">T6\nATGTGGCCAGTTGATGCTTCTGGTAAGTTT\n";
    }
    const std::string nwk = "((T1:0.05,T2:0.05):0.04,((T3:0.06,(T4:0.02,T5:0.02):0.0):0.05,T6:0.07):0.03);";

    Alignment aln = Alignment::from_fasta(tmp_fna);
    std::remove(tmp_fna.c_str());
    Tree tree = Tree::from_newick(nwk);

    ForecastSettings settings;
    settings.mode = "fast";
    settings.compress_identical_tips = false;
    settings.branches = "Internal";
    settings.syn_model = "None";

    ForecastAnalyzer analyzer(tree, aln, settings);
    ForecastResult res = analyzer.run(false, false);

    CHECK(res.effective_mode == "fast");
    CHECK(res.total_sites == 10);
    CHECK(res.aa_dms_matrix.allFinite());
    CHECK(res.aa_stationary_matrix.allFinite());
    CHECK(res.ancestral_aa_matrix.allFinite());
    CHECK(res.site_lambda_matrix.allFinite());
    CHECK(res.codon_rate_matrix.allFinite());
    CHECK(res.codon_log_prob_matrix.allFinite());

    // Conserved 1-codon amino acids Met (ATG, site 0) and Trp (TGG, site 1) must have E_syn == 0 and no phantom beta
    CHECK(res.site_results[0].beta < 1e-6);
    CHECK(res.site_results[1].beta < 1e-6);
    CHECK(std::isfinite(res.site_results[0].effective_omega));
    CHECK(std::isfinite(res.site_results[1].effective_omega));

    // Short-branch 3-nucleotide jump (AAA <-> TTT) across 5e-4 / 1e-6 edges + cloned 1e-6 tip contraction
    const std::string tmp_3nt_fna = "/tmp/hyphy3_test_3nt_jump_fast.fna";
    {
        std::ofstream ofs(tmp_3nt_fna);
        ofs << ">A\nAAAGCTGTTGACGCTTCT\n"
            << ">B\nTTTGCTGTTGACGCTTCT\n"
            << ">B_dup\nTTTGCTGTTGACGCTTCT\n"
            << ">C\nAAAGCTTTCGATGAATTC\n"
            << ">D\nAAAGCTTTCGACGCTTCT\n"
            << ">E\nAAGGCCGTAGATGCTTCT\n";
    }
    const std::string nwk_3nt =
        "((A:1e-6,(B:1e-6,B_dup:1e-6):1e-6):5e-4,((C:0.05,D:0.04):0.03,E:0.06):0.04);";

    Alignment aln_3nt = Alignment::from_fasta(tmp_3nt_fna);
    std::remove(tmp_3nt_fna.c_str());
    Tree tree_3nt = Tree::from_newick(nwk_3nt);

    ForecastSettings settings_3nt;
    settings_3nt.mode = "fast";
    settings_3nt.compress_identical_tips = true;
    settings_3nt.branches = "Internal";
    settings_3nt.syn_model = "None";

    ForecastAnalyzer analyzer_3nt(tree_3nt, aln_3nt, settings_3nt);
    ForecastResult res_3nt = analyzer_3nt.run(false, false);

    CHECK(res_3nt.original_taxa_count == 6);
    CHECK(res_3nt.compressed_taxa_count == 5);
    CHECK(std::isfinite(res_3nt.prime_global_log_l));
    CHECK(res_3nt.prime_global_log_l > -1e6);
    CHECK(res_3nt.aa_dms_matrix.allFinite());
    CHECK(res_3nt.codon_log_prob_matrix.allFinite());
}

TEST_CASE("FORECAST: Fast vs Exact Parity on cd2.fna, adh.fna, and 115-taxon adh115") {
    struct ParityDataset {
        std::string fna;
        std::string nwk;
        std::string label;
        bool cleanup = false;
        bool compress_tips = true;
    };

    // Build deterministic 115-taxon (23 * 5 = 228 nodes > 200, 60 codons) uncalibrated topology & alignment from adh
    const std::string adh_fna_path = resolve_test_path("benchmarks/data/adh.fna");
    const std::string adh_nwk_path = resolve_test_path("benchmarks/data/adh.nwk");
    Alignment adh_aln = Alignment::from_fasta(adh_fna_path);
    std::string adh_topo_nwk;
    {
        std::ifstream nw_in(adh_nwk_path);
        std::getline(nw_in, adh_topo_nwk);
    }

    // Expand each leaf token "<name>" in uncalibrated adh.nwk into a 5-leaf subtree (sum_bl == 0, matching cd2/adh)
    std::string adh115_nwk;
    adh115_nwk.reserve(adh_topo_nwk.size() * 6);
    for (size_t i = 0; i < adh_topo_nwk.size();) {
        const char ch = adh_topo_nwk[i];
        if (ch == '(' || ch == ',') {
            adh115_nwk.push_back(ch);
            ++i;
            if (i < adh_topo_nwk.size() && adh_topo_nwk[i] != '(') {
                const size_t end_tok = adh_topo_nwk.find_first_of(",);", i);
                if (end_tok != std::string::npos) {
                    const std::string nm = adh_topo_nwk.substr(i, end_tok - i);
                    adh115_nwk += "((" + nm + "_0," + nm + "_1),((" +
                                  nm + "_2," + nm + "_3)," + nm + "_4))";
                    i = end_tok;
                    continue;
                }
            }
        } else {
            adh115_nwk.push_back(ch);
            ++i;
        }
    }

    const auto& code = *(adh_aln.code ? adh_aln.code : GeneticCode::universal());
    const int S = code.num_sense_codons;
    std::vector<std::vector<int>> one_nt_neighbors(static_cast<size_t>(S));
    for (int u = 0; u < S; ++u) {
        for (int v = 0; v < S; ++v) {
            if (u != v && code.diff_matrix[u][v].num_diffs == 1) {
                one_nt_neighbors[static_cast<size_t>(u)].push_back(v);
            }
        }
    }

    const size_t n_codons_115 = std::min<size_t>(adh_aln.num_codons, 60);
    const std::string adh115_fna = "/tmp/hyphy3_test_adh115.fna";
    const std::string adh115_nwk_path = "/tmp/hyphy3_test_adh115.nwk";
    {
        std::ofstream fn_out(adh115_fna);
        for (size_t t = 0; t < adh_aln.num_taxa; ++t) {
            const std::string& tname = adh_aln.taxon_names[t];
            const std::string raw_full = extract_fasta_seq(adh_fna_path, tname);
            REQUIRE(raw_full.size() == adh_aln.num_codons * 3);
            const std::string raw = raw_full.substr(0, n_codons_115 * 3);
            for (int m = 0; m < 5; ++m) {
                std::string mut_seq = raw;
                if (m > 0) {
                    for (size_t s = 0; s < n_codons_115; ++s) {
                        if (m == 4 && t < 3 && s < 3) {
                            mut_seq[3 * s] = '-';
                            mut_seq[3 * s + 1] = '-';
                            mut_seq[3 * s + 2] = '-';
                            continue;
                        }
                        if (s % 4 == 0) {
                            const int8_t cod = adh_aln.sequences[t].codons[s];
                            if (cod >= 0 && cod < S && !one_nt_neighbors[static_cast<size_t>(cod)].empty()) {
                                const auto& nbrs = one_nt_neighbors[static_cast<size_t>(cod)];
                                const size_t pick = ((t * 131 + s * 17 + static_cast<size_t>(m) * 31) % 100);
                                if ((m >= 3 && pick < 60) || (m < 3 && pick < 15)) {
                                    const int v = nbrs[(s + static_cast<size_t>(m)) % nbrs.size()];
                                    const std::string& vc = code.sense_codons[static_cast<size_t>(v)];
                                    mut_seq[3 * s] = vc[0];
                                    mut_seq[3 * s + 1] = vc[1];
                                    mut_seq[3 * s + 2] = vc[2];
                                }
                            }
                        }
                    }
                }
                fn_out << ">" << tname << "_" << m << "\n" << mut_seq << "\n";
            }
        }
    }
    {
        std::ofstream nw_out(adh115_nwk_path);
        nw_out << adh115_nwk << "\n";
    }

    const std::vector<ParityDataset> datasets = {
        {resolve_test_path("benchmarks/data/cd2.fna"), resolve_test_path("benchmarks/data/cd2.nwk"), "cd2", false, true},
        {adh_fna_path, adh_nwk_path, "adh", false, true},
        {adh115_fna, adh115_nwk_path, "adh115", true, false}
    };

    for (const auto& ds : datasets) {
        CAPTURE(ds.label);
        Alignment aln = Alignment::from_fasta(ds.fna);
        Tree tree = Tree::from_newick_file(ds.nwk);
        if (ds.cleanup) {
            std::remove(ds.fna.c_str());
            std::remove(ds.nwk.c_str());
        }

        ForecastSettings s_exact;
        s_exact.mode = "exact";
        s_exact.branches = "Internal";
        s_exact.property_set = "3PROP";
        s_exact.syn_model = "None";
        s_exact.ancestral_weighting = "residence_time";
        s_exact.compress_identical_tips = ds.compress_tips;

        ForecastSettings s_fast = s_exact;
        s_fast.mode = "fast";

        ForecastAnalyzer az_exact(tree, aln, s_exact);
        ForecastResult r_exact = az_exact.run(false, false);

        ForecastAnalyzer az_fast(tree, aln, s_fast);
        ForecastResult r_fast = az_fast.run(false, false);

        CHECK(r_exact.effective_mode == "exact");
        CHECK(r_fast.effective_mode == "fast");
        REQUIRE(r_exact.total_sites == r_fast.total_sites);

        const size_t L = r_exact.total_sites;
        std::vector<double> ex_a(L), fa_a(L), ex_b(L), fa_b(L), ex_lw(L), fa_lw(L);
        for (size_t s = 0; s < L; ++s) {
            ex_a[s] = r_exact.site_results[s].alpha;
            fa_a[s] = r_fast.site_results[s].alpha;
            ex_b[s] = r_exact.site_results[s].beta;
            fa_b[s] = r_fast.site_results[s].beta;
            ex_lw[s] = std::log(std::max(r_exact.site_results[s].effective_omega, 1e-12));
            fa_lw[s] = std::log(std::max(r_fast.site_results[s].effective_omega, 1e-12));
        }

        std::vector<double> ex_dms, fa_dms, ex_lp, fa_lp;
        ex_dms.reserve(L * 20);
        fa_dms.reserve(L * 20);
        for (Eigen::Index r = 0; r < r_exact.aa_dms_matrix.rows(); ++r) {
            for (Eigen::Index c = 0; c < r_exact.aa_dms_matrix.cols(); ++c) {
                ex_dms.push_back(r_exact.aa_dms_matrix(r, c));
                fa_dms.push_back(r_fast.aa_dms_matrix(r, c));
            }
        }
        ex_lp.reserve(L * r_exact.num_sense_codons);
        fa_lp.reserve(L * r_fast.num_sense_codons);
        for (Eigen::Index r = 0; r < r_exact.codon_log_prob_matrix.rows(); ++r) {
            for (Eigen::Index c = 0; c < r_exact.codon_log_prob_matrix.cols(); ++c) {
                ex_lp.push_back(r_exact.codon_log_prob_matrix(r, c));
                fa_lp.push_back(r_fast.codon_log_prob_matrix(r, c));
            }
        }

        const double corr_a = pearson_corr(ex_a, fa_a);
        const double corr_b = pearson_corr(ex_b, fa_b);
        const double corr_lw = pearson_corr(ex_lw, fa_lw);
        const double corr_dms = pearson_corr(ex_dms, fa_dms);
        const double corr_lp = pearson_corr(ex_lp, fa_lp);

        INFO("Parity correlations for " << ds.label
             << ": alpha=" << corr_a << " beta=" << corr_b
             << " log_omega=" << corr_lw << " aa_dms=" << corr_dms
             << " codon_log_prob=" << corr_lp);
        CHECK(corr_a > 0.97);
        CHECK(corr_b > 0.97);
        CHECK(corr_lw > 0.97);
        CHECK(corr_dms > 0.97);
        CHECK(corr_lp > 0.97);
    }
}

TEST_CASE("FORECAST: Flux-Normalized S-PRIME Psi Scale Invariance (#48)") {
    std::string aln_path = resolve_test_path("benchmarks/data/cd2.fna");
    std::string tree_path = resolve_test_path("benchmarks/data/cd2.nwk");

    Alignment aln = Alignment::from_fasta(aln_path);
    Tree tree = Tree::from_newick_file(tree_path);

    const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
    const int S = code.num_sense_codons;
    const size_t L = aln.num_codons;
    const size_t num_patterns = aln.patterns.size();
    REQUIRE(num_patterns >= 3);

    std::vector<AminoAcidProperty> props = PropertyDatabase::get_predefined_properties("3PROP");
    const size_t K = props.size();
    std::vector<Matrix> prop_diffs(K, Matrix::Zero(S, S));
    for (size_t k = 0; k < K; ++k) {
        for (int u = 0; u < S; ++u) {
            const int au = aa_char_to_index(code.sense_codon_aa[u]);
            for (int v = 0; v < S; ++v) {
                const int av = aa_char_to_index(code.sense_codon_aa[v]);
                if (au >= 0 && av >= 0) {
                    prop_diffs[k](u, v) = std::abs(props[k].z_scores[au] - props[k].z_scores[av]);
                }
            }
        }
    }

    GTRParameters gtr;
    const auto flux_norm = ForecastAnalyzer::NsFluxNormalizer::build(
        code, gtr, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, K
    );

    const std::vector<Scalar> g_lams = {0.4, -0.3, 0.2};
    const Scalar raw_global_omega = 0.50;
    const Scalar psi_bar_glob = flux_norm.psi_bar(g_lams, prop_diffs, 8.0);
    const Scalar expected_glob_flux = raw_global_omega * psi_bar_glob;

    const std::vector<Scalar> lam_neg = {-10.0, -10.0, -10.0};
    const std::vector<Scalar> lam_pos = {10.0, 10.0, 10.0};
    const Scalar psi_bar_neg = flux_norm.psi_bar(lam_neg, prop_diffs, 8.0);
    const Scalar psi_bar_pos = flux_norm.psi_bar(lam_pos, prop_diffs, 8.0);
    REQUIRE(psi_bar_neg > 50.0);
    REQUIRE(psi_bar_pos < 0.05);

    const Scalar alpha_neg = 0.50;
    const Scalar dN_neg = 0.30;
    const Scalar beta_raw_neg = dN_neg / psi_bar_neg;

    const Scalar alpha_pos = 1.00;
    const Scalar dN_pos = 0.15;
    const Scalar beta_raw_pos = dN_pos / psi_bar_pos;
    REQUIRE(beta_raw_pos > 10.0);

    const size_t s_neg = aln.patterns[0].sites.at(0);
    const size_t s_pos = aln.patterns[1].sites.at(0);
    const size_t s_fel = aln.patterns[2].sites.at(0);

    std::vector<ForecastAnalyzer::PatternSiteStats> site_stats(L);
    for (size_t site : aln.patterns[0].sites) {
        site_stats[site].alpha = alpha_neg;
        site_stats[site].beta = beta_raw_neg;
        site_stats[site].lambdas = lam_neg;
    }
    for (size_t site : aln.patterns[1].sites) {
        site_stats[site].alpha = alpha_pos;
        site_stats[site].beta = beta_raw_pos;
        site_stats[site].lambdas = lam_pos;
    }
    for (size_t site : aln.patterns[2].sites) {
        site_stats[site].alpha = 1.00;
        site_stats[site].beta = 1e-4;
        site_stats[site].beta_is_fel_flux = true;
        site_stats[site].lambdas = g_lams;
    }
    for (size_t p = 3; p < num_patterns; ++p) {
        for (size_t site : aln.patterns[p].sites) {
            site_stats[site].alpha = 1.0;
            site_stats[site].beta = 0.5;
            site_stats[site].lambdas = {0.0, 0.0, 0.0};
        }
    }

    std::vector<Scalar> q_vals(L, 0.5);
    std::vector<Vector> pat_anc_cod(num_patterns, aln.codon_frequencies_f3x4);
    std::array<Scalar, 20> uniform_aa{};
    uniform_aa.fill(0.05);
    std::vector<std::array<Scalar, 20>> pat_anc_aa(num_patterns, uniform_aa);
    std::vector<int> pat_root_cod(num_patterns, 0);

    const Matrix syn_mat = Matrix::Ones(S, S);

    ForecastSettings fs_prior;
    fs_prior.branches = "Internal";
    fs_prior.property_set = "3PROP";
    fs_prior.syn_model = "None";
    fs_prior.ancestral_exponent = 0.0;
    fs_prior.rate_prior_weight = 0.02;
    fs_prior.omega_prior_weight = 0.05;
    fs_prior.horizon = 0.05;
    fs_prior.reference_taxon = aln.taxon_names[0];

    ForecastResult res_prior = ForecastAnalyzer::assemble_forecast_outputs(
        tree, aln, fs_prior, "Internal", "MG94", "residence_time", "exact",
        aln.num_taxa, aln.num_taxa, 0, fs_prior.reference_taxon,
        gtr, -100.0, -100.0, 200.0, raw_global_omega, g_lams, props, prop_diffs, syn_mat,
        0.0, 0.0, 0.0, 1.0, 1, {"NEUTRAL"}, {1.0},
        site_stats, q_vals, pat_anc_cod, pat_anc_aa, pat_root_cod
    );

    ForecastSettings fs_noprior = fs_prior;
    fs_noprior.rate_prior_weight = 1e-6;
    fs_noprior.omega_prior_weight = 1e-6;

    ForecastResult res_noprior = ForecastAnalyzer::assemble_forecast_outputs(
        tree, aln, fs_noprior, "Internal", "MG94", "residence_time", "exact",
        aln.num_taxa, aln.num_taxa, 0, fs_noprior.reference_taxon,
        gtr, -100.0, -100.0, 200.0, raw_global_omega, g_lams, props, prop_diffs, syn_mat,
        0.0, 0.0, 0.0, 1.0, 1, {"NEUTRAL"}, {1.0},
        site_stats, q_vals, pat_anc_cod, pat_anc_aa, pat_root_cod
    );

    CHECK(res_prior.global_omega == doctest::Approx(expected_glob_flux).epsilon(1e-10));

    // 1. Extreme negative lambda: beta stays at true physical dN, omega stays near ~0.59,
    // no generator rate blowup (+30) or horizon saturation, and no +2..+5 nat DMS prior distortion.
    CHECK(res_prior.site_results[s_neg].beta == doctest::Approx(dN_neg).epsilon(1e-10));
    const Scalar expected_omega_neg = (dN_neg + 0.05 * expected_glob_flux) / (alpha_neg + 0.05);
    CHECK(res_prior.site_results[s_neg].effective_omega == doctest::Approx(expected_omega_neg).epsilon(1e-10));
    CHECK(res_prior.codon_rate_matrix.row(static_cast<Eigen::Index>(s_neg)).maxCoeff() < 5.0);
    CHECK(res_prior.site_results[s_neg].expected_substitutions_horizon < 0.25);

    const Scalar dms_prior_shift_neg =
        (res_prior.aa_dms_matrix.row(static_cast<Eigen::Index>(s_neg)) -
         res_noprior.aa_dms_matrix.row(static_cast<Eigen::Index>(s_neg))).cwiseAbs().maxCoeff();
    CHECK(dms_prior_shift_neg < 0.05);

    const int focal_aa_neg = aa_char_to_index(res_noprior.site_results[s_neg].focal_aa);
    REQUIRE(focal_aa_neg >= 0);
    for (int b = 0; b < 20; ++b) {
        if (b == focal_aa_neg) {
            CHECK(res_noprior.aa_dms_matrix(static_cast<Eigen::Index>(s_neg), b) == doctest::Approx(0.0).epsilon(1e-12));
            continue;
        }
        Scalar eta = 0.0;
        for (size_t k = 0; k < K; ++k) {
            eta += lam_neg[k] * std::abs(props[k].z_scores[focal_aa_neg] - props[k].z_scores[b]);
        }
        const Scalar log_psi = -8.0 * std::tanh(eta / 8.0);
        const Scalar analytical = std::log(beta_raw_neg / alpha_neg) + log_psi;
        CHECK(res_noprior.aa_dms_matrix(static_cast<Eigen::Index>(s_neg), b) == doctest::Approx(analytical).epsilon(1e-4));
    }

    // 2. Extreme positive lambda: beta recovers physical dN (0.15) instead of >50, omega < 0.25.
    CHECK(res_prior.site_results[s_pos].beta == doctest::Approx(dN_pos).epsilon(1e-10));
    CHECK(res_prior.site_results[s_pos].effective_omega < 0.25);

    const int focal_aa_pos = aa_char_to_index(res_noprior.site_results[s_pos].focal_aa);
    REQUIRE(focal_aa_pos >= 0);
    for (int b = 0; b < 20; ++b) {
        if (b == focal_aa_pos) {
            CHECK(res_noprior.aa_dms_matrix(static_cast<Eigen::Index>(s_pos), b) == doctest::Approx(0.0).epsilon(1e-12));
            continue;
        }
        Scalar eta = 0.0;
        for (size_t k = 0; k < K; ++k) {
            eta += lam_pos[k] * std::abs(props[k].z_scores[focal_aa_pos] - props[k].z_scores[b]);
        }
        const Scalar log_psi = -8.0 * std::tanh(eta / 8.0);
        const Scalar analytical = std::log(beta_raw_pos / alpha_pos) + log_psi;
        CHECK(res_noprior.aa_dms_matrix(static_cast<Eigen::Index>(s_pos), b) == doctest::Approx(analytical).epsilon(1e-4));
    }

    // 3. FEL-skipped boundary site retains its neutral FEL flux beta without multiplying by psi_bar(g_lams).
    CHECK(res_prior.site_results[s_fel].beta == doctest::Approx(1e-4).epsilon(1e-12));

    // 4. build_reversible_site_codon_model preserves detailed balance with normalized psi_tilde.
    Matrix Q_neg, P_neg;
    Vector pi_neg;
    std::array<Scalar, 20> ones_phi{};
    ones_phi.fill(1.0);
    ForecastAnalyzer::build_reversible_site_codon_model(
        S, code, gtr, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4,
        syn_mat, prop_diffs, alpha_neg, dN_neg, lam_neg, ones_phi, 8.0, 0.05,
        Q_neg, pi_neg, P_neg
    );
    Scalar max_db_err = 0.0;
    for (int u = 0; u < S; ++u) {
        CHECK(std::abs(Q_neg.row(u).sum()) < 1e-12);
        for (int v = 0; v < S; ++v) {
            max_db_err = std::max(max_db_err, std::abs(pi_neg(u) * Q_neg(u, v) - pi_neg(v) * Q_neg(v, u)));
        }
    }
    CHECK(max_db_err < 1e-13);
}
