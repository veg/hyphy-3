#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/analyses/busted.hpp"
#include "hyphy/analyses/characterize.hpp"
#include "hyphy/analyses/code_scan.hpp"
#include "hyphy/analyses/dual_frame.hpp"
#include "hyphy/analyses/epistatic_landscape.hpp"
#include "hyphy/analyses/fubar.hpp"
#include "hyphy/analyses/joint_align.hpp"
#include "hyphy/analyses/slac.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/report/html_report.hpp"

#include <cmath>
#include <string>
#include <thread>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

static size_t count_substr(const std::string& haystack, const std::string& needle) {
    size_t n = 0;
    for (size_t pos = haystack.find(needle); pos != std::string::npos; pos = haystack.find(needle, pos + 1)) {
        ++n;
    }
    return n;
}

TEST_CASE("Wave5C: concurrent const BUSTEDAnalyzer::run is race-free and isolates partitions") {
    auto gc = GeneticCode::universal();
    Alignment aln = Alignment::from_fasta(HYPHY3_SOURCE_DIR "/benchmarks/data/cd2_reduced.fna", gc);
    Tree tree = Tree::from_newick_file(HYPHY3_SOURCE_DIR "/benchmarks/data/cd2_reduced.nwk");

    const BUSTEDAnalyzer analyzer(tree, aln);

    BUSTEDSettings s_leaves;
    s_leaves.num_rate_classes = 2;
    s_leaves.srv = false;
    s_leaves.refine_branch_lengths = false;
    s_leaves.test_branches = "Leaves";

    BUSTEDSettings s_internal;
    s_internal.num_rate_classes = 2;
    s_internal.srv = false;
    s_internal.refine_branch_lengths = false;
    s_internal.test_branches = "Internal";

    // Reference sequential runs
    const BUSTEDResult ref_leaves = analyzer.run(s_leaves, false, false);
    const BUSTEDResult ref_internal = analyzer.run(s_internal, false, false);

    // Concurrent calls on the same const analyzer
    BUSTEDResult res_leaves, res_internal;
    std::thread t1([&]() { res_leaves = analyzer.run(s_leaves, false, false); });
    std::thread t2([&]() { res_internal = analyzer.run(s_internal, false, false); });
    t1.join();
    t2.join();

    CHECK(res_leaves.unconstrained.log_likelihood == doctest::Approx(ref_leaves.unconstrained.log_likelihood).epsilon(1e-10));
    CHECK(res_leaves.constrained.log_likelihood == doctest::Approx(ref_leaves.constrained.log_likelihood).epsilon(1e-10));
    CHECK(res_internal.unconstrained.log_likelihood == doctest::Approx(ref_internal.unconstrained.log_likelihood).epsilon(1e-10));
    CHECK(res_internal.constrained.log_likelihood == doctest::Approx(ref_internal.constrained.log_likelihood).epsilon(1e-10));

    auto j_leaves = analyzer.to_modern_json(res_leaves);
    auto j_internal = analyzer.to_modern_json(res_internal);
    REQUIRE(j_leaves.contains("phylogeny"));
    REQUIRE(j_internal.contains("phylogeny"));
    REQUIRE(j_leaves["phylogeny"].contains("nodes"));
    REQUIRE(j_internal["phylogeny"].contains("nodes"));
    REQUIRE(j_leaves.contains("dataset"));
    CHECK(j_leaves["phylogeny"]["nodes"] != j_internal["phylogeny"]["nodes"]);

    auto leg_leaves = analyzer.to_legacy_json(res_leaves);
    auto leg_internal = analyzer.to_legacy_json(res_internal);
    REQUIRE(leg_leaves.contains("tested"));
    REQUIRE(leg_internal.contains("tested"));
    CHECK(leg_leaves["tested"]["0"] != leg_internal["tested"]["0"]);
}

TEST_CASE("Wave5C: ExpCMCodeStructure::get keeps references stable across 16+ genetic codes") {
    auto gc0 = GeneticCode::universal();
    const ExpCMCodeStructure& ref0 = ExpCMCodeStructure::get(*gc0);
    const ExpCMCodeStructure* ptr0 = &ref0;
    const int expected_N = ref0.N;
    const auto expected_aa0 = ref0.sense_codon_aa;

    const std::vector<std::string> overrides = {
        "TGA=W", "TAG=Q", "TAA=Q", "ATA=M",
        "AGA=S", "AGG=S", "CTG=S", "TGA=C",
        "TAG=Y", "TAA=Y", "TAG=E", "TAA=E",
        "TGA=W,ATA=M", "TAG=Q,TAA=Q", "AGA=G,AGG=G", "CTG=T"
    };
    for (const auto& ov : overrides) {
        std::string spec = GeneticCode::combine_code_and_overrides("Universal", ov);
        auto gc = GeneticCode::from_name(spec);
        const ExpCMCodeStructure& cur = ExpCMCodeStructure::get(*gc);
        CHECK(cur.N >= 61);
        CHECK(cur.N <= 64);
    }

    CHECK(&ExpCMCodeStructure::get(*gc0) == ptr0);
    CHECK(ptr0->N == expected_N);
    CHECK(ptr0->sense_codon_aa == expected_aa0);
}

TEST_CASE("Wave5C: FUBAR compute_psrf_and_neff_cols matches row-major compute_psrf_and_neff") {
    const std::vector<size_t> chain_lens = {10, 10, 10};
    const std::vector<std::vector<Scalar>> chains = {
        {0.10, 0.22, 0.19, 0.25, 0.30, 0.18, 0.21, 0.24, 0.28, 0.20},
        {0.12, 0.20, 0.23, 0.26, 0.27, 0.17, 0.22, 0.25, 0.29, 0.19},
        {0.09, 0.21, 0.18, 0.24, 0.31, 0.16, 0.20, 0.23, 0.27, 0.21}
    };
    std::vector<Scalar> pos_col, den_col;
    for (size_t c = 0; c < chains.size(); ++c) {
        for (size_t i = 0; i < chains[c].size(); ++i) {
            const Scalar d = 0.5 + 0.1 * static_cast<Scalar>(i % 5);
            den_col.push_back(d);
            pos_col.push_back(chains[c][i] * d);
        }
    }
    std::vector<Scalar> means(chains.size(), 0.0), vars(chains.size(), 0.0);
    auto [psrf_ref, neff_ref] = FUBARAnalyzer::compute_psrf_and_neff(chains);
    auto [psrf_col, neff_col] = FUBARAnalyzer::compute_psrf_and_neff_cols(
        pos_col.data(), den_col.data(), chain_lens, 0.0, means, vars
    );
    CHECK(psrf_col == doctest::Approx(psrf_ref).epsilon(1e-12));
    CHECK(neff_col == doctest::Approx(neff_ref).epsilon(1e-12));
}

TEST_CASE("Wave5C: SLAC replicate-major ancestral resampling produces monotonic quantiles") {
    auto gc = GeneticCode::universal();
    Alignment aln = Alignment::from_fasta(HYPHY3_SOURCE_DIR "/benchmarks/data/cd2_reduced.fna", gc);
    Tree tree = Tree::from_newick_file(HYPHY3_SOURCE_DIR "/benchmarks/data/cd2_reduced.nwk");

    SLACSettings ss;
    ss.samples = 20;
    ss.quiet = true;
    ss.full_model = false;
    ss.random_seed = 123;

    SLACAnalyzer slac(tree, aln, MG94Parameters{}, ss);
    SLACResult res = slac.run();
    REQUIRE(res.resolved_sites.size() == aln.num_codons);
    REQUIRE(res.averaged_sites.size() == aln.num_codons);

    for (size_t s = 0; s < aln.num_codons; ++s) {
        const auto& r = res.resolved_sites[s];
        const auto& a = res.averaged_sites[s];
        REQUIRE(r.quantiles_2_5.size() == 11);
        REQUIRE(r.quantiles_median.size() == 11);
        REQUIRE(r.quantiles_97_5.size() == 11);
        REQUIRE(a.quantiles_2_5.size() == 11);
        REQUIRE(a.quantiles_median.size() == 11);
        REQUIRE(a.quantiles_97_5.size() == 11);
        for (size_t k = 0; k < 11; ++k) {
            if (std::isfinite(r.quantiles_2_5[k]) && std::isfinite(r.quantiles_median[k]) && std::isfinite(r.quantiles_97_5[k])) {
                CHECK(r.quantiles_2_5[k] <= r.quantiles_median[k] + 1e-12);
                CHECK(r.quantiles_median[k] <= r.quantiles_97_5[k] + 1e-12);
            }
            if (std::isfinite(a.quantiles_2_5[k]) && std::isfinite(a.quantiles_median[k]) && std::isfinite(a.quantiles_97_5[k])) {
                CHECK(a.quantiles_2_5[k] <= a.quantiles_median[k] + 1e-12);
                CHECK(a.quantiles_median[k] <= a.quantiles_97_5[k] + 1e-12);
            }
        }
    }
}

TEST_CASE("Wave5C: JointAlignEngine::EmpiricalTwoStratumModel::from_alignment invariants on CD2") {
    auto gc = GeneticCode::universal();
    Alignment aln = Alignment::load(HYPHY3_SOURCE_DIR "/benchmarks/data/CD2.nex", gc);
    auto model = JointAlignEngine::EmpiricalTwoStratumModel::from_alignment(aln);

    CHECK(std::isfinite(model.w_loop));
    CHECK(model.w_loop > 0.0);
    CHECK(model.w_loop < 1.0);
    CHECK(std::isfinite(model.rho_loop_to_core));
    CHECK(model.rho_loop_to_core > 0.0);
    CHECK(std::isfinite(model.emp_core.omega_hat));
    CHECK(std::isfinite(model.emp_loop.omega_hat));

    Matrix P = model.transition_matrix(0.15);
    REQUIRE(P.rows() == gc->num_sense_codons);
    REQUIRE(P.cols() == gc->num_sense_codons);
    for (Eigen::Index r = 0; r < P.rows(); ++r) {
        Scalar row_sum = P.row(r).sum();
        CHECK(std::isfinite(row_sum));
        CHECK(row_sum == doctest::Approx(1.0).epsilon(1e-6));
        CHECK(P.row(r).minCoeff() >= -1e-9);
    }
}

TEST_CASE("Wave5C: HTML standalone renderers escape XSS payloads and render summary methods") {
    const std::string evil_tag = "</script><script>alert(1)</script>";
    const std::string evil_upper = "</SCRIPT><img src=x onerror=alert(1)>";
    const std::string evil_quote = "Taxon' + alert(1) + '";

    // 1. WALRUS characterize HTML
    nlohmann::json wj = {
        {"analysis", {{"id", "characterize"}, {"version", "3.0.0"}}},
        {"dataset", {{"num_taxa", 2}, {"num_codons", 10}}},
        {"branch_profiles", nlohmann::json::array({{
            {"branch_name", evil_quote},
            {"macro_regime", evil_tag},
            {"compositional_regime", evil_upper},
            {"relax_call", "Neutral"},
            {"absrel_p_value", 0.5},
            {"relax_p_value", 0.5},
            {"is_leaf", true}
        }})},
        {"site_atlas", nlohmann::json::array()}
    };
    std::string whtml = CharacterizeEngine::render_standalone_html_from_json_string(wj.dump(), evil_tag);
    CHECK(count_substr(whtml, "</script>") == 2); // walrus-data + main script
    CHECK(whtml.find("selectBranch('") == std::string::npos);
    CHECK(whtml.find("hoverBranch(event, '") == std::string::npos);
    CHECK(whtml.find("data-branch=") != std::string::npos);
    CHECK(whtml.find("\\u003c/SCRIPT>") != std::string::npos);
    CHECK(whtml.find(".replace(/'/g,'&#39;')") != std::string::npos);

    // 2. code-scan HTML
    nlohmann::json cj = {
        {"analysis", {{"base_code", evil_tag}}},
        {"input", {{"num_taxa", 2}, {"num_codons", 10}, {"foreground_branches", 1}, {"background_branches", 1}}},
        {"summary", {{"dll_m3_minus_m1", 0.0}, {"dll_m3_minus_m2", 0.0}, {"exceeds_all_null_controls", false}}},
        {"model_ladder", nlohmann::json::array({{{"name", evil_upper}, {"description", evil_quote}, {"log_l", -10.0}, {"parameters", 3}, {"aicc", 26.0}, {"delta_ll_vs_m1", 0.0}}})},
        {"focal_codons", nlohmann::json::array()},
        {"null_controls", nlohmann::json::array()},
        {"site_audits", nlohmann::json::array()}
    };
    std::string chtml = CodeScanResult::render_standalone_html_from_json_string(cj.dump());
    CHECK(count_substr(chtml, "</script>") == 2);
    CHECK(chtml.find("esc(m.name)") != std::string::npos);
    CHECK(chtml.find("\\u003c/SCRIPT>") != std::string::npos);

    // 3. dual-frame HTML
    nlohmann::json dj = {
        {"analysis", {{"base_code", evil_tag}, {"frames_tested", {evil_quote}}}},
        {"input", {{"num_taxa", 2}, {"num_codons", 10}}},
        {"summary", {{"dual_coding_windows", 0}, {"cis_rna_windows", 0}, {"ambiguous_windows", 1}}},
        {"windows", nlohmann::json::array({{
            {"start_codon", 1}, {"end_codon", 10}, {"source", evil_upper},
            {"best_alt_frame", "+1"}, {"call", evil_quote}
        }})}
    };
    std::string dhtml = DualFrameResult::render_standalone_html_from_json_string(dj.dump());
    CHECK(count_substr(dhtml, "</script>") == 2);
    CHECK(dhtml.find("esc(w.call)") != std::string::npos);
    CHECK(dhtml.find("\\u003c/SCRIPT>") != std::string::npos);

    // 4. hyphaeon-gen HTML
    nlohmann::json hj = {
        {"input", {{"gene_id", evil_quote}, {"num_sites", 10}, {"num_taxa", 3}, {"n_observed_codons", 30}}},
        {"fits", {{"ladder_rungs", {{"R0", {{"n_params", 5}, {"fit_status", evil_tag}, {"tree_total_ll", -20.0}, {"aic", 50.0}, {"bic", 55.0}}}}}}},
        {"epistatic_pairs", nlohmann::json::array()},
        {"scored_variants", nlohmann::json::array({{{"mutation", evil_upper}, {"depth", 1}}})}
    };
    std::string hhtml = EpistaticLandscape::render_standalone_html_from_json_string(hj.dump());
    CHECK(count_substr(hhtml, "</script>") == 1);
    CHECK(hhtml.find("&#39;") != std::string::npos);
    CHECK(hhtml.find("esc(v.mutation)") != std::string::npos);

    // 5. Generic standalone summary reports in hyphy::report::render_html
    const std::vector<std::string> summary_methods = {
        "busted", "busted-ph", "relax", "prime", "contrast-fel", "toggle", "esm-fel"
    };
    for (const auto& method : summary_methods) {
        nlohmann::json mj = {
            {"schema_version", "3.0.0"},
            {"analysis", {{"id", method}, {"name", method}}},
            {"dataset", {{"taxa", {evil_tag, evil_quote}}, {"codon_sites", 10}}},
            {"statistical_tests", {{"gene_level", {{"p_value", 0.05}, {"note", evil_upper}}}}},
            {"model_fits", {{"null", {{"log_likelihood", -12.3}, {"parameters_count", 4}}}}},
            {"site_results", {
                {"columns", nlohmann::json::array({{{"name", "site"}}, {{"name", "p_value"}}})},
                {"data", {{"site", {1, 2}}, {"p_value", {0.01, 0.5}}}}
            }}
        };
        if (method == "relax") {
            mj["domain_relax"] = {
                {"omega_mode", "shared"},
                {"heterogeneity_lrt", 1.2},
                {"heterogeneity_p_value", 0.27},
                {"domains_decoupled", false},
                {"domains", nlohmann::json::array({{{"name", "D1"}, {"k", 0.8}, {"p_value", 0.3}}})}
            };
        }
        std::string out_html = hyphy::report::render_html(mj.dump(), evil_tag + ".json");
        INFO(method);
        CHECK(out_html.find("<!DOCTYPE html>") != std::string::npos);
        CHECK(out_html.find("Download JSON") != std::string::npos);
        CHECK(count_substr(out_html, "</script>") == 1);
        CHECK(out_html.find("\\u003c/script>") != std::string::npos);
        if (method == "relax") {
            CHECK(out_html.find("Domain RELAX") != std::string::npos);
        }
    }
}
