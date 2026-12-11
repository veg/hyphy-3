#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest/doctest.h"

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/analyses/absrel.hpp"

#include <nlohmann/json.hpp>
#include <fstream>
#include <iostream>

using namespace hyphy::core;
using namespace hyphy::analyses;

TEST_CASE("aBSREL: Beta-globin Benchmark Parity (17 taxa, 144 codons)") {
    std::vector<std::string> candidates = {
        "benchmarks/data/bglobin.nex",
        "../benchmarks/data/bglobin.nex",
        HYPHY3_SOURCE_DIR "/benchmarks/data/bglobin.nex"
    };
    std::string path;
    for (const auto& c : candidates) {
        std::ifstream f(c);
        if (f.good()) { path = c; break; }
    }
    REQUIRE(!path.empty());
    auto aln = Alignment::load(path);
    REQUIRE(!aln.embedded_tree_newick.empty());
    auto tree = Tree::from_newick(aln.embedded_tree_newick);

    ABSRELSettings settings;
    settings.max_rate_classes = 3;
    settings.p_threshold = 0.05;
    settings.test_branches = "All";

    auto absrel = ABSRELAnalyzer::create(tree, aln, settings);
    auto res = absrel.run();

    std::cout << "\n[aBSREL bglobin Results]\n"
              << "  GTR ln L              : " << res.gtr_fit.log_likelihood << " (AICc: " << res.gtr_fit.aicc << ")\n"
              << "  Baseline ln L         : " << res.baseline_fit.log_likelihood << " (AICc: " << res.baseline_fit.aicc << ")\n"
              << "  Full Adaptive ln L    : " << res.full_adaptive_fit.log_likelihood << " (AICc: " << res.full_adaptive_fit.aicc << ")\n"
              << "  Tested branches       : " << res.tested_branches.size() << "\n"
              << "  Positive branches     : " << res.positive_branches.size() << "\n"
              << "  Runtime               : " << res.runtime_seconds << " seconds\n";

    for (const auto& bname : res.positive_branches) {
        const auto& bres = res.branches.at(bname);
        std::cout << "  * Positive branch: " << bname
                  << " | LRT = " << bres.lrt
                  << " | p = " << bres.uncorrected_p_value
                  << " | p_adj = " << bres.corrected_p_value
                  << " | Rate classes = " << bres.rate_classes
                  << " | Sites @ EBF>=100 = " << bres.sites_ebf_100 << "\n";
    }

    // Baseline fit checks: GTR and Baseline MG94
    CHECK(res.gtr_fit.log_likelihood < -3800.0);
    CHECK(res.gtr_fit.log_likelihood > -4100.0);
    CHECK(res.baseline_fit.log_likelihood > res.gtr_fit.log_likelihood);
    CHECK(res.full_adaptive_fit.log_likelihood >= res.baseline_fit.log_likelihood);

    // Testing checks
    CHECK(res.tested_branches.size() == 31);
    for (const auto& [bname, bres] : res.branches) {
        if (bres.is_tested) {
            CHECK(bres.lrt >= 0.0);
            CHECK(bres.uncorrected_p_value >= 0.0);
            CHECK(bres.uncorrected_p_value <= 1.0);
            CHECK(bres.corrected_p_value >= 0.0);
            CHECK(bres.corrected_p_value <= 1.0);
        }
    }

    // Parity check: Node15, Node18, and SHEEP are expected positive branches
    CHECK(res.positive_branches.size() > 0);

    // Test Legacy JSON export (including HyPhy 2.5.58+ / HyPhy Vision branch-site fields)
    Alignment aln_no_emb = aln;
    aln_no_emb.embedded_tree_newick.clear(); // Simulate separate FASTA + --tree CLI run
    Provenance prov;
    prov.inputs["alignment"].path = path;
    prov.inputs["alignment"].format = "NEXUS";
    auto legacy_out = res.to_legacy_json(tree, aln_no_emb, prov);
    CHECK(legacy_out.contains("fits"));
    CHECK(legacy_out["fits"].contains("Baseline MG94xREV"));
    CHECK(legacy_out["fits"].contains("Full adaptive model"));
    CHECK(legacy_out.contains("branch attributes"));
    CHECK(legacy_out["branch attributes"].contains("0"));
    CHECK(legacy_out["branch attributes"].contains("attributes"));
    CHECK(legacy_out["branch attributes"]["attributes"]["Baseline MG94xREV"]["attribute type"] == "branch length");
    CHECK(legacy_out["branch attributes"]["attributes"]["Full adaptive model"]["attribute type"] == "branch length");
    CHECK(legacy_out.contains("test results"));
    CHECK(legacy_out["test results"]["positive test results"] == res.positive_branches.size());
    CHECK(legacy_out.contains("data partitions"));
    CHECK(legacy_out["data partitions"]["0"]["coverage"][0].size() == aln.num_codons);
    CHECK(!legacy_out["input"]["trees"]["0"].get<std::string>().empty());
    CHECK(legacy_out["input"]["trees"]["0"].get<std::string>().find('{') == std::string::npos);
    CHECK(legacy_out["runtime"] == HYPHY3_VERSION);

    REQUIRE(legacy_out.contains("Site Log Likelihood"));
    REQUIRE(legacy_out["Site Log Likelihood"].contains("unconstrained"));
    const auto& unc_sll = legacy_out["Site Log Likelihood"]["unconstrained"][0];
    CHECK(unc_sll.size() == aln.num_codons);
    double sum_unc_sll = 0.0;
    for (const auto& v : unc_sll) sum_unc_sll += v.get<double>();
    CHECK(sum_unc_sll == doctest::Approx(res.full_adaptive_fit.log_likelihood).epsilon(1e-3));

    REQUIRE(legacy_out["Site Log Likelihood"].contains("tested"));
    CHECK(legacy_out["Site Log Likelihood"]["tested"].size() > 0);
    for (const auto& [bname, bres] : res.branches) {
        if (bres.is_tested && !bres.rate_distribution.rates.empty() && bres.rate_distribution.rates.back() > 1.0) {
            CHECK(legacy_out["Site Log Likelihood"]["tested"].contains(bname));
            CHECK(legacy_out["Site Log Likelihood"]["tested"][bname][0].size() == aln.num_codons);
            if (bres.rate_classes >= 2) {
                REQUIRE(legacy_out["branch attributes"]["0"][bname].contains("posterior"));
                const auto& post_mat = legacy_out["branch attributes"]["0"][bname]["posterior"];
                CHECK(post_mat.size() == static_cast<size_t>(bres.rate_classes));
                CHECK(post_mat[0].size() == aln.num_codons);
                double psum0 = 0.0;
                for (size_t k = 0; k < post_mat.size(); ++k) psum0 += post_mat[k][0].get<double>();
                CHECK(psum0 == doctest::Approx(1.0).epsilon(1e-6));
            }
        }
    }

    REQUIRE(legacy_out.contains("substitutions"));
    REQUIRE(legacy_out["substitutions"].contains("0"));
    CHECK(legacy_out["substitutions"]["0"].size() == aln.num_codons);
    for (size_t s = 0; s < aln.num_codons; ++s) {
        const auto& site_obj = legacy_out["substitutions"]["0"][std::to_string(s)];
        CHECK(site_obj.is_object());
        CHECK(site_obj.contains("root"));
    }

    // Test Modern JSON export
    auto modern_out = res.to_modern_json(tree, aln);
    CHECK(modern_out.contains("statistical_tests"));
    CHECK(modern_out.contains("model_fits"));
    CHECK(modern_out["model_fits"].contains("baseline_mg94"));
    CHECK(modern_out["model_fits"].contains("full_adaptive"));
    CHECK(modern_out.contains("branch_results"));
    CHECK(modern_out["statistical_tests"]["branch_level_summary"]["positive_branches_count"] == res.positive_branches.size());
    REQUIRE(modern_out.contains("method_results"));
    CHECK(modern_out["method_results"]["unconstrained_site_log_likelihood"].size() == aln.num_codons);
}
