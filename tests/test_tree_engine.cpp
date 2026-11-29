#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/analyses/tree_engine.hpp"

using namespace hyphy::core;
using namespace hyphy::analyses;

TEST_CASE("TreeEngine: Spectral Scaffolding & Native Polytomy Detection") {
    std::string aln_path = HYPHY3_SOURCE_DIR "/benchmarks/data/cd2.fna";
    auto aln = Alignment::from_fasta(aln_path);

    CHECK(aln.num_taxa == 10);
    CHECK(aln.num_nucleotides == 561);

    // Build spectral scaffold
    Tree tree = TreeEngine::build_spectral_scaffold(aln, true, 0.05, 0.15);

    CHECK(tree.num_leaves() == 10);
    CHECK(tree.root_id != INVALID_INDEX);
    CHECK(tree.nodes.size() >= 11);

    // Verify all leaves are present
    for (const auto& seq : aln.sequences) {
        CHECK(tree.leaf_name_to_id.find(seq.name) != tree.leaf_name_to_id.end());
    }

    std::string nwk = tree.to_newick(false);
    CHECK(!nwk.empty());
    CHECK(nwk.back() == ';');
}

TEST_CASE("TreeEngine: Simultaneous All-Branch Quasi-Newton (L-BFGS) Optimization") {
    std::string aln_path = HYPHY3_SOURCE_DIR "/benchmarks/data/cd2.fna";
    auto aln = Alignment::from_fasta(aln_path).to_nucleotide_alignment();

    Tree tree = TreeEngine::build_spectral_scaffold(aln, true);

    GTRMatrix gtr;
    GTRParameters gtr_p;
    gtr.update(gtr_p, aln.nuc_frequencies);

    Scalar init_ll = LikelihoodEngine::compute_gtr_log_likelihood(tree, aln, gtr);
    CHECK(std::isfinite(init_ll));

    // Optimize all branches simultaneously
    Scalar opt_ll = TreeEngine::optimize_branches_gtr(tree, aln, gtr, 35, 1e-4);

    CHECK(std::isfinite(opt_ll));
    CHECK(opt_ll > init_ll); // Log-likelihood strictly improves!
    CHECK(opt_ll > -3850.0);  // Initial unoptimized GTR rates on CD2 gives ~ -3785
}

TEST_CASE("TreeEngine: End-to-End Pipeline Execution on CD2 and ADH") {
    TreeEngine engine;
    engine.settings.quiet = false;
    engine.settings.lbfgs_max_iterations = 30;

    SUBCASE("CD2 10 taxa") {
        std::string aln_path = HYPHY3_SOURCE_DIR "/benchmarks/data/cd2.fna";
        auto aln = Alignment::from_fasta(aln_path);

        auto res = engine.run(aln);

        CHECK(res.num_taxa == 10);
        CHECK(res.optimized_gtr_log_l > res.initial_gtr_log_l);
        CHECK(res.final_log_l > -4500.0);
        CHECK(res.num_final_nodes > 0);
        CHECK(!res.optimized_tree.to_newick().empty());

        auto json_out = engine.to_json(res);
        CHECK(json_out["analysis"]["name"] == "HyPhy-3 ML/Ohmic Tree Engine");
        CHECK(json_out["likelihoods"]["final"].get<double>() == doctest::Approx(res.final_log_l));
    }

    SUBCASE("ADH 23 taxa") {
        std::string aln_path = HYPHY3_SOURCE_DIR "/benchmarks/data/adh.fna";
        auto aln = Alignment::from_fasta(aln_path);

        auto res = engine.run(aln);

        CHECK(res.num_taxa == 23);
        CHECK(res.optimized_gtr_log_l > res.initial_gtr_log_l);
        CHECK(res.final_log_l > -7000.0);
        CHECK(res.runtime_seconds > 0.0);
    }
}

TEST_CASE("TreeEngine: Unified CLI Tree Resolution Helper (--tree auto)") {
    std::string aln_path = HYPHY3_SOURCE_DIR "/benchmarks/data/cd2.fna";
    auto aln = Alignment::from_fasta(aln_path);

    SUBCASE("Explicit --tree auto") {
        std::string source_desc;
        Tree tree = TreeEngine::resolve_tree(aln, "auto", false, false, "", &source_desc, true);
        CHECK(tree.num_leaves() == 10);
        CHECK(source_desc.find("TreeEngine") != std::string::npos);
        CHECK(source_desc.find("auto") != std::string::npos);
    }

    SUBCASE("Explicit --tree AUTO case-insensitivity") {
        std::string source_desc;
        Tree tree = TreeEngine::resolve_tree(aln, "AUTO", false, false, "", &source_desc, true);
        CHECK(tree.num_leaves() == 10);
        CHECK(source_desc.find("TreeEngine") != std::string::npos);
    }

    SUBCASE("Explicit tree file") {
        std::string tree_path = HYPHY3_SOURCE_DIR "/benchmarks/data/cd2.nwk";
        std::string source_desc;
        Tree tree = TreeEngine::resolve_tree(aln, tree_path, false, false, "", &source_desc, true);
        CHECK(tree.num_leaves() == 10);
        CHECK(source_desc == tree_path);
    }

    SUBCASE("Tree-free default fallback (no tree specified, runs TreeEngine)") {
        std::string source_desc;
        Tree tree = TreeEngine::resolve_tree(aln, "", false, false, "", &source_desc, true);
        CHECK(tree.num_leaves() == 10);
        CHECK(source_desc.find("TreeEngine") != std::string::npos);
    }

    SUBCASE("Tree-free with force_ohmic runs OhmicNetwork") {
        std::string source_desc;
        Tree tree = TreeEngine::resolve_tree(aln, "", true, false, "", &source_desc, true);
        CHECK(tree.num_leaves() == 10);
        CHECK(source_desc.find("OhmicNetwork") != std::string::npos);
    }
}

TEST_CASE("TreeEngine: Ohmic Divide-and-Conquer Subtree Optimization") {
    std::string aln_path = HYPHY3_SOURCE_DIR "/benchmarks/data/adh.fna";
    auto aln = Alignment::from_fasta(aln_path);

    TreeEngineSettings settings;
    settings.quiet = true;
    settings.enable_dnc = true;
    settings.dnc_min_taxa = 16;
    settings.dnc_target_island_size = 14;

    TreeEngine engine(settings);
    auto res = engine.run(aln);

    CHECK(res.dnc_used == true);
    CHECK(res.num_islands >= 2);
    CHECK(res.island_sizes.size() == res.num_islands);

    size_t total_island_taxa = 0;
    for (size_t sz : res.island_sizes) {
        CHECK(sz >= 4);
        CHECK(sz <= 14);
        total_island_taxa += sz;
    }
    CHECK(total_island_taxa <= 23);
    CHECK(total_island_taxa >= 18); // Bulk of tree covered by islands

    auto json_out = engine.to_json(res);
    CHECK(json_out.contains("divide_and_conquer"));
    CHECK(json_out["divide_and_conquer"]["enabled"] == true);
    CHECK(json_out["divide_and_conquer"]["num_islands"].get<size_t>() == res.num_islands);
    CHECK(!res.optimized_tree.to_newick().empty());
    CHECK(res.optimized_tree.num_leaves() == 23);
}

TEST_CASE("TreeEngine: Option C - Default GTR vs Explicit MG94 Codon Optimization") {
    std::string aln_path = HYPHY3_SOURCE_DIR "/benchmarks/data/cd2.fna";
    auto aln = Alignment::load(aln_path);

    SUBCASE("Default settings (Option C: pure GTR, no escalation)") {
        TreeEngineSettings settings;
        settings.quiet = true;
        TreeEngine engine(settings);
        auto res = engine.run(aln);

        CHECK(res.active_model == "GTR");
        CHECK(res.final_log_l == res.optimized_gtr_log_l);
    }

    SUBCASE("Explicit MG94 model (Option C: full MG94 branch length & omega optimization)") {
        TreeEngineSettings settings;
        settings.quiet = true;
        settings.model = TreeSearchModel::MG94;
        settings.lbfgs_max_iterations = 20;

        TreeEngine engine(settings);
        auto res = engine.run(aln);

        CHECK(res.active_model == "MG94");
        CHECK(res.mg94_omega > 0.0);
        CHECK(res.mg94_omega < 10.0);
        CHECK(res.final_log_l > -4000.0);
    }
}

TEST_CASE("TreeEngine: Large-N (>64) Iterative Spectral Scaffold Separates Deep Clades & Star Clusters") {
    // 160 taxa (> kExactEigenMaxTaxa = 64): Clade A (80 star-like taxa) separated by an
    // internal stem of length 0.40 from Clade B (80 pectinate/caterpillar taxa).
    const size_t N = 160;
    std::vector<std::string> names(N);
    std::vector<Scalar> tip_len(N, 0.0);
    for (size_t i = 0; i < N; ++i) {
        names[i] = (i < 80 ? "CladeA_" : "CladeB_") + std::to_string(i);
        tip_len[i] = 0.005 + 0.0005 * static_cast<Scalar>(i % 17);
    }

    Matrix D = Matrix::Zero(N, N);
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = i + 1; j < N; ++j) {
            Scalar d = tip_len[i] + tip_len[j];
            if ((i < 80) != (j < 80)) {
                d += 0.40 + 0.004 * static_cast<Scalar>((i >= 80 ? (i - 80) : (j - 80)));
            } else if (i >= 80 && j >= 80) {
                // Additive caterpillar spine inside Clade B
                d += 0.004 * static_cast<Scalar>(j - i);
            }
            D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = d;
            D(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) = d;
        }
    }

    Tree tree = TreeEngine::build_spectral_scaffold_from_distances(D, names, true, 0.05, 0.15);

    REQUIRE(tree.num_leaves() == N);
    REQUIRE(tree.root_id != INVALID_INDEX);
    REQUIRE(tree.post_order.size() == tree.num_nodes());

    for (const auto& nm : names) {
        CHECK(tree.leaf_name_to_id.count(nm) == 1);
    }
    for (const auto& nd : tree.nodes) {
        if (nd.id != tree.root_id) {
            CHECK(std::isfinite(nd.branch_length));
            CHECK(nd.branch_length > 0.0);
        }
    }

    // Verify the root bipartition cleanly separates CladeA (0..79) from CladeB (80..159)
    REQUIRE(tree.nodes[tree.root_id].children.size() == 2);
    int32_t c0 = tree.nodes[tree.root_id].children[0];
    std::vector<int32_t> stk = {c0};
    size_t cnt_a = 0, cnt_b = 0;
    while (!stk.empty()) {
        int32_t u = stk.back();
        stk.pop_back();
        if (tree.nodes[u].is_leaf) {
            if (tree.nodes[u].name.rfind("CladeA_", 0) == 0) cnt_a++;
            else cnt_b++;
        }
        for (int32_t ch : tree.nodes[u].children) stk.push_back(ch);
    }
    CHECK(((cnt_a == 80 && cnt_b == 0) || (cnt_a == 0 && cnt_b == 80)));

    // Symmetric interleaved block matrix (A,B,B,A repeated, N = 80 > 64) where row sums are uniform
    {
        const size_t M = 80;
        std::vector<std::string> sym_names(M);
        std::vector<int> grp(M, 0);
        for (size_t i = 0; i < M; ++i) {
            const size_t mod = i % 4;
            grp[i] = (mod == 0 || mod == 3) ? 0 : 1;
            sym_names[i] = (grp[i] == 0 ? "SymA_" : "SymB_") + std::to_string(i);
        }
        Matrix D_sym = Matrix::Zero(M, M);
        for (size_t i = 0; i < M; ++i) {
            for (size_t j = i + 1; j < M; ++j) {
                const Scalar d = (grp[i] == grp[j]) ? 1.0 : 2.0;
                D_sym(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = d;
                D_sym(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) = d;
            }
        }
        Tree sym_tree = TreeEngine::build_spectral_scaffold_from_distances(D_sym, sym_names, true, 0.05, 0.15);
        REQUIRE(sym_tree.num_leaves() == M);
        REQUIRE(sym_tree.nodes[sym_tree.root_id].children.size() == 2);
        std::vector<int32_t> st = {sym_tree.nodes[sym_tree.root_id].children[0]};
        size_t sa = 0, sb = 0;
        while (!st.empty()) {
            int32_t u = st.back();
            st.pop_back();
            if (sym_tree.nodes[u].is_leaf) {
                if (sym_tree.nodes[u].name.rfind("SymA_", 0) == 0) sa++;
                else sb++;
            }
            for (int32_t ch : sym_tree.nodes[u].children) st.push_back(ch);
        }
        CHECK(((sa == 40 && sb == 0) || (sa == 0 && sb == 40)));
    }

    // Three-clade matrix (N = 90 > 64, 30 taxa each) verifying 2nd algebraic mode / hierarchical separation
    {
        const size_t M = 90;
        std::vector<std::string> tri_names(M);
        std::vector<int> grp(M, 0);
        for (size_t i = 0; i < M; ++i) {
            grp[i] = static_cast<int>(i / 30);
            tri_names[i] = "Clade" + std::to_string(grp[i]) + "_" + std::to_string(i);
        }
        Matrix D_tri = Matrix::Zero(M, M);
        for (size_t i = 0; i < M; ++i) {
            for (size_t j = i + 1; j < M; ++j) {
                const Scalar d = (grp[i] == grp[j]) ? 0.6 : 2.4;
                D_tri(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = d;
                D_tri(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) = d;
            }
        }
        Tree tri_tree = TreeEngine::build_spectral_scaffold_from_distances(D_tri, tri_names, true, 0.05, 0.15);
        REQUIRE(tri_tree.num_leaves() == M);

        tri_tree.compute_post_order();
        std::vector<std::array<size_t, 3>> clade_counts(tri_tree.num_nodes(), {0, 0, 0});
        for (int32_t nid : tri_tree.post_order) {
            const auto& nd = tri_tree.nodes[nid];
            if (nd.is_leaf) {
                if (nd.name.rfind("Clade0_", 0) == 0) clade_counts[nid][0] = 1;
                else if (nd.name.rfind("Clade1_", 0) == 0) clade_counts[nid][1] = 1;
                else if (nd.name.rfind("Clade2_", 0) == 0) clade_counts[nid][2] = 1;
            } else {
                for (int32_t ch : nd.children) {
                    for (int g = 0; g < 3; ++g) {
                        clade_counts[nid][g] += clade_counts[ch][g];
                    }
                }
            }
        }
        for (int g = 0; g < 3; ++g) {
            bool found_clade = false;
            for (size_t nid = 0; nid < tri_tree.num_nodes(); ++nid) {
                const auto& cc = clade_counts[nid];
                const size_t total = cc[0] + cc[1] + cc[2];
                if (total == 30 && cc[g] == 30) {
                    found_clade = true;
                    break;
                }
            }
            CHECK(found_clade);
        }
    }
}

