#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/alignment.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/nexus_utils.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/analyses/contrast_fel.hpp"
#include "hyphy/analyses/gard.hpp"
#include "hyphy/analyses/ohmic.hpp"
#include "hyphy/analyses/relax.hpp"
#include "hyphy/analyses/slac.hpp"
#include "hyphy/analyses/directional_fel.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/meme.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::analyses;

namespace {

struct TempFile {
    std::string path;
    TempFile(const std::string& name, const std::string& content) {
        path = "/tmp/hyphy3_adv_" + name;
        std::ofstream out(path, std::ios::binary | std::ios::trunc);
        out << content;
    }
    ~TempFile() { std::remove(path.c_str()); }
};

} // namespace

TEST_CASE("Adversarial: CR-only line endings in FASTA, PHYLIP, and CSV preferences") {
    TempFile fa("cr.fa", ">T1\rATGCGTTAC\r>T2\rATGCGTTAT\r>T3\rATGCGCTAC\r");
    auto aln = Alignment::from_fasta(fa.path);
    CHECK(aln.num_taxa == 3);
    CHECK(aln.num_codons == 3);
    CHECK(aln.taxon_names[0] == "T1");
    CHECK(aln.taxon_names[2] == "T3");

    TempFile phy("cr.phy", "3 6\rT1 ATGCGT\rT2 ATGCGC\rT3 ATGCGA\r");
    auto aln_p = Alignment::from_phylip(phy.path);
    CHECK(aln_p.num_taxa == 3);
    CHECK(aln_p.num_codons == 2);

    TempFile csv("cr.csv",
        "site,A,C,D,E,F,G,H,I,K,L,M,N,P,Q,R,S,T,V,W,Y\r"
        "1,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05,0.05\r");
    auto prefs = Preferences::from_csv(csv.path);
    CHECK(prefs.num_sites() == 1);
}

TEST_CASE("Adversarial: Newick comments, strict branch lengths, 1-taxon, duplicate leaves, and pruning") {
    // Nested comments skipped
    Tree t_nested = Tree::from_newick("((A[outer [inner]]:0.1,B:0.2):0.05,C:0.3);");
    CHECK(t_nested.num_leaves() == 3);

    // Unclosed comment and unmatched closing bracket throw
    CHECK_THROWS_AS(Tree::from_newick("(A:0.1,B:0.2[unclosed);"), std::runtime_error);
    CHECK_THROWS_AS(Tree::from_newick("(A:0.1,B:0.2]):0.1;"), std::runtime_error);

    // Negative, NaN, Inf, and trailing garbage branch lengths throw
    CHECK_THROWS_AS(Tree::from_newick("(A:-0.1,B:0.2,C:0.3);"), std::runtime_error);
    CHECK_THROWS_AS(Tree::from_newick("(A:nan,B:0.2,C:0.3);"), std::runtime_error);
    CHECK_THROWS_AS(Tree::from_newick("(A:inf,B:0.2,C:0.3);"), std::runtime_error);
    CHECK_THROWS_AS(Tree::from_newick("(A:0.1xyz,B:0.2,C:0.3);"), std::runtime_error);
    CHECK_THROWS_AS(Tree::from_newick("(A:abc,B:0.2,C:0.3);"), std::runtime_error);

    // 1-taxon Newick parses cleanly
    Tree t1 = Tree::from_newick("A;");
    CHECK(t1.num_leaves() == 1);
    CHECK(t1.nodes[t1.root_id].name == "A");

    // Duplicate leaves throw
    CHECK_THROWS_AS(Tree::from_newick("(A:0.1,A:0.2,B:0.3);"), std::runtime_error);

    // prune_to_leaves(unroot=true) must unroot a bifurcating root; unroot=false keeps it rooted
    Tree t_rooted = Tree::from_newick("((A:0.1,B:0.1):0.05,(C:0.1,D:0.1):0.05,Out:0.2);", /*keep_rooted=*/true);
    Tree p_unrooted = t_rooted.prune_to_leaves({"A", "B", "C", "D"}, /*unroot=*/true);
    CHECK(p_unrooted.nodes[p_unrooted.root_id].children.size() == 3);
    Tree p_rooted = t_rooted.prune_to_leaves({"A", "B", "C", "D"}, /*unroot=*/false);
    CHECK(p_rooted.nodes[p_rooted.root_id].children.size() == 2);

    // Extended Newick quotes labels with special characters
    Tree t_special = Tree::from_newick("('Taxon 1:A':0.1,'B,C':0.2,D:0.3);");
    std::string enwk = t_special.to_extended_newick();
    Tree t_round = Tree::from_newick(enwk);
    CHECK(t_round.num_leaves() == 3);
    CHECK(t_round.leaf_name_to_id.count("Taxon 1:A") == 1);
    CHECK(t_round.leaf_name_to_id.count("B,C") == 1);
}

TEST_CASE("Adversarial: NEXUS Matrix_A taxon, quoted tree name, nested/unclosed comments, and quoted FASTA") {
    // Nested / unclosed NEXUS comments
    CHECK(strip_nexus_comments("BEGIN [a [b] c] DATA;").find("DATA") != std::string::npos);
    CHECK_THROWS_AS(strip_nexus_comments("BEGIN [unclosed DATA;"), std::runtime_error);

    // Quoted tree name containing '=' and '('
    std::string nex_tree =
        "#NEXUS\n"
        "BEGIN TREES;\n"
        "  TREE 't = (1)' = (A:0.1,B:0.2,C:0.3);\n"
        "END;\n";
    Tree t_q = Tree::from_newick(nex_tree);
    CHECK(t_q.num_leaves() == 3);

    // Taxon named Matrix_A inside TAXLABELS must not prematurely trigger MATRIX block
    TempFile nex("matrix_taxon.nex",
        "#NEXUS\n"
        "BEGIN DATA;\n"
        "  DIMENSIONS NTAX=3 NCHAR=6;\n"
        "  FORMAT DATATYPE=DNA GAP=- MISSING=?;\n"
        "  TAXLABELS 'Matrix_A' TaxB TaxC;\n"
        "  MATRIX\n"
        "    Matrix_A ATGCGT\n"
        "    TaxB ATGCGC\n"
        "    TaxC ATGCGA\n"
        "  ;\n"
        "END;\n");
    auto aln_m = Alignment::from_nexus(nex.path);
    CHECK(aln_m.num_taxa == 3);
    CHECK(aln_m.num_codons == 2);

    // Quoted FASTA header with space
    TempFile qfa("quoted.fa", ">'Taxon 1'\nATGCGT\n>'Taxon 2'\nATGCGC\n>'Taxon 3'\nATGCGA\n");
    auto aln_q = Alignment::from_fasta(qfa.path);
    CHECK(aln_q.taxon_names[0] == "Taxon 1");
    CHECK(aln_q.taxon_names[1] == "Taxon 2");
}

TEST_CASE("Adversarial: 0-bp alignment, duplicate taxa, injective leaf reconciliation, transl_table=11, stats") {
    // 0-bp alignment rejected
    Alignment empty_bp;
    empty_bp.add_sequence("A", "");
    empty_bp.add_sequence("B", "");
    CHECK_THROWS_AS(empty_bp.finalize(GeneticCode::universal()), std::runtime_error);
    CHECK_THROWS_AS(empty_bp.finalize_nucleotide(), std::runtime_error);

    // Duplicate taxon (case-insensitive) rejected
    Alignment dup;
    dup.add_sequence("TaxA", "ATGCGT");
    dup.add_sequence("taxa", "ATGCGC");
    CHECK_THROWS_AS(dup.finalize(GeneticCode::universal()), std::runtime_error);

    // NCBI transl_table=11 registered with unique ID distinct from Blepharisma-Nuclear
    auto gc11 = GeneticCode::from_name("11");
    auto gc15 = GeneticCode::from_name("15");
    auto gc_bact = GeneticCode::from_name("Bacterial");
    CHECK(gc11->num_sense_codons == 61);
    CHECK(gc_bact->num_sense_codons == 61);
    CHECK(gc11->id != gc15->id);
    CHECK(GeneticCode::from_name("transl_table=11")->id == gc11->id);

    // Injective leaf reconciliation prevents two leaves collapsing onto one taxon
    Alignment aln_h;
    aln_h.add_sequence("Homo_sapiens", "ATGCGT");
    aln_h.add_sequence("Pan_troglodytes", "ATGCGC");
    aln_h.add_sequence("Gorilla", "ATGCGA");
    aln_h.finalize(GeneticCode::universal());
    Tree t_amb = Tree::from_newick("(Homo:0.1,Homo_sp:0.1,Gorilla:0.1);");
    LikelihoodEngine::reconcile_tree_leaf_names(t_amb, aln_h);
    CHECK(t_amb.leaf_name_to_id.size() == 3);

    // stats::chi2_p_value(+Inf) == 0.0, NaN preserved in BH/Holm without inflating m
    const double inf = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    CHECK(stats::chi2_p_value(inf, 1.0) == 0.0);
    CHECK(stats::chi2_p_value(nan, 1.0) == 1.0);
    auto bh = stats::benjamini_hochberg_fdr({0.01, nan, 0.04});
    REQUIRE(bh.size() == 3);
    CHECK(std::isnan(bh[1]));
    CHECK(bh[0] == doctest::Approx(0.02).epsilon(1e-12)); // m = 2, not 3
    CHECK(bh[2] == doctest::Approx(0.04).epsilon(1e-12));
    auto holm = stats::holm_bonferroni({0.01, nan, 0.04});
    REQUIRE(holm.size() == 3);
    CHECK(std::isnan(holm[1]));
    CHECK(holm[0] == doctest::Approx(0.02).epsilon(1e-12));
    CHECK(holm[2] == doctest::Approx(0.04).epsilon(1e-12));
}

TEST_CASE("Adversarial: GARD --population-size 0, RELAX 0 test branches, Contrast-FEL invariant site 1, IUPAC invariance") {
    // 1. RELAX throws on untagged tree (0 test branches)
    {
        Alignment aln;
        aln.add_sequence("A", "ATGGCTAAAGGT");
        aln.add_sequence("B", "ATGGCCAAAGGC");
        aln.add_sequence("C", "ATGGCGAAGGGG");
        aln.add_sequence("D", "ATGGCAAAGGGT");
        aln.finalize(GeneticCode::universal());
        Tree untagged = Tree::from_newick("((A:0.1,B:0.1):0.05,(C:0.1,D:0.1):0.05);");
        RELAXSettings rs;
        CHECK_THROWS_AS((void)RELAXAnalyzer::create(untagged, aln, rs), std::runtime_error);
    }

    // 2. GARD handles population_size = 0 and tiny alignments without crash or hang
    {
        Alignment aln;
        aln.add_sequence("T1", "ATGCGTACGTAGCTAGCTAGCTAGCTAGCTACGTACGT");
        aln.add_sequence("T2", "ATGCGTTCGTAGCTGGCTAGCTACGTAGCTACGTACGT");
        aln.add_sequence("T3", "ATGCGAACGTAGCTAGCGAGCTAGCTAGCGACGTACGT");
        aln.add_sequence("T4", "ATGCGGACGTAGCTAGCTTGCTAGCTAGCTACGTACGT");
        aln.finalize_nucleotide();
        GARDSettings gs;
        gs.population_size = 0;
        gs.max_breakpoints = 2;
        gs.max_stagnant_generations = 3;
        gs.quiet = true;
        GARDAnalyzer gard(aln, gs);
        auto gres = gard.run();
        CHECK(!std::isnan(gres.single_tree_aicc));
    }

    // 3. Contrast-FEL emits pairwise contrasts even when codon site 1 is invariant ATG (K=3 groups)
    {
        Alignment aln;
        aln.add_sequence("A1", "ATGGCTGTTTAC");
        aln.add_sequence("A2", "ATGGCCGTCTAT");
        aln.add_sequence("B1", "ATGGCGGTAGAG");
        aln.add_sequence("B2", "ATGAGAGTCGAA");
        aln.add_sequence("C1", "ATGGGAGTTCAC");
        aln.add_sequence("C2", "ATGGGGGTTCAT");
        aln.finalize(GeneticCode::universal());
        Tree t = Tree::from_newick("(((A1:0.1,A2:0.1){G1}:0.05,(B1:0.1,B2:0.1){G2}:0.05):0.05,(C1:0.1,C2:0.1){G3}:0.05);");
        ContrastFELSettings cs;
        cs.full_model = false;
        auto cfel = ContrastFELAnalyzer::create_and_fit(t, aln, cs);
        cfel.run(false, false);
        auto j = cfel.to_modern_json();
        CHECK(j["statistical_tests"].contains("pairwise_contrasts"));
        CHECK(j["statistical_tests"]["pairwise_contrasts"].size() == 3);
        CHECK(j["site_results"]["data"].contains("p_value_G1_vs_G2"));
    }

    // 4. SLAC throws when 0/N leaves match alignment
    {
        Alignment aln;
        aln.add_sequence("A", "ATGGCT");
        aln.add_sequence("B", "ATGGCC");
        aln.add_sequence("C", "ATGGCG");
        aln.finalize(GeneticCode::universal());
        Tree bad = Tree::from_newick("(X:0.1,Y:0.1,Z:0.1);");
        CHECK_THROWS_AS(SLACAnalyzer(bad, aln, MG94Parameters{}, SLACSettings{}), std::runtime_error);
    }

    // 5. IUPAC-ambiguous codon site (AAA vs TTY) is NOT falsely skipped as invariant in FEL/dFEL
    {
        Alignment aln;
        aln.add_sequence("A", "AAA");
        aln.add_sequence("B", "TTY");
        aln.add_sequence("C", "TTY");
        aln.add_sequence("D", "TTY");
        aln.finalize(GeneticCode::universal());
        Tree t = Tree::from_newick("((A:0.2,B:0.2):0.1,(C:0.2,D:0.2):0.1);");
        FELSettings fs;
        auto fel = FELAnalyzer::create_and_fit(t, aln, fs);
        auto fres = fel.run(false, false);
        REQUIRE(fres.size() == 1);
        CHECK(fres[0].beta > 0.0);
        CHECK(fres[0].log_l_alt < 0.0);

        // dFEL short-circuits 100%-gap site cleanly with log_l == 0.0
        Alignment gap_aln;
        gap_aln.add_sequence("A", "---");
        gap_aln.add_sequence("B", "---");
        gap_aln.add_sequence("C", "---");
        gap_aln.add_sequence("D", "---");
        gap_aln.finalize(GeneticCode::universal());
        DirectionalFELAnalyzer dfel(t, gap_aln, MG94Parameters{}, DirectionalFELSettings{});
        auto dres = dfel.run(false, false);
        REQUIRE(dres.size() == 1);
        CHECK(dres[0].log_l_alt == 0.0);
    }
}
