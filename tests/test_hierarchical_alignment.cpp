#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include <doctest/doctest.h>

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/horizon_bubbles.hpp"
#include "hyphy/analyses/hierarchical_selection.hpp"

#include <cmath>
#include <cstring>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using namespace hyphy::core;
using namespace hyphy::opt;
using namespace hyphy::analyses;

namespace {

inline void check_or_throw(bool cond, const std::string& msg) {
    if (!cond) {
        throw std::runtime_error("HierarchicalAlignmentTest failure: " + msg);
    }
}

uint64_t double_bits(double v) {
    uint64_t bits = 0;
    std::memcpy(&bits, &v, sizeof(bits));
    return bits;
}

FELAnalyzer run_fel_on_alignment(
    const Alignment& aln,
    const Tree& initial_tree,
    bool weight_homology = false
) {
    Tree t = initial_tree;
    LikelihoodEngine::reconcile_tree_leaf_names(t, aln);

    GTRFitter gtr_fitter(t, aln);
    auto gtr_res = gtr_fitter.fit();

    MG94Parameters mg_params;
    mg_params.theta_AC = gtr_res.params.theta_AC;
    mg_params.theta_AT = gtr_res.params.theta_AT;
    mg_params.theta_CG = gtr_res.params.theta_CG;
    mg_params.theta_CT = gtr_res.params.theta_CT;
    mg_params.theta_GT = gtr_res.params.theta_GT;

    MG94Fitter mg_fitter(gtr_res.tree, aln);
    auto mg_res = mg_fitter.fit_omega_and_scale(1.0, mg_params);
    mg_params.alpha = 1.0;
    mg_params.beta = mg_res.x_opt(0);

    FELSettings fsettings;
    fsettings.full_model = false;
    fsettings.weight_homology = weight_homology;
    FELAnalyzer fel(mg_res.tree, aln, mg_params, fsettings);
    fel.global_log_l = mg_res.log_likelihood;
    fel.has_gtr_fit = true;
    fel.gtr_log_l = gtr_res.log_likelihood;
    fel.gtr_aicc = gtr_res.aicc;
    fel.gtr_rates = gtr_res.params;
    fel.run(false, false);
    return fel;
}

// Helper to create an in-memory twin-duplicated clade on `arch` by splitting every leaf
// in `clade_leaf_names` into `(orig_leaf:0.001, orig_leaf_dup:0.001)` cherry inside the tree.
HierarchicalArchive duplicate_clade_leaves_cleanly(
    const HierarchicalArchive& src,
    size_t comp_idx,
    const std::set<std::string>& clade_leaf_names,
    size_t extra_block_idx
) {
    HierarchicalArchive dst = src;
    auto& comp = dst.components.at(comp_idx);
    auto sid_map = dst.build_seq_id_index_map();

    size_t next_seq_id = 0;
    for (const auto& s : dst.seqs) next_seq_id = std::max(next_seq_id, s.seq_id + 1);
    size_t next_node_id = 0;
    for (const auto& nd : comp.tree_nodes) next_node_id = std::max(next_node_id, nd.node_id + 1);

    std::unordered_map<size_t, size_t> old_loc_to_dup_loc;
    const size_t orig_m = comp.seq_ids.size();

    // Record existing leaf node indices in tree_nodes before appending new nodes
    std::vector<size_t> orig_leaf_tree_indices;
    for (size_t i = 0; i < comp.tree_nodes.size(); ++i) {
        if (comp.tree_nodes[i].is_leaf) orig_leaf_tree_indices.push_back(i);
    }

    for (size_t idx : orig_leaf_tree_indices) {
        auto orig_nd = comp.tree_nodes[idx];
        if (orig_nd.local_seq_idx < 0 || static_cast<size_t>(orig_nd.local_seq_idx) >= orig_m) continue;
        size_t old_loc = static_cast<size_t>(orig_nd.local_seq_idx);
        const auto& base_sq = dst.seqs[sid_map.at(comp.seq_ids[old_loc])];
        if (clade_leaf_names.count(base_sq.name) == 0) continue;

        HierarchicalSeq dup_sq = base_sq;
        dup_sq.seq_id = next_seq_id++;
        dup_sq.local_seq_idx = comp.seq_ids.size();
        dup_sq.name = base_sq.name + "_twin";
        size_t dup_loc = dup_sq.local_seq_idx;
        old_loc_to_dup_loc[old_loc] = dup_loc;
        comp.seq_ids.push_back(dup_sq.seq_id);
        dst.seqs.push_back(std::move(dup_sq));

        // Convert original leaf node in-place into an internal bifurcating parent of (orig_child, dup_child)
        size_t orig_child_id = next_node_id++;
        size_t dup_child_id = next_node_id++;

        SquintTreeNode orig_child;
        orig_child.node_id = orig_child_id;
        orig_child.is_leaf = true;
        orig_child.label = base_sq.name;
        orig_child.local_seq_idx = static_cast<int64_t>(old_loc);

        SquintTreeNode dup_child;
        dup_child.node_id = dup_child_id;
        dup_child.is_leaf = true;
        dup_child.label = base_sq.name + "_twin";
        dup_child.local_seq_idx = static_cast<int64_t>(dup_loc);

        comp.tree_nodes[idx].is_leaf = false;
        comp.tree_nodes[idx].label = base_sq.name + "_cherry";
        comp.tree_nodes[idx].local_seq_idx = -1;
        comp.tree_nodes[idx].left_node_id = static_cast<int64_t>(orig_child_id);
        comp.tree_nodes[idx].right_node_id = static_cast<int64_t>(dup_child_id);
        comp.tree_nodes[idx].len_left = 0.001;
        comp.tree_nodes[idx].len_right = 0.001;

        comp.tree_nodes.push_back(std::move(orig_child));
        comp.tree_nodes.push_back(std::move(dup_child));
    }

    // Propagate segments to twin sequences on GlobalFine blocks and all CladeLocalFine blocks owned by target clade
    for (size_t bi = 0; bi < comp.blocks.size(); ++bi) {
        auto& blk = comp.blocks[bi];
        if (blk.scale == ColumnScale::GlobalFine || blk.owner_node_id == 14 || bi == extra_block_idx) {
            std::vector<BlockSegment> extra_segs;
            for (const auto& seg : blk.segments) {
                auto it = old_loc_to_dup_loc.find(seg.local_seq_idx);
                if (it != old_loc_to_dup_loc.end()) {
                    BlockSegment dseg = seg;
                    dseg.local_seq_idx = it->second;
                    dseg.seq_id = comp.seq_ids[it->second];
                    extra_segs.push_back(dseg);
                }
            }
            for (const auto& es : extra_segs) blk.segments.push_back(es);
        }
    }
    comp.newick_tree.clear(); // force rebuild from tree_nodes so twins appear in Newick
    return dst;
}

} // namespace

// Assertion 1: Flat vs .hnex Global Core Parity
TEST_CASE("Assertion 1: Flat FASTA vs .hnex Global Core Parity on cd2") {
    const std::string hnex_path = HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hnex";
    const std::string core_fa_path = HYPHY3_SOURCE_DIR "/tests/data/squint/cd2_global_core.fa";

    HierarchicalArchive arch = HierarchicalArchive::from_hnex_file(hnex_path);
    MaterializeOptions mopts;
    mopts.scale_filter = SquintScaleFilter::GlobalCoreOnly;
    Alignment hnex_core = arch.materialize_component(0, mopts);
    Tree tree = Tree::from_newick(hnex_core.embedded_tree_newick);

    Alignment flat_core = Alignment::from_fasta(core_fa_path, hnex_core.code);

    check_or_throw(hnex_core.num_codons == flat_core.num_codons, "GlobalCoreOnly site count matches cd2_global_core.fa");
    check_or_throw(hnex_core.num_taxa == flat_core.num_taxa, "GlobalCoreOnly taxon count matches cd2_global_core.fa");

    FELAnalyzer fel_hnex = run_fel_on_alignment(hnex_core, tree, false);
    FELAnalyzer fel_flat = run_fel_on_alignment(flat_core, tree, false);

    check_or_throw(std::abs(fel_hnex.global_log_l - fel_flat.global_log_l) < 1e-4,
                   "Global MG94 logL parity |dlnL| < 1e-4");
    check_or_throw(fel_hnex.site_results.size() == fel_flat.site_results.size(), "Site count matches");
    for (size_t s = 0; s < fel_hnex.site_results.size(); ++s) {
        double dlrt = std::abs(fel_hnex.site_results[s].lrt - fel_flat.site_results[s].lrt);
        double dp = std::abs(fel_hnex.site_results[s].p_value - fel_flat.site_results[s].p_value);
        check_or_throw(dlrt < 1e-4 && dp < 1e-4, "Site FEL LRT & p-value parity < 1e-4");
    }
}

// Assertion 2: .hnex vs .hdb Equivalence
#ifdef HYPHY3_HAS_SQLITE
TEST_CASE("Assertion 2: .hnex vs .hdb SQLite exact materialization & region equivalence") {
    const std::string hnex_path = HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hnex";
    const std::string hdb_path = HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hdb";

    HierarchicalArchive a_hnex = HierarchicalArchive::from_hnex_file(hnex_path);
    HierarchicalArchive a_hdb = HierarchicalArchive::from_hdb_file(hdb_path);

    check_or_throw(a_hnex.components.size() == a_hdb.components.size(), "Component count matches");

    MaterializeOptions mopts;
    Alignment aln_hnex = a_hnex.materialize_component(0, mopts);
    Alignment aln_hdb = a_hdb.materialize_component(0, mopts);

    check_or_throw(aln_hnex.taxon_names == aln_hdb.taxon_names, "Taxon names match");
    check_or_throw(aln_hnex.num_codons == aln_hdb.num_codons, "Codon count matches");
    check_or_throw(aln_hnex.site_homology_posteriors.size() == aln_hdb.site_homology_posteriors.size(), "Posterior size matches");
    for (size_t t = 0; t < aln_hnex.num_taxa; ++t) {
        check_or_throw(aln_hnex.sequences[t].codons == aln_hdb.sequences[t].codons, "Codon vectors match");
    }
    for (size_t c = 0; c < aln_hnex.site_homology_posteriors.size(); ++c) {
        check_or_throw(std::abs(aln_hnex.site_homology_posteriors[c] - aln_hdb.site_homology_posteriors[c]) < 1e-12,
                       "Site homology posteriors match");
    }
    check_or_throw(aln_hnex.hierarchical_meta && aln_hdb.hierarchical_meta, "Hierarchical metadata present");
    check_or_throw(aln_hnex.hierarchical_meta->site_owner_leaves == aln_hdb.hierarchical_meta->site_owner_leaves,
                   "Directed clade owner leaf sets match");
    check_or_throw(aln_hnex.hierarchical_meta->horizon_bubbles.size() == aln_hdb.hierarchical_meta->horizon_bubbles.size(),
                   "Horizon bubbles count matches");
    check_or_throw(aln_hnex.hierarchical_meta->frameshifts_repaired.size() == aln_hdb.hierarchical_meta->frameshifts_repaired.size(),
                   "Frameshift records count matches");

    // Verify --region window parity across .hnex and .hdb (SQLite pre-filtered blocks + region materialization)
    MaterializeOptions r_opts;
    r_opts.region_spec = "Human:10-60";
    Alignment r_hnex = a_hnex.materialize_component(0, r_opts);
    Alignment r_hdb_full = a_hdb.materialize_component(0, r_opts);
    HierarchicalArchive a_hdb_reg = HierarchicalArchive::from_hdb_file(hdb_path, 0, "Human:10-60");
    Alignment r_hdb_slice = a_hdb_reg.materialize_component(0, r_opts);

    check_or_throw(a_hdb_reg.components[0].blocks.size() < a_hdb.components[0].blocks.size(),
                   "SQLite region query pushed block filter down to storage");
    check_or_throw(r_hnex.num_codons == r_hdb_full.num_codons && r_hnex.num_codons > 0,
                   "Region window codon count matches across .hnex and .hdb");
    check_or_throw(r_hdb_slice.num_codons == r_hnex.num_codons,
                   "SQLite region filter matches in-memory region window");
    for (size_t t = 0; t < r_hnex.num_taxa; ++t) {
        check_or_throw(r_hnex.sequences[t].codons == r_hdb_slice.sequences[t].codons,
                       "Region window codons match exactly across .hnex and .hdb");
    }
}
#endif

// Assertion 3: Nuisance Sharing vs Outgroup-Polluted Baseline & <3-taxon Skip
TEST_CASE("Assertion 3: Lentivirus vpx/vpu stratified subtree isolation, outgroup invariance & <3 skip") {
    const std::string lenti_path = HYPHY3_SOURCE_DIR "/tests/data/squint/lentivirus_vpx_vpu.hnex";
    HierarchicalArchive arch = HierarchicalArchive::from_hnex_file(lenti_path);

    CommonCLIOptions cli_opts;
    cli_opts.alignment_file = lenti_path;
    cli_opts.nuisance_sharing = "shared";
    cli_opts.partition_branches = "proportional";
    cli_opts.full_model = false;

    LoadedCodonDataset ds;
    ds.aln = arch.materialize_component(0, MaterializeOptions{});
    ds.gcode = ds.aln.code;
    ds.tree = Tree::from_newick(ds.aln.embedded_tree_newick);
    LikelihoodEngine::reconcile_tree_leaf_names(ds.tree, ds.aln);

    StratifiedNuisanceFit fit_orig = fit_stratified_nuisance_models(arch, 0, ds.aln, ds.tree, cli_opts, false);
    check_or_throw(fit_orig.part_fits.size() >= 3, "Expected GlobalFine plus vpu & vpx CladeLocalFine partitions");

    // Verify partition taxon containment (no outgroup taxa leaked into vpu or vpx partitions)
    int vpu_pk = -1, vpx_pk = -1;
    for (size_t pk = 0; pk < fit_orig.part_fits.size(); ++pk) {
        const auto& pf = fit_orig.part_fits[pk];
        if (pf.partition.scale == ColumnScale::CladeLocalFine) {
            bool all_vpu = !pf.partition.leaf_names.empty();
            bool all_vpx = !pf.partition.leaf_names.empty();
            for (const auto& nm : pf.partition.leaf_names) {
                if (nm.find("_vpu") == std::string::npos) all_vpu = false;
                if (nm.find("_vpx") == std::string::npos) all_vpx = false;
            }
            check_or_throw(all_vpu || all_vpx, "CladeLocal partition strictly contains only ingroup leaves");
            check_or_throw(pf.partition.alignment.num_taxa >= 3, "Active clade partitions all have >= 3 taxa");
            check_or_throw(pf.partition.branch_scale > 0.0, "Proportional branch_scale > 0");
            if (all_vpu && pf.partition.owner_node_id == 13 && pf.partition.leaf_names.size() == 4) {
                vpu_pk = static_cast<int>(pk);
            }
            if (all_vpx && pf.partition.owner_node_id == 10 && pf.partition.leaf_names.size() == 4) {
                vpx_pk = static_cast<int>(pk);
            }
        }
    }
    check_or_throw(vpu_pk >= 0 && vpx_pk >= 0, "Found both 4-taxon vpu (owner=13) and vpx (owner=10) partitions");

    // Shared theta exchangeabilities copied identically from GlobalCore
    for (const auto& pf : fit_orig.part_fits) {
        check_or_throw(std::abs(pf.mg94_params.theta_CT - fit_orig.shared_mg94_params.theta_CT) < 1e-12,
                       "Shared theta_CT propagated identically");
    }

    FELSettings fel_settings;
    fel_settings.full_model = false;
    Provenance prov;
    nlohmann::json fel_orig_json = run_stratified_fel(arch, 0, ds, cli_opts, fel_settings, prov);

    // Clone archive and circularly shift authentic vpx-only CladeLocal codons in vpx outgroups
    HierarchicalArchive arch_perm = arch;
    const auto& orig_comp = arch.components[0];
    for (const auto& blk : orig_comp.blocks) {
        if (blk.scale == ColumnScale::CladeLocalFine &&
            (blk.owner_node_id == 10 || blk.owner_node_id == 9)) { // vpx clade nodes N2 (4 taxa) and N1 (3 taxa)
            for (const auto& seg : blk.segments) {
                auto& seq_str = arch_perm.seqs[seg.local_seq_idx].raw_seq;
                size_t len_nt = (seg.end_pos - seg.start_pos) * 3;
                if (len_nt >= 6 && seg.start_pos * 3 + len_nt <= seq_str.size()) {
                    std::string sub = seq_str.substr(seg.start_pos * 3, len_nt);
                    // Circularly permute codons by +1 codon strictly within authentic vpx segment
                    std::string rotated = sub.substr(3) + sub.substr(0, 3);
                    seq_str.replace(seg.start_pos * 3, len_nt, rotated);
                }
            }
        }
    }

    LoadedCodonDataset ds_perm = ds;
    ds_perm.aln = arch_perm.materialize_component(0, MaterializeOptions{});
    ds_perm.tree = Tree::from_newick(ds_perm.aln.embedded_tree_newick);
    LikelihoodEngine::reconcile_tree_leaf_names(ds_perm.tree, ds_perm.aln);

    StratifiedNuisanceFit fit_perm = fit_stratified_nuisance_models(arch_perm, 0, ds_perm.aln, ds_perm.tree, cli_opts, false);
    check_or_throw(std::abs(fit_orig.part_fits[vpu_pk].mg94_log_l - fit_perm.part_fits[vpu_pk].mg94_log_l) < 1e-6,
                   "Outgroup CladeLocal mutation leaves ingroup vpu logL invariant");

    nlohmann::json fel_perm_json = run_stratified_fel(arch_perm, 0, ds_perm, cli_opts, fel_settings, prov);
    const auto& orig_scales = fel_orig_json["site_results"]["data"]["owner_clade"];
    const auto& orig_pvals = fel_orig_json["site_results"]["data"]["p_value"];
    const auto& perm_pvals = fel_perm_json["site_results"]["data"]["p_value"];
    size_t vpu_sites_checked = 0;
    for (size_t i = 0; i < orig_scales.size(); ++i) {
        std::string oc = orig_scales[i].get<std::string>();
        if (oc == "N5" || oc == "N4") { // vpu clade N5 and sub-clade N4
            check_or_throw(std::abs(orig_pvals[i].get<double>() - perm_pvals[i].get<double>()) < 1e-6,
                           "Outgroup mutation leaves vpu FEL p-value invariant < 1e-6");
            vpu_sites_checked++;
        }
    }
    check_or_throw(vpu_sites_checked >= 50, "Checked vpu FEL site invariance");

    // Verify < 3-taxon clade block produces skipped_reason == "fewer_than_3_taxa" on cd2.hnex (which has 2-taxon Mouse/Rat N1 clade)
    HierarchicalArchive cd2_arch = HierarchicalArchive::from_hnex_file(HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hnex");
    Alignment cd2_full = cd2_arch.materialize_component(0, MaterializeOptions{});
    Tree cd2_tree = Tree::from_newick(cd2_full.embedded_tree_newick);
    LikelihoodEngine::reconcile_tree_leaf_names(cd2_tree, cd2_full);
    StratifiedCohort cd2_cohort = cd2_arch.materialize_stratified_partitions(0, cd2_tree, cd2_full, StratifiedOptions{});
    bool saw_fewer_than_3 = false;
    for (const auto& sk : cd2_cohort.skipped_partitions) {
        if (sk.skipped_reason == "fewer_than_3_taxa") {
            saw_fewer_than_3 = true;
            break;
        }
    }
    check_or_throw(saw_fewer_than_3, "2-taxon clade recorded skipped_reason == 'fewer_than_3_taxa'");
}

// Assertion 4: Column-Normalized ΔAICc F3x4 Promotion, Pseudoreplication Invariance, & Multi-Component K>1
TEST_CASE("Assertion 4: F3x4 ΔAICc promotion, pseudoreplication invariance & K=7 mixed archive") {
    // Part A: K=7 mixed component archive
    const std::string mixed_path = HYPHY3_SOURCE_DIR "/tests/data/squint/mixed_k7.hnex";
    HierarchicalArchive mixed_arch = HierarchicalArchive::from_hnex_file(mixed_path);
    check_or_throw(mixed_arch.components.size() == 7, "mixed_k7.hnex has 7 components");

    CommonCLIOptions opts;
    opts.alignment_file = mixed_path;
    opts.full_model = false;
    opts.json_format = JSONFormat::ModernV3;
    Provenance prov;
    nlohmann::json k7_json = run_multi_component_hierarchical(
        mixed_arch, opts, nullptr,
        [&](size_t cidx, const LoadedCodonDataset& cds) {
            FELSettings fs;
            fs.full_model = false;
            return run_stratified_fel(mixed_arch, cidx, cds, opts, fs, prov);
        });

    check_or_throw(k7_json.contains("$schema") && k7_json.contains("schema_version"), "Root projects v3 keys");
    check_or_throw(k7_json.contains("dataset") && k7_json.contains("site_results"), "Root projects first valid component");
    check_or_throw(k7_json.contains("components") && k7_json["components"].size() == 7, "7 component entries preserved");

    size_t ok_comps = 0, skipped_comps = 0;
    for (const auto& ce : k7_json["components"]) {
        if (ce.contains("skipped_reason")) {
            skipped_comps++;
            check_or_throw(ce["skipped_reason"].get<std::string>() == "fewer_than_3_taxa", "Small components skipped cleanly");
        } else {
            ok_comps++;
            check_or_throw(ce.contains("result"), "Valid component holds result object");
        }
    }
    check_or_throw(ok_comps == 3 && skipped_comps == 4, "mixed_k7.hnex yields 3 analyzed components and 4 skipped");

    // Part B: Compositional shift ΔAICc > 10 promotion & pseudoreplication invariance
    // Graft authentic 100-codon GC3-rich RBP3 CDS slices (tests/data/rbp3.nex, GC3=78%) onto CD2's 4-taxon primate clade (owner 14 = N4, GC3=50%)
    HierarchicalArchive cd2_arch = HierarchicalArchive::from_hnex_file(HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hnex");
    Alignment rbp3_aln = Alignment::load(HYPHY3_SOURCE_DIR "/tests/data/rbp3.nex");

    const size_t shift_codons = 100;
    auto& cd2_comp = cd2_arch.components[0];
    const size_t orig_ncols = cd2_comp.num_columns;
    HierarchicalBlock rbp3_block;
    rbp3_block.block_id = cd2_comp.blocks.size();
    rbp3_block.col_start = orig_ncols;
    rbp3_block.col_len = shift_codons;
    rbp3_block.scale = ColumnScale::CladeLocalFine;
    rbp3_block.owner_node_id = 14; // N4: Human, Chimp, Baboon, RhMonkey
    rbp3_block.fine_posteriors.assign(shift_codons, 1.0);
    rbp3_block.bubble_posteriors.assign(shift_codons, 0.0);

    for (size_t loc = 0; loc < 4; ++loc) {
        std::string authentic_rbp3_slice;
        authentic_rbp3_slice.reserve(shift_codons * 3);
        const std::string& rseq = rbp3_aln.sequences[loc].raw_seq;
        for (size_t p = 0; p + 2 < rseq.size() && authentic_rbp3_slice.size() < shift_codons * 3; p += 3) {
            if (rbp3_aln.code->triplet_to_sense(rseq[p], rseq[p + 1], rseq[p + 2]) >= 0) {
                authentic_rbp3_slice.append(rseq, p, 3);
            }
        }
        check_or_throw(authentic_rbp3_slice.size() == shift_codons * 3, "Extracted 100 sense codons from rbp3.nex");

        size_t old_len = cd2_arch.seqs[loc].seq_len;
        cd2_arch.seqs[loc].raw_seq += authentic_rbp3_slice;
        cd2_arch.seqs[loc].seq_len = old_len + shift_codons;

        BlockSegment seg;
        seg.local_seq_idx = loc;
        seg.seq_id = cd2_arch.seqs[loc].seq_id;
        seg.start_pos = old_len;
        seg.end_pos = old_len + shift_codons;
        rbp3_block.segments.push_back(seg);
    }
    const size_t extra_block_idx = cd2_comp.blocks.size();
    cd2_comp.blocks.push_back(std::move(rbp3_block));
    cd2_comp.num_columns += shift_codons;
    cd2_comp.num_clade_local_cols += shift_codons;

    Alignment cd2_shift_full = cd2_arch.materialize_component(0, MaterializeOptions{});
    Tree cd2_shift_tree = Tree::from_newick(cd2_shift_full.embedded_tree_newick);
    LikelihoodEngine::reconcile_tree_leaf_names(cd2_shift_tree, cd2_shift_full);
    StratifiedCohort cohort_orig = cd2_arch.materialize_stratified_partitions(0, cd2_shift_tree, cd2_shift_full, StratifiedOptions{});

    const StratifiedPartition* promo_part = nullptr;
    for (const auto& pt : cohort_orig.partitions) {
        if (pt.scale == ColumnScale::CladeLocalFine && pt.owner_node_id == 14) {
            promo_part = &pt;
            break;
        }
    }
    check_or_throw(promo_part != nullptr, "Materialized shifted N4 CladeLocal partition");
    check_or_throw(promo_part->alignment.num_codons == 11 + shift_codons,
                   "Partition has 11 native N4 + 100 grafted = 111 codons");
    check_or_throw(promo_part->delta_aicc_f3x4 > 10.0,
                   "Expected delta_aicc_f3x4 > 10 on GC3-rich RBP3 slice grafted onto CD2 core (got " +
                   std::to_string(promo_part->delta_aicc_f3x4) + ")");
    check_or_throw(promo_part->freq_source == "partition_f3x4_aicc", "Promoted to partition_f3x4_aicc");

    // Duplicate all 4 primate sequences as twin pairs (4 -> 8 taxa in clade) & verify column-normalized ΔAICc invariance
    HierarchicalArchive arch_dup = duplicate_clade_leaves_cleanly(
        cd2_arch, 0, {"Human", "Chimp", "Baboon", "RhMonkey"}, extra_block_idx);
    Alignment aln_dup = arch_dup.materialize_component(0, MaterializeOptions{});
    Tree tree_dup = Tree::from_newick(aln_dup.embedded_tree_newick);
    LikelihoodEngine::reconcile_tree_leaf_names(tree_dup, aln_dup);
    StratifiedCohort cohort_dup = arch_dup.materialize_stratified_partitions(0, tree_dup, aln_dup, StratifiedOptions{});

    const StratifiedPartition* dup_part = nullptr;
    for (const auto& pt : cohort_dup.partitions) {
        if (pt.scale == ColumnScale::CladeLocalFine && pt.owner_node_id == 14) {
            dup_part = &pt;
            break;
        }
    }
    check_or_throw(dup_part != nullptr && dup_part->leaf_names.size() == 8, "Twin-duplicated clade has 8 taxa");
    check_or_throw(dup_part->freq_source == "partition_f3x4_aicc", "Twin-duplicated clade stays promoted");
    check_or_throw(std::abs(promo_part->delta_aicc_f3x4 - dup_part->delta_aicc_f3x4) < 1e-9,
                   "Column-normalized delta_aicc_f3x4 is invariant to twin pseudoreplication");

    // Also verify default non-shifted clade stays on clade_pooled_f3x4 (lentivirus vpu/vpx homogeneous composition or <80 col block)
    HierarchicalArchive cd2_plain = HierarchicalArchive::from_hnex_file(HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hnex");
    // Attach an authentic 40-codon (< 80 codon threshold) CD2 primate slice cleanly -> must remain clade_pooled_f3x4
    auto& plain_comp = cd2_plain.components[0];
    HierarchicalBlock short_blk;
    short_blk.block_id = plain_comp.blocks.size();
    short_blk.col_start = plain_comp.num_columns;
    short_blk.col_len = 40;
    short_blk.scale = ColumnScale::CladeLocalFine;
    short_blk.owner_node_id = 14;
    short_blk.fine_posteriors.assign(40, 1.0);
    for (size_t loc = 0; loc < 4; ++loc) {
        size_t old_len = cd2_plain.seqs[loc].seq_len;
        cd2_plain.seqs[loc].raw_seq += cd2_plain.seqs[loc].raw_seq.substr(0, 120);
        cd2_plain.seqs[loc].seq_len = old_len + 40;
        short_blk.segments.push_back({loc, cd2_plain.seqs[loc].seq_id, old_len, old_len + 40});
    }
    plain_comp.blocks.push_back(std::move(short_blk));
    plain_comp.num_columns += 40;
    plain_comp.num_clade_local_cols += 40;
    Alignment aln_short = cd2_plain.materialize_component(0, MaterializeOptions{});
    Tree t_short = Tree::from_newick(aln_short.embedded_tree_newick);
    LikelihoodEngine::reconcile_tree_leaf_names(t_short, aln_short);
    StratifiedCohort ch_short = cd2_plain.materialize_stratified_partitions(0, t_short, aln_short, StratifiedOptions{});
    for (const auto& pt : ch_short.partitions) {
        if (pt.scale == ColumnScale::CladeLocalFine && pt.owner_node_id == 14) {
            check_or_throw(pt.freq_source == "clade_pooled_f3x4", "<80-codon block uses clade_pooled_f3x4");
        }
    }
}

// Assertion 5: Horizon Bubble Extraction, Mode Safety, & Frameshift Provenance
TEST_CASE("Assertion 5: GJD2 bubble disorder shift, protein mode rejection & Kringle frameshift") {
    const std::string gjd2_path = HYPHY3_SOURCE_DIR "/tests/data/squint/gjd2_bubble.hnex";
    HierarchicalArchive gjd2 = HierarchicalArchive::from_hnex_file(gjd2_path);
    check_or_throw(gjd2.mode == SquintMode::Protein, "gjd2_bubble.hnex has mode=protein");

    auto bubs = HorizonBubbleAnalyzer::analyze(gjd2, 0);
    check_or_throw(!bubs.empty(), "gjd2_bubble.hnex has at least one HorizonBubble");
    const auto& b0 = bubs[0];
    check_or_throw(b0.left_taxa.size() == 10 && b0.right_taxa.size() == 8, "Bubble 0 clade sizes 10 vs 8");

    bool saw_qdsm = false, saw_disorder = false;
    for (const auto& lt : b0.left_taxa) {
        if (lt.extracted_seq == "QDSM") {
            saw_qdsm = true;
            check_or_throw(lt.length_tokens == 4, "QDSM len=4");
            check_or_throw(std::abs(lt.gpc_disorder_fraction) < 1e-12, "QDSM gpc_disorder_fraction=0.0");
        }
    }
    for (const auto& rt : b0.right_taxa) {
        if (rt.extracted_seq == "PPESIGGPGGTGGGGSGGG") {
            saw_disorder = true;
            check_or_throw(rt.length_tokens == 19, "PPESIGGPGGTGGGGSGGG len=19");
            check_or_throw(std::abs(rt.gpc_disorder_fraction - (14.0 / 19.0)) < 1e-9, "gpc_disorder_fraction = 14/19");
        }
    }
    check_or_throw(saw_qdsm && saw_disorder, "Exact GJD2 bubble slices extracted");

    bool len_sig = false, gpc_sig = false;
    for (const auto& ft : b0.feature_tests) {
        if (ft.feature == "length_tokens" && ft.mann_whitney_p < 0.05) len_sig = true;
        if (ft.feature == "gpc_disorder_fraction" && ft.mann_whitney_p < 0.05) gpc_sig = true;
    }
    check_or_throw(len_sig && gpc_sig, "Tie-exact Mann-Whitney U p < 0.05 on length_tokens and gpc_disorder_fraction");

    // Mode safety: Alignment::load must reject mode=protein .hnex rather than silently reading protein chars as codons
    bool threw_mode_err = false;
    try {
        (void)Alignment::load(gjd2_path);
    } catch (const std::exception&) {
        threw_mode_err = true;
    }
    check_or_throw(threw_mode_err, "Alignment::load rejects mode=protein .hnex cleanly");

    // Frameshift provenance in kringle.hnex
    const std::string kringle_path = HYPHY3_SOURCE_DIR "/tests/data/squint/kringle.hnex";
    HierarchicalArchive kringle = HierarchicalArchive::from_hnex_file(kringle_path);
    Alignment kr_aln = kringle.materialize_component(0, MaterializeOptions{});
    check_or_throw(kr_aln.hierarchical_meta != nullptr, "Kringle hierarchical metadata attached");
    bool found_fa12 = false;
    for (const auto& fs : kr_aln.hierarchical_meta->frameshifts_repaired) {
        if (fs.seq_name == "fa12_human" && fs.phase_shift == 2 && fs.nt_pos == 105) {
            found_fa12 = true;
        }
    }
    check_or_throw(found_fa12, "kringle.hnex exposes fa12_human phase_shift=2 nt_pos=105 frameshift");
}

// Assertion 6: Quoted Newick Labels, mito_tga_trp, & --weight-homology
TEST_CASE("Assertion 6: Quoted Newick labels, mito_tga_trp auto-selection & --weight-homology") {
    // 6a: Quoted Newick with spaces, colons, apostrophes, and degree-1 tag contraction
    std::string raw_nwk = "(('Taxon A:1':0.1,'O''Brien''s seq'{FG}:0.2)N1:0.3,'Outgroup 1'{BG}:0.4)Root;";
    Tree t = Tree::from_newick(raw_nwk);
    Tree pruned = t.prune_to_leaves({"O'Brien's seq", "Outgroup 1"}, true);
    std::string rt_nwk = pruned.to_newick();
    Tree reparsed = Tree::from_newick(rt_nwk);

    bool found_obrien_fg = false, found_outgroup = false;
    for (const auto& nd : reparsed.nodes) {
        if (nd.is_leaf && nd.name == "O'Brien's seq") {
            found_obrien_fg = (nd.model_tag == "FG");
        }
        if (nd.is_leaf && nd.name == "Outgroup 1") {
            found_outgroup = (nd.model_tag == "BG");
        }
    }
    check_or_throw(found_obrien_fg && found_outgroup,
                   "Tree::prune_to_leaves + to_newick preserves apostrophes, colons, spaces & model_tags");

    // 6b: mito_tga_trp auto-selects 62-sense Mold-Protozoan-mtDNA
    HierarchicalArchive mito_arch = HierarchicalArchive::from_hnex_file(HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hnex");
    mito_arch.mito_tga_trp = true;
    MaterializeOptions mopts_mito;
    mopts_mito.allow_auto_mito_code = true;
    Alignment mito_aln = mito_arch.materialize_component(0, mopts_mito, nullptr);
    check_or_throw(mito_aln.code != nullptr && mito_aln.code->num_sense_codons == 62,
                   "mito_tga_trp auto-selects 62-sense Mold-Protozoan-mtDNA");
    int8_t tga_s = mito_aln.code->triplet_to_sense('T', 'G', 'A');
    int8_t aga_s = mito_aln.code->triplet_to_sense('A', 'G', 'A');
    check_or_throw(tga_s >= 0 && mito_aln.code->sense_codon_aa.at(static_cast<size_t>(tga_s)) == 'W',
                   "Mold-Protozoan-mtDNA maps TGA -> W");
    check_or_throw(aga_s >= 0 && mito_aln.code->sense_codon_aa.at(static_cast<size_t>(aga_s)) == 'R',
                   "Mold-Protozoan-mtDNA keeps AGA -> R");

    // 6c: --weight-homology bit-identity when pp==1.0 and monotonicity when pp<1.0
    HierarchicalArchive cd2 = HierarchicalArchive::from_hnex_file(HYPHY3_SOURCE_DIR "/tests/data/squint/cd2.hnex");
    MaterializeOptions core_opts;
    core_opts.scale_filter = SquintScaleFilter::GlobalCoreOnly;
    Alignment aln_unit = cd2.materialize_component(0, core_opts);
    Tree cd2_tree = Tree::from_newick(aln_unit.embedded_tree_newick);

    // Explicitly set all site posteriors to 1.0 and compare FEL with weight_homology false vs true
    aln_unit.site_homology_posteriors.assign(aln_unit.num_codons, 1.0);
    Alignment aln_unit_w = aln_unit;
    aln_unit_w.apply_homology_weights(true);

    FELAnalyzer fel_off = run_fel_on_alignment(aln_unit, cd2_tree, false);
    FELAnalyzer fel_on_unit = run_fel_on_alignment(aln_unit_w, cd2_tree, true);
    check_or_throw(fel_off.site_results.size() == fel_on_unit.site_results.size(), "Site count matches");
    for (size_t s = 0; s < fel_off.site_results.size(); ++s) {
        check_or_throw(double_bits(fel_off.site_results[s].lrt) == double_bits(fel_on_unit.site_results[s].lrt),
                       "pp==1.0 weight_homology LRT is bit-identical");
        check_or_throw(double_bits(fel_off.site_results[s].p_value) == double_bits(fel_on_unit.site_results[s].p_value),
                       "pp==1.0 weight_homology p_value is bit-identical");
    }

    // Find a variable site with LRT > 0.1, set its posterior to 0.5, and verify weighted LRT drops and p_value rises
    size_t target_site = aln_unit.num_codons;
    for (size_t s = 0; s < fel_off.site_results.size(); ++s) {
        if (fel_off.site_results[s].lrt > 0.1) {
            target_site = s;
            break;
        }
    }
    check_or_throw(target_site < aln_unit.num_codons, "Found variable site with LRT > 0.1 in cd2 GlobalCore");

    Alignment aln_half = aln_unit;
    aln_half.site_homology_posteriors[target_site] = 0.5;
    aln_half.apply_homology_weights(true);
    FELAnalyzer fel_half = run_fel_on_alignment(aln_half, cd2_tree, true);
    check_or_throw(fel_half.site_results[target_site].lrt < fel_off.site_results[target_site].lrt,
                   "Downweighting pp=0.5 strictly reduces site LRT");
    check_or_throw(fel_half.site_results[target_site].p_value > fel_off.site_results[target_site].p_value,
                   "Downweighting pp=0.5 strictly increases site p_value");
}
