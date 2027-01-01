#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/cli_common.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/analyses/tree_engine.hpp"
#include "hyphy/analyses/horizon_bubbles.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/meme.hpp"
#include "hyphy/analyses/contrast_fel.hpp"
#include "hyphy/analyses/prime.hpp"
#include "hyphy/analyses/busted.hpp"
#include "hyphy/analyses/absrel.hpp"
#include "hyphy/analyses/relax.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

inline void attach_hierarchical_json_blocks(
    nlohmann::json& j,
    const HierarchicalComponentMeta& meta,
    bool include_bubbles,
    const GeneticCode* gcode,
    const nlohmann::json* clade_partition_results = nullptr
) {
    nlohmann::json hblock = HorizonBubbleAnalyzer::build_hierarchical_json_block(
        meta, include_bubbles, gcode, nullptr, clade_partition_results);
    if (!meta.partitions_summary.empty() &&
        j.contains("dataset") && j["dataset"].is_object() &&
        hblock.contains("partitions_summary")) {
        j["dataset"]["partitions"] = hblock["partitions_summary"];
    }
    j["hierarchical"] = std::move(hblock);
}

inline bool should_run_stratified(
    const HierarchicalArchive* arch,
    size_t comp_idx,
    const CommonCLIOptions& opts
) {
    if (!arch || comp_idx >= arch->components.size()) {
        return false;
    }
    auto sflt = parse_squint_scale_filter(opts.squint_scale);
    if (sflt != SquintScaleFilter::All || !opts.squint_clade.empty() || !opts.squint_region.empty()) {
        return false;
    }
    const auto& comp = arch->components[comp_idx];
    return comp.num_clade_local_cols > 0 || comp.num_lineage_private_cols > 0;
}

inline void copy_tree_branch_lengths_by_name(const Tree& src, Tree& dst) {
    std::unordered_map<std::string, Scalar> bl_map;
    bl_map.reserve(src.num_nodes());
    for (const auto& nd : src.nodes) {
        if (nd.id != src.root_id && !nd.name.empty()) {
            bl_map[nd.name] = nd.branch_length;
        }
    }
    for (auto& nd : dst.nodes) {
        if (nd.id != dst.root_id && !nd.name.empty()) {
            auto it = bl_map.find(nd.name);
            if (it != bl_map.end()) {
                nd.branch_length = it->second;
            }
        }
    }
}

struct StratifiedPartitionFit {
    StratifiedPartition partition;
    MG94Parameters mg94_params;
    GTRParameters gtr_params;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    Scalar mg94_log_l = 0.0;
    Scalar mg94_aicc = 0.0;
    Scalar background_omega = -1.0;
    bool has_gtr_fit = false;
    bool skipped_in_method = false;
    std::string skipped_reason;
};

struct StratifiedNuisanceFit {
    std::vector<StratifiedPartitionFit> part_fits;
    std::vector<PartitionRecordMeta> skipped_partitions;
    MG94Parameters shared_mg94_params;
    GTRParameters shared_gtr_params;
    Tree fitted_backbone_tree;
    std::shared_ptr<const GeneticCode> gcode;
    std::shared_ptr<HierarchicalComponentMeta> meta;
};

namespace detail {

inline Scalar eval_mg94_partition_ll(
    const Tree& tree,
    const Alignment& aln,
    const GTRParameters& theta,
    Scalar omega
) {
    const auto& gc = *(aln.code ? aln.code : GeneticCode::universal());
    MG94Parameters p;
    p.alpha = 1.0;
    p.beta = omega;
    p.theta_AC = theta.theta_AC;
    p.theta_AT = theta.theta_AT;
    p.theta_CG = theta.theta_CG;
    p.theta_CT = theta.theta_CT;
    p.theta_GT = theta.theta_GT;

    MG94Matrix mg;
    mg.update(p, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gc);
    Scalar conv = (mg.scale_factor > 1e-12) ? (3.0 / mg.scale_factor) : 1.0;

    Tree t_eval = tree;
    for (auto& nd : t_eval.nodes) {
        if (nd.id != t_eval.root_id) {
            nd.branch_length *= conv;
        }
    }
    t_eval.scale_bridge_lengths(conv);
    return LikelihoodEngine::compute_mg94_log_likelihood(t_eval, aln, mg);
}

inline Scalar optimize_omega_fixed_tree(
    const Tree& tree,
    const Alignment& aln,
    const GTRParameters& theta,
    Scalar init_omega
) {
    auto obj = [&](Scalar w) -> Scalar {
        return -eval_mg94_partition_ll(tree, aln, theta, w);
    };
    auto [opt_w, opt_nll] = Brent1D::minimize(
        obj, 0.01, std::clamp<Scalar>(init_omega, 0.05, 10.0), 20.0, 1e-3, 18
    );
    (void)opt_nll;
    return opt_w;
}

inline std::pair<Scalar, Scalar> optimize_clade_proportional_scale_and_omega(
    const Tree& base_tree,
    const Alignment& aln,
    const GTRParameters& theta,
    Scalar init_omega,
    Scalar init_c = 1.0
) {
    Scalar cur_w = std::clamp<Scalar>(init_omega, 0.05, 10.0);
    Scalar cur_c = std::clamp<Scalar>(init_c, 0.1, 10.0);

    for (int round = 0; round < 2; ++round) {
        auto obj_c = [&](Scalar c) -> Scalar {
            Tree t_c = base_tree;
            for (auto& nd : t_c.nodes) {
                if (nd.id != t_c.root_id) nd.branch_length *= c;
            }
            t_c.scale_bridge_lengths(c);
            return -eval_mg94_partition_ll(t_c, aln, theta, cur_w);
        };
        auto [opt_c, nll_c] = Brent1D::minimize(obj_c, 0.05, cur_c, 20.0, 1e-2, 16);
        (void)nll_c;
        cur_c = opt_c;

        Tree t_scaled = base_tree;
        for (auto& nd : t_scaled.nodes) {
            if (nd.id != t_scaled.root_id) nd.branch_length *= cur_c;
        }
        t_scaled.scale_bridge_lengths(cur_c);
        cur_w = optimize_omega_fixed_tree(t_scaled, aln, theta, cur_w);
    }
    return {cur_c, cur_w};
}

inline Alignment build_merged_tested_alignment(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const StratifiedNuisanceFit& fit,
    const std::vector<size_t>& global_part_indices,
    const std::vector<size_t>& merged_orig_cols,
    const std::vector<size_t>& merged_part_pos,
    std::shared_ptr<HierarchicalComponentMeta>& out_meta
) {
    const auto& comp = arch.components[comp_idx];
    const size_t n_taxa = comp.seq_ids.size();
    const size_t n_sites = merged_orig_cols.size();
    auto sid_map = arch.build_seq_id_index_map();

    std::vector<std::string> seq_names(n_taxa);
    std::unordered_map<std::string, size_t> name_to_comp_tax;
    for (size_t i = 0; i < n_taxa; ++i) {
        seq_names[i] = arch.seqs[sid_map.at(comp.seq_ids[i])].name;
        name_to_comp_tax[seq_names[i]] = i;
    }

    // Per partition: map local taxon idx in sub_aln -> component taxon idx in [0..n_taxa)
    std::vector<std::vector<int64_t>> sub_to_comp(fit.part_fits.size());
    for (size_t pk = 0; pk < fit.part_fits.size(); ++pk) {
        const auto& sa = fit.part_fits[pk].partition.alignment;
        sub_to_comp[pk].resize(sa.num_taxa, -1);
        for (size_t st = 0; st < sa.num_taxa; ++st) {
            auto it = name_to_comp_tax.find(sa.sequences[st].name);
            if (it != name_to_comp_tax.end()) {
                sub_to_comp[pk][st] = static_cast<int64_t>(it->second);
            }
        }
    }

    std::vector<std::string> rows(n_taxa);
    for (auto& r : rows) r.reserve(n_sites * 3);

    out_meta = std::make_shared<HierarchicalComponentMeta>();
    out_meta->format_version = arch.format_version;
    out_meta->mode = arch.mode;
    out_meta->mito_tga_trp = arch.mito_tga_trp;
    out_meta->components_total = arch.components.size();
    out_meta->component_id = comp.comp_id;
    out_meta->root_node_id = comp.root_node_id;
    out_meta->num_columns = comp.num_columns;
    out_meta->num_global_fine_cols = comp.num_global_fine_cols;
    out_meta->num_clade_local_cols = comp.num_clade_local_cols;
    out_meta->num_lineage_private_cols = comp.num_lineage_private_cols;
    out_meta->mean_core_posterior = comp.mean_core_posterior;
    out_meta->tree_nodes = comp.tree_nodes;
    out_meta->horizon_bubbles = comp.horizon_bubbles;
    out_meta->frameshifts_repaired = comp.frameshifts_repaired;
    out_meta->component_seqs.reserve(n_taxa);
    for (size_t sid : comp.seq_ids) {
        out_meta->component_seqs.push_back(arch.seqs[sid_map.at(sid)]);
    }

    std::vector<Scalar> post_vec;
    post_vec.reserve(n_sites);
    std::vector<size_t> part_id_vec;
    part_id_vec.reserve(n_sites);

    const std::string gap_cod = "---";
    for (size_t idx = 0; idx < n_sites; ++idx) {
        const size_t pk = global_part_indices[idx];
        const size_t sk = merged_part_pos[idx];
        const auto& sa = fit.part_fits[pk].partition.alignment;

        std::vector<bool> filled(n_taxa, false);
        for (size_t st = 0; st < sa.num_taxa; ++st) {
            int64_t ct = sub_to_comp[pk][st];
            if (ct < 0) continue;
            const auto& raw = sa.sequences[st].raw_seq;
            if (3 * sk + 3 <= raw.size()) {
                rows[static_cast<size_t>(ct)].append(raw, 3 * sk, 3);
                filled[static_cast<size_t>(ct)] = true;
            }
        }
        for (size_t t = 0; t < n_taxa; ++t) {
            if (!filled[t]) {
                rows[t].append(gap_cod);
            }
        }

        const auto* smeta = sa.hierarchical_meta.get();
        out_meta->orig_col_map.push_back(merged_orig_cols[idx]);
        if (smeta && sk < smeta->site_scales.size()) {
            out_meta->site_scales.push_back(smeta->site_scales[sk]);
            out_meta->site_owner_nodes.push_back(smeta->site_owner_nodes[sk]);
            out_meta->site_owner_labels.push_back(smeta->site_owner_labels[sk]);
            out_meta->site_owner_leaves.push_back(smeta->site_owner_leaves[sk]);
        } else {
            out_meta->site_scales.push_back(fit.part_fits[pk].partition.scale);
            out_meta->site_owner_nodes.push_back(fit.part_fits[pk].partition.owner_node_id);
            out_meta->site_owner_labels.push_back(
                (fit.part_fits[pk].partition.scale == ColumnScale::GlobalFine)
                    ? std::string() : fit.part_fits[pk].partition.owner_clade_label);
            out_meta->site_owner_leaves.push_back(fit.part_fits[pk].partition.leaf_names);
        }
        Scalar pp = (sk < sa.site_homology_posteriors.size()) ? sa.site_homology_posteriors[sk] : 1.0;
        post_vec.push_back(pp);
        part_id_vec.push_back(pk);
    }

    Alignment merged;
    for (size_t t = 0; t < n_taxa; ++t) {
        merged.add_sequence(seq_names[t], std::move(rows[t]));
    }
    merged.embedded_tree_newick = fit.fitted_backbone_tree.to_newick();
    merged.site_homology_posteriors = std::move(post_vec);
    merged.site_partition_ids = std::move(part_id_vec);
    merged.hierarchical_meta = out_meta;
    merged.finalize(fit.gcode);
    return merged;
}

inline std::vector<PartitionRecordMeta> finalize_partition_summaries(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const StratifiedNuisanceFit& fit
) {
    std::vector<PartitionRecordMeta> out;
    for (const auto& pf : fit.part_fits) {
        const auto& part = pf.partition;
        const auto& comp = arch.components[comp_idx];
        PartitionRecordMeta rec;
        rec.id = part.partition_id;
        rec.scale = part.scale;
        rec.owner_clade = (part.scale == ColumnScale::GlobalFine) ? "" : part.owner_clade_label;
        rec.taxa_count = part.leaf_names.size();
        rec.sites_count = part.alignment.num_codons;
        rec.patterns_count = part.alignment.patterns.size();
        rec.freq_source = part.freq_source;
        rec.branch_scale = part.branch_scale;
        rec.delta_aicc_f3x4 = part.delta_aicc_f3x4;
        rec.span = core::detail::coalesce_1based_spans(part.component_col_indices);
        if (pf.skipped_in_method) {
            rec.skipped_reason = pf.skipped_reason;
        }
        (void)comp;
        out.push_back(std::move(rec));
    }
    for (const auto& sk : fit.skipped_partitions) {
        out.push_back(sk);
    }
    return out;
}

} // namespace detail

inline StratifiedNuisanceFit fit_stratified_nuisance_models(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const Alignment& comp_aln,
    const Tree& labeled_comp_tree,
    const CommonCLIOptions& opts,
    bool use_full_model = true,
    const std::string& branch_spec_for_backbone = "All",
    const std::string& branch_regex_for_backbone = ""
) {
    StratifiedNuisanceFit result;
    result.gcode = comp_aln.code ? comp_aln.code : GeneticCode::universal();

    // 1. Fit GlobalCore GTR + MG94 backbone so branch lengths and user tags propagate to pruned clade trees
    MaterializeOptions core_mopts;
    core_mopts.scale_filter = SquintScaleFilter::GlobalCoreOnly;
    core_mopts.min_posterior = opts.min_posterior;
    core_mopts.coding_blocks_only = opts.coding_blocks_only;
    core_mopts.weight_homology = opts.weight_homology;
    core_mopts.allow_auto_mito_code = !opts.code_explicitly_set;

    Tree backbone_tree = labeled_comp_tree;
    GTRParameters shared_gtr;
    MG94Parameters shared_mg94;
    Scalar core_gtr_ll = 0.0;
    Scalar core_gtr_aicc = 0.0;
    Scalar core_mg94_ll = 0.0;
    Scalar core_mg94_aicc = 0.0;
    Scalar core_bg_omega = -1.0;
    bool has_core_fit = false;

    if (arch.components[comp_idx].num_global_fine_cols > 0) {
        try {
            Alignment core_aln = arch.materialize_component(comp_idx, core_mopts, result.gcode);
            GTRFitter gtr_fitter(backbone_tree, core_aln);
            auto gtr_res = gtr_fitter.fit();
            shared_gtr = gtr_res.params;
            core_gtr_ll = gtr_res.log_likelihood;
            core_gtr_aicc = gtr_res.aicc;

            shared_mg94.theta_AC = shared_gtr.theta_AC;
            shared_mg94.theta_AT = shared_gtr.theta_AT;
            shared_mg94.theta_CG = shared_gtr.theta_CG;
            shared_mg94.theta_CT = shared_gtr.theta_CT;
            shared_mg94.theta_GT = shared_gtr.theta_GT;

            auto sel = gtr_res.tree.select_branches(
                branch_spec_for_backbone, branch_regex_for_backbone, {}, false, false);
            const std::vector<bool>* p_sel =
                (sel.num_selected > 0 && sel.num_unselected > 0) ? &sel.is_selected : nullptr;

            MG94Fitter mg_fitter(gtr_res.tree, core_aln);
            FitResult mg_res;
            if (use_full_model && core_aln.num_codons >= 20) {
                mg_res = mg_fitter.fit_full_model(1.0, shared_mg94, nullptr, 250, 1e-5,
                                                  p_sel, p_sel ? &core_bg_omega : nullptr);
                shared_mg94 = mg_res.params;
            } else {
                mg_res = mg_fitter.fit_omega_and_scale(1.0, shared_mg94);
                shared_mg94.alpha = 1.0;
                shared_mg94.beta = mg_res.x_opt(0);
                core_bg_omega = shared_mg94.beta;
            }
            // Copy fitted branch lengths back while preserving user model_tag on backbone_tree
            copy_tree_branch_lengths_by_name(mg_res.tree, backbone_tree);
            core_mg94_ll = mg_res.log_likelihood;
            size_t K_mg = 5 + (p_sel ? 2 : 1) + (backbone_tree.num_nodes() - 1);
            core_mg94_aicc = stats::compute_aicc(core_mg94_ll, K_mg, core_aln.num_codons);
            has_core_fit = true;
        } catch (const std::exception&) {
            has_core_fit = false;
        }
    }

    if (!has_core_fit) {
        GTRFitter gtr_fitter(backbone_tree, comp_aln);
        auto gtr_res = gtr_fitter.fit();
        shared_gtr = gtr_res.params;
        core_gtr_ll = gtr_res.log_likelihood;
        core_gtr_aicc = gtr_res.aicc;
        shared_mg94.theta_AC = shared_gtr.theta_AC;
        shared_mg94.theta_AT = shared_gtr.theta_AT;
        shared_mg94.theta_CG = shared_gtr.theta_CG;
        shared_mg94.theta_CT = shared_gtr.theta_CT;
        shared_mg94.theta_GT = shared_gtr.theta_GT;
        MG94Fitter mg_fitter(gtr_res.tree, comp_aln);
        auto mg_res = mg_fitter.fit_omega_and_scale(1.0, shared_mg94);
        shared_mg94.alpha = 1.0;
        shared_mg94.beta = mg_res.x_opt(0);
        copy_tree_branch_lengths_by_name(mg_res.tree, backbone_tree);
        core_mg94_ll = mg_res.log_likelihood;
        core_mg94_aicc = stats::compute_aicc(
            core_mg94_ll, 6 + backbone_tree.num_nodes() - 1, comp_aln.num_codons);
    }

    // 2. Materialize stratified partitions using the tag-bearing fitted backbone tree
    StratifiedOptions sopts;
    sopts.min_posterior = opts.min_posterior;
    sopts.coding_blocks_only = opts.coding_blocks_only;
    sopts.weight_homology = opts.weight_homology;
    sopts.include_global_core = true;
    sopts.include_clade_local = true;

    StratifiedCohort cohort = arch.materialize_stratified_partitions(
        comp_idx, backbone_tree, comp_aln, sopts);

    result.fitted_backbone_tree = backbone_tree;
    result.shared_gtr_params = shared_gtr;
    result.shared_mg94_params = shared_mg94;
    result.skipped_partitions = std::move(cohort.skipped_partitions);

    result.part_fits.reserve(cohort.partitions.size());
    for (auto& part : cohort.partitions) {
        StratifiedPartitionFit pf;
        pf.partition = std::move(part);
        pf.gtr_params = shared_gtr;
        pf.mg94_params = shared_mg94;
        pf.has_gtr_fit = true;
        if (pf.partition.scale == ColumnScale::GlobalFine) {
            pf.gtr_log_l = core_gtr_ll;
            pf.gtr_aicc = core_gtr_aicc;
            pf.mg94_log_l = core_mg94_ll;
            pf.mg94_aicc = core_mg94_aicc;
            pf.background_omega = core_bg_omega;
        }
        result.part_fits.push_back(std::move(pf));
    }

    // 3. Apply --nuisance-sharing and --partition-branches across clade partitions
    auto apply_clade_branch_mode = [&](StratifiedPartitionFit& pf, const GTRParameters& theta) {
        if (opts.partition_branches == "fixed") {
            pf.partition.branch_scale = 1.0;
            pf.mg94_params.beta = detail::optimize_omega_fixed_tree(
                pf.partition.tree, pf.partition.alignment, theta, pf.mg94_params.beta);
            pf.mg94_log_l = detail::eval_mg94_partition_ll(
                pf.partition.tree, pf.partition.alignment, theta, pf.mg94_params.beta);
        } else if (opts.partition_branches == "free" && pf.partition.alignment.num_codons >= 100) {
            MG94Fitter mf(pf.partition.tree, pf.partition.alignment);
            auto mr = mf.fit_full_model(pf.mg94_params.beta, pf.mg94_params, nullptr, 150, 1e-4);
            pf.partition.tree = std::move(mr.tree);
            pf.mg94_params = mr.params;
            pf.mg94_log_l = mr.log_likelihood;
            pf.partition.branch_scale = 1.0;
        } else {
            auto [ck, wk] = detail::optimize_clade_proportional_scale_and_omega(
                pf.partition.tree, pf.partition.alignment, theta,
                pf.mg94_params.beta, pf.partition.branch_scale);
            for (auto& nd : pf.partition.tree.nodes) {
                if (nd.id != pf.partition.tree.root_id) nd.branch_length *= ck;
            }
            pf.partition.tree.scale_bridge_lengths(ck);
            pf.partition.branch_scale = ck;
            pf.mg94_params.beta = wk;
            pf.mg94_log_l = detail::eval_mg94_partition_ll(
                pf.partition.tree, pf.partition.alignment, theta, wk);
        }
        size_t K_p = 6 + pf.partition.tree.num_nodes() - 1;
        pf.mg94_aicc = stats::compute_aicc(
            pf.mg94_log_l, K_p, std::max<size_t>(1, pf.partition.alignment.num_codons));
    };

    if (opts.nuisance_sharing == "joint" && result.part_fits.size() > 1) {
        // Store unscaled base subtrees for proportional scaling across alternating joint EM cycles
        std::vector<Tree> base_subtrees(result.part_fits.size());
        for (size_t k = 0; k < result.part_fits.size(); ++k) {
            base_subtrees[k] = result.part_fits[k].partition.tree;
        }
        GTRParameters cur_theta = shared_gtr;
        Scalar prev_total_ll = -std::numeric_limits<Scalar>::infinity();

        for (int cyc = 0; cyc < 3; ++cyc) {
            // Update per-partition branch scale c_k and omega_k holding cur_theta fixed
            for (size_t k = 0; k < result.part_fits.size(); ++k) {
                auto& pf = result.part_fits[k];
                if (pf.partition.scale == ColumnScale::GlobalFine) {
                    pf.mg94_params.beta = detail::optimize_omega_fixed_tree(
                        pf.partition.tree, pf.partition.alignment, cur_theta, pf.mg94_params.beta);
                } else {
                    pf.partition.tree = base_subtrees[k];
                    pf.partition.branch_scale = 1.0;
                    apply_clade_branch_mode(pf, cur_theta);
                }
            }

            // Update shared 5 GTR exchangeabilities across all partitions
            std::vector<Scalar> init_x = {
                std::clamp<Scalar>(cur_theta.theta_AC, 0.02, 20.0),
                std::clamp<Scalar>(cur_theta.theta_AT, 0.02, 20.0),
                std::clamp<Scalar>(cur_theta.theta_CG, 0.02, 20.0),
                std::clamp<Scalar>(cur_theta.theta_CT, 0.02, 20.0),
                std::clamp<Scalar>(cur_theta.theta_GT, 0.02, 20.0)
            };
            std::vector<Scalar> lb(5, 0.02), ub(5, 20.0);
            auto joint_obj = [&](const std::vector<Scalar>& x) -> Scalar {
                GTRParameters th;
                th.theta_AC = x[0];
                th.theta_AT = x[1];
                th.theta_CG = x[2];
                th.theta_CT = x[3];
                th.theta_GT = x[4];
                Scalar tot = 0.0;
                for (const auto& pf : result.part_fits) {
                    tot += detail::eval_mg94_partition_ll(
                        pf.partition.tree, pf.partition.alignment, th, pf.mg94_params.beta);
                }
                return -tot;
            };
            auto pt = NelderMeadDynamic::minimize(joint_obj, init_x, lb, ub, 1e-3, 40);
            cur_theta.theta_AC = pt.x[0];
            cur_theta.theta_AT = pt.x[1];
            cur_theta.theta_CG = pt.x[2];
            cur_theta.theta_CT = pt.x[3];
            cur_theta.theta_GT = pt.x[4];

            Scalar cur_total_ll = -pt.f;
            if (std::isfinite(prev_total_ll) && std::abs(cur_total_ll - prev_total_ll) < 1e-3) {
                break;
            }
            prev_total_ll = cur_total_ll;
        }

        shared_gtr = cur_theta;
        result.shared_gtr_params = cur_theta;
        result.shared_mg94_params.theta_AC = cur_theta.theta_AC;
        result.shared_mg94_params.theta_AT = cur_theta.theta_AT;
        result.shared_mg94_params.theta_CG = cur_theta.theta_CG;
        result.shared_mg94_params.theta_CT = cur_theta.theta_CT;
        result.shared_mg94_params.theta_GT = cur_theta.theta_GT;
        for (auto& pf : result.part_fits) {
            pf.gtr_params = cur_theta;
            pf.mg94_params.theta_AC = cur_theta.theta_AC;
            pf.mg94_params.theta_AT = cur_theta.theta_AT;
            pf.mg94_params.theta_CG = cur_theta.theta_CG;
            pf.mg94_params.theta_CT = cur_theta.theta_CT;
            pf.mg94_params.theta_GT = cur_theta.theta_GT;
            pf.mg94_log_l = detail::eval_mg94_partition_ll(
                pf.partition.tree, pf.partition.alignment, cur_theta, pf.mg94_params.beta);
        }
    } else {
        for (auto& pf : result.part_fits) {
            if (pf.partition.scale == ColumnScale::GlobalFine) {
                continue;
            }
            if (opts.nuisance_sharing == "independent" && pf.partition.alignment.num_codons >= 50) {
                GTRFitter gf(pf.partition.tree, pf.partition.alignment);
                auto gr = gf.fit();
                pf.gtr_params = gr.params;
                pf.gtr_log_l = gr.log_likelihood;
                pf.gtr_aicc = gr.aicc;
                pf.mg94_params.theta_AC = gr.params.theta_AC;
                pf.mg94_params.theta_AT = gr.params.theta_AT;
                pf.mg94_params.theta_CG = gr.params.theta_CG;
                pf.mg94_params.theta_CT = gr.params.theta_CT;
                pf.mg94_params.theta_GT = gr.params.theta_GT;
                MG94Fitter mf(gr.tree, pf.partition.alignment);
                if (opts.partition_branches == "free" && pf.partition.alignment.num_codons >= 100) {
                    auto mr = mf.fit_full_model(1.0, pf.mg94_params, nullptr, 150, 1e-4);
                    pf.partition.tree = std::move(mr.tree);
                    pf.mg94_params = mr.params;
                    pf.mg94_log_l = mr.log_likelihood;
                    pf.partition.branch_scale = 1.0;
                } else {
                    auto mr = mf.fit_omega_and_scale(1.0, pf.mg94_params);
                    pf.partition.tree = std::move(mr.tree);
                    pf.mg94_params.alpha = 1.0;
                    pf.mg94_params.beta = mr.x_opt(0);
                    pf.partition.branch_scale = mr.x_opt(1);
                    pf.mg94_log_l = mr.log_likelihood;
                }
                size_t K_p = 6 + pf.partition.tree.num_nodes() - 1;
                pf.mg94_aicc = stats::compute_aicc(pf.mg94_log_l, K_p, pf.partition.alignment.num_codons);
            } else {
                apply_clade_branch_mode(pf, shared_gtr);
            }
        }
    }

    auto base_meta = comp_aln.hierarchical_meta
        ? std::make_shared<HierarchicalComponentMeta>(*comp_aln.hierarchical_meta)
        : std::make_shared<HierarchicalComponentMeta>();
    base_meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, result);
    result.meta = std::move(base_meta);
    return result;
}

inline nlohmann::json project_multi_component_json(
    std::vector<nlohmann::json> comp_entries
) {
    nlohmann::json root_j;
    bool found_valid = false;
    for (const auto& c : comp_entries) {
        if (c.contains("result") && c["result"].is_object()) {
            root_j = c["result"];
            found_valid = true;
            break;
        }
    }
    if (!found_valid) {
        throw std::runtime_error(
            "All components in the hierarchical archive were skipped (fewer than 3 taxa or 0 valid codons)."
        );
    }
    root_j["components"] = std::move(comp_entries);
    return root_j;
}

// ============================================================================
// Tier A Stratified Analyzers (FEL, MEME, Contrast-FEL, PRIME)
// ============================================================================

inline nlohmann::json run_stratified_fel(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const LoadedCodonDataset& ds,
    const CommonCLIOptions& opts,
    const FELSettings& base_fel_settings,
    const Provenance& prov,
    FELAnalyzer* out_summary_analyzer = nullptr
) {
    StratifiedNuisanceFit nfit = fit_stratified_nuisance_models(
        arch, comp_idx, ds.aln, ds.tree, opts, opts.full_model,
        base_fel_settings.test_branches, base_fel_settings.test_branch_regex);

    struct MergedFELRow {
        size_t orig_col = 0;
        size_t part_idx = 0;
        size_t part_site = 0;
        SiteResult res;
    };
    std::vector<MergedFELRow> rows;

    size_t backbone_idx = 0;
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        auto& pf = nfit.part_fits[pk];
        if (pf.partition.scale == ColumnScale::GlobalFine) backbone_idx = pk;

        auto sel = pf.partition.tree.select_branches(
            base_fel_settings.test_branches,
            base_fel_settings.test_branch_regex,
            base_fel_settings.test_branch_names,
            false, false);
        if (sel.num_selected == 0) {
            pf.skipped_in_method = true;
            pf.skipped_reason = "insufficient_tested_branches";
            continue;
        }

        FELSettings ps = base_fel_settings;
        ps.weight_homology = opts.weight_homology;
        FELAnalyzer fel(pf.partition.tree, pf.partition.alignment, pf.mg94_params, ps, pf.background_omega);
        fel.global_log_l = pf.mg94_log_l;
        fel.global_aicc = pf.mg94_aicc;
        fel.has_gtr_fit = pf.has_gtr_fit;
        fel.gtr_log_l = pf.gtr_log_l;
        fel.gtr_aicc = pf.gtr_aicc;
        fel.gtr_rates = pf.gtr_params;
        fel.run(false, false);

        for (size_t s = 0; s < fel.site_results.size(); ++s) {
            size_t ocol = (s < pf.partition.component_col_indices.size())
                ? pf.partition.component_col_indices[s] : s;
            rows.push_back({ocol, pk, s, std::move(fel.site_results[s])});
        }
    }

    if (rows.empty()) {
        throw std::runtime_error("No eligible hierarchical partitions had testable branches for FEL.");
    }

    std::sort(rows.begin(), rows.end(), [](const MergedFELRow& a, const MergedFELRow& b) {
        return a.orig_col < b.orig_col;
    });

    std::vector<size_t> part_indices, orig_cols, part_sites;
    std::vector<SiteResult> merged_results;
    part_indices.reserve(rows.size());
    orig_cols.reserve(rows.size());
    part_sites.reserve(rows.size());
    merged_results.reserve(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        part_indices.push_back(rows[i].part_idx);
        orig_cols.push_back(rows[i].orig_col);
        part_sites.push_back(rows[i].part_site);
        rows[i].res.site_index = i;
        rows[i].res.subs.site_index = i;
        merged_results.push_back(std::move(rows[i].res));
    }

    std::shared_ptr<HierarchicalComponentMeta> merged_meta;
    Alignment merged_aln = detail::build_merged_tested_alignment(
        arch, comp_idx, nfit, part_indices, orig_cols, part_sites, merged_meta);
    merged_meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, nfit);

    const auto& bb = nfit.part_fits[backbone_idx];
    FELAnalyzer out_fel(nfit.fitted_backbone_tree, std::move(merged_aln),
                        nfit.shared_mg94_params, base_fel_settings, bb.background_omega);
    out_fel.site_results = std::move(merged_results);
    out_fel.global_log_l = bb.mg94_log_l;
    out_fel.global_aicc = bb.mg94_aicc;
    out_fel.has_gtr_fit = bb.has_gtr_fit;
    out_fel.gtr_log_l = bb.gtr_log_l;
    out_fel.gtr_aicc = bb.gtr_aicc;
    out_fel.gtr_rates = bb.gtr_params;
    for (const auto& nd : nfit.fitted_backbone_tree.nodes) {
        if (nd.id != nfit.fitted_backbone_tree.root_id) {
            out_fel.gtr_branch_lengths[nd.name] = nd.branch_length;
        }
    }

    if (out_summary_analyzer != nullptr) {
        *out_summary_analyzer = out_fel;
    }

    nlohmann::json j = out_fel.to_json(opts.alignment_file, "", opts.json_format, prov);
    if (opts.json_format == JSONFormat::ModernV3) {
        attach_hierarchical_json_blocks(j, *merged_meta, opts.include_bubbles, nfit.gcode.get());
    }
    return j;
}

inline nlohmann::json run_stratified_meme(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const LoadedCodonDataset& ds,
    const CommonCLIOptions& opts,
    const Provenance& prov,
    MEMEAnalyzer* out_summary_analyzer = nullptr
) {
    StratifiedNuisanceFit nfit = fit_stratified_nuisance_models(
        arch, comp_idx, ds.aln, ds.tree, opts, opts.full_model,
        opts.branches, opts.branch_regex);

    struct MergedMEMERow {
        size_t orig_col = 0;
        size_t part_idx = 0;
        size_t part_site = 0;
        MEMESiteResult res;
    };
    std::vector<MergedMEMERow> rows;

    size_t backbone_idx = 0;
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        auto& pf = nfit.part_fits[pk];
        if (pf.partition.scale == ColumnScale::GlobalFine) backbone_idx = pk;

        auto sel = pf.partition.tree.select_branches(opts.branches, opts.branch_regex, {}, false, false);
        if (sel.num_selected == 0) {
            pf.skipped_in_method = true;
            pf.skipped_reason = "insufficient_tested_branches";
            continue;
        }

        MEMEAnalyzer meme(pf.partition.tree, pf.partition.alignment, pf.mg94_params, opts.branches);
        meme.p_value_threshold = opts.pvalue_threshold;
        meme.weight_homology = opts.weight_homology;
        meme.global_log_l = pf.mg94_log_l;
        meme.global_aicc = pf.mg94_aicc;
        meme.has_gtr_fit = pf.has_gtr_fit;
        meme.gtr_log_l = pf.gtr_log_l;
        meme.gtr_aicc = pf.gtr_aicc;
        meme.gtr_rates = pf.gtr_params;
        meme.run(false, false);

        std::unordered_map<std::string, int32_t> bb_id_by_name;
        for (const auto& nd : nfit.fitted_backbone_tree.nodes) {
            if (nd.id != nfit.fitted_backbone_tree.root_id && !nd.name.empty()) {
                bb_id_by_name[nd.name] = nd.id;
            }
        }
        const size_t bb_nodes = nfit.fitted_backbone_tree.num_nodes();

        for (size_t s = 0; s < meme.site_results.size(); ++s) {
            size_t ocol = (s < pf.partition.component_col_indices.size())
                ? pf.partition.component_col_indices[s] : s;
            auto sr = std::move(meme.site_results[s]);
            if (pk != backbone_idx && !sr.branch_ebf.empty()) {
                std::vector<Scalar> remapped_ebf(bb_nodes, 1.0);
                for (const auto& pnd : pf.partition.tree.nodes) {
                    if (pnd.id >= 0 && static_cast<size_t>(pnd.id) < sr.branch_ebf.size() && !pnd.name.empty()) {
                        auto bit = bb_id_by_name.find(pnd.name);
                        if (bit != bb_id_by_name.end() && bit->second >= 0 &&
                            static_cast<size_t>(bit->second) < bb_nodes) {
                            remapped_ebf[static_cast<size_t>(bit->second)] = sr.branch_ebf[static_cast<size_t>(pnd.id)];
                        }
                    }
                }
                sr.branch_ebf = std::move(remapped_ebf);
            }
            rows.push_back({ocol, pk, s, std::move(sr)});
        }
    }

    if (rows.empty()) {
        throw std::runtime_error("No eligible hierarchical partitions had testable branches for MEME.");
    }

    std::sort(rows.begin(), rows.end(), [](const MergedMEMERow& a, const MergedMEMERow& b) {
        return a.orig_col < b.orig_col;
    });

    std::vector<size_t> part_indices, orig_cols, part_sites;
    std::vector<MEMESiteResult> merged_results;
    part_indices.reserve(rows.size());
    orig_cols.reserve(rows.size());
    part_sites.reserve(rows.size());
    merged_results.reserve(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        part_indices.push_back(rows[i].part_idx);
        orig_cols.push_back(rows[i].orig_col);
        part_sites.push_back(rows[i].part_site);
        rows[i].res.site_index = i;
        rows[i].res.subs.site_index = i;
        merged_results.push_back(std::move(rows[i].res));
    }

    std::shared_ptr<HierarchicalComponentMeta> merged_meta;
    Alignment merged_aln = detail::build_merged_tested_alignment(
        arch, comp_idx, nfit, part_indices, orig_cols, part_sites, merged_meta);
    merged_meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, nfit);

    const auto& bb = nfit.part_fits[backbone_idx];
    MEMEAnalyzer out_meme(nfit.fitted_backbone_tree, std::move(merged_aln),
                          nfit.shared_mg94_params, opts.branches);
    out_meme.p_value_threshold = opts.pvalue_threshold;
    out_meme.weight_homology = opts.weight_homology;
    out_meme.input_filepath = opts.alignment_file;
    out_meme.site_results = std::move(merged_results);
    out_meme.global_log_l = bb.mg94_log_l;
    out_meme.global_aicc = bb.mg94_aicc;
    out_meme.has_gtr_fit = bb.has_gtr_fit;
    out_meme.gtr_log_l = bb.gtr_log_l;
    out_meme.gtr_aicc = bb.gtr_aicc;
    out_meme.gtr_rates = bb.gtr_params;
    for (const auto& nd : nfit.fitted_backbone_tree.nodes) {
        if (nd.id != nfit.fitted_backbone_tree.root_id) {
            out_meme.gtr_branch_lengths[nd.name] = nd.branch_length;
        }
    }

    if (out_summary_analyzer != nullptr) {
        *out_summary_analyzer = out_meme;
    }

    nlohmann::json j = out_meme.to_json(opts.json_format, prov);
    if (opts.json_format == JSONFormat::ModernV3) {
        attach_hierarchical_json_blocks(j, *merged_meta, opts.include_bubbles, nfit.gcode.get());
    }
    return j;
}

inline nlohmann::json run_stratified_contrast_fel(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const LoadedCodonDataset& ds,
    const CommonCLIOptions& opts,
    const ContrastFELSettings& base_cfel_settings,
    const Provenance& prov,
    ContrastFELAnalyzer* out_summary_analyzer = nullptr
) {
    StratifiedNuisanceFit nfit = fit_stratified_nuisance_models(
        arch, comp_idx, ds.aln, ds.tree, opts, opts.full_model,
        base_cfel_settings.branch_specs, base_cfel_settings.branch_regex);

    struct MergedCFELRow {
        size_t orig_col = 0;
        size_t part_idx = 0;
        size_t part_site = 0;
        ContrastSiteResult res;
    };
    std::vector<MergedCFELRow> rows;

    size_t expected_groups = 0;
    size_t backbone_idx = 0;
    bool have_ref_analyzer = false;
    std::vector<std::string> ref_group_names;

    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        auto& pf = nfit.part_fits[pk];
        if (pf.partition.scale == ColumnScale::GlobalFine) backbone_idx = pk;

        ContrastFELSettings ps = base_cfel_settings;
        ps.weight_homology = opts.weight_homology;
        ContrastFELAnalyzer probe(pf.partition.tree, pf.partition.alignment, pf.mg94_params, ps, {}, -1.0, false);
        bool valid_groups = (probe.testable_groups.size() >= 2);
        if (valid_groups) {
            for (const auto& g : probe.testable_groups) {
                if (g.branch_count == 0) {
                    valid_groups = false;
                    break;
                }
            }
        }
        if (valid_groups && have_ref_analyzer && probe.testable_groups.size() != expected_groups) {
            valid_groups = false;
        }
        if (!valid_groups) {
            pf.skipped_in_method = true;
            pf.skipped_reason = "insufficient_tested_branches";
            continue;
        }

        if (!have_ref_analyzer) {
            have_ref_analyzer = true;
            expected_groups = probe.testable_groups.size();
            for (const auto& g : probe.testable_groups) ref_group_names.push_back(g.name);
        }

        std::vector<Scalar> grp_omegas(probe.testable_groups.size(), pf.mg94_params.beta);
        ContrastFELAnalyzer cfel(
            pf.partition.tree, pf.partition.alignment, pf.mg94_params, ps,
            grp_omegas, pf.mg94_params.beta, true);
        cfel.global_log_l = pf.mg94_log_l;
        cfel.global_aicc = pf.mg94_aicc;
        cfel.has_gtr_fit = pf.has_gtr_fit;
        cfel.gtr_log_l = pf.gtr_log_l;
        cfel.gtr_aicc = pf.gtr_aicc;
        cfel.gtr_rates = pf.gtr_params;
        cfel.run(false, false);

        for (size_t s = 0; s < cfel.site_results.size(); ++s) {
            size_t ocol = (s < pf.partition.component_col_indices.size())
                ? pf.partition.component_col_indices[s] : s;
            rows.push_back({ocol, pk, s, std::move(cfel.site_results[s])});
        }
    }

    if (rows.empty()) {
        throw std::runtime_error("No eligible hierarchical partitions had >= 2 testable branch groups for Contrast-FEL.");
    }

    std::sort(rows.begin(), rows.end(), [](const MergedCFELRow& a, const MergedCFELRow& b) {
        return a.orig_col < b.orig_col;
    });

    std::vector<size_t> part_indices, orig_cols, part_sites;
    std::vector<ContrastSiteResult> merged_results;
    std::vector<Scalar> all_pvals;
    part_indices.reserve(rows.size());
    orig_cols.reserve(rows.size());
    part_sites.reserve(rows.size());
    merged_results.reserve(rows.size());
    all_pvals.reserve(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        part_indices.push_back(rows[i].part_idx);
        orig_cols.push_back(rows[i].orig_col);
        part_sites.push_back(rows[i].part_site);
        rows[i].res.site_index = i;
        rows[i].res.subs.site_index = i;
        all_pvals.push_back(rows[i].res.p_value);
        merged_results.push_back(std::move(rows[i].res));
    }
    auto q_vals = stats::benjamini_hochberg_fdr(all_pvals);
    for (size_t i = 0; i < merged_results.size(); ++i) {
        merged_results[i].q_value = q_vals[i];
    }

    std::shared_ptr<HierarchicalComponentMeta> merged_meta;
    Alignment merged_aln = detail::build_merged_tested_alignment(
        arch, comp_idx, nfit, part_indices, orig_cols, part_sites, merged_meta);
    merged_meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, nfit);

    const auto& bb = nfit.part_fits[backbone_idx];
    std::vector<Scalar> grp_omegas(expected_groups, nfit.shared_mg94_params.beta);
    ContrastFELAnalyzer out_cfel(
        nfit.fitted_backbone_tree, std::move(merged_aln),
        nfit.shared_mg94_params, base_cfel_settings, grp_omegas, nfit.shared_mg94_params.beta, true);
    out_cfel.site_results = std::move(merged_results);
    out_cfel.global_log_l = bb.mg94_log_l;
    out_cfel.global_aicc = bb.mg94_aicc;
    out_cfel.has_gtr_fit = bb.has_gtr_fit;
    out_cfel.gtr_log_l = bb.gtr_log_l;
    out_cfel.gtr_aicc = bb.gtr_aicc;
    out_cfel.gtr_rates = bb.gtr_params;
    for (const auto& nd : nfit.fitted_backbone_tree.nodes) {
        if (nd.id != nfit.fitted_backbone_tree.root_id) {
            out_cfel.gtr_branch_lengths[nd.name] = nd.branch_length;
        }
    }

    if (out_summary_analyzer != nullptr) {
        *out_summary_analyzer = out_cfel;
    }

    nlohmann::json j = (opts.json_format == JSONFormat::Legacy)
        ? out_cfel.to_legacy_json(opts.alignment_file, "")
        : out_cfel.to_modern_json(opts.alignment_file, "", prov);
    if (opts.json_format == JSONFormat::ModernV3) {
        attach_hierarchical_json_blocks(j, *merged_meta, opts.include_bubbles, nfit.gcode.get());
    }
    return j;
}

inline nlohmann::json run_stratified_prime(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const LoadedCodonDataset& ds,
    const CommonCLIOptions& opts,
    const PRIMESettings& base_prime_settings,
    const std::string& cli_cmd,
    const std::string& output_format,
    PRIMEResult* out_summary_res = nullptr,
    Tree* out_summary_tree = nullptr,
    Alignment* out_summary_aln = nullptr
) {
    StratifiedNuisanceFit nfit = fit_stratified_nuisance_models(
        arch, comp_idx, ds.aln, ds.tree, opts, opts.full_model,
        base_prime_settings.test_branches, base_prime_settings.test_branch_regex);

    // Fit global G-PRIME once on GlobalFine backbone (or first partition)
    size_t gprime_idx = 0;
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        if (nfit.part_fits[pk].partition.scale == ColumnScale::GlobalFine) {
            gprime_idx = pk;
            break;
        }
    }
    PRIMEGlobalResult shared_global_prime;
    if (!nfit.part_fits.empty()) {
        const auto& gp = nfit.part_fits[gprime_idx];
        PRIMEAnalyzer gprime_analyzer(gp.partition.tree, gp.partition.alignment, gp.mg94_params, base_prime_settings);
        gprime_analyzer.has_gtr_fit = gp.has_gtr_fit;
        gprime_analyzer.gtr_rates = gp.gtr_params;
        gprime_analyzer.gtr_log_l = gp.gtr_log_l;
        gprime_analyzer.gtr_aicc = gp.gtr_aicc;
        if (base_prime_settings.fit_global) {
            gprime_analyzer.fit_global_g_prime();
            shared_global_prime = gprime_analyzer.global_fit;
        }
    }

    struct MergedPRIMERow {
        size_t orig_col = 0;
        size_t part_idx = 0;
        size_t part_site = 0;
        PRIMESiteResult res;
    };
    std::vector<MergedPRIMERow> rows;
    std::vector<AminoAcidProperty> shared_props;

    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        auto& pf = nfit.part_fits[pk];
        PRIMESettings ps = base_prime_settings;
        ps.weight_homology = opts.weight_homology;
        PRIMEAnalyzer prime(pf.partition.tree, pf.partition.alignment, pf.mg94_params, ps);
        if (prime.num_tested == 0) {
            pf.skipped_in_method = true;
            pf.skipped_reason = "insufficient_tested_branches";
            continue;
        }
        prime.has_gtr_fit = pf.has_gtr_fit;
        prime.gtr_rates = pf.gtr_params;
        prime.gtr_log_l = pf.gtr_log_l;
        prime.gtr_aicc = pf.gtr_aicc;
        prime.global_fit = shared_global_prime;

        auto pres = prime.run(nullptr, false, false);
        if (shared_props.empty()) {
            shared_props = pres.properties;
        }
        for (size_t s = 0; s < pres.site_results.size(); ++s) {
            size_t ocol = (s < pf.partition.component_col_indices.size())
                ? pf.partition.component_col_indices[s] : s;
            rows.push_back({ocol, pk, s, std::move(pres.site_results[s])});
        }
    }

    if (rows.empty()) {
        throw std::runtime_error("No eligible hierarchical partitions had testable branches for PRIME.");
    }

    std::sort(rows.begin(), rows.end(), [](const MergedPRIMERow& a, const MergedPRIMERow& b) {
        return a.orig_col < b.orig_col;
    });

    const size_t N_sites = rows.size();
    const size_t K_prop = shared_props.size();
    std::vector<size_t> part_indices, orig_cols, part_sites;
    std::vector<PRIMESiteResult> merged_results;
    std::vector<Scalar> omni_p(N_sites, 1.0);
    part_indices.reserve(N_sites);
    orig_cols.reserve(N_sites);
    part_sites.reserve(N_sites);
    merged_results.reserve(N_sites);

    for (size_t i = 0; i < N_sites; ++i) {
        part_indices.push_back(rows[i].part_idx);
        orig_cols.push_back(rows[i].orig_col);
        part_sites.push_back(rows[i].part_site);
        rows[i].res.site_index = i;
        rows[i].res.subs.site_index = i;
        omni_p[i] = rows[i].res.omnibus_p_value;
        merged_results.push_back(std::move(rows[i].res));
    }

    auto omni_q = stats::benjamini_hochberg_fdr(omni_p);
    size_t sig_site_cnt = 0;
    for (size_t i = 0; i < N_sites; ++i) {
        merged_results[i].omnibus_q_value = omni_q[i];
        if (merged_results[i].is_significant(base_prime_settings.p_value_threshold)) {
            ++sig_site_cnt;
        }
    }

    Scalar stage2_alpha = base_prime_settings.stage2_p_value;
    if (N_sites > 0 && sig_site_cnt > 0) {
        stage2_alpha = base_prime_settings.p_value_threshold *
            (static_cast<Scalar>(sig_site_cnt) / static_cast<Scalar>(N_sites));
    }

    PRIMEResult out_res;
    out_res.settings = base_prime_settings;
    out_res.settings.weight_homology = opts.weight_homology;
    out_res.properties = std::move(shared_props);
    out_res.global_fit = shared_global_prime;
    for (const auto& p : out_res.properties) {
        out_res.conserved_counts[p.name] = 0;
        out_res.changing_counts[p.name] = 0;
    }

    for (size_t i = 0; i < N_sites; ++i) {
        auto& sr = merged_results[i];
        std::vector<Scalar> ppv(K_prop, 1.0);
        for (size_t k = 0; k < K_prop && k < sr.properties.size(); ++k) {
            ppv[k] = sr.properties[k].p_value;
        }
        auto adj_ppv = stats::holm_bonferroni(ppv);
        for (size_t k = 0; k < K_prop && k < sr.properties.size(); ++k) {
            sr.properties[k].adjusted_p_value = adj_ppv[k];
            if (sr.is_significant(base_prime_settings.p_value_threshold) && adj_ppv[k] <= stage2_alpha) {
                sr.properties[k].classification =
                    (sr.properties[k].lambda > 0.0) ? "Conserved"
                    : ((sr.properties[k].lambda < 0.0) ? "Changing" : "Neutral");
            } else {
                sr.properties[k].classification = "Neutral";
            }
        }
        if (sr.alpha == 0.0 && sr.beta == 0.0 && sr.omnibus_lrt == 0.0) {
            out_res.invariant_sites++;
        }
        if (sr.is_significant(base_prime_settings.p_value_threshold)) {
            out_res.significant_sites++;
            for (const auto& pinf : sr.properties) {
                if (pinf.classification == "Conserved") out_res.conserved_counts[pinf.property_name]++;
                else if (pinf.classification == "Changing") out_res.changing_counts[pinf.property_name]++;
            }
        }
    }
    out_res.site_results = std::move(merged_results);
    out_res.total_sites = N_sites;

    std::shared_ptr<HierarchicalComponentMeta> merged_meta;
    Alignment merged_aln = detail::build_merged_tested_alignment(
        arch, comp_idx, nfit, part_indices, orig_cols, part_sites, merged_meta);
    merged_meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, nfit);

    if (out_summary_res) *out_summary_res = out_res;
    if (out_summary_tree) *out_summary_tree = nfit.fitted_backbone_tree;
    if (out_summary_aln) *out_summary_aln = merged_aln;

    if (output_format == "legacy") {
        return out_res.to_legacy_json(nfit.fitted_backbone_tree, merged_aln, opts.alignment_file);
    }
    nlohmann::json mj = out_res.to_modern_json(nfit.fitted_backbone_tree, merged_aln, cli_cmd, opts.alignment_file);
    attach_hierarchical_json_blocks(mj, *merged_meta, opts.include_bubbles, nfit.gcode.get());
    if (output_format == "both") {
        mj["legacy_mle"] = out_res.to_legacy_json(nfit.fitted_backbone_tree, merged_aln, opts.alignment_file)["MLE"];
    }
    return mj;
}

// ============================================================================
// Tier B Primary GlobalCore + Optional Clade Subtree Helpers (BUSTED/aBSREL/RELAX)
// ============================================================================

inline nlohmann::json run_hierarchical_busted(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const LoadedCodonDataset& ds,
    const CommonCLIOptions& opts,
    const BUSTEDSettings& settings,
    const Provenance& prov,
    BUSTEDResult* out_primary_res = nullptr
) {
    StratifiedNuisanceFit nfit = fit_stratified_nuisance_models(
        arch, comp_idx, ds.aln, ds.tree, opts, true,
        settings.test_branches, "");

    size_t primary_idx = 0;
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        if (nfit.part_fits[pk].partition.scale == ColumnScale::GlobalFine) {
            primary_idx = pk;
            break;
        }
    }

    auto run_on_part = [&](StratifiedPartitionFit& pf) -> BUSTEDResult {
        auto sel_t = pf.partition.tree.select_branches(
            settings.test_branches, "", {}, false, false);
        const std::vector<bool>* p_sel =
            (sel_t.num_selected > 0 && sel_t.num_unselected > 0) ? &sel_t.is_selected : nullptr;
        auto busted = BUSTEDAnalyzer::create_and_fit(pf.partition.tree, pf.partition.alignment, p_sel);
        BUSTEDSettings ps = settings;
        ps.test_branches = (sel_t.num_selected > 0) ? settings.test_branches : "All";
        busted.select_branch_partitions(ps.test_branches, ps.comparison_branches, ps.phenotype_mode || ps.relax_mode);
        return busted.run(ps, false, false);
    };

    if (nfit.part_fits.empty()) {
        throw std::runtime_error("No eligible hierarchical partitions available for BUSTED.");
    }

    auto& primary_pf = nfit.part_fits[primary_idx];
    BUSTEDAnalyzer prim_analyzer = BUSTEDAnalyzer::create_and_fit(
        primary_pf.partition.tree, primary_pf.partition.alignment);
    prim_analyzer.select_branch_partitions(
        settings.test_branches, settings.comparison_branches, settings.phenotype_mode || settings.relax_mode);
    BUSTEDResult prim_res = prim_analyzer.run(settings, false, false);
    if (out_primary_res) *out_primary_res = prim_res;

    nlohmann::json clade_summaries = nlohmann::json::array();
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        if (pk == primary_idx) continue;
        auto& pf = nfit.part_fits[pk];
        try {
            auto cres = run_on_part(pf);
            clade_summaries.push_back({
                {"partition_id", pf.partition.partition_id},
                {"owner_clade", pf.partition.owner_clade_label},
                {"taxa_count", static_cast<int>(pf.partition.leaf_names.size())},
                {"sites_count", static_cast<int>(pf.partition.alignment.num_codons)},
                {"lrt", finite_or_null(cres.lrt)},
                {"p_value", finite_or_null(cres.p_value)},
                {"evidence_for_selection", (cres.p_value <= settings.p_value_threshold)}
            });
        } catch (const std::exception&) {
            pf.skipped_in_method = true;
            pf.skipped_reason = "insufficient_tested_branches";
            clade_summaries.push_back({
                {"partition_id", pf.partition.partition_id},
                {"owner_clade", pf.partition.owner_clade_label},
                {"taxa_count", static_cast<int>(pf.partition.leaf_names.size())},
                {"sites_count", static_cast<int>(pf.partition.alignment.num_codons)},
                {"skipped_reason", "insufficient_tested_branches"}
            });
        }
    }

    nfit.meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, nfit);
    nlohmann::json j = prim_analyzer.to_json(prim_res, opts.json_format, prov);
    if (opts.json_format == JSONFormat::ModernV3) {
        attach_hierarchical_json_blocks(j, *nfit.meta, opts.include_bubbles, nfit.gcode.get(), &clade_summaries);
    }
    return j;
}

inline nlohmann::json run_hierarchical_absrel(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const LoadedCodonDataset& ds,
    const CommonCLIOptions& opts,
    const ABSRELSettings& settings,
    const Provenance& prov,
    ABSRELResult* out_primary_res = nullptr,
    Tree* out_primary_tree = nullptr,
    Alignment* out_primary_aln = nullptr
) {
    StratifiedNuisanceFit nfit = fit_stratified_nuisance_models(
        arch, comp_idx, ds.aln, ds.tree, opts, true,
        settings.test_branches, "");

    size_t primary_idx = 0;
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        if (nfit.part_fits[pk].partition.scale == ColumnScale::GlobalFine) {
            primary_idx = pk;
            break;
        }
    }
    if (nfit.part_fits.empty()) {
        throw std::runtime_error("No eligible hierarchical partitions available for aBSREL.");
    }

    auto& primary_pf = nfit.part_fits[primary_idx];
    auto prim_abs = ABSRELAnalyzer::create(
        primary_pf.partition.tree, primary_pf.partition.alignment, settings);
    ABSRELResult prim_res = prim_abs.run(nullptr, false, false);
    if (out_primary_res) *out_primary_res = prim_res;
    if (out_primary_tree) *out_primary_tree = primary_pf.partition.tree;
    if (out_primary_aln) *out_primary_aln = primary_pf.partition.alignment;

    nlohmann::json clade_summaries = nlohmann::json::array();
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        if (pk == primary_idx) continue;
        auto& pf = nfit.part_fits[pk];
        try {
            auto sel_t = pf.partition.tree.select_branches(
                settings.test_branches, "", {}, false, false);
            if (sel_t.num_selected == 0) {
                throw std::runtime_error("No testable branches in clade subtree");
            }
            auto ca = ABSRELAnalyzer::create(pf.partition.tree, pf.partition.alignment, settings);
            auto cres = ca.run(nullptr, false, false);
            clade_summaries.push_back({
                {"partition_id", pf.partition.partition_id},
                {"owner_clade", pf.partition.owner_clade_label},
                {"taxa_count", static_cast<int>(pf.partition.leaf_names.size())},
                {"sites_count", static_cast<int>(pf.partition.alignment.num_codons)},
                {"tested_branches", static_cast<int>(cres.tested_branches.size())},
                {"positive_branches", static_cast<int>(cres.positive_branches.size())}
            });
        } catch (const std::exception&) {
            pf.skipped_in_method = true;
            pf.skipped_reason = "insufficient_tested_branches";
            clade_summaries.push_back({
                {"partition_id", pf.partition.partition_id},
                {"owner_clade", pf.partition.owner_clade_label},
                {"taxa_count", static_cast<int>(pf.partition.leaf_names.size())},
                {"sites_count", static_cast<int>(pf.partition.alignment.num_codons)},
                {"skipped_reason", "insufficient_tested_branches"}
            });
        }
    }

    nfit.meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, nfit);
    nlohmann::json j = prim_res.to_json(
        primary_pf.partition.tree, primary_pf.partition.alignment, opts.json_format, prov);
    if (opts.json_format == JSONFormat::ModernV3) {
        attach_hierarchical_json_blocks(j, *nfit.meta, opts.include_bubbles, nfit.gcode.get(), &clade_summaries);
    }
    return j;
}

inline nlohmann::json run_hierarchical_relax(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const LoadedCodonDataset& ds,
    const CommonCLIOptions& opts,
    const RELAXSettings& settings,
    const Provenance& prov,
    RELAXResult* out_primary_res = nullptr,
    Tree* out_primary_tree = nullptr,
    Alignment* out_primary_aln = nullptr
) {
    StratifiedNuisanceFit nfit = fit_stratified_nuisance_models(
        arch, comp_idx, ds.aln, ds.tree, opts, true,
        settings.test_branch_regex, "");

    size_t primary_idx = 0;
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        if (nfit.part_fits[pk].partition.scale == ColumnScale::GlobalFine) {
            primary_idx = pk;
            break;
        }
    }
    if (nfit.part_fits.empty()) {
        throw std::runtime_error("No eligible hierarchical partitions available for RELAX.");
    }

    auto& primary_pf = nfit.part_fits[primary_idx];
    auto prim_relax = RELAXAnalyzer::create(
        primary_pf.partition.tree, primary_pf.partition.alignment, settings);
    if (prim_relax.test_branch_names.empty() || prim_relax.ref_branch_names.empty()) {
        throw std::runtime_error("RELAX primary GlobalFine partition requires both Test and Reference branches.");
    }
    RELAXResult prim_res = prim_relax.run(nullptr, false, false);
    if (out_primary_res) *out_primary_res = prim_res;
    if (out_primary_tree) *out_primary_tree = primary_pf.partition.tree;
    if (out_primary_aln) *out_primary_aln = primary_pf.partition.alignment;

    nlohmann::json clade_summaries = nlohmann::json::array();
    for (size_t pk = 0; pk < nfit.part_fits.size(); ++pk) {
        if (pk == primary_idx) continue;
        auto& pf = nfit.part_fits[pk];
        try {
            auto cr = RELAXAnalyzer::create(pf.partition.tree, pf.partition.alignment, settings);
            if (cr.test_branch_names.empty() || cr.ref_branch_names.empty()) {
                throw std::runtime_error("Missing Test or Reference branches in clade subtree");
            }
            auto cres = cr.run(nullptr, false, false);
            clade_summaries.push_back({
                {"partition_id", pf.partition.partition_id},
                {"owner_clade", pf.partition.owner_clade_label},
                {"taxa_count", static_cast<int>(pf.partition.leaf_names.size())},
                {"sites_count", static_cast<int>(pf.partition.alignment.num_codons)},
                {"k", finite_or_null(cres.k)},
                {"lrt", finite_or_null(cres.lrt)},
                {"p_value", finite_or_null(cres.p_value)},
                {"is_significant", cres.is_significant}
            });
        } catch (const std::exception&) {
            pf.skipped_in_method = true;
            pf.skipped_reason = "insufficient_tested_branches";
            clade_summaries.push_back({
                {"partition_id", pf.partition.partition_id},
                {"owner_clade", pf.partition.owner_clade_label},
                {"taxa_count", static_cast<int>(pf.partition.leaf_names.size())},
                {"sites_count", static_cast<int>(pf.partition.alignment.num_codons)},
                {"skipped_reason", "insufficient_tested_branches"}
            });
        }
    }

    nfit.meta->partitions_summary = detail::finalize_partition_summaries(arch, comp_idx, nfit);
    nlohmann::json j = prim_res.to_json(
        primary_pf.partition.tree, primary_pf.partition.alignment, opts.json_format, prov);
    if (opts.json_format == JSONFormat::ModernV3) {
        attach_hierarchical_json_blocks(j, *nfit.meta, opts.include_bubbles, nfit.gcode.get(), &clade_summaries);
    }
    return j;
}

// Helper for K > 1 component iteration: prepares LoadedCodonDataset for a single valid component c
inline bool prepare_component_dataset(
    const HierarchicalArchive& arch,
    size_t comp_idx,
    const CommonCLIOptions& opts,
    const std::shared_ptr<const GeneticCode>& explicit_gcode,
    LoadedCodonDataset& out_ds,
    std::string* out_skipped_reason = nullptr
) {
    const auto& comp = arch.components[comp_idx];
    if (comp.seq_ids.size() < 3) {
        if (out_skipped_reason) *out_skipped_reason = "fewer_than_3_taxa";
        return false;
    }
    try {
        MaterializeOptions mopts;
        mopts.scale_filter = parse_squint_scale_filter(opts.squint_scale);
        mopts.clade_label = opts.squint_clade;
        mopts.region_spec = opts.squint_region;
        mopts.min_posterior = opts.min_posterior;
        mopts.coding_blocks_only = opts.coding_blocks_only;
        mopts.weight_homology = opts.weight_homology;
        mopts.allow_auto_mito_code = !opts.code_explicitly_set;

        out_ds.aln = arch.materialize_component(
            comp_idx, mopts, opts.code_explicitly_set ? explicit_gcode : nullptr);
        out_ds.gcode = out_ds.aln.code ? out_ds.aln.code : explicit_gcode;
        if (out_ds.aln.num_taxa < 3) {
            if (out_skipped_reason) *out_skipped_reason = "fewer_than_3_taxa";
            return false;
        }
        if (out_ds.aln.num_codons == 0) {
            if (out_skipped_reason) *out_skipped_reason = "no_valid_codons";
            return false;
        }
        out_ds.tree = TreeEngine::resolve_tree(
            out_ds.aln, opts.tree_file, opts.use_ohmic, opts.use_hyphaeon,
            opts.embeddings_file, nullptr, &out_ds.tree_source, true);
        if (out_ds.tree.num_leaves() > out_ds.aln.num_taxa) {
            out_ds.tree = out_ds.tree.prune_to_leaves(out_ds.aln.taxon_names, true);
        }
        LikelihoodEngine::reconcile_tree_leaf_names(out_ds.tree, out_ds.aln);
        if (!opts.label_map_file.empty()) {
            auto lgroups = Tree::parse_label_map_file(opts.label_map_file);
            out_ds.tree.apply_label_map(lgroups, opts.internal_nodes_mode, opts.label_map_file);
        }
        return true;
    } catch (const std::exception&) {
        if (out_skipped_reason) *out_skipped_reason = "component_materialization_failed";
        return false;
    }
}

template <typename Fn>
inline nlohmann::json run_multi_component_hierarchical(
    const HierarchicalArchive& arch,
    const CommonCLIOptions& opts,
    const std::shared_ptr<const GeneticCode>& explicit_gcode,
    Fn&& run_single_component_fn
) {
    std::vector<nlohmann::json> entries;
    entries.reserve(arch.components.size());
    for (size_t c = 0; c < arch.components.size(); ++c) {
        const auto& comp = arch.components[c];
        LoadedCodonDataset cds;
        std::string skip_reason;
        if (!prepare_component_dataset(arch, c, opts, explicit_gcode, cds, &skip_reason)) {
            entries.push_back({
                {"component_id", static_cast<int>(comp.comp_id)},
                {"taxa_count", static_cast<int>(comp.seq_ids.size())},
                {"sites_count", 0},
                {"skipped_reason", skip_reason}
            });
            continue;
        }
        try {
            nlohmann::json cres = run_single_component_fn(c, cds);
            size_t reported_sites = cds.aln.num_codons;
            if (cres.contains("dataset") && cres["dataset"].is_object() &&
                cres["dataset"].contains("codon_sites") && cres["dataset"]["codon_sites"].is_number_integer()) {
                reported_sites = cres["dataset"]["codon_sites"].get<size_t>();
            } else if (cres.contains("alignment_and_network") && cres["alignment_and_network"].is_object() &&
                       cres["alignment_and_network"].contains("num_codons") &&
                       cres["alignment_and_network"]["num_codons"].is_number_integer()) {
                reported_sites = cres["alignment_and_network"]["num_codons"].get<size_t>();
            }
            entries.push_back({
                {"component_id", static_cast<int>(comp.comp_id)},
                {"taxa_count", static_cast<int>(cds.aln.num_taxa)},
                {"sites_count", static_cast<int>(reported_sites)},
                {"result", std::move(cres)}
            });
        } catch (const std::exception& e) {
            entries.push_back({
                {"component_id", static_cast<int>(comp.comp_id)},
                {"taxa_count", static_cast<int>(comp.seq_ids.size())},
                {"sites_count", 0},
                {"skipped_reason", std::string("component_failed: ") + e.what()}
            });
        }
    }
    return project_multi_component_json(std::move(entries));
}

} // namespace hyphy::analyses
