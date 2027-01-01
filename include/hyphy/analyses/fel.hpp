#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/ancestral.hpp"
#include "hyphy/analyses/site_visualizer.hpp"
#include "LBFGSB.h"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "nlohmann/json.hpp"
#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <memory>
#include <regex>
#include <unordered_set>
#include <set>
#include <sstream>

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

struct SubstitutionEvent {
    int32_t node_id = -1;
    std::string branch_name;
    bool is_tested = true;
    Scalar branch_length = 0.0;

    int8_t parent_codon_idx = -1;
    int8_t child_codon_idx = -1;
    std::string parent_codon;
    std::string child_codon;

    char parent_aa = '?';
    char child_aa = '?';

    int nt_distance = 0;       // 1, 2, or 3
    bool is_synonymous = false; // true if parent_aa == child_aa

    Scalar transition_prob = 0.0;
    Scalar surprise_bits = 0.0; // Shannon self-information: -log2(transition_prob)
};

struct SiteSubstitutions {
    size_t site_index = 0;
    std::string root_codon;
    char root_aa = '?';
    std::vector<SubstitutionEvent> events;

    size_t syn_test = 0;
    size_t nonsyn_test = 0;
    size_t syn_bg = 0;
    size_t nonsyn_bg = 0;

    size_t subs_1nt = 0;
    size_t subs_2nt = 0;
    size_t subs_3nt = 0;

    Scalar mean_surprise_bits = 0.0;
    Scalar total_surprise_bits = 0.0;
    Scalar mean_branch_length = 0.0;
    Scalar site_perplexity = 1.0;

    std::string summary_string = "Conserved";
    std::string summary_string_partitioned = "Conserved";
};

struct SiteResult {
    size_t site_index = 0;
    Scalar alpha = 0.0;
    Scalar beta = 0.0;             // on tested branches
    Scalar beta_nuisance = 0.0;    // on background branches (nuisance parameter)
    Scalar alpha_null = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;
    Scalar total_branch_length = 0.0; // tested branches length
    Scalar log_l_alt = 0.0;
    Scalar log_l_null = 0.0;
    Scalar expected_neutral_nonsyn = 0.0;
    bool invariant_aa_zero_ds = false;
    bool in_synonymous_island = false;
    std::string invariant_diagnostic = "none";
    SiteSubstitutions subs;
};

struct FELSettings {
    Scalar p_value_threshold = 0.1;
    bool full_model = true;
    bool srv = true;
    bool compute_ancestral_subs = true;
    bool weight_homology = false;
    std::string test_branches = "All"; // "All", "Internal", "Leaves", "Unlabeled", or tag/comma-separated names
    std::string test_branch_regex = ""; // Optional regex to match branch names
    std::vector<std::string> test_branch_names = {}; // Optional explicit branch names
};

class FELAnalyzer {
public:
    Tree tree;
    Alignment aln;
    MG94Parameters base_params;
    FELSettings settings;

    Scalar p_value_threshold = 0.1;
    Scalar baseline_tree_length = 0.0;
    Scalar baseline_tested_tree_length = 0.0;
    Scalar baseline_bg_tree_length = 0.0;
    Scalar conversion_factor = 1.0;
    Scalar bg_conversion_factor = 1.0;
    Scalar global_log_l = 0.0;
    Scalar global_aicc = 0.0;
    size_t global_mg_params = 0;
    std::vector<SiteResult> site_results;

    bool has_gtr_fit = false;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    GTRParameters gtr_rates;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;
    bool full_model = true;

    // Branch selection partition:
    std::vector<bool> is_test_branch;
    std::vector<std::string> test_branch_names;
    std::vector<std::string> bg_branch_names;
    size_t num_tested = 0;
    size_t num_background = 0;

    MG94Matrix base_mg94_matrix;
    std::vector<Matrix> branch_transition_matrices;

    Scalar background_omega = -1.0;

    FELAnalyzer(Tree t, Alignment a, MG94Parameters params = MG94Parameters{}, FELSettings s = FELSettings{}, Scalar bg_om = -1.0)
        : tree(std::move(t)), aln(std::move(a)), base_params(params), settings(std::move(s)), background_omega(bg_om) {
        p_value_threshold = settings.p_value_threshold;
        full_model = settings.full_model;
        prepare_branch_lengths();
    }

    // Static factory that performs Phase 1 GTR and Phase 2 MG94 fitting automatically
    static FELAnalyzer create_and_fit(
        Tree input_tree,
        Alignment aln,
        FELSettings settings = FELSettings{},
        std::function<void(const std::string&, double)> progress_cb = nullptr
    ) {
        if (progress_cb) progress_cb("Phase 1: Fitting Nucleotide GTR Model", 0.1);
        GTRFitter gtr_fitter(input_tree, aln);
        auto gtr_res = gtr_fitter.fit();

        if (progress_cb) progress_cb("Phase 2: Refining under Global MG94 Model", 0.3);
        MG94Parameters base_p;
        base_p.theta_AC = gtr_res.params.theta_AC;
        base_p.theta_AT = gtr_res.params.theta_AT;
        base_p.theta_CG = gtr_res.params.theta_CG;
        base_p.theta_CT = gtr_res.params.theta_CT;
        base_p.theta_GT = gtr_res.params.theta_GT;

        auto sel = gtr_res.tree.select_branches(
            settings.test_branches,
            settings.test_branch_regex,
            settings.test_branch_names,
            true
        );

        MG94Fitter mg_fitter(gtr_res.tree, aln);
        FitResult mg_res;
        Scalar bg_om = -1.0;
        if (settings.full_model) {
            const std::vector<bool>* p_sel = (sel.num_selected > 0 && sel.num_unselected > 0) ? &sel.is_selected : nullptr;
            mg_res = mg_fitter.fit_full_model(1.0, base_p, progress_cb, 250, 1e-5, p_sel, p_sel ? &bg_om : nullptr);
            base_p = mg_res.params;
        } else {
            mg_res = mg_fitter.fit_omega_and_scale(1.0, base_p);
            base_p.alpha = 1.0;
            base_p.beta = mg_res.x_opt(0);
            bg_om = base_p.beta;
        }

        FELAnalyzer analyzer(mg_res.tree, std::move(aln), base_p, settings, bg_om);
        analyzer.global_log_l = mg_res.log_likelihood;
        size_t K_mg = 5 + ((sel.num_selected > 0 && sel.num_unselected > 0) ? 2 : 1) + (mg_res.tree.num_nodes() - 1);
        size_t N_codons = analyzer.aln.num_codons;
        analyzer.global_mg_params = K_mg;
        analyzer.global_aicc = hyphy::core::stats::compute_aicc(mg_res.log_likelihood, K_mg, N_codons);

        analyzer.has_gtr_fit = true;
        analyzer.gtr_log_l = gtr_res.log_likelihood;
        analyzer.gtr_aicc = gtr_res.aicc;
        analyzer.gtr_rates = gtr_res.params;
        for (const auto& node : gtr_res.tree.nodes) {
            if (node.id != gtr_res.tree.root_id) {
                analyzer.gtr_branch_lengths[node.name] = node.branch_length;
            }
        }
        return analyzer;
    }

    // Overload for backward compatibility
    static FELAnalyzer create_and_fit(
        Tree input_tree,
        Alignment aln,
        Scalar pvalue_threshold,
        std::function<void(const std::string&, double)> progress_cb = nullptr,
        bool full_model = true
    ) {
        FELSettings s;
        s.p_value_threshold = pvalue_threshold;
        s.full_model = full_model;
        return create_and_fit(std::move(input_tree), std::move(aln), s, progress_cb);
    }

    void partition_branches() {
        auto sel = tree.select_branches(
            settings.test_branches,
            settings.test_branch_regex,
            settings.test_branch_names,
            true
        );
        is_test_branch = std::move(sel.is_selected);
        test_branch_names = std::move(sel.selected_names);
        bg_branch_names = std::move(sel.unselected_names);
        num_tested = sel.num_selected;
        num_background = sel.num_unselected;
    }

    void prepare_branch_lengths() {
        partition_branches();

        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        base_mg94_matrix.update(base_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        Scalar Q_scale = base_mg94_matrix.scale_factor;
        conversion_factor = (Q_scale > 1e-12) ? (3.0 / Q_scale) : 1.0;

        Scalar bg_conv = conversion_factor;
        if (num_background > 0 && background_omega > 0.0) {
            MG94Parameters pbg = base_params;
            pbg.alpha = 1.0;
            pbg.beta = background_omega;
            MG94Matrix mgbg;
            mgbg.update(pbg, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            if (mgbg.scale_factor > 1e-12) {
                bg_conv = 3.0 / mgbg.scale_factor;
            }
        }
        bg_conversion_factor = bg_conv;

        baseline_tree_length = 0.0;
        baseline_tested_tree_length = 0.0;
        baseline_bg_tree_length = 0.0;
        for (auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                baseline_tree_length += node.branch_length;
                if (is_test_branch[node.id]) {
                    baseline_tested_tree_length += node.branch_length;
                    node.branch_length *= conversion_factor;
                } else {
                    baseline_bg_tree_length += node.branch_length;
                    node.branch_length *= bg_conv;
                }
            }
        }
        tree.scale_bridge_lengths(conversion_factor);

        branch_transition_matrices.resize(tree.num_nodes());
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                branch_transition_matrices[node.id] = base_mg94_matrix.transition_matrix(node.branch_length);
            }
        }
    }

    // Evaluate single pattern log-likelihood with underflow protection
    static Scalar compute_pattern_log_likelihood(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const MG94Matrix& mg94_model,
        const std::vector<Matrix>& P_branches,
        std::vector<Vector>& node_L,
        std::vector<double>& node_log_scale,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr,
        const std::vector<Scalar>* taxon_leaf_pp = nullptr
    ) {
        int S = mg94_model.pi.size();

        for (int32_t node_id : tree.post_order) {
            const auto& node = tree.nodes[node_id];

            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[node_id];
                LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, S, node_L[node_id], taxon_leaf_pp, &mg94_model.pi);
                node_log_scale[node_id] = 0.0;
            } else {
                double child_scale_sum = 0.0;
                tree.eval_internal_node_with_model(node_id, P_branches, mg94_model, node_L, node_log_scale, node_L[node_id], child_scale_sum, 1.0, nullptr, P_bridges);
                node_log_scale[node_id] = child_scale_sum;
            }
        }

        Scalar pat_l = mg94_model.pi.dot(node_L[tree.root_id]);
        if (pat_l > 0.0) {
            return std::log(pat_l) + node_log_scale[tree.root_id];
        } else {
            return -1e20;
        }
    }

    template <typename ApplyBranchFn>
    static Scalar compute_pattern_log_likelihood_spectral(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const Vector& root_pi,
        ApplyBranchFn&& apply_branch,
        std::vector<Vector>& node_L,
        std::vector<double>& node_log_scale,
        std::vector<int8_t>& node_exact_state,
        Vector& child_msg_buf,
        const std::vector<Scalar>* taxon_leaf_pp = nullptr
    ) {
        return LikelihoodEngine::compute_pattern_log_likelihood_spectral(
            tree, pattern, leaf_to_taxon, root_pi, std::forward<ApplyBranchFn>(apply_branch),
            node_L, node_log_scale, node_exact_state, child_msg_buf, taxon_leaf_pp
        );
    }

    // Backward-compatible unscaled pattern likelihood
    static Scalar compute_pattern_likelihood(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const MG94Matrix& mg94_model,
        const std::vector<Matrix>& P_branches,
        std::vector<Vector>& node_L,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) {
        std::vector<double> node_log_scale(tree.num_nodes(), 0.0);
        Scalar log_l = compute_pattern_log_likelihood(tree, pattern, leaf_to_taxon, mg94_model, P_branches, node_L, node_log_scale, P_bridges);
        return (log_l > -1e10) ? std::exp(log_l) : 0.0;
    }

    // Optimize single pattern
    SiteResult analyze_pattern(size_t p_idx, const std::vector<size_t>& leaf_to_taxon, const std::vector<Scalar>* taxon_leaf_pp = nullptr) const {
        const auto& pattern = aln.patterns[p_idx];
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        int S = gcode.num_sense_codons;

        SiteResult res;
        res.site_index = p_idx;

        // Check if invariant via tree-mapped 64-bit sense-codon bitmask intersection
        const uint64_t all_sense = (S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1);
        uint64_t common_mask = all_sense;
        bool any_valid = false;
        int8_t first_state = -1;
        bool all_single_same = true;
        for (const auto& node : tree.nodes) {
            if (!node.is_leaf) continue;
            size_t t_idx = leaf_to_taxon[node.id];
            if (t_idx == static_cast<size_t>(-1) || t_idx >= pattern.states.size()) continue;
            uint64_t tip_mask = 0;
            int8_t s = pattern.states[t_idx];
            if (s >= 0 && s < S) {
                tip_mask = (uint64_t(1) << s);
            } else if (t_idx < pattern.ambiguous_masks.size()) {
                tip_mask = pattern.ambiguous_masks[t_idx] & all_sense;
            }
            if (tip_mask == 0 || tip_mask == all_sense) continue;
            any_valid = true;
            common_mask &= tip_mask;
            if (s >= 0 && s < S) {
                if (first_state == -1) first_state = s;
                else if (first_state != s) all_single_same = false;
            } else {
                all_single_same = false;
            }
        }
        const bool is_invariant = !any_valid || (common_mask != 0 && all_single_same && first_state >= 0);

        if (is_invariant) {
            Scalar const_ll = 0.0;
            if (any_valid && first_state >= 0 && first_state < aln.codon_frequencies_f3x4.size()) {
                const_ll = std::log(std::max<Scalar>(aln.codon_frequencies_f3x4(first_state), 1e-300));
            }
            res.alpha = 0.0;
            res.beta = 0.0;
            res.beta_nuisance = 0.0;
            res.alpha_null = 0.0;
            res.log_l_alt = const_ll;
            res.log_l_null = const_ll;
            res.lrt = 0.0;
            res.p_value = 1.0;
            res.total_branch_length = 0.0;
            return res;
        }

        std::vector<Vector> thread_node_L(tree.num_nodes(), Vector::Zero(S));
        std::vector<double> thread_node_scale(tree.num_nodes(), 0.0);
        std::vector<int8_t> thread_exact_st(tree.num_nodes(), -1);
        Vector spec_tmp(S), spec_msg(S);
        std::vector<Matrix> P_branches(tree.bridges.empty() ? 0 : tree.num_nodes());
        std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.empty() ? 0 : tree.bridges.size());
        if (!tree.bridges.empty()) {
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id) {
                    P_branches[node.id].resize(S, S);
                }
            }
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                for (int r = 0; r < 3; ++r) {
                    P_bridges[k][r].setIdentity(S, S);
                }
            }
        }

        if (num_background == 0) {
            // Fast path: All branches tested (2-parameter Alternative vs 1-parameter Null)
            MG94Matrix mg;
            Scalar cached_omega = -1.0;
            auto eval_pattern_lnl = [&](Scalar a, Scalar b) -> Scalar {
                Scalar a_safe = std::max<Scalar>(a, 1e-12);
                Scalar omega = b / a_safe;
                if (std::abs(omega - cached_omega) > 1e-12) {
                    MG94Parameters p = base_params;
                    p.alpha = 1.0;
                    p.beta = omega;
                    mg.update(p, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
                    cached_omega = omega;
                }

                if (tree.bridges.empty()) {
                    auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                        mg.apply_transition_to_vec(a_safe * tree.nodes[cid].branch_length, v, leaf_st, spec_tmp, out, 0.0);
                    };
                    return compute_pattern_log_likelihood_spectral(
                        tree, pattern, leaf_to_taxon, mg.pi, apply_br,
                        thread_node_L, thread_node_scale, thread_exact_st, spec_msg, taxon_leaf_pp
                    );
                }

                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id) {
                        mg.transition_matrix_into(a_safe * node.branch_length, P_branches[node.id]);
                    }
                }
                for (size_t k = 0; k < tree.bridges.size(); ++k) {
                    const auto& wb = tree.bridges[k];
                    for (int r = 0; r < 3; ++r) {
                        if (wb.weights[r] > 0.0 || r == 0) {
                            mg.transition_matrix_into(a_safe * wb.branch_lengths[r], P_bridges[k][r]);
                        }
                    }
                }

                return compute_pattern_log_likelihood(tree, pattern, leaf_to_taxon, mg, P_branches, thread_node_L, thread_node_scale, &P_bridges, taxon_leaf_pp);
            };

            const std::vector<std::pair<Scalar, Scalar>> start_grid = {
                {0.01, 0.1}, {1.0, 0.1}, {1.0, 0.5}, {1.0, 1.0},
                {1.0, 5.0}, {10.0, 0.1}, {0.01, 0.5}, {0.01, 5.0},
                {10.0, 0.5}, {10.0, 1.0}, {10.0, 50.0}, {100.0, 1.0}
            };

            Scalar best_grid_lnl = -1e20;
            Scalar best_a = 1.0, best_b = 1.0;
            for (const auto& pt : start_grid) {
                Scalar lnl = eval_pattern_lnl(pt.first, pt.second);
                if (lnl > best_grid_lnl) {
                    best_grid_lnl = lnl;
                    best_a = pt.first;
                    best_b = pt.second;
                }
            }

            auto obj_alt = [&](Scalar a, Scalar b) -> Scalar {
                return -eval_pattern_lnl(a, b);
            };
            auto pt_alt = NelderMead2D::minimize(obj_alt, best_a, best_b, 1e-4, 1000.0, 1e-4, 100);
            res.alpha = pt_alt.a;
            res.beta = pt_alt.b;
            res.beta_nuisance = 0.0;
            res.log_l_alt = -pt_alt.f;

            auto obj_null = [&](Scalar a) -> Scalar {
                return -eval_pattern_lnl(a, a);
            };

            Scalar init_null = (std::min(res.alpha, 100.0) + 3.0 * std::min(res.beta, 100.0)) / 4.0;
            Scalar best_null_lnl = eval_pattern_lnl(init_null, init_null);
            Scalar best_null_a = init_null;
            for (Scalar cand : {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0}) {
                Scalar lnl = eval_pattern_lnl(cand, cand);
                if (lnl > best_null_lnl) {
                    best_null_lnl = lnl;
                    best_null_a = cand;
                }
            }

            Scalar ax = 1e-4;
            Scalar bx = std::clamp(best_null_a, 0.01, 45.0);
            Scalar cx = 50.0;
            auto [opt_null_a, opt_null_nll] = Brent1D::minimize(obj_null, ax, bx, cx, 1e-4, 60);

            res.alpha_null = opt_null_a;
            res.log_l_null = -opt_null_nll;

            Scalar lrt = 0.0;
            if (res.log_l_alt > -1e10 && res.log_l_null > -1e10) {
                lrt = 2.0 * (res.log_l_alt - res.log_l_null);
                if (lrt < 0.0) lrt = 0.0;
            }
            res.lrt = lrt;
            res.p_value = std::erfc(std::sqrt(lrt / 2.0));
            res.total_branch_length = res.alpha_null * baseline_tested_tree_length;

            return res;
        }

        // Branch subset path: Test vs Background (3-parameter Alternative vs 2-parameter Null)
        MG94Matrix mg_test, mg_bg;

        auto eval_pattern_lnl_subset = [&](Scalar a, Scalar b_test, Scalar b_bg) -> Scalar {
            MG94Parameters p_t = base_params;
            p_t.alpha = a;
            p_t.beta = b_test;
            mg_test.update(p_t, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

            if (tree.bridges.empty()) {
                const bool same_rate = (std::abs(b_test - b_bg) < 1e-9);
                if (!same_rate) {
                    MG94Parameters p_b = base_params;
                    p_b.alpha = a;
                    p_b.beta = b_bg;
                    mg_bg.update(p_b, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
                }
                auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                    const MG94Matrix& m = (same_rate || is_test_branch[cid]) ? mg_test : mg_bg;
                    m.apply_transition_to_vec(tree.nodes[cid].branch_length, v, leaf_st, spec_tmp, out, 0.0);
                };
                return compute_pattern_log_likelihood_spectral(
                    tree, pattern, leaf_to_taxon, mg_test.pi, apply_br,
                    thread_node_L, thread_node_scale, thread_exact_st, spec_msg, taxon_leaf_pp
                );
            }

            if (std::abs(b_test - b_bg) < 1e-9) {
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id) {
                        mg_test.transition_matrix_into(node.branch_length, P_branches[node.id]);
                    }
                }
                for (size_t k = 0; k < tree.bridges.size(); ++k) {
                    const auto& wb = tree.bridges[k];
                    for (int r = 0; r < 3; ++r) {
                        if (wb.weights[r] > 0.0 || r == 0) {
                            mg_test.transition_matrix_into(wb.branch_lengths[r], P_bridges[k][r]);
                        }
                    }
                }
            } else {
                MG94Parameters p_b = base_params;
                p_b.alpha = a;
                p_b.beta = b_bg;
                mg_bg.update(p_b, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id) {
                        if (is_test_branch[node.id]) {
                            mg_test.transition_matrix_into(node.branch_length, P_branches[node.id]);
                        } else {
                            mg_bg.transition_matrix_into(node.branch_length, P_branches[node.id]);
                        }
                    }
                }
                for (size_t k = 0; k < tree.bridges.size(); ++k) {
                    const auto& wb = tree.bridges[k];
                    int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
                    const MG94Matrix& mg_br = (bid >= 0 && static_cast<size_t>(bid) < is_test_branch.size() && !is_test_branch[bid]) ? mg_bg : mg_test;
                    for (int r = 0; r < 3; ++r) {
                        if (wb.weights[r] > 0.0 || r == 0) {
                            mg_br.transition_matrix_into(wb.branch_lengths[r], P_bridges[k][r]);
                        }
                    }
                }
            }

            return compute_pattern_log_likelihood(tree, pattern, leaf_to_taxon, mg_test, P_branches, thread_node_L, thread_node_scale, &P_bridges, taxon_leaf_pp);
        };

        const std::vector<std::array<Scalar, 3>> start_grid_3d = {
            {0.01, 0.1, 0.1}, {1.0, 0.1, 0.1}, {1.0, 0.5, 0.5}, {1.0, 1.0, 1.0},
            {1.0, 5.0, 5.0}, {10.0, 0.1, 0.1}, {0.01, 0.5, 0.5}, {0.01, 5.0, 5.0},
            {10.0, 0.5, 0.5}, {10.0, 1.0, 1.0}, {10.0, 50.0, 50.0}, {100.0, 1.0, 1.0}
        };

        Scalar best_grid_lnl = -1e20;
        Scalar best_a = 1.0, best_b_test = 1.0, best_b_bg = 1.0;
        for (const auto& pt : start_grid_3d) {
            Scalar lnl = eval_pattern_lnl_subset(pt[0], pt[1], pt[2]);
            if (lnl > best_grid_lnl) {
                best_grid_lnl = lnl;
                best_a = pt[0];
                best_b_test = pt[1];
                best_b_bg = pt[2];
            }
        }

        // Alternative Model: Nelder-Mead 3D on (alpha, beta_test, beta_bg)
        auto obj_alt = [&](const std::array<Scalar, 3>& x) -> Scalar {
            return -eval_pattern_lnl_subset(x[0], x[1], x[2]);
        };
        std::array<Scalar, 3> init_alt = {best_a, best_b_test, best_b_bg};
        std::array<Scalar, 3> lb_alt = {1e-4, 1e-4, 1e-4};
        std::array<Scalar, 3> ub_alt = {1000.0, 1000.0, 1000.0};
        auto pt_alt = NelderMeadND<3>::minimize(obj_alt, init_alt, lb_alt, ub_alt, 1e-4, 100);

        res.alpha = pt_alt.x[0];
        res.beta = pt_alt.x[1];
        res.beta_nuisance = pt_alt.x[2];
        res.log_l_alt = -pt_alt.f;

        // Null Model: beta_test = alpha, beta_bg free. Nelder-Mead 2D on (alpha, beta_bg)
        auto obj_null = [&](const std::array<Scalar, 2>& x) -> Scalar {
            return -eval_pattern_lnl_subset(x[0], x[0], x[1]);
        };

        Scalar init_null_a = (std::min(res.alpha, 100.0) + 3.0 * std::min(res.beta, 100.0)) / 4.0;
        Scalar init_null_bg = res.beta_nuisance;

        Scalar best_null_lnl = -obj_null({init_null_a, init_null_bg});
        Scalar best_null_a = init_null_a;
        Scalar best_null_bg = init_null_bg;

        for (Scalar cand_a : {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0}) {
            for (Scalar cand_bg : {init_null_bg, 0.1, 1.0, 5.0}) {
                Scalar lnl = -obj_null({cand_a, cand_bg});
                if (lnl > best_null_lnl) {
                    best_null_lnl = lnl;
                    best_null_a = cand_a;
                    best_null_bg = cand_bg;
                }
            }
        }

        std::array<Scalar, 2> init_null = {best_null_a, best_null_bg};
        std::array<Scalar, 2> lb_null = {1e-4, 1e-4};
        std::array<Scalar, 2> ub_null = {1000.0, 1000.0};
        auto pt_null = NelderMeadND<2>::minimize(obj_null, init_null, lb_null, ub_null, 1e-4, 80);

        res.alpha_null = pt_null.x[0];
        res.log_l_null = -pt_null.f;

        // LRT & p-value
        Scalar lrt = 0.0;
        if (res.log_l_alt > -1e10 && res.log_l_null > -1e10) {
            lrt = 2.0 * (res.log_l_alt - res.log_l_null);
            if (lrt < 0.0) lrt = 0.0;
        }
        res.lrt = lrt;
        res.p_value = std::erfc(std::sqrt(lrt / 2.0));
        res.total_branch_length = res.alpha_null * baseline_tested_tree_length;

        return res;
    }

    static std::string format_undirected_summary(const std::vector<SubstitutionEvent>& evs, size_t s_count, size_t n_count) {
        if (n_count == 0 && s_count == 0) {
            return "Conserved";
        }
        if (n_count == 0) {
            bool syn_high_perpl = false;
            for (const auto& ev : evs) {
                if (ev.is_synonymous && ev.surprise_bits >= 10.0) {
                    syn_high_perpl = true;
                    break;
                }
            }
            std::string s = "Conserved (+" + std::to_string(s_count) + " syn";
            if (syn_high_perpl) s += "⚡";
            s += ")";
            return s;
        }

        struct PairInfo {
            char a1;
            char a2;
            int max_nt = 1;
            size_t count = 0;
            bool high_perpl = false;
        };

        // Canonical undirected pair (min_aa, max_aa)
        std::map<std::pair<char, char>, PairInfo> pairs;
        bool any_high_perpl = false;
        for (const auto& ev : evs) {
            if (ev.is_synonymous) continue;
            char u = std::min(ev.parent_aa, ev.child_aa);
            char v = std::max(ev.parent_aa, ev.child_aa);
            auto& info = pairs[{u, v}];
            info.a1 = u;
            info.a2 = v;
            info.count++;
            if (ev.nt_distance > info.max_nt) {
                info.max_nt = ev.nt_distance;
            }
            if (ev.surprise_bits >= 10.0) {
                info.high_perpl = true;
                any_high_perpl = true;
            }
        }

        // If there are more than 3 distinct pairs, use Option C compact archetype:
        // e.g. "8 NS [5 multi-hit]⚡ across 8 AAs (+1 syn)"
        if (pairs.size() > 3) {
            std::set<char> unique_aas;
            size_t multi_hit_events = 0;
            for (const auto& ev : evs) {
                if (ev.is_synonymous) continue;
                unique_aas.insert(ev.parent_aa);
                unique_aas.insert(ev.child_aa);
                if (ev.nt_distance > 1) {
                    multi_hit_events++;
                }
            }

            std::ostringstream ss;
            ss << n_count << " NS";
            if (multi_hit_events > 0) {
                ss << " [" << multi_hit_events << " multi-hit]";
            }
            if (any_high_perpl) {
                ss << "⚡";
            }
            ss << " across " << unique_aas.size() << " AAs";
            if (s_count > 0) {
                ss << " (+" << s_count << " syn)";
            }
            return ss.str();
        }

        std::ostringstream ss;
        bool first = true;
        for (const auto& [pair, info] : pairs) {
            if (!first) ss << ", ";
            ss << info.a1 << " ↔ " << info.a2;
            if (info.max_nt > 1) {
                ss << " [" << info.max_nt << "nt]";
            }
            if (info.count > 1) {
                ss << " (" << info.count << "×)";
            }
            if (info.high_perpl) {
                ss << "⚡";
            }
            first = false;
        }

        if (s_count > 0) {
            ss << " (+" << s_count << " syn)";
        }

        return ss.str();
    }

    static void format_substitution_strings(SiteSubstitutions& subs, bool has_background) {
        if (subs.events.empty()) {
            subs.summary_string = "Conserved";
            subs.summary_string_partitioned = "Conserved";
            return;
        }

        size_t total_s = subs.syn_test + subs.syn_bg;
        size_t total_n = subs.nonsyn_test + subs.nonsyn_bg;
        subs.summary_string = format_undirected_summary(subs.events, total_s, total_n);

        if (has_background) {
            std::vector<SubstitutionEvent> test_evs;
            for (const auto& ev : subs.events) {
                if (ev.is_tested) test_evs.push_back(ev);
            }
            subs.summary_string_partitioned = format_undirected_summary(test_evs, subs.syn_test, subs.nonsyn_test);
        } else {
            subs.summary_string_partitioned = subs.summary_string;
        }
    }

    SiteSubstitutions reconstruct_ancestral_pattern(size_t p, const std::vector<size_t>& leaf_to_taxon) const {
        SiteSubstitutions subs;
        const auto& pattern = aln.patterns[p];
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        int S = code.num_sense_codons;
        size_t num_nodes = tree.num_nodes();

        auto vit = hyphy::core::ancestral::reconstruct_viterbi_states(
            tree, pattern, leaf_to_taxon, branch_transition_matrices, base_mg94_matrix.pi, S
        );
        subs.root_codon = code.sense_codons[vit.root_state];
        subs.root_aa = code.sense_codon_aa[vit.root_state];
        if (vit.is_constant) {
            subs.summary_string = "Conserved";
            subs.summary_string_partitioned = "Conserved";
            return subs;
        }
        const auto& reconstructed_states = vit.node_states;

        // 5. Collect substitution events
        Scalar total_surprise = 0.0;
        Scalar total_mut_branch_length = 0.0;

        for (size_t node_id = 0; node_id < num_nodes; ++node_id) {
            if (static_cast<int32_t>(node_id) == tree.root_id) continue;
            const auto& node = tree.nodes[node_id];
            int32_t parent_id = node.parent_id;
            if (parent_id < 0) continue;
            int8_t parent_st = reconstructed_states[parent_id];
            int8_t child_st = reconstructed_states[node_id];

            if (parent_st != child_st && parent_st >= 0 && child_st >= 0) {
                SubstitutionEvent ev;
                ev.node_id = static_cast<int32_t>(node_id);
                ev.branch_name = node.name;
                ev.is_tested = is_test_branch[node_id];
                const Scalar node_conv = is_test_branch[node_id] ? conversion_factor : bg_conversion_factor;
                ev.branch_length = (node_conv > 0.0) ? (node.branch_length / node_conv) : node.branch_length;
                ev.parent_codon_idx = parent_st;
                ev.child_codon_idx = child_st;
                ev.parent_codon = code.sense_codons[parent_st];
                ev.child_codon = code.sense_codons[child_st];
                ev.parent_aa = code.sense_codon_aa[parent_st];
                ev.child_aa = code.sense_codon_aa[child_st];

                const auto& diff = code.diff_matrix[parent_st][child_st];
                ev.nt_distance = diff.num_diffs;
                ev.is_synonymous = (ev.parent_aa == ev.child_aa);

                const Matrix& P = branch_transition_matrices[node_id];
                ev.transition_prob = std::max(P(parent_st, child_st), 1e-15);
                ev.surprise_bits = -std::log2(ev.transition_prob);

                total_surprise += ev.surprise_bits;
                total_mut_branch_length += ev.branch_length;

                if (ev.is_tested) {
                    if (ev.is_synonymous) subs.syn_test++;
                    else subs.nonsyn_test++;
                } else {
                    if (ev.is_synonymous) subs.syn_bg++;
                    else subs.nonsyn_bg++;
                }

                if (ev.nt_distance == 1) subs.subs_1nt++;
                else if (ev.nt_distance == 2) subs.subs_2nt++;
                else if (ev.nt_distance == 3) subs.subs_3nt++;

                subs.events.push_back(std::move(ev));
            }
        }

        if (!subs.events.empty()) {
            subs.total_surprise_bits = total_surprise;
            subs.mean_surprise_bits = total_surprise / subs.events.size();
            subs.mean_branch_length = total_mut_branch_length / subs.events.size();
            subs.site_perplexity = std::pow(2.0, subs.mean_surprise_bits);
        }

        format_substitution_strings(subs, num_background > 0);

        return subs;
    }

    std::vector<SiteResult> run(bool show_progress = false, bool force_progress = false) {
        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);

        size_t num_patterns = aln.patterns.size();
        std::vector<SiteResult> pattern_results(num_patterns);

        SiteVisualizer viz(aln.num_codons, num_patterns, SiteVisualizerConfig{
            .method_name = "FEL",
            .p_value_threshold = p_value_threshold,
            .pos_label = "positive",
            .neg_label = "negative",
            .sig_label = "significant",
            .quiet = !show_progress,
            .force_tty = force_progress,
            .enable_chart = true
        });

        #pragma omp parallel for schedule(dynamic)
        for (size_t p = 0; p < num_patterns; ++p) {
            pattern_results[p] = analyze_pattern(p, leaf_to_taxon);
            if (settings.compute_ancestral_subs) {
                pattern_results[p].subs = reconstruct_ancestral_pattern(p, leaf_to_taxon);
            }

            const auto& r = pattern_results[p];
            SiteSelectionType type = SiteSelectionType::Neutral;
            Scalar metric = 0.0;
            std::string detail;
            if (r.p_value <= p_value_threshold) {
                if (r.beta > r.alpha) {
                    type = SiteSelectionType::Positive;
                    metric = r.beta / std::max(r.alpha, 1e-4);
                    detail = "▲ dN/dS = " + SiteVisualizer::format_scalar(metric, 2) + ", p = " + SiteVisualizer::format_pvalue(r.p_value);
                } else if (r.alpha > r.beta) {
                    type = SiteSelectionType::Negative;
                    metric = r.beta / std::max(r.alpha, 1e-4);
                    detail = "▼ dN/dS = " + SiteVisualizer::format_scalar(metric, 2) + ", p = " + SiteVisualizer::format_pvalue(r.p_value);
                }
            }
            viz.record_pattern(p, aln.patterns[p].sites, type, r.p_value, metric, detail);
        }

        viz.finish();

        site_results.resize(aln.num_codons);
        std::vector<size_t> soft_sites;
        for (size_t s = 0; s < aln.num_codons; ++s) {
            size_t p_idx = aln.site_to_pattern[s];
            site_results[s] = pattern_results[p_idx];
            site_results[s].site_index = s;
            site_results[s].subs.site_index = s;
            if (aln.has_soft_leaves_at_site(s)) {
                soft_sites.push_back(s);
            }
        }
        if (!soft_sites.empty()) {
            #pragma omp parallel for schedule(dynamic)
            for (size_t i = 0; i < soft_sites.size(); ++i) {
                size_t s = soft_sites[i];
                std::vector<Scalar> leaf_pp;
                aln.extract_site_leaf_posteriors(s, leaf_pp);
                SiteResult r_soft = analyze_pattern(aln.site_to_pattern[s], leaf_to_taxon, &leaf_pp);
                r_soft.subs = site_results[s].subs;
                r_soft.site_index = s;
                r_soft.subs.site_index = s;
                site_results[s] = std::move(r_soft);
            }
        }
        if (settings.weight_homology && !aln.site_homology_posteriors.empty()) {
            for (size_t s = 0; s < aln.num_codons; ++s) {
                if (s < aln.site_homology_posteriors.size() && !aln.has_soft_leaves_at_site(s)) {
                    const Scalar ws = LikelihoodEngine::effective_site_weight(aln, s, true);
                    if (ws < 1.0) {
                        site_results[s].lrt *= ws;
                        site_results[s].p_value = (site_results[s].lrt > 0.0)
                            ? hyphy::core::stats::chi2_p_value(site_results[s].lrt, 1.0)
                            : 1.0;
                    }
                }
            }
        }

        // Wave 4D-1: Invariant-site & synonymous-island cross-annotation
        {
            const size_t C = aln.num_codons;
            const size_t N = aln.num_taxa;
            const GeneticCode& gcode = *(aln.code ? aln.code : GeneticCode::universal());
            const int S = gcode.num_sense_codons;
            MG94Parameters p_neu = base_params;
            p_neu.alpha = 1.0;
            p_neu.beta = 1.0;
            MG94Matrix q_neu;
            q_neu.update(p_neu, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            std::vector<Scalar> p_ns_codon(S, 0.72);
            for (int u = 0; u < S; ++u) {
                Scalar num_ns = 0.0, den = 0.0;
                int8_t aa_u = gcode.sense_codon_aa[u];
                for (int v = 0; v < S; ++v) {
                    if (u == v) continue;
                    Scalar q = q_neu.Q(u, v);
                    if (q <= 0.0) continue;
                    den += q;
                    if (gcode.sense_codon_aa[v] != aa_u) num_ns += q;
                }
                if (den > 1e-12) p_ns_codon[u] = num_ns / den;
            }
            const Scalar tested_codon_subs = (conversion_factor > 1e-12)
                ? (baseline_tested_tree_length * conversion_factor * q_neu.scale_factor)
                : (Scalar(3.0) * baseline_tested_tree_length);

            // Synonymous constraint island scan (same Winsorized-alpha + exact binomial test as WALRUS)
            if (C >= 25) {
                std::vector<Scalar> win_alpha(C, 0.0), gap_frac(C, 0.0);
                Scalar sum_a = 0.0, sum_a2 = 0.0;
                size_t total_silent = 0;
                for (size_t c = 0; c < C; ++c) {
                    size_t gaps = 0;
                    for (size_t t = 0; t < N; ++t) {
                        if (aln.sequences[t].codons[c] < 0) gaps++;
                    }
                    gap_frac[c] = (N > 0) ? (static_cast<Scalar>(gaps) / static_cast<Scalar>(N)) : 0.0;
                    win_alpha[c] = std::min<Scalar>(5.0, site_results[c].alpha);
                    sum_a += win_alpha[c];
                    sum_a2 += win_alpha[c] * win_alpha[c];
                    if (win_alpha[c] <= 0.15 && gap_frac[c] <= 0.25) total_silent++;
                }
                Scalar gene_mean_a = std::max<Scalar>(0.15, sum_a / static_cast<Scalar>(C));
                Scalar gene_sd_a = std::sqrt(std::max<Scalar>(0.04, (sum_a2 / static_cast<Scalar>(C)) - gene_mean_a * gene_mean_a));
                Scalar p_silent = std::clamp<Scalar>(static_cast<Scalar>(total_silent) / static_cast<Scalar>(C), 0.05, 0.90);
                auto binom_upper = [](size_t k_obs, size_t n_tot, Scalar p0) -> Scalar {
                    if (k_obs == 0) return 1.0;
                    Scalar log_p = std::log(p0), log_q = std::log(1.0 - p0);
                    Scalar prob = 0.0;
                    for (size_t k = k_obs; k <= n_tot; ++k) {
                        Scalar lch = std::lgamma(static_cast<Scalar>(n_tot + 1))
                                   - std::lgamma(static_cast<Scalar>(k + 1))
                                   - std::lgamma(static_cast<Scalar>(n_tot - k + 1));
                        prob += std::exp(lch + static_cast<Scalar>(k) * log_p + static_cast<Scalar>(n_tot - k) * log_q);
                    }
                    return std::clamp<Scalar>(prob, 0.0, 1.0);
                };
                size_t win_len = std::min<size_t>(11, C / 3);
                std::vector<bool> used(C, false);
                for (size_t s = 0; s + win_len <= C; ++s) {
                    if (used[s]) continue;
                    size_t best_e = s + win_len - 1;
                    Scalar best_p = 1.0;
                    for (size_t e = s + win_len - 1; e < std::min<size_t>(C, s + 24); ++e) {
                        size_t span = e - s + 1;
                        Scalar w_sum = 0.0, g_sum = 0.0;
                        size_t k_sil = 0;
                        for (size_t c = s; c <= e; ++c) {
                            w_sum += win_alpha[c];
                            g_sum += gap_frac[c];
                            if (win_alpha[c] <= 0.15) k_sil++;
                        }
                        Scalar w_mean = w_sum / static_cast<Scalar>(span);
                        if (g_sum / static_cast<Scalar>(span) > 0.20 || w_mean > 0.35 * gene_mean_a) continue;
                        Scalar z_dep = (gene_mean_a - w_mean) / (gene_sd_a / std::sqrt(static_cast<Scalar>(span)));
                        Scalar p_cand = std::min<Scalar>(0.5 * std::erfc(z_dep / std::sqrt(2.0)), binom_upper(k_sil, span, p_silent));
                        if (p_cand < best_p) { best_p = p_cand; best_e = e; }
                    }
                    Scalar adj_p = std::min<Scalar>(1.0, best_p * static_cast<Scalar>(std::max<size_t>(1, C / 12)));
                    if (best_p <= 0.010 && adj_p <= 0.12) {
                        for (size_t k = s; k <= best_e; ++k) {
                            used[k] = true;
                            site_results[k].in_synonymous_island = true;
                        }
                        s = best_e;
                    }
                }
            }

            for (size_t c = 0; c < C; ++c) {
                auto& r = site_results[c];
                size_t valid_n = 0;
                int8_t first_aa = -1;
                size_t distinct_aa = 0;
                Scalar pns_sum = 0.0;
                for (size_t t = 0; t < N; ++t) {
                    int8_t sc = aln.sequences[t].codons[c];
                    if (sc < 0 || sc >= S) continue;
                    valid_n++;
                    pns_sum += p_ns_codon[sc];
                    int8_t aa = gcode.sense_codon_aa[sc];
                    if (distinct_aa == 0) { first_aa = aa; distinct_aa = 1; }
                    else if (aa != first_aa) { distinct_aa = 2; }
                }
                Scalar p_ns = (valid_n > 0) ? (pns_sum / static_cast<Scalar>(valid_n)) : Scalar(0.72);
                r.expected_neutral_nonsyn = tested_codon_subs * p_ns;
                r.invariant_aa_zero_ds = (valid_n >= 3 && distinct_aa == 1 && r.alpha <= 1e-4 && r.beta <= 1e-4 && r.lrt <= 1e-6);
                if (!r.invariant_aa_zero_ds) {
                    r.invariant_diagnostic = "none";
                } else if (r.in_synonymous_island) {
                    r.invariant_diagnostic = "invariant_synonymous_island";
                } else if (r.expected_neutral_nonsyn >= 1.0) {
                    r.invariant_diagnostic = "invariant_ds_suppressed";
                } else {
                    r.invariant_diagnostic = "invariant_low_depth";
                }
            }
        }
        return site_results;
    }

nlohmann::json to_legacy_json(const std::string& input_filepath = "", const std::string& tree_string = "") const;

nlohmann::json to_modern_json(const std::string& input_filepath = "",
                                  const std::string& tree_string = "",
                                  const Provenance& prov = {}) const;
    nlohmann::json to_json(const std::string& input_filepath = "",
                           const std::string& tree_string = "",
                           JSONFormat format = JSONFormat::ModernV3,
                           const Provenance& prov = {}) const {
        if (format == JSONFormat::Legacy) {
            return to_legacy_json(input_filepath, tree_string);
        }
        return to_modern_json(input_filepath, tree_string, prov);
    }

    void save_json(const std::string& output_filepath,
                   const std::string& input_filepath = "",
                   const std::string& tree_string = "",
                   JSONFormat format = JSONFormat::ModernV3,
                   const Provenance& prov = {}) const {
        auto j = to_json(input_filepath, tree_string, format, prov);
        std::ofstream out(output_filepath);
        if (!out.is_open()) {
            throw std::runtime_error("Could not open output JSON file: " + output_filepath);
        }
        out << j.dump(2) << std::endl;
        core::close_or_throw(out, output_filepath);
    }

    struct Summary {
        size_t tested_sites = 0;
        size_t positively_selected = 0;
        size_t negatively_selected = 0;
    };

    Summary get_summary() const {
        Summary s;
        s.tested_sites = site_results.size();
        for (const auto& r : site_results) {
            if (r.p_value <= p_value_threshold) {
                if (r.beta > r.alpha) {
                    s.positively_selected++;
                } else if (r.alpha > r.beta) {
                    s.negatively_selected++;
                }
            }
        }
        return s;
    }
};

} // namespace hyphy::analyses
