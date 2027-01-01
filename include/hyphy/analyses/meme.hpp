#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/analyses/fel.hpp"
#include "hyphy/analyses/site_visualizer.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "nlohmann/json.hpp"

#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <unordered_map>
#include <memory>
#include <atomic>

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

struct MEMESiteResult {
    size_t site_index = 0;
    Scalar alpha = 0.0;
    Scalar beta1 = 0.0;
    Scalar p1 = 1.0;
    Scalar beta_plus = 0.0;
    Scalar p_plus = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;
    int branches_under_selection = 0;
    Scalar total_branch_length = 0.0;
    Scalar log_l_meme = 0.0;
    Scalar log_l_fel = 0.0;
    Scalar p_value_meme_vs_fel = 1.0;
    Scalar fel_alpha = 0.0;
    Scalar fel_beta = 0.0;
    Scalar beta_bg = 0.0;
    std::vector<Scalar> branch_ebf;
    SiteSubstitutions subs;
};

class MEMEAnalyzer {
public:
    Tree tree;
    Alignment aln;
    MG94Parameters base_params;
    FELAnalyzer fel_analyzer;

    Scalar p_value_threshold = 0.1;
    Scalar baseline_tree_length = 0.0;
    Scalar conversion_factor = 1.0;
    Scalar global_log_l = 0.0;
    Scalar global_aicc = 0.0;
    size_t global_mg_params = 0;
    std::vector<MEMESiteResult> site_results;

    bool has_gtr_fit = false;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    GTRParameters gtr_rates;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;

    std::string input_filepath;
    std::string tree_string;
    std::string test_branches = "All";
    std::vector<bool> is_test_branch;
    size_t num_tested = 0;
    size_t num_background = 0;
    bool weight_homology = false;

    // Precomputed ω=0 and ω=1 eigensystems + linear syn/nonsyn scaling factors
    MG94Matrix mg_omega0;
    MG94Matrix mg_omega1;
    Scalar scale_syn = 0.0;
    Scalar scale_nonsyn = 0.0;

    MEMEAnalyzer(Tree t, Alignment a, MG94Parameters params = MG94Parameters{}, std::string branches_spec = "All")
        : tree(t), aln(std::move(a)), base_params(params), fel_analyzer(t, aln, params), test_branches(std::move(branches_spec)) {
        prepare_branch_lengths();
        select_test_branches(test_branches);
    }

    void select_test_branches(const std::string& spec) {
        test_branches = spec;
        auto sel = tree.select_branches(spec, "", {}, /*auto_detect_test_tags_when_all=*/true);
        is_test_branch = sel.is_selected;
        num_tested = sel.num_selected;
        num_background = sel.num_unselected;
        fel_analyzer.settings.test_branches = spec;
        fel_analyzer.is_test_branch = is_test_branch;
        fel_analyzer.test_branch_names = sel.selected_names;
        fel_analyzer.bg_branch_names = sel.unselected_names;
        fel_analyzer.num_tested = num_tested;
        fel_analyzer.num_background = num_background;
    }

    static MEMEAnalyzer create_and_fit(
        Tree input_tree,
        Alignment aln,
        Scalar pvalue_threshold = 0.1,
        std::function<void(const std::string&, double)> progress_cb = nullptr,
        bool full_model = true,
        std::string branches_spec = "All"
    ) {
        // Validate branch selection upfront before fitting GTR/MG94
        input_tree.select_branches(branches_spec, "", {}, /*auto_detect_test_tags_when_all=*/true);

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

        auto sel = gtr_res.tree.select_branches(branches_spec, "", {}, true);
        MG94Fitter mg_fitter(gtr_res.tree, aln);
        FitResult mg_res;
        if (full_model) {
            const std::vector<bool>* p_sel = (sel.num_selected > 0 && sel.num_unselected > 0) ? &sel.is_selected : nullptr;
            mg_res = mg_fitter.fit_full_model(1.0, base_p, progress_cb, 250, 1e-5, p_sel);
            base_p = mg_res.params;
        } else {
            mg_res = mg_fitter.fit_omega_and_scale(1.0, base_p);
            base_p.alpha = 1.0;
            base_p.beta = mg_res.x_opt(0);
        }

        MEMEAnalyzer analyzer(mg_res.tree, std::move(aln), base_p, std::move(branches_spec));
        analyzer.p_value_threshold = pvalue_threshold;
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

    void prepare_branch_lengths() {
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        MG94Matrix mat;
        mat.update(base_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        Scalar Q_scale = mat.scale_factor;
        conversion_factor = (Q_scale > 1e-12) ? (3.0 / Q_scale) : 1.0;

        MG94Parameters p0 = base_params;
        p0.alpha = 1.0;
        p0.beta = 0.0;
        mg_omega0.update(p0, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

        MG94Parameters p1 = base_params;
        p1.alpha = 1.0;
        p1.beta = 1.0;
        mg_omega1.update(p1, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

        scale_syn = mg_omega0.scale_factor;
        scale_nonsyn = mg_omega1.scale_factor - mg_omega0.scale_factor;

        baseline_tree_length = 0.0;
        for (auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                baseline_tree_length += node.branch_length;
                node.branch_length *= conversion_factor;
            }
        }
        tree.scale_bridge_lengths(conversion_factor);
    }

    struct MEMEThreadWorkspace {
        std::vector<Vector> node_L;
        std::vector<double> node_scale;
        std::vector<int8_t> exact_st;
        Vector spec_tmp;
        Vector spec_out1;
        Vector spec_out2;
        Vector spec_msg;
        Vector ebf_tmp;
        Matrix scratch_P;
        std::vector<Matrix> P1;
        std::vector<Matrix> P_plus;
        std::vector<Matrix> P_mix;
        std::vector<Matrix> P_temp;
        std::vector<std::array<Matrix, 3>> P_bridges_1;
        std::vector<std::array<Matrix, 3>> P_bridges_plus;
        std::vector<std::array<Matrix, 3>> P_bridges_mix;
        std::vector<std::array<Matrix, 3>> P_bridges_temp;
        LikelihoodEngine::InsideOutsideWorkspace io_ws;
        struct OmegaCacheSlot {
            Scalar omega = -1.0;
            uint64_t last_use = 0;
            bool valid = false;
            MG94Matrix mg;
        };
        static constexpr size_t kOmegaCacheSize = 12;
        OmegaCacheSlot omega_cache[kOmegaCacheSize];
        uint64_t omega_clock = 0;
        const void* owner = nullptr;

        void init(size_t num_nodes, size_t num_bridges, int S) {
            if (node_L.size() != num_nodes || (num_nodes > 0 && node_L[0].size() != S)) {
                node_L.assign(num_nodes, Vector::Zero(S));
                node_scale.assign(num_nodes, 0.0);
                exact_st.assign(num_nodes, -1);
                spec_tmp.resize(S);
                spec_out1.resize(S);
                spec_out2.resize(S);
                spec_msg.resize(S);
                ebf_tmp.resize(S);
                P1.resize(num_nodes);
                P_plus.resize(num_nodes);
                P_mix.resize(num_nodes);
                P_temp.resize(num_nodes);
                scratch_P.resize(S, S);
                io_ws.init(num_nodes, S);
            }
            if (P_bridges_mix.size() != num_bridges) {
                P_bridges_1.resize(num_bridges);
                P_bridges_plus.resize(num_bridges);
                P_bridges_mix.resize(num_bridges);
                P_bridges_temp.resize(num_bridges);
            }
        }
    };

    MEMESiteResult analyze_pattern(
        size_t p_idx,
        const std::vector<size_t>& leaf_to_taxon
    ) const {
        MEMEThreadWorkspace local_ws;
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        local_ws.init(tree.num_nodes(), tree.bridges.size(), gcode.num_sense_codons);
        return analyze_pattern(p_idx, leaf_to_taxon, local_ws);
    }

    MEMESiteResult analyze_pattern(
        size_t p_idx,
        const std::vector<size_t>& leaf_to_taxon,
        MEMEThreadWorkspace& ws
    ) const {
        const auto& pattern = aln.patterns[p_idx];
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        int S = gcode.num_sense_codons;
        size_t num_nodes = tree.num_nodes();

        MEMESiteResult res;
        res.site_index = p_idx;
        res.branch_ebf.assign(num_nodes, 1.0);

        // Invariant pattern check via tree-mapped 64-bit sense-codon bitmask intersection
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
            res.beta1 = 0.0;
            res.p1 = 1.0;
            res.beta_plus = 0.0;
            res.p_plus = 0.0;
            res.lrt = 0.0;
            res.p_value = 1.0;
            res.branches_under_selection = 0;
            res.log_l_meme = const_ll;
            res.log_l_fel = const_ll;
            res.p_value_meme_vs_fel = 1.0;
            res.total_branch_length = 0.0;
            return res;
        }

        // Run FEL on this pattern as the starting baseline
        SiteResult fel_res = fel_analyzer.analyze_pattern(p_idx, leaf_to_taxon);
        res.fel_alpha = fel_res.alpha;
        res.fel_beta = fel_res.beta;
        res.log_l_fel = fel_res.log_l_alt;

        ws.init(num_nodes, tree.bridges.size(), S);
        if (ws.owner != this) {
            ws.owner = this;
            ws.omega_clock = 0;
            for (auto& slot : ws.omega_cache) {
                slot.valid = false;
                slot.omega = -1.0;
                slot.last_use = 0;
            }
        }

        auto get_mg_for_omega = [&](Scalar omega) -> const MG94Matrix& {
            if (std::abs(omega) <= 1e-12) {
                return mg_omega0;
            }
            if (std::abs(omega - 1.0) <= 1e-12) {
                return mg_omega1;
            }
            size_t victim = 0;
            uint64_t oldest_use = std::numeric_limits<uint64_t>::max();
            for (size_t i = 0; i < MEMEThreadWorkspace::kOmegaCacheSize; ++i) {
                auto& slot = ws.omega_cache[i];
                if (slot.valid && std::abs(omega - slot.omega) <= 1e-12) {
                    slot.last_use = ++ws.omega_clock;
                    return slot.mg;
                }
                if (!slot.valid) {
                    victim = i;
                    oldest_use = 0;
                    break;
                }
                if (slot.last_use < oldest_use) {
                    oldest_use = slot.last_use;
                    victim = i;
                }
            }
            auto& slot = ws.omega_cache[victim];
            MG94Parameters p = base_params;
            p.alpha = 1.0;
            p.beta = omega;
            slot.mg.update(p, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            slot.omega = omega;
            slot.last_use = ++ws.omega_clock;
            slot.valid = true;
            return slot.mg;
        };

        bool has_bg = (num_background > 0);
        auto eval_pattern_meme_lnl = [&](Scalar a, Scalar w1, Scalar p1, Scalar b_plus, Scalar b_bg) -> Scalar {
            const Scalar a_safe = std::max<Scalar>(a, 1e-12);
            const Scalar wp = b_plus / a_safe;
            const MG94Matrix& m1 = get_mg_for_omega(w1);
            const MG94Matrix& mp = get_mg_for_omega(wp);
            const MG94Matrix* mbg_ptr = nullptr;
            if (has_bg) {
                const Scalar wbg = b_bg / a_safe;
                mbg_ptr = &get_mg_for_omega(wbg);
            }

            const Scalar p_plus_wt = 1.0 - p1;
            if (tree.bridges.empty()) {
                auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                    const Scalar eff_t = a_safe * tree.nodes[static_cast<size_t>(cid)].branch_length;
                    const bool is_test = (static_cast<size_t>(cid) < is_test_branch.size()) ? is_test_branch[static_cast<size_t>(cid)] : true;
                    if (is_test) {
                        m1.apply_transition_to_vec(eff_t, v, leaf_st, ws.spec_tmp, ws.spec_out1, 0.0);
                        mp.apply_transition_to_vec(eff_t, v, leaf_st, ws.spec_tmp, ws.spec_out2, 0.0);
                        out.noalias() = p1 * ws.spec_out1 + p_plus_wt * ws.spec_out2;
                    } else {
                        mbg_ptr->apply_transition_to_vec(eff_t, v, leaf_st, ws.spec_tmp, out, 0.0);
                    }
                };
                return LikelihoodEngine::compute_pattern_log_likelihood_spectral(
                    tree, pattern, leaf_to_taxon, m1.pi, apply_br,
                    ws.node_L, ws.node_scale, ws.exact_st, ws.spec_msg
                );
            }

            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id) {
                    const Scalar eff_t = a_safe * node.branch_length;
                    const bool is_test = (static_cast<size_t>(node.id) < is_test_branch.size()) ? is_test_branch[node.id] : true;
                    if (is_test) {
                        m1.transition_matrix_into(eff_t, ws.P_mix[node.id]);
                        ws.P_mix[node.id] *= p1;
                        mp.add_weighted_transition(p_plus_wt, eff_t, ws.P_mix[node.id], ws.scratch_P);
                    } else {
                        mbg_ptr->transition_matrix_into(eff_t, ws.P_mix[node.id]);
                    }
                }
            }

            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                const auto& wb = tree.bridges[k];
                int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
                bool is_test = (bid >= 0 && static_cast<size_t>(bid) < is_test_branch.size()) ? is_test_branch[bid] : true;
                for (int r = 0; r < 3; ++r) {
                    if (wb.weights[r] > 0.0 || r == 0) {
                        const Scalar eff_t = a_safe * wb.branch_lengths[r];
                        if (is_test) {
                            m1.transition_matrix_into(eff_t, ws.P_bridges_mix[k][r]);
                            ws.P_bridges_mix[k][r] *= p1;
                            mp.add_weighted_transition(p_plus_wt, eff_t, ws.P_bridges_mix[k][r], ws.scratch_P);
                        } else {
                            mbg_ptr->transition_matrix_into(eff_t, ws.P_bridges_mix[k][r]);
                        }
                    } else {
                        ws.P_bridges_mix[k][r] = Matrix::Identity(S, S);
                    }
                }
            }

            return FELAnalyzer::compute_pattern_log_likelihood(
                tree, pattern, leaf_to_taxon, m1, ws.P_mix, ws.node_L, ws.node_scale, &ws.P_bridges_mix
            );
        };

        // Construct grid starting points matching HyPhy 2.5 MEME.bf
        Scalar alpha_fel = std::clamp(fel_res.alpha, 1e-4, 10000.0);
        Scalar beta_fel = std::clamp(fel_res.beta, 1e-4, 100000.0);
        Scalar beta_bg_0 = (has_bg && fel_res.beta_nuisance > 0.0)
            ? std::clamp(fel_res.beta_nuisance, 1e-4, 100000.0)
            : beta_fel;
        std::vector<std::array<Scalar, 4>> start_grid;

        Scalar w1_0 = std::clamp(beta_fel / std::max(alpha_fel, 1e-4), 0.0, 1.0);

        // Seed with exact nested 1-class FEL MLE first so log_l_meme >= fel.log_l_alt
        const Scalar fel_nested_p1 = (beta_fel > alpha_fel) ? Scalar(1e-6) : Scalar(1.0 - 1e-6);
        start_grid.push_back({alpha_fel, w1_0, fel_nested_p1, beta_fel});

        if (alpha_fel >= beta_fel) {
            // Conserved Site Regime: targeted grid points + episodic beta_plus > alpha probes (F-040)
            start_grid.push_back({alpha_fel, w1_0, 0.75, beta_fel});
            start_grid.push_back({alpha_fel, 0.0, 0.75, beta_fel});
            start_grid.push_back({alpha_fel, 0.0, 0.95, alpha_fel * 0.5});
            start_grid.push_back({alpha_fel, 0.25, 0.85, alpha_fel * 0.9});
            Scalar bp1 = std::max(alpha_fel * 1.5, beta_fel * 2.0);
            Scalar bp2 = std::max(alpha_fel * 2.5, beta_fel * 4.0);
            Scalar bp3 = std::max(alpha_fel * 4.0, beta_fel * 8.0);
            for (Scalar p_plus_probe : {0.05, 0.10, 0.20}) {
                Scalar p1_probe = 1.0 - p_plus_probe;
                start_grid.push_back({alpha_fel, w1_0, p1_probe, bp1});
                start_grid.push_back({alpha_fel, w1_0, p1_probe, bp2});
                start_grid.push_back({alpha_fel, w1_0, p1_probe, bp3});
            }
        } else {
            // Positive Selection Regime: structured grid points matching HyPhy
            start_grid.push_back({alpha_fel, w1_0, 0.75, beta_fel});
            start_grid.push_back({alpha_fel, 0.0, 0.75, beta_fel});
            start_grid.push_back({alpha_fel, 0.25, 0.50, beta_fel * 2.0});
            start_grid.push_back({alpha_fel, 0.25, 0.75, beta_fel * 5.0});
            start_grid.push_back({alpha_fel, 0.10, 0.90, beta_fel * 15.0});
            start_grid.push_back({alpha_fel, 0.00, 0.95, beta_fel * 30.0});
            start_grid.push_back({alpha_fel, 1.00, 0.01, std::max(beta_fel, alpha_fel * 1.5)});
        }

        Scalar omega1 = w1_0;
        if (has_bg) {
            // F-012: Optimize Alternative Model with free background rate beta_bg (5D Nelder-Mead: alpha, omega1, p1, beta_plus, beta_bg)
            auto obj_alt5 = [&](const std::array<Scalar, 5>& x) -> Scalar {
                return -eval_pattern_meme_lnl(x[0], x[1], x[2], x[3], x[4]);
            };
            std::vector<std::array<Scalar, 5>> start_grid5;
            start_grid5.reserve(start_grid.size());
            for (const auto& pt : start_grid) {
                start_grid5.push_back({pt[0], pt[1], pt[2], pt[3], beta_bg_0});
            }
            std::array<Scalar, 5> lb_alt5 = {1e-4, 0.0, 1e-6, 1e-4, 1e-4};
            std::array<Scalar, 5> ub_alt5 = {10000.0, 1.0, 1.0 - 1e-6, 100000.0, 100000.0};
            std::vector<std::array<Scalar, 5>> extra_alt5(start_grid5.begin() + 1, start_grid5.end());
            auto opt_alt5 = NelderMeadND<5>::minimize(obj_alt5, start_grid5[0], lb_alt5, ub_alt5, 1e-5, 800, extra_alt5);
            res.alpha = opt_alt5.x[0];
            omega1 = opt_alt5.x[1];
            res.p1 = opt_alt5.x[2];
            res.beta_plus = opt_alt5.x[3];
            res.beta_bg = opt_alt5.x[4];
            res.beta1 = res.alpha * omega1;
            res.p_plus = 1.0 - res.p1;
            res.log_l_meme = -opt_alt5.f;
        } else {
            // Optimize Alternative Model (4D Nelder-Mead: alpha, omega1, p1, beta_plus)
            auto obj_alt = [&](const std::array<Scalar, 4>& x) -> Scalar {
                return -eval_pattern_meme_lnl(x[0], x[1], x[2], x[3], 0.0);
            };
            std::array<Scalar, 4> lb_alt = {1e-4, 0.0, 1e-6, 1e-4};
            std::array<Scalar, 4> ub_alt = {10000.0, 1.0, 1.0 - 1e-6, 100000.0};
            std::vector<std::array<Scalar, 4>> extra_alt4(start_grid.begin() + 1, start_grid.end());
            auto opt_alt = NelderMeadND<4>::minimize(obj_alt, start_grid[0], lb_alt, ub_alt, 1e-5, 800, extra_alt4);
            res.alpha = opt_alt.x[0];
            omega1 = opt_alt.x[1];
            res.p1 = opt_alt.x[2];
            res.beta_plus = opt_alt.x[3];
            res.beta_bg = 0.0;
            res.beta1 = res.alpha * omega1;
            res.p_plus = 1.0 - res.p1;
            res.log_l_meme = -opt_alt.f;
        }

        // Guarantee nestedness: MEME alt log-L >= FEL alt log-L
        if (std::isfinite(res.log_l_fel) && res.log_l_meme < res.log_l_fel) {
            res.alpha = alpha_fel;
            omega1 = w1_0;
            res.p1 = fel_nested_p1;
            res.beta_plus = beta_fel;
            res.beta_bg = has_bg ? beta_bg_0 : 0.0;
            res.beta1 = res.alpha * omega1;
            res.p_plus = 1.0 - res.p1;
            res.log_l_meme = res.log_l_fel;
        }

        // Hypothesis Testing: Alternative vs. Null (beta_plus == alpha)
        if (res.beta_plus > res.alpha && res.p_plus > 1e-6) {
            Scalar log_l_null = -1e20;
            Scalar alpha_null = res.alpha;
            Scalar omega1_null = omega1;
            Scalar p1_null = res.p1;
            Scalar beta_bg_null = res.beta_bg;

            if (has_bg) {
                auto obj_null4 = [&](const std::array<Scalar, 4>& x) -> Scalar {
                    return -eval_pattern_meme_lnl(x[0], x[1], x[2], x[0], x[3]); // beta_plus = alpha, free beta_bg
                };
                std::vector<std::array<Scalar, 4>> null_grid4;
                null_grid4.push_back({res.alpha, omega1, res.p1, res.beta_bg});
                null_grid4.push_back({std::clamp(fel_res.alpha_null, 1e-4, 50.0), 1.0, 0.5, beta_bg_0});
                null_grid4.push_back({std::clamp(fel_res.alpha_null, 1e-4, 50.0), omega1, res.p1, beta_bg_0});
                null_grid4.push_back({std::clamp(res.alpha, 1e-4, 50.0), 1.0, 0.5, res.beta_bg});
                for (Scalar a_cand : {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0}) {
                    null_grid4.push_back({a_cand, 0.5, 0.5, res.beta_bg});
                    null_grid4.push_back({a_cand, 0.0, 0.9, res.beta_bg});
                }
                std::array<Scalar, 4> lb_null4 = {1e-4, 0.0, 1e-6, 1e-4};
                std::array<Scalar, 4> ub_null4 = {10000.0, 1.0, 1.0 - 1e-6, 100000.0};
                std::vector<std::array<Scalar, 4>> extra_null4(null_grid4.begin() + 1, null_grid4.end());
                auto opt_null4 = NelderMeadND<4>::minimize(obj_null4, null_grid4[0], lb_null4, ub_null4, 1e-5, 800, extra_null4);
                log_l_null = -opt_null4.f;
                alpha_null = opt_null4.x[0];
                omega1_null = opt_null4.x[1];
                p1_null = opt_null4.x[2];
                beta_bg_null = opt_null4.x[3];

                if (log_l_null > res.log_l_meme && std::isfinite(log_l_null)) {
                    auto obj_alt5 = [&](const std::array<Scalar, 5>& x) -> Scalar {
                        return -eval_pattern_meme_lnl(x[0], x[1], x[2], x[3], x[4]);
                    };
                    std::vector<std::array<Scalar, 5>> warm_alt_grid5 = {
                        {alpha_null, omega1_null, 0.99, alpha_null, beta_bg_null}
                    };
                    std::array<Scalar, 5> lb_alt5 = {1e-4, 0.0, 1e-6, 1e-4, 1e-4};
                    std::array<Scalar, 5> ub_alt5 = {10000.0, 1.0, 1.0 - 1e-6, 100000.0, 100000.0};
                    auto opt_alt2 = NelderMeadND<5>::minimize(
                        obj_alt5, {alpha_null, omega1_null, p1_null, alpha_null, beta_bg_null},
                        lb_alt5, ub_alt5, 1e-5, 800, warm_alt_grid5
                    );
                    if (-opt_alt2.f > res.log_l_meme) {
                        res.alpha = opt_alt2.x[0];
                        omega1 = opt_alt2.x[1];
                        res.p1 = opt_alt2.x[2];
                        res.beta_plus = opt_alt2.x[3];
                        res.beta_bg = opt_alt2.x[4];
                        res.beta1 = res.alpha * omega1;
                        res.p_plus = 1.0 - res.p1;
                        res.log_l_meme = -opt_alt2.f;
                    }
                }
            } else {
                auto obj_null = [&](const std::array<Scalar, 3>& x) -> Scalar {
                    return -eval_pattern_meme_lnl(x[0], x[1], x[2], x[0], 0.0); // beta_plus = alpha
                };
                std::vector<std::array<Scalar, 3>> null_grid;
                null_grid.push_back({res.alpha, omega1, res.p1});
                null_grid.push_back({std::clamp(fel_res.alpha_null, 1e-4, 50.0), 1.0, 0.5});
                null_grid.push_back({std::clamp(fel_res.alpha_null, 1e-4, 50.0), omega1, res.p1});
                null_grid.push_back({std::clamp(res.alpha, 1e-4, 50.0), 1.0, 0.5});
                for (Scalar a_cand : {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0}) {
                    null_grid.push_back({a_cand, 0.5, 0.5});
                    null_grid.push_back({a_cand, 0.0, 0.9});
                }

                std::array<Scalar, 3> lb_null = {1e-4, 0.0, 1e-6};
                std::array<Scalar, 3> ub_null = {10000.0, 1.0, 1.0 - 1e-6};
                std::vector<std::array<Scalar, 3>> extra_null(null_grid.begin() + 1, null_grid.end());
                auto opt_null = NelderMeadND<3>::minimize(obj_null, null_grid[0], lb_null, ub_null, 1e-5, 800, extra_null);

                log_l_null = -opt_null.f;
                alpha_null = opt_null.x[0];
                omega1_null = opt_null.x[1];
                p1_null = opt_null.x[2];
                if (log_l_null > res.log_l_meme && std::isfinite(log_l_null)) {
                    // Warm-start alternative model directly from the null MLE (F-074, F-094)
                    auto obj_alt = [&](const std::array<Scalar, 4>& x) -> Scalar {
                        return -eval_pattern_meme_lnl(x[0], x[1], x[2], x[3], 0.0);
                    };
                    std::array<Scalar, 4> lb_alt = {1e-4, 0.0, 1e-6, 1e-4};
                    std::array<Scalar, 4> ub_alt = {10000.0, 1.0, 1.0 - 1e-6, 100000.0};
                    std::vector<std::array<Scalar, 4>> warm_alt_grid = {
                        {alpha_null, omega1_null, 0.99, alpha_null}
                    };
                    auto opt_alt2 = NelderMeadND<4>::minimize(
                        obj_alt, {alpha_null, omega1_null, p1_null, alpha_null},
                        lb_alt, ub_alt, 1e-5, 800, warm_alt_grid
                    );
                    if (-opt_alt2.f > res.log_l_meme) {
                        res.alpha = opt_alt2.x[0];
                        omega1 = opt_alt2.x[1];
                        res.p1 = opt_alt2.x[2];
                        res.beta_plus = opt_alt2.x[3];
                        res.beta1 = res.alpha * omega1;
                        res.p_plus = 1.0 - res.p1;
                        res.log_l_meme = -opt_alt2.f;
                    }
                }
            }

            if (log_l_null <= -1e10 || res.log_l_meme <= -1e10 || !std::isfinite(log_l_null) || !std::isfinite(res.log_l_meme)) {
                res.lrt = 0.0;
                res.p_value = 1.0;
                res.branches_under_selection = 0;
            } else if (log_l_null > res.log_l_meme) {
                Scalar beta1_null = alpha_null * omega1_null;
                res.alpha = alpha_null;
                res.beta1 = beta1_null;
                res.p1 = p1_null;
                res.beta_plus = alpha_null;
                res.beta_bg = beta_bg_null;
                res.p_plus = 1.0 - p1_null;
                res.log_l_meme = log_l_null;
                res.lrt = 0.0;
                res.p_value = 2.0 / 3.0;
                res.branches_under_selection = 0;
            } else if (std::abs(res.log_l_meme - log_l_null) <= 1e-12 || res.beta_plus <= res.alpha) {
                res.lrt = 0.0;
                res.p_value = 2.0 / 3.0;
                res.branches_under_selection = 0;
            } else {
                Scalar lrt = 2.0 * (res.log_l_meme - log_l_null);
                res.lrt = lrt;

                // Asymptotic mixture p-value: 2/3 * [0.45 * erfc(sqrt(LRT/2)) + 0.55 * exp(-LRT/2)]
                res.p_value = (2.0 / 3.0) * (0.45 * std::erfc(std::sqrt(lrt / 2.0)) + 0.55 * std::exp(-lrt / 2.0));
            }

            // Compute branch Empirical Bayes Factors (EBF) in O(B S^2) via a single Inside-Outside pass
            const Scalar a_res = std::max<Scalar>(res.alpha, 1e-12);
            const Scalar w1_res = res.beta1 / a_res;
            const Scalar wp_res = res.beta_plus / a_res;
            const MG94Matrix& m1 = get_mg_for_omega(w1_res);
            const MG94Matrix& mp = get_mg_for_omega(wp_res);
            const MG94Matrix* mbg_ptr = nullptr;
            if (has_bg) {
                const Scalar wbg_res = ((res.beta_bg > 0.0) ? res.beta_bg : res.beta1) / a_res;
                mbg_ptr = &get_mg_for_omega(wbg_res);
            }

            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id) {
                    const Scalar eff_t = a_res * node.branch_length;
                    bool is_test = (static_cast<size_t>(node.id) < is_test_branch.size()) ? is_test_branch[node.id] : true;
                    if (is_test) {
                        m1.transition_matrix_into(eff_t, ws.P1[node.id]);
                        mp.transition_matrix_into(eff_t, ws.P_plus[node.id]);
                        ws.P_mix[node.id].resize(S, S);
                        ws.P_mix[node.id].noalias() = res.p1 * ws.P1[node.id] + res.p_plus * ws.P_plus[node.id];
                    } else {
                        mbg_ptr->transition_matrix_into(eff_t, ws.P_mix[node.id]);
                    }
                } else {
                    ws.P_mix[node.id].setIdentity(S, S);
                }
            }

            const std::vector<std::array<Matrix, 3>>* p_bridges_mix_ptr = nullptr;
            const std::vector<std::array<Matrix, 3>>* p_bridges_temp_ptr = nullptr;
            if (!tree.bridges.empty()) {
                for (size_t k = 0; k < tree.bridges.size(); ++k) {
                    const auto& wb = tree.bridges[k];
                    int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
                    bool is_test = (bid >= 0 && static_cast<size_t>(bid) < is_test_branch.size()) ? is_test_branch[bid] : true;
                    for (int r = 0; r < 3; ++r) {
                        if (wb.weights[r] > 0.0 || r == 0) {
                            Scalar eff_t = a_res * wb.branch_lengths[r];
                            m1.transition_matrix_into(eff_t, ws.P_bridges_1[k][r]);
                            mp.transition_matrix_into(eff_t, ws.P_bridges_plus[k][r]);
                            if (is_test) {
                                ws.P_bridges_mix[k][r].resize(S, S);
                                ws.P_bridges_mix[k][r].noalias() = res.p1 * ws.P_bridges_1[k][r] + res.p_plus * ws.P_bridges_plus[k][r];
                            } else {
                                mbg_ptr->transition_matrix_into(eff_t, ws.P_bridges_mix[k][r]);
                            }
                        } else {
                            ws.P_bridges_1[k][r] = Matrix::Identity(S, S);
                            ws.P_bridges_plus[k][r] = Matrix::Identity(S, S);
                            ws.P_bridges_mix[k][r] = Matrix::Identity(S, S);
                        }
                    }
                }
                p_bridges_mix_ptr = &ws.P_bridges_mix;
            }

            LikelihoodEngine::compute_inside_outside_in_place(
                tree, pattern, leaf_to_taxon, ws.P_mix, m1.pi, S, ws.io_ws, p_bridges_mix_ptr
            );
            const bool have_io = (ws.io_ws.likelihood > 0.0 && std::isfinite(ws.io_ws.log_likelihood));
            const double root_scale = ws.io_ws.node_log_scale[tree.root_id];
            bool init_fallback_temp = false;

            int branches_under_sel = 0;
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id) {
                    bool is_test = (static_cast<size_t>(node.id) < is_test_branch.size()) ? is_test_branch[node.id] : true;
                    if (!is_test) {
                        res.branch_ebf[node.id] = 1.0;
                        continue;
                    }
                    int bridge_k = -1;
                    for (size_t k = 0; k < tree.bridges.size(); ++k) {
                        const auto& wb = tree.bridges[k];
                        if (wb.bridge_node_id == node.id && wb.bridge_node_id != wb.hub_node_id) {
                            bridge_k = static_cast<int>(k);
                            break;
                        }
                    }
                    Scalar log_L1 = -1e20;
                    Scalar log_L_plus = -1e20;
                    if (have_io && bridge_k < 0 && node.parent_id != INVALID_INDEX) {
                        Scalar L1 = 0.0;
                        Scalar L_plus = 0.0;
                        const size_t nid = static_cast<size_t>(node.id);
                        int8_t exact_leaf_st = -1;
                        if (node.is_leaf) {
                            const size_t t_idx = leaf_to_taxon[nid];
                            if (t_idx < pattern.states.size() && pattern.states[t_idx] >= 0 && pattern.states[t_idx] < S) {
                                exact_leaf_st = pattern.states[t_idx];
                            }
                        }
                        if (exact_leaf_st >= 0) {
                            L1 = ws.io_ws.V[nid].dot(ws.P1[nid].col(exact_leaf_st));
                            L_plus = ws.io_ws.V[nid].dot(ws.P_plus[nid].col(exact_leaf_st));
                        } else {
                            ws.ebf_tmp.noalias() = ws.P1[nid] * ws.io_ws.D[nid];
                            L1 = ws.io_ws.V[nid].dot(ws.ebf_tmp);
                            ws.ebf_tmp.noalias() = ws.P_plus[nid] * ws.io_ws.D[nid];
                            L_plus = ws.io_ws.V[nid].dot(ws.ebf_tmp);
                        }
                        log_L1 = (L1 > 0.0) ? (std::log(L1) + root_scale) : -1e20;
                        log_L_plus = (L_plus > 0.0) ? (std::log(L_plus) + root_scale) : -1e20;
                    } else if (bridge_k >= 0 || node.parent_id != INVALID_INDEX) {
                        if (!init_fallback_temp) {
                            ws.P_temp = ws.P_mix;
                            if (!tree.bridges.empty()) {
                                ws.P_bridges_temp = ws.P_bridges_mix;
                                p_bridges_temp_ptr = &ws.P_bridges_temp;
                            }
                            init_fallback_temp = true;
                        }
                        if (bridge_k >= 0) {
                            ws.P_bridges_temp[static_cast<size_t>(bridge_k)] = ws.P_bridges_1[static_cast<size_t>(bridge_k)];
                            log_L1 = FELAnalyzer::compute_pattern_log_likelihood(tree, pattern, leaf_to_taxon, m1, ws.P_temp, ws.node_L, ws.node_scale, p_bridges_temp_ptr);
                            ws.P_bridges_temp[static_cast<size_t>(bridge_k)] = ws.P_bridges_plus[static_cast<size_t>(bridge_k)];
                            log_L_plus = FELAnalyzer::compute_pattern_log_likelihood(tree, pattern, leaf_to_taxon, m1, ws.P_temp, ws.node_L, ws.node_scale, p_bridges_temp_ptr);
                            ws.P_bridges_temp[static_cast<size_t>(bridge_k)] = ws.P_bridges_mix[static_cast<size_t>(bridge_k)];
                        } else {
                            ws.P_temp[node.id] = ws.P1[node.id];
                            log_L1 = FELAnalyzer::compute_pattern_log_likelihood(tree, pattern, leaf_to_taxon, m1, ws.P_temp, ws.node_L, ws.node_scale, p_bridges_temp_ptr);
                            ws.P_temp[node.id] = ws.P_plus[node.id];
                            log_L_plus = FELAnalyzer::compute_pattern_log_likelihood(tree, pattern, leaf_to_taxon, m1, ws.P_temp, ws.node_L, ws.node_scale, p_bridges_temp_ptr);
                            ws.P_temp[node.id] = ws.P_mix[node.id];
                        }
                    } else {
                        continue;
                    }

                    Scalar ebf = 1.0;
                    if (log_L1 > -1e10 && log_L_plus > -1e10) {
                        ebf = std::exp(std::clamp(log_L_plus - log_L1, -50.0, 50.0));
                    } else if (log_L1 <= -1e10 && log_L_plus > -1e10) {
                        ebf = 1e6;
                    } else {
                        ebf = 0.0;
                    }
                    res.branch_ebf[node.id] = ebf;
                    if (ebf >= 100.0) {
                        branches_under_sel++;
                    }
                }
            }
            res.branches_under_selection = branches_under_sel;
        } else {
            res.lrt = 0.0;
            res.p_value = 2.0 / 3.0;
            res.branches_under_selection = 0;
        }

        // Compute MEME vs FEL LRT p-value (df = 2)
        Scalar delta_fel = 2.0 * (res.log_l_meme - res.log_l_fel);
        if (delta_fel > 0.0) {
            res.p_value_meme_vs_fel = std::exp(-delta_fel / 2.0);
        } else {
            res.p_value_meme_vs_fel = 1.0;
        }

        const Scalar mg1_scale = res.alpha * scale_syn + res.beta1 * scale_nonsyn;
        const Scalar mgp_scale = res.alpha * scale_syn + res.beta_plus * scale_nonsyn;
        const Scalar b_bg_eff = (res.beta_bg > 0.0) ? res.beta_bg : res.beta1;
        const Scalar mgbg_scale = res.alpha * scale_syn + b_bg_eff * scale_nonsyn;
        Scalar test_rate = (res.p1 * mg1_scale + res.p_plus * mgp_scale) / 3.0;
        Scalar bg_rate = has_bg ? (mgbg_scale / 3.0) : test_rate;
        Scalar site_tbl = 0.0;
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                bool is_test = (static_cast<size_t>(node.id) < is_test_branch.size()) ? is_test_branch[node.id] : true;
                site_tbl += node.branch_length * (is_test ? test_rate : bg_rate);
            }
        }
        res.total_branch_length = site_tbl;

        // Ancestral state reconstruction and substitution history
        res.subs = fel_analyzer.reconstruct_ancestral_pattern(p_idx, leaf_to_taxon);
        FELAnalyzer::format_substitution_strings(res.subs, false);

        return res;
    }

    std::vector<MEMESiteResult> run(bool show_progress = false, bool force_progress = false) {
        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);

        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        const int S = gcode.num_sense_codons;
        const size_t num_nodes = tree.num_nodes();
        const size_t num_bridges = tree.bridges.size();
        size_t num_patterns = aln.patterns.size();
        std::vector<MEMESiteResult> pattern_results(num_patterns);

        SiteVisualizer viz(aln.num_codons, num_patterns, SiteVisualizerConfig{
            .method_name = "MEME",
            .p_value_threshold = p_value_threshold,
            .pos_label = "episodic",
            .neg_label = "purifying",
            .sig_label = "significant",
            .quiet = !show_progress,
            .force_tty = force_progress,
            .enable_chart = true
        });

        int n_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
        (void)n_threads;

        #pragma omp parallel num_threads(n_threads)
        {
            MEMEThreadWorkspace ws;
            ws.init(num_nodes, num_bridges, S);

            #pragma omp for schedule(dynamic, 1)
            for (size_t p = 0; p < num_patterns; ++p) {
                pattern_results[p] = analyze_pattern(p, leaf_to_taxon, ws);

                const auto& r = pattern_results[p];
                SiteSelectionType type = SiteSelectionType::Neutral;
                Scalar metric = 0.0;
                std::string detail;
                if (r.p_value <= p_value_threshold && r.beta_plus > r.alpha) {
                    type = SiteSelectionType::Positive;
                    metric = r.beta_plus / std::max(r.alpha, 1e-4);
                    detail = "▲ β+ = " + SiteVisualizer::format_scalar(r.beta_plus, 2) + " (p+ = " + SiteVisualizer::format_scalar(r.p_plus, 2) + "), p = " + SiteVisualizer::format_pvalue(r.p_value);
                }
                viz.record_pattern(p, aln.patterns[p].sites, type, r.p_value, metric, detail);
            }
        }

        viz.finish();

        site_results.resize(aln.num_codons);
        for (size_t s = 0; s < aln.num_codons; ++s) {
            size_t p_idx = aln.site_to_pattern[s];
            site_results[s] = pattern_results[p_idx];
            site_results[s].site_index = s;
            if (weight_homology && s < aln.site_homology_posteriors.size()) {
                const Scalar ws = LikelihoodEngine::effective_site_weight(aln, s, true);
                if (ws < 1.0) {
                    site_results[s].lrt *= ws;
                    const Scalar zero_lrt_p = (site_results[s].alpha == 0.0 && site_results[s].beta1 == 0.0 && site_results[s].beta_plus == 0.0)
                        ? Scalar(1.0)
                        : Scalar(2.0 / 3.0);
                    site_results[s].p_value = (site_results[s].lrt > 0.0 && site_results[s].beta_plus > site_results[s].alpha)
                        ? ((2.0 / 3.0) * (0.45 * std::erfc(std::sqrt(site_results[s].lrt / 2.0)) +
                                          0.55 * std::exp(-site_results[s].lrt / 2.0)))
                        : zero_lrt_p;
                }
            }
        }

        return site_results;
    }

nlohmann::json to_legacy_json() const;

nlohmann::json to_modern_json(const Provenance& prov = {}) const;
    nlohmann::json to_json(JSONFormat format = JSONFormat::ModernV3, const Provenance& prov = {}) const {
        if (format == JSONFormat::Legacy) {
            return to_legacy_json();
        }
        return to_modern_json(prov);
    }

    void save_json(const std::string& filepath, JSONFormat format = JSONFormat::ModernV3, const Provenance& prov = {}) const {
        std::ofstream out(filepath);
        if (!out.is_open()) {
            throw std::runtime_error("Failed to open output file: " + filepath);
        }
        out << to_json(format, prov).dump(2);
        core::close_or_throw(out, filepath);
    }
};

} // namespace hyphy::analyses
