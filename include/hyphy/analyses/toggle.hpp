#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/analyses/fel.hpp"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

struct ToggleSettings {
    Scalar p_value_threshold = 0.05;
    Scalar fdr_threshold = 0.10;
    size_t max_alleles = 2;              // K_max in {2, 3}
    bool srv = true;                     // Allow site-level synonymous rate variation (alpha_i)
    bool multihit_in = false;            // Allow reversible 2-nt/3-nt jumps inside S_i
    bool full_model = true;              // Stage 1 global MG94xREV full fit vs omega+scale
    Scalar min_depth_frac = 0.20;        // Minimum frac_tree_depth_shared (unless >= 2 deep clades polymorphic) for LTBS
    size_t min_parsimony_in = 3;         // Minimum Fitch switches within S_i for LTBS
    std::string test_branches = "All";   // Branch partition ("All", "Internal", "Leaves", regex, tag)
    std::string test_branch_regex = "";
    std::vector<std::string> test_branch_names = {};
};

struct ToggleSiteResult {
    size_t site_index = 0;
    bool invariable = false;
    size_t n_aa = 0;
    std::string active_set;
    uint32_t active_mask = 0;
    bool is_1step_connected = true;
    bool is_codon_1step_connected = true;

    // Option C1 marginalized mixture MLEs under M_toggle
    Scalar alpha = 0.0;
    Scalar beta_in = 0.0;
    Scalar beta_out = 0.0;
    Scalar omega_in = 0.0;
    Scalar omega_out = 0.0;

    // Standard single-beta MG94 (FEL) parameters
    Scalar alpha_mg94 = 0.0;
    Scalar beta_mg94 = 0.0;
    Scalar alpha_null_mg94 = 0.0;
    Scalar fel_lrt = 0.0;
    Scalar fel_p_value = 1.0;

    // Unified Option C1 marginalized mixture log-likelihoods (L_mix(a, b, b) == L_MG94(a, b))
    Scalar log_l_mg94 = 0.0;
    Scalar log_l_null_neut = 0.0;
    Scalar log_l_toggle = 0.0;

    Scalar lrt_super = 0.0;
    Scalar p_super = 1.0;
    Scalar lrt_closed = 0.0;
    Scalar p_closed = 1.0;
    Scalar p_joint = 1.0;
    Scalar bh_q_value = 1.0;
    Scalar posterior_active_set = 0.0;

    // Deterministic ILS / phylogenetic span diagnostics
    size_t parsimony_in = 0;
    Scalar mrca_depth_shared = 0.0;
    Scalar frac_tree_depth_shared = 0.0;
    size_t n_deep_clades_polymorphic = 0;
    Scalar total_branch_length = 0.0;

    std::string classification = "invariable";
};

class ToggleAnalyzer {
public:
    static constexpr const char* CANONICAL_AA = "ACDEFGHIKLMNPQRSTVWY";

    Tree tree;
    Alignment aln;
    MG94Parameters base_params;
    ToggleSettings settings;

    Scalar conversion_factor = 1.0;
    Scalar bg_conversion_factor = 1.0;
    Scalar baseline_tree_length = 0.0;
    Scalar baseline_tested_tree_length = 0.0;
    Scalar baseline_bg_tree_length = 0.0;
    Scalar tree_height_subs = 0.0;
    Scalar global_log_l = 0.0;
    Scalar global_aicc = 0.0;
    size_t global_mg_params = 0;

    bool has_gtr_fit = false;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    GTRParameters gtr_rates;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;

    std::vector<bool> is_test_branch;
    std::vector<std::string> test_branch_names;
    std::vector<std::string> bg_branch_names;
    size_t num_tested = 0;
    size_t num_background = 0;
    Scalar background_omega = -1.0;

    MG94Matrix base_mg94_matrix;
    std::vector<uint32_t> candidate_masks; // All candidate subsets P_K in Option C1 mixture
    std::vector<Scalar> node_height;       // Height from tips (same scale as tree_height_subs)
    std::vector<Scalar> node_depth;        // Depth from root (same scale as tree_height_subs)
    std::vector<ToggleSiteResult> site_results;

    ToggleAnalyzer(
        Tree t,
        Alignment a,
        MG94Parameters params = MG94Parameters{},
        ToggleSettings s = ToggleSettings{},
        Scalar bg_om = -1.0
    ) : tree(std::move(t)), aln(std::move(a)), base_params(params), settings(std::move(s)), background_omega(bg_om) {
        if (settings.max_alleles < 2) settings.max_alleles = 2;
        if (settings.max_alleles > 3) settings.max_alleles = 3;
        prepare_branch_lengths();
        build_candidate_repertoires();
        compute_tree_heights();
    }

    static ToggleAnalyzer create_and_fit(
        Tree input_tree,
        Alignment aln,
        ToggleSettings settings = ToggleSettings{},
        std::function<void(const std::string&, double)> progress_cb = nullptr
    ) {
        if (progress_cb) progress_cb("Phase 1: Fitting Nucleotide GTR Model", 0.10);
        GTRFitter gtr_fitter(input_tree, aln);
        auto gtr_res = gtr_fitter.fit();

        if (progress_cb) progress_cb("Phase 2: Refining under Global MG94xREV Model", 0.30);
        MG94Parameters base_p;
        base_p.theta_AC = gtr_res.params.theta_AC;
        base_p.theta_AT = gtr_res.params.theta_AT;
        base_p.theta_CG = gtr_res.params.theta_CG;
        base_p.theta_CT = gtr_res.params.theta_CT;
        base_p.theta_GT = gtr_res.params.theta_GT;

        auto sel = gtr_res.tree.select_branches(
            settings.test_branches, settings.test_branch_regex, settings.test_branch_names, true
        );

        MG94Fitter mg_fitter(gtr_res.tree, aln);
        FitResult mg_res;
        Scalar bg_om = -1.0;
        if (settings.full_model) {
            const std::vector<bool>* p_sel =
                (sel.num_selected > 0 && sel.num_unselected > 0) ? &sel.is_selected : nullptr;
            mg_res = mg_fitter.fit_full_model(1.0, base_p, progress_cb, 250, 1e-5, p_sel, p_sel ? &bg_om : nullptr);
            base_p = mg_res.params;
        } else {
            mg_res = mg_fitter.fit_omega_and_scale(1.0, base_p);
            base_p.alpha = 1.0;
            base_p.beta = mg_res.x_opt(0);
            bg_om = base_p.beta;
        }

        ToggleAnalyzer analyzer(mg_res.tree, std::move(aln), base_p, settings, bg_om);
        analyzer.global_log_l = mg_res.log_likelihood;
        size_t K_mg = 5 + ((sel.num_selected > 0 && sel.num_unselected > 0) ? 2 : 1) +
                      (mg_res.tree.num_nodes() > 0 ? mg_res.tree.num_nodes() - 1 : 0);
        analyzer.global_mg_params = K_mg;
        analyzer.global_aicc = stats::compute_aicc(mg_res.log_likelihood, K_mg, analyzer.aln.num_codons);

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

    static bool is_mask_1step_aa_connected(uint32_t mask, const std::array<uint32_t, 20>& adj) {
        if (mask == 0) return true;
        int n_bits = 0;
        int start = -1;
        for (int a = 0; a < 20; ++a) {
            if ((mask >> static_cast<uint32_t>(a)) & 1u) {
                if (start < 0) start = a;
                n_bits++;
            }
        }
        if (n_bits <= 1) return true;
        uint32_t visited = (1u << static_cast<uint32_t>(start));
        uint32_t frontier = visited;
        while (frontier != 0) {
            uint32_t next = 0;
            for (int a = 0; a < 20; ++a) {
                if ((frontier >> static_cast<uint32_t>(a)) & 1u) {
                    next |= (adj[a] & mask);
                }
            }
            next &= ~visited;
            visited |= next;
            frontier = next;
        }
        return visited == mask;
    }

    static std::array<uint32_t, 20> build_aa_1step_adjacency(const GeneticCode& gcode) {
        std::array<uint32_t, 20> adj{};
        adj.fill(0);
        const int S = gcode.num_sense_codons;
        for (int i = 0; i < S; ++i) {
            int ai = (i < static_cast<int>(gcode.sense_codon_aa.size()))
                         ? canonical_aa_bit_index(gcode.sense_codon_aa[i])
                         : -1;
            if (ai < 0) continue;
            for (int j = i + 1; j < S; ++j) {
                if (gcode.diff_matrix[i][j].num_diffs != 1 || gcode.diff_matrix[i][j].synonymous) continue;
                int aj = (j < static_cast<int>(gcode.sense_codon_aa.size()))
                             ? canonical_aa_bit_index(gcode.sense_codon_aa[j])
                             : -1;
                if (aj >= 0 && ai != aj) {
                    adj[ai] |= (1u << static_cast<uint32_t>(aj));
                    adj[aj] |= (1u << static_cast<uint32_t>(ai));
                }
            }
        }
        return adj;
    }

    static std::string mask_to_aa_string(uint32_t mask) {
        std::string s;
        for (int a = 0; a < 20; ++a) {
            if ((mask >> static_cast<uint32_t>(a)) & 1u) s.push_back(CANONICAL_AA[a]);
        }
        return s;
    }

    struct MaskPhyloStats {
        bool is_1step_connected = true;
        bool is_codon_1step_connected = true;
        size_t parsimony_in = 0;
        Scalar mrca_depth_shared = 0.0;
        Scalar frac_tree_depth_shared = 0.0;
        size_t n_deep_clades_polymorphic = 0;
    };

    struct SiteSummaryStats {
        bool invariable = true;
        size_t n_aa = 0;
        uint32_t active_mask = 0;
        uint64_t obs_codon_mask = 0;
        std::string active_set;
        bool is_1step_connected = true;
        bool is_codon_1step_connected = true;
        size_t parsimony_in = 0;
        Scalar mrca_depth_shared = 0.0;
        Scalar frac_tree_depth_shared = 0.0;
        size_t n_deep_clades_polymorphic = 0;
    };

    MaskPhyloStats compute_mask_phylo_stats(
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        uint32_t active_mask,
        const std::array<uint32_t, 20>& aa_adj,
        uint64_t obs_codon_mask
    ) const {
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        const int S = gcode.num_sense_codons;

        MaskPhyloStats mstats;
        mstats.is_1step_connected = is_mask_1step_aa_connected(active_mask, aa_adj);

        // Codon-level 1-step connectivity restricted to observed codons whose AA lies in active_mask
        std::vector<int> active_codons;
        for (int s = 0; s < S; ++s) {
            if (!((obs_codon_mask >> static_cast<uint64_t>(s)) & 1ULL)) continue;
            int ai = canonical_aa_bit_index(gcode.sense_codon_aa[s]);
            if (ai >= 0 && ((active_mask >> static_cast<uint32_t>(ai)) & 1u)) {
                active_codons.push_back(s);
            }
        }
        if (active_codons.size() <= 1) {
            mstats.is_codon_1step_connected = mstats.is_1step_connected;
        } else {
            uint32_t reached_aa = 0;
            std::vector<bool> vis_c(active_codons.size(), false);
            std::vector<size_t> q_idx;
            vis_c[0] = true;
            q_idx.push_back(0);
            for (size_t head = 0; head < q_idx.size(); ++head) {
                int c_u = active_codons[q_idx[head]];
                int a_u = canonical_aa_bit_index(gcode.sense_codon_aa[c_u]);
                if (a_u >= 0) reached_aa |= (1u << static_cast<uint32_t>(a_u));
                for (size_t nb = 0; nb < active_codons.size(); ++nb) {
                    if (vis_c[nb]) continue;
                    int c_v = active_codons[nb];
                    if (gcode.diff_matrix[c_u][c_v].num_diffs == 1) {
                        vis_c[nb] = true;
                        q_idx.push_back(nb);
                    }
                }
            }
            mstats.is_codon_1step_connected = (reached_aa == active_mask);
        }

        // Fitch parsimony switches strictly inside active_mask + shared MRCA phylogenetic depth
        const size_t N_nodes = tree.num_nodes();
        if (N_nodes == 0 || tree.root_id < 0) return mstats;

        std::vector<uint32_t> fitch(N_nodes, 0);
        std::vector<uint32_t> seen(N_nodes, 0);
        size_t switches = 0;
        Scalar deepest_mrca_h = 0.0;

        auto popcount32 = [](uint32_t x) -> size_t {
            size_t cnt = 0;
            while (x) {
                x &= (x - 1);
                cnt++;
            }
            return cnt;
        };

        for (int32_t nid : tree.post_order) {
            const auto& nd = tree.nodes[nid];
            if (nd.is_leaf) {
                size_t tid = (static_cast<size_t>(nid) < leaf_to_taxon.size()) ? leaf_to_taxon[nid] : aln.num_taxa;
                int8_t cod = (tid < pattern.states.size()) ? pattern.states[tid] : -1;
                int ai = -1;
                if (cod >= 0 && cod < S) {
                    ai = canonical_aa_bit_index(gcode.sense_codon_aa[cod]);
                } else if (tid < pattern.ambiguous_masks.size() && pattern.ambiguous_masks[tid] != 0) {
                    uint64_t mask = pattern.ambiguous_masks[tid] & ((S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1));
                    int common_aa = -2;
                    for (int s = 0; s < S; ++s) {
                        if (!(mask & (uint64_t(1) << s))) continue;
                        int a_s = canonical_aa_bit_index(gcode.sense_codon_aa[s]);
                        if (a_s < 0) { common_aa = -1; break; }
                        if (common_aa == -2) common_aa = a_s;
                        else if (common_aa != a_s) { common_aa = -1; break; }
                    }
                    if (common_aa >= 0) ai = common_aa;
                }
                if (ai >= 0 && ((active_mask >> static_cast<uint32_t>(ai)) & 1u)) {
                    uint32_t bit = (1u << static_cast<uint32_t>(ai));
                    fitch[nid] = bit;
                    seen[nid] = bit;
                }
            } else {
                uint32_t cur_f = 0;
                uint32_t u_seen = 0;
                size_t poly_children = 0;
                bool has_f = false;
                for (int32_t cid : nd.children) {
                    u_seen |= seen[cid];
                    if (popcount32(seen[cid]) >= 2) poly_children++;
                    if (fitch[cid] != 0) {
                        if (!has_f) {
                            cur_f = fitch[cid];
                            has_f = true;
                        } else {
                            uint32_t isect = cur_f & fitch[cid];
                            if (isect != 0) {
                                cur_f = isect;
                            } else {
                                cur_f |= fitch[cid];
                                switches++;
                            }
                        }
                    }
                }
                fitch[nid] = cur_f;
                seen[nid] = u_seen;
                if (poly_children >= 2) {
                    deepest_mrca_h = std::max(deepest_mrca_h, node_height[nid]);
                }
            }
        }

        size_t deep_clades = 0;
        if (tree_height_subs > 1e-12) {
            const Scalar cut_depth = 0.5 * tree_height_subs;
            std::vector<int32_t> stack = {tree.root_id};
            while (!stack.empty()) {
                int32_t nid = stack.back();
                stack.pop_back();
                const auto& nd = tree.nodes[nid];
                if (nd.is_leaf || node_depth[nid] >= cut_depth || nd.children.empty()) {
                    if (popcount32(seen[nid]) >= 2) deep_clades++;
                } else {
                    for (int32_t cid : nd.children) stack.push_back(cid);
                }
            }
        }

        mstats.parsimony_in = switches;
        mstats.mrca_depth_shared = deepest_mrca_h;
        mstats.frac_tree_depth_shared = (tree_height_subs > 1e-12)
                                            ? std::clamp<Scalar>(deepest_mrca_h / tree_height_subs, 0.0, 1.0)
                                            : 0.0;
        mstats.n_deep_clades_polymorphic = deep_clades;
        return mstats;
    }

    SiteSummaryStats compute_site_diagnostics(
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const std::array<uint32_t, 20>& aa_adj
    ) const {
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        const int S = gcode.num_sense_codons;

        SiteSummaryStats stats;
        std::array<size_t, 20> aa_counts{};
        aa_counts.fill(0);
        uint64_t obs_codon_mask = 0;
        uint32_t obs_aa_mask = 0;

        for (size_t t = 0; t < pattern.states.size(); ++t) {
            int8_t cod = pattern.states[t];
            if (cod >= 0 && cod < S) {
                obs_codon_mask |= (uint64_t(1) << static_cast<uint64_t>(cod));
                int ai = (cod < static_cast<int8_t>(gcode.sense_codon_aa.size()))
                             ? canonical_aa_bit_index(gcode.sense_codon_aa[cod])
                             : -1;
                if (ai >= 0) {
                    aa_counts[ai]++;
                    obs_aa_mask |= (1u << static_cast<uint32_t>(ai));
                }
            } else if (t < pattern.ambiguous_masks.size() && pattern.ambiguous_masks[t] != 0) {
                uint64_t mask = pattern.ambiguous_masks[t] & ((S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1));
                int common_aa = -2;
                for (int s = 0; s < S; ++s) {
                    if (!(mask & (uint64_t(1) << s))) continue;
                    int a_s = (s < static_cast<int>(gcode.sense_codon_aa.size()))
                                  ? canonical_aa_bit_index(gcode.sense_codon_aa[s])
                                  : -1;
                    if (a_s < 0) { common_aa = -1; break; }
                    if (common_aa == -2) common_aa = a_s;
                    else if (common_aa != a_s) { common_aa = -1; break; }
                }
                if (common_aa >= 0) {
                    aa_counts[common_aa]++;
                    obs_aa_mask |= (1u << static_cast<uint32_t>(common_aa));
                }
            }
        }
        stats.obs_codon_mask = obs_codon_mask;

        size_t distinct_aa = 0;
        for (int a = 0; a < 20; ++a) {
            if (aa_counts[a] > 0) distinct_aa++;
        }
        stats.n_aa = distinct_aa;
        if (distinct_aa <= 1) {
            stats.invariable = true;
            if (distinct_aa == 1) {
                stats.active_mask = obs_aa_mask;
                stats.active_set = mask_to_aa_string(obs_aa_mask);
            }
            return stats;
        }
        stats.invariable = false;

        // Top-K most frequent amino acids (ties broken deterministically by canonical A..Y alphabetical index)
        std::vector<int> ranked_aa;
        ranked_aa.reserve(distinct_aa);
        for (int a = 0; a < 20; ++a) {
            if (aa_counts[a] > 0) ranked_aa.push_back(a);
        }
        std::sort(ranked_aa.begin(), ranked_aa.end(), [&](int a, int b) {
            if (aa_counts[a] != aa_counts[b]) return aa_counts[a] > aa_counts[b];
            return a < b;
        });

        size_t k_target = std::min(distinct_aa, settings.max_alleles);
        uint32_t active_mask = 0;
        for (size_t k = 0; k < k_target; ++k) {
            active_mask |= (1u << static_cast<uint32_t>(ranked_aa[k]));
        }
        stats.active_mask = active_mask;
        stats.active_set = mask_to_aa_string(active_mask);

        MaskPhyloStats mstats = compute_mask_phylo_stats(pattern, leaf_to_taxon, active_mask, aa_adj, obs_codon_mask);
        stats.is_1step_connected = mstats.is_1step_connected;
        stats.is_codon_1step_connected = mstats.is_codon_1step_connected;
        stats.parsimony_in = mstats.parsimony_in;
        stats.mrca_depth_shared = mstats.mrca_depth_shared;
        stats.frac_tree_depth_shared = mstats.frac_tree_depth_shared;
        stats.n_deep_clades_polymorphic = mstats.n_deep_clades_polymorphic;
        return stats;
    }

    ToggleSiteResult analyze_site(
        size_t site_idx,
        const std::vector<size_t>& leaf_to_taxon,
        const std::array<uint32_t, 20>& aa_adj,
        const ToggleSiteResult* precomputed_mg94 = nullptr
    ) const {
        const size_t p_idx = aln.site_to_pattern[site_idx];
        const auto& pattern = aln.patterns[p_idx];
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        const int S = gcode.num_sense_codons;

        ToggleSiteResult res;
        res.site_index = site_idx;

        SiteSummaryStats diag = compute_site_diagnostics(pattern, leaf_to_taxon, aa_adj);
        res.invariable = diag.invariable;
        res.n_aa = diag.n_aa;
        res.active_set = diag.active_set;
        res.active_mask = diag.active_mask;
        res.is_1step_connected = diag.is_1step_connected;
        res.is_codon_1step_connected = diag.is_codon_1step_connected;
        res.parsimony_in = diag.parsimony_in;
        res.mrca_depth_shared = diag.mrca_depth_shared;
        res.frac_tree_depth_shared = diag.frac_tree_depth_shared;
        res.n_deep_clades_polymorphic = diag.n_deep_clades_polymorphic;

        if (diag.invariable) {
            res.classification = "invariable";
            return res;
        }

        // Thread-local workspaces for zero-allocation tree likelihood evaluation
        std::vector<Vector> thread_node_L(tree.num_nodes(), Vector::Zero(S));
        std::vector<double> thread_node_scale(tree.num_nodes(), 0.0);
        std::vector<int8_t> thread_exact_st(tree.num_nodes(), -1);
        Vector spec_tmp(S), spec_msg(S);
        std::vector<Matrix> P_branches(tree.bridges.empty() ? 0 : tree.num_nodes());
        std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.empty() ? 0 : tree.bridges.size());
        if (!tree.bridges.empty()) {
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id) P_branches[node.id].resize(S, S);
            }
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                for (int r = 0; r < 3; ++r) P_bridges[k][r].setIdentity(S, S);
            }
        }

        MG94Matrix mg_test, mg_bg_mat;

        auto fast_apply_mat = [](const MG94Matrix& m, Scalar bl, const Vector& v, int8_t leaf_st, Vector& tmp, Vector& out) {
            if (leaf_st >= 0 && leaf_st < m.V_pi.cols()) {
                tmp = m.V_pi.col(leaf_st);
            } else {
                tmp.noalias() = m.V_pi * v;
            }
            tmp.array() *= (m.eigenvalues * bl).array().exp();
            out.noalias() = m.U_pi * tmp;
            out = out.cwiseMax(0.0);
        };

        // Evaluate log L(D_i | alpha, beta_in, beta_out, mask, [beta_bg]) with spectral rate scaling
        auto eval_single_mask = [&](Scalar a, Scalar b_in, Scalar b_out, uint32_t mask, Scalar b_bg,
                                    const MG94Matrix* pre_mg_bg = nullptr) -> Scalar {
            const Scalar a_safe = std::clamp<Scalar>(a, 1e-6, 1500.0);
            const Scalar bin_safe = std::clamp<Scalar>(b_in, 1e-6, 1500.0);
            const Scalar bout_safe = std::clamp<Scalar>(b_out, 1e-6, 1500.0);

            MG94Parameters p_t = base_params;
            Scalar br_mult = 1.0;
            if (mask == 0 && num_background == 0) {
                // Identical parameterization to FELAnalyzer (alpha=1.0, beta=bout/a, branch*a) for machine-precision parity
                p_t.alpha = 1.0;
                p_t.beta = bout_safe / a_safe;
                p_t.beta_in = p_t.beta;
                p_t.active_aa_mask = 0;
                p_t.multihit_in_only = false;
                br_mult = a_safe;
            } else {
                const Scalar s_scale = std::max<Scalar>(1e-9, a_safe + bin_safe + bout_safe);
                p_t.alpha = a_safe / s_scale;
                p_t.beta = bout_safe / s_scale;
                p_t.beta_in = bin_safe / s_scale;
                p_t.active_aa_mask = mask;
                p_t.multihit_in_only = (mask != 0 && settings.multihit_in);
                br_mult = s_scale;
            }
            mg_test.update(p_t, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

            if (num_background == 0) {
                if (tree.bridges.empty()) {
                    auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                        fast_apply_mat(mg_test, br_mult * tree.nodes[cid].branch_length, v, leaf_st, spec_tmp, out);
                    };
                    return LikelihoodEngine::compute_pattern_log_likelihood_spectral(
                        tree, pattern, leaf_to_taxon, mg_test.pi, apply_br,
                        thread_node_L, thread_node_scale, thread_exact_st, spec_msg
                    );
                }
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id) {
                        mg_test.transition_matrix_into(br_mult * node.branch_length, P_branches[node.id]);
                    }
                }
                for (size_t k = 0; k < tree.bridges.size(); ++k) {
                    const auto& wb = tree.bridges[k];
                    for (int r = 0; r < 3; ++r) {
                        if (wb.weights[r] > 0.0 || r == 0) {
                            mg_test.transition_matrix_into(br_mult * wb.branch_lengths[r], P_bridges[k][r]);
                        }
                    }
                }
                return FELAnalyzer::compute_pattern_log_likelihood(
                    tree, pattern, leaf_to_taxon, mg_test, P_branches, thread_node_L, thread_node_scale, &P_bridges
                );
            }

            // Branch-partitioned path: tested branches use subspace toggle model; background uses standard MG94 (alpha, b_bg)
            const Scalar bbg_safe = std::clamp<Scalar>(b_bg, 1e-6, 1500.0);
            const Scalar s_bg = std::max<Scalar>(1e-9, a_safe + bbg_safe);
            const bool same_rate = (mask == 0 && std::abs(bout_safe - bbg_safe) < 1e-9);
            if (!same_rate && pre_mg_bg == nullptr) {
                MG94Parameters p_b = base_params;
                p_b.alpha = a_safe / s_bg;
                p_b.beta = bbg_safe / s_bg;
                p_b.active_aa_mask = 0;
                p_b.multihit_in_only = false;
                mg_bg_mat.update(p_b, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            }
            const MG94Matrix& active_mg_bg = (pre_mg_bg != nullptr) ? *pre_mg_bg : mg_bg_mat;
            if (tree.bridges.empty()) {
                auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                    if (same_rate || is_test_branch[cid]) {
                        fast_apply_mat(mg_test, br_mult * tree.nodes[cid].branch_length, v, leaf_st, spec_tmp, out);
                    } else {
                        fast_apply_mat(active_mg_bg, s_bg * tree.nodes[cid].branch_length, v, leaf_st, spec_tmp, out);
                    }
                };
                return LikelihoodEngine::compute_pattern_log_likelihood_spectral(
                    tree, pattern, leaf_to_taxon, mg_test.pi, apply_br,
                    thread_node_L, thread_node_scale, thread_exact_st, spec_msg
                );
            }
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id) {
                    if (same_rate || is_test_branch[node.id]) {
                        mg_test.transition_matrix_into(br_mult * node.branch_length, P_branches[node.id]);
                    } else {
                        active_mg_bg.transition_matrix_into(s_bg * node.branch_length, P_branches[node.id]);
                    }
                }
            }
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                const auto& wb = tree.bridges[k];
                int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
                bool use_test = (same_rate || bid < 0 || static_cast<size_t>(bid) >= is_test_branch.size() || is_test_branch[bid]);
                const MG94Matrix& mg_br = use_test ? mg_test : active_mg_bg;
                Scalar s_br = use_test ? br_mult : s_bg;
                for (int r = 0; r < 3; ++r) {
                    if (wb.weights[r] > 0.0 || r == 0) {
                        mg_br.transition_matrix_into(s_br * wb.branch_lengths[r], P_bridges[k][r]);
                    }
                }
            }
            return FELAnalyzer::compute_pattern_log_likelihood(
                tree, pattern, leaf_to_taxon, mg_test, P_branches, thread_node_L, thread_node_scale, &P_bridges
            );
        };

        auto lse_vec = [](const std::vector<Scalar>& vals) -> Scalar {
            if (vals.empty()) return -1e20;
            Scalar mx = *std::max_element(vals.begin(), vals.end());
            if (mx <= -1e15) return mx;
            Scalar sum_e = 0.0;
            for (Scalar v : vals) {
                if (v > mx - 50.0) sum_e += std::exp(v - mx);
            }
            return mx + std::log(std::max<Scalar>(sum_e, 1e-300));
        };

        // ---------------------------------------------------------------------
        // Step A: Standard Single-Beta MG94 Fit (Open-Alphabet Null & FEL Rate)
        // ---------------------------------------------------------------------
        Scalar mg_alpha = 1.0, mg_beta = 1.0, mg_bg = 1.0, mg_ll = -1e20;
        Scalar mg_null_a = 1.0, mg_null_ll = -1e20;

        if (precomputed_mg94 != nullptr && precomputed_mg94->log_l_mg94 > -1e15) {
            mg_alpha = std::clamp<Scalar>(precomputed_mg94->alpha_mg94, 1e-4, 1000.0);
            mg_beta = std::clamp<Scalar>(precomputed_mg94->beta_mg94, 1e-4, 1000.0);
            if (!settings.srv) mg_alpha = 1.0;
            mg_bg = mg_beta;
            if (num_background == 0 && settings.srv) {
                Scalar best_start_ll = eval_single_mask(mg_alpha, mg_beta, mg_beta, 0, mg_beta);
                Scalar start_a = mg_alpha, start_b = mg_beta;
                for (const auto& cnd : {std::pair<Scalar, Scalar>{1.0, 1.0},
                                        std::pair<Scalar, Scalar>{std::max<Scalar>(mg_alpha, 0.1), 0.1}}) {
                    Scalar cll = eval_single_mask(cnd.first, cnd.second, cnd.second, 0, cnd.second);
                    if (cll > best_start_ll) {
                        best_start_ll = cll;
                        start_a = cnd.first;
                        start_b = cnd.second;
                    }
                }
                auto obj_mg_warm = [&](Scalar a, Scalar b) -> Scalar {
                    return -eval_single_mask(a, b, b, 0, b);
                };
                auto pt = NelderMead2D::minimize(obj_mg_warm, start_a, start_b, 1e-4, 1000.0, 1e-4, 65);
                mg_alpha = pt.a;
                mg_beta = pt.b;
                mg_bg = mg_beta;
                mg_ll = -pt.f;
            } else {
                mg_ll = eval_single_mask(mg_alpha, mg_beta, mg_beta, 0, mg_bg);
            }
            mg_null_a = precomputed_mg94->alpha_null_mg94 > 0.0 ? precomputed_mg94->alpha_null_mg94 : mg_alpha;
            res.fel_lrt = precomputed_mg94->fel_lrt;
            res.fel_p_value = precomputed_mg94->fel_p_value;
        } else {
            if (num_background == 0) {
                Scalar best_gl = -1e20, best_a = 1.0, best_b = 1.0;
                if (settings.srv) {
                    const std::vector<std::pair<Scalar, Scalar>> grid = {
                        {0.01, 0.1}, {1.0, 0.1}, {1.0, 0.5}, {1.0, 1.0},
                        {1.0, 5.0}, {10.0, 0.1}, {0.01, 0.5}, {0.01, 5.0},
                        {10.0, 0.5}, {10.0, 1.0}, {10.0, 50.0}, {100.0, 1.0}
                    };
                    for (const auto& pt : grid) {
                        Scalar lnl = eval_single_mask(pt.first, pt.second, pt.second, 0, pt.second);
                        if (lnl > best_gl) { best_gl = lnl; best_a = pt.first; best_b = pt.second; }
                    }
                    auto obj_mg = [&](Scalar a, Scalar b) -> Scalar {
                        return -eval_single_mask(a, b, b, 0, b);
                    };
                    auto pt = NelderMead2D::minimize(obj_mg, best_a, best_b, 1e-4, 1000.0, 1e-4, 100);
                    mg_alpha = pt.a;
                    mg_beta = pt.b;
                    mg_ll = -pt.f;
                } else {
                    for (Scalar cand_b : {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 15.0}) {
                        Scalar lnl = eval_single_mask(1.0, cand_b, cand_b, 0, cand_b);
                        if (lnl > best_gl) { best_gl = lnl; best_b = cand_b; }
                    }
                    auto obj_1d = [&](Scalar x) -> Scalar {
                        Scalar b = std::exp(x);
                        return -eval_single_mask(1.0, b, b, 0, b);
                    };
                    auto bres = Brent1D::minimize_point(obj_1d, std::log(1e-4), std::log(std::clamp<Scalar>(best_b, 1e-3, 100.0)), std::log(1000.0), 1e-4, 50);
                    mg_alpha = 1.0;
                    mg_beta = std::exp(bres.x);
                    mg_ll = -bres.f;
                }
                mg_bg = mg_beta;

                // 1-parameter neutral fit (alpha == beta) for FEL LRT
                if (settings.srv) {
                    Scalar init_na = (std::min<Scalar>(mg_alpha, 100.0) + 3.0 * std::min<Scalar>(mg_beta, 100.0)) / 4.0;
                    Scalar best_nl = eval_single_mask(init_na, init_na, init_na, 0, init_na);
                    Scalar best_na = init_na;
                    for (Scalar cand : {0.01, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0}) {
                        Scalar lnl = eval_single_mask(cand, cand, cand, 0, cand);
                        if (lnl > best_nl) { best_nl = lnl; best_na = cand; }
                    }
                    auto obj_n = [&](Scalar a) -> Scalar { return -eval_single_mask(a, a, a, 0, a); };
                    auto [opt_na, opt_nll] = Brent1D::minimize(obj_n, 1e-4, std::clamp<Scalar>(best_na, 0.01, 45.0), 50.0, 1e-4, 60);
                    mg_null_a = opt_na;
                    mg_null_ll = -opt_nll;
                } else {
                    mg_null_a = 1.0;
                    mg_null_ll = eval_single_mask(1.0, 1.0, 1.0, 0, 1.0);
                }
            } else {
                const std::vector<std::array<Scalar, 3>> grid3 = {
                    {0.01, 0.1, 0.1}, {1.0, 0.1, 0.1}, {1.0, 0.5, 0.5}, {1.0, 1.0, 1.0},
                    {1.0, 5.0, 5.0}, {10.0, 0.5, 0.5}, {10.0, 1.0, 1.0}, {10.0, 50.0, 50.0}
                };
                Scalar best_gl = -1e20, ba = 1.0, bt = 1.0, bb = 1.0;
                for (const auto& pt : grid3) {
                    Scalar a0 = settings.srv ? pt[0] : 1.0;
                    Scalar lnl = eval_single_mask(a0, pt[1], pt[1], 0, pt[2]);
                    if (lnl > best_gl) { best_gl = lnl; ba = a0; bt = pt[1]; bb = pt[2]; }
                }
                if (settings.srv) {
                    auto obj_3 = [&](const std::array<Scalar, 3>& x) -> Scalar {
                        return -eval_single_mask(x[0], x[1], x[1], 0, x[2]);
                    };
                    auto pt = NelderMeadND<3>::minimize(obj_3, {ba, bt, bb}, {1e-4, 1e-4, 1e-4}, {1000.0, 1000.0, 1000.0}, 1e-4, 100);
                    mg_alpha = pt.x[0]; mg_beta = pt.x[1]; mg_bg = pt.x[2]; mg_ll = -pt.f;
                } else {
                    auto obj_2 = [&](Scalar bt_v, Scalar bb_v) -> Scalar {
                        return -eval_single_mask(1.0, bt_v, bt_v, 0, bb_v);
                    };
                    auto pt = NelderMead2D::minimize(obj_2, bt, bb, 1e-4, 1000.0, 1e-4, 100);
                    mg_alpha = 1.0; mg_beta = pt.a; mg_bg = pt.b; mg_ll = -pt.f;
                }

                auto obj_n2 = [&](Scalar a, Scalar bb_v) -> Scalar {
                    return -eval_single_mask(settings.srv ? a : 1.0, settings.srv ? a : 1.0, settings.srv ? a : 1.0, 0, bb_v);
                };
                auto pt_n = NelderMead2D::minimize(obj_n2, mg_alpha, mg_bg, 1e-4, 1000.0, 1e-4, 80);
                mg_null_a = settings.srv ? pt_n.a : 1.0;
                mg_null_ll = -pt_n.f;
            }
            res.fel_lrt = (mg_ll > -1e10 && mg_null_ll > -1e10) ? std::max<Scalar>(0.0, 2.0 * (mg_ll - mg_null_ll)) : 0.0;
            res.fel_p_value = (res.fel_lrt > 1e-9) ? std::erfc(std::sqrt(res.fel_lrt / 2.0)) : 1.0;
        }

        res.alpha_mg94 = mg_alpha;
        res.beta_mg94 = mg_beta;
        res.alpha_null_mg94 = mg_null_a;
        res.log_l_mg94 = mg_ll;
        res.total_branch_length = mg_null_a * baseline_tested_tree_length;

        // ---------------------------------------------------------------------
        // Step B: Pick Top Candidate Subspace for Fast Surrogate Screening
        // ---------------------------------------------------------------------
        const auto& gcode_ref = gcode;
        std::array<size_t, 20> aa_cnt{};
        aa_cnt.fill(0);
        uint32_t obs_mask_all = 0;
        for (size_t t = 0; t < pattern.states.size(); ++t) {
            int8_t cod = pattern.states[t];
            int ai = -1;
            if (cod >= 0 && cod < S) {
                ai = canonical_aa_bit_index(gcode_ref.sense_codon_aa[cod]);
            } else if (t < pattern.ambiguous_masks.size() && pattern.ambiguous_masks[t] != 0) {
                uint64_t mask = pattern.ambiguous_masks[t] & ((S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1));
                int common_aa = -2;
                for (int s = 0; s < S; ++s) {
                    if (!(mask & (uint64_t(1) << s))) continue;
                    int a_s = canonical_aa_bit_index(gcode_ref.sense_codon_aa[s]);
                    if (a_s < 0) { common_aa = -1; break; }
                    if (common_aa == -2) common_aa = a_s;
                    else if (common_aa != a_s) { common_aa = -1; break; }
                }
                if (common_aa >= 0) ai = common_aa;
            }
            if (ai >= 0) {
                aa_cnt[ai]++;
                obs_mask_all |= (1u << static_cast<uint32_t>(ai));
            }
        }

        // Partition candidate_masks overlapping observed AAs and rank by Fitch switch count + tip count
        std::vector<std::pair<size_t, uint32_t>> hit_scored;
        bool diag_in_cands = false;
        uint32_t best_cand_mask = candidate_masks.empty() ? diag.active_mask : candidate_masks[0];
        size_t best_sc_only = 0;
        for (uint32_t cm : candidate_masks) {
            if (cm == diag.active_mask) diag_in_cands = true;
            uint32_t shared = cm & obs_mask_all;
            size_t n_shared = 0;
            size_t sc = 0;
            for (int a = 0; a < 20; ++a) {
                if ((cm >> static_cast<uint32_t>(a)) & 1u) sc += aa_cnt[a];
                if ((shared >> static_cast<uint32_t>(a)) & 1u) n_shared++;
            }
            if (n_shared >= 2) {
                hit_scored.push_back({sc, cm});
            }
            if (cm == diag.active_mask) {
                best_cand_mask = cm;
                best_sc_only = std::numeric_limits<size_t>::max();
            } else if (sc > best_sc_only) {
                best_sc_only = sc;
                best_cand_mask = cm;
            }
        }
        if (diag_in_cands && std::find_if(hit_scored.begin(), hit_scored.end(), [&](const auto& p) {
                return p.second == diag.active_mask;
            }) == hit_scored.end()) {
            size_t sc_diag = 0;
            for (int a = 0; a < 20; ++a) {
                if ((diag.active_mask >> static_cast<uint32_t>(a)) & 1u) sc_diag += aa_cnt[a];
            }
            hit_scored.push_back({sc_diag, diag.active_mask});
        }
        if (hit_scored.size() > 1) {
            std::sort(hit_scored.begin(), hit_scored.end(), [](const auto& x, const auto& y) {
                if (x.first != y.first) return x.first > y.first;
                return x.second < y.second;
            });
            const size_t n_eval_hits = std::min<size_t>(hit_scored.size(), 80);
            size_t best_fitch_score = 0;
            for (size_t hi = 0; hi < n_eval_hits; ++hi) {
                size_t sc = hit_scored[hi].first;
                uint32_t cm = hit_scored[hi].second;
                auto pstats = compute_mask_phylo_stats(pattern, leaf_to_taxon, cm, aa_adj, diag.obs_codon_mask);
                size_t fscore = pstats.parsimony_in * (aln.num_taxa + 1) + sc;
                if (fscore > best_fitch_score || (fscore == best_fitch_score && cm == diag.active_mask)) {
                    best_fitch_score = fscore;
                    best_cand_mask = cm;
                }
            }
        } else if (hit_scored.size() == 1) {
            best_cand_mask = hit_scored[0].second;
        }

        const size_t M_cand = std::max<size_t>(1, candidate_masks.size());
        const Scalar log_M_cand = std::log(static_cast<Scalar>(M_cand));
        const bool small_full_exact = (aln.num_taxa <= 150 && M_cand <= 200);

        // Surrogate mixture evaluator (fast O(1) matrices) and Full Option C1 mixture evaluator
        auto eval_surrogate_mix = [&](Scalar a, Scalar bin, Scalar bout, uint32_t mask, Scalar bbg) -> Scalar {
            if (std::abs(bin - bout) <= 1e-6 * (1.0 + a + bin + bout)) {
                return eval_single_mask(a, bout, bout, 0, bbg);
            }
            Scalar ll_in = eval_single_mask(a, bin, bout, mask, bbg);
            Scalar ll_out_bg = eval_single_mask(a, bout, bout, 0, bbg);
            Scalar term1 = ll_in - log_M_cand;
            Scalar term2 = ll_out_bg + std::log(static_cast<Scalar>(std::max<size_t>(1, M_cand - 1))) - log_M_cand;
            Scalar mx = std::max(term1, term2);
            return mx + std::log(std::exp(std::max<Scalar>(-50.0, term1 - mx)) +
                                  std::exp(std::max<Scalar>(-50.0, term2 - mx)));
        };

        auto eval_exact_mix = [&](Scalar a, Scalar bin, Scalar bout, Scalar bbg,
                                  const std::vector<uint32_t>* subset_override,
                                  Scalar fixed_tail_lse = -1e20,
                                  Scalar* out_post_active = nullptr,
                                  uint32_t* out_map_mask = nullptr,
                                  Scalar* out_map_post = nullptr) -> Scalar {
            if (std::abs(bin - bout) <= 1e-6 * (1.0 + a + bin + bout)) {
                Scalar l0 = eval_single_mask(a, bout, bout, 0, bbg);
                if (out_post_active) *out_post_active = 1.0 / static_cast<Scalar>(M_cand);
                if (out_map_mask) *out_map_mask = diag.active_mask;
                if (out_map_post) *out_map_post = 1.0 / static_cast<Scalar>(M_cand);
                return l0;
            }
            const MG94Matrix* bg_ptr = nullptr;
            if (num_background > 0) {
                const Scalar a_safe = std::clamp<Scalar>(a, 1e-6, 1500.0);
                const Scalar bbg_safe = std::clamp<Scalar>(bbg, 1e-6, 1500.0);
                const Scalar s_bg = std::max<Scalar>(1e-9, a_safe + bbg_safe);
                MG94Parameters p_b = base_params;
                p_b.alpha = a_safe / s_bg;
                p_b.beta = bbg_safe / s_bg;
                p_b.active_aa_mask = 0;
                p_b.multihit_in_only = false;
                mg_bg_mat.update(p_b, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
                bg_ptr = &mg_bg_mat;
            }
            const std::vector<uint32_t>& eval_list = subset_override ? *subset_override : candidate_masks;
            std::vector<Scalar> terms;
            terms.reserve(eval_list.size() + 1);
            std::vector<Scalar> act_terms;
            Scalar top_cm_ll = -1e20;
            uint32_t top_cm = diag.active_mask;
            for (uint32_t cm : eval_list) {
                Scalar l_c = eval_single_mask(a, bin, bout, cm, bbg, bg_ptr);
                terms.push_back(l_c);
                if (l_c > top_cm_ll) {
                    top_cm_ll = l_c;
                    top_cm = cm;
                }
                if (diag.active_mask != 0 && (cm & diag.active_mask) == diag.active_mask) {
                    act_terms.push_back(l_c);
                }
            }
            if (subset_override && fixed_tail_lse > -1e15) {
                terms.push_back(fixed_tail_lse);
            }
            Scalar lsum = lse_vec(terms);
            if (out_post_active) {
                Scalar act_lse = act_terms.empty()
                                     ? eval_single_mask(a, bin, bout, diag.active_mask, bbg, bg_ptr)
                                     : lse_vec(act_terms);
                *out_post_active = (lsum > -1e15 && act_lse > -1e15)
                                       ? std::clamp<Scalar>(std::exp(act_lse - lsum), 0.0, 1.0)
                                       : 0.0;
            }
            if (out_map_mask) *out_map_mask = top_cm;
            if (out_map_post) {
                *out_map_post = (lsum > -1e15 && top_cm_ll > -1e15)
                                    ? std::clamp<Scalar>(std::exp(top_cm_ll - lsum), 0.0, 1.0)
                                    : 0.0;
            }
            return lsum - log_M_cand;
        };

        auto score_full_support = [&](Scalar a, Scalar bin, Scalar bout, Scalar bbg,
                                      std::vector<uint32_t>& out_support,
                                      Scalar& out_tail_lse,
                                      Scalar& out_post_active,
                                      uint32_t& out_map_mask,
                                      Scalar& out_map_post) -> Scalar {
            out_support.clear();
            out_tail_lse = -1e20;
            if (std::abs(bin - bout) <= 1e-6 * (1.0 + a + bin + bout)) {
                Scalar l0 = eval_single_mask(a, bout, bout, 0, bbg);
                out_post_active = 1.0 / static_cast<Scalar>(M_cand);
                out_map_mask = diag.active_mask;
                out_map_post = 1.0 / static_cast<Scalar>(M_cand);
                return l0;
            }
            const MG94Matrix* bg_ptr = nullptr;
            if (num_background > 0) {
                const Scalar a_safe = std::clamp<Scalar>(a, 1e-6, 1500.0);
                const Scalar bbg_safe = std::clamp<Scalar>(bbg, 1e-6, 1500.0);
                const Scalar s_bg = std::max<Scalar>(1e-9, a_safe + bbg_safe);
                MG94Parameters p_b = base_params;
                p_b.alpha = a_safe / s_bg;
                p_b.beta = bbg_safe / s_bg;
                p_b.active_aa_mask = 0;
                p_b.multihit_in_only = false;
                mg_bg_mat.update(p_b, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
                bg_ptr = &mg_bg_mat;
            }
            std::vector<std::pair<Scalar, uint32_t>> scored;
            scored.reserve(candidate_masks.size());
            std::vector<Scalar> all_terms;
            all_terms.reserve(candidate_masks.size());
            std::vector<Scalar> act_terms;
            Scalar top_ll = -1e20;
            uint32_t top_cm = diag.active_mask;
            for (uint32_t cm : candidate_masks) {
                Scalar l_c = eval_single_mask(a, bin, bout, cm, bbg, bg_ptr);
                scored.push_back({l_c, cm});
                all_terms.push_back(l_c);
                if (l_c > top_ll) {
                    top_ll = l_c;
                    top_cm = cm;
                }
                if (diag.active_mask != 0 && (cm & diag.active_mask) == diag.active_mask) {
                    act_terms.push_back(l_c);
                }
            }
            std::sort(scored.begin(), scored.end(), [](const auto& x, const auto& y) {
                return x.first > y.first;
            });
            std::vector<Scalar> tail_terms;
            for (const auto& sc : scored) {
                if (out_support.size() < 4 && (out_support.empty() || sc.first >= top_ll - 8.0)) {
                    out_support.push_back(sc.second);
                } else {
                    tail_terms.push_back(sc.first);
                }
            }
            if (!tail_terms.empty()) out_tail_lse = lse_vec(tail_terms);
            Scalar lsum = lse_vec(all_terms);
            Scalar act_lse = act_terms.empty()
                                 ? eval_single_mask(a, bin, bout, diag.active_mask, bbg, bg_ptr)
                                 : lse_vec(act_terms);
            out_post_active = (lsum > -1e15 && act_lse > -1e15)
                                  ? std::clamp<Scalar>(std::exp(act_lse - lsum), 0.0, 1.0)
                                  : 0.0;
            out_map_mask = top_cm;
            out_map_post = (lsum > -1e15 && top_ll > -1e15)
                               ? std::clamp<Scalar>(std::exp(top_ll - lsum), 0.0, 1.0)
                               : 0.0;
            return lsum - log_M_cand;
        };

        // ---------------------------------------------------------------------
        // Step C1: Fast Surrogate Optimization of M_null_neut (0 <= beta_in <= alpha, beta_out >= 0 free)
        // ---------------------------------------------------------------------
        Scalar nn_a = mg_alpha, nn_bin = std::min(mg_alpha, mg_beta), nn_bout = mg_beta, nn_bg = mg_bg;
        Scalar nn_surr_ll = mg_ll;
        {
            Scalar a_base = settings.srv ? std::clamp<Scalar>(mg_alpha, 0.02, 50.0) : 1.0;
            Scalar na_ref = settings.srv ? std::clamp<Scalar>(mg_null_a, 1e-4, 50.0) : 1.0;
            std::vector<std::array<Scalar, 3>> nn_seeds = {
                {std::log(na_ref), 1.0, std::log(na_ref)},
                {std::log(a_base), std::clamp<Scalar>(mg_beta / a_base, 1e-4, 1.0), std::log(std::clamp<Scalar>(mg_beta, 1e-4, 500.0))},
                {std::log(a_base), 0.999, std::log(0.02)},
                {std::log(std::max<Scalar>(a_base, 0.5)), 0.95, std::log(0.002)}
            };
            auto obj_nn_surr = [&](const std::array<Scalar, 3>& z) -> Scalar {
                Scalar a = settings.srv ? std::exp(z[0]) : 1.0;
                Scalar rho = std::clamp<Scalar>(z[1], 1e-4, 1.0);
                return -eval_surrogate_mix(a, rho * a, std::exp(z[2]), best_cand_mask, mg_bg);
            };
            std::array<Scalar, 3> lb_nn = {settings.srv ? std::log(1e-4) : -0.01, 1e-4, std::log(1e-6)};
            std::array<Scalar, 3> ub_nn = {settings.srv ? std::log(1000.0) : 0.01, 1.0, std::log(1000.0)};
            auto opt_nn = NelderMeadND<3>::minimize(obj_nn_surr, nn_seeds[0], lb_nn, ub_nn, 1e-4, 45, nn_seeds);
            nn_a = settings.srv ? std::exp(opt_nn.x[0]) : 1.0;
            nn_bin = std::clamp<Scalar>(opt_nn.x[1], 1e-4, 1.0) * nn_a;
            nn_bout = std::exp(opt_nn.x[2]);
            nn_surr_ll = -opt_nn.f;
            if (mg_beta <= mg_alpha + 1e-9 && mg_ll > nn_surr_ll) {
                nn_a = mg_alpha;
                nn_bin = mg_beta;
                nn_bout = mg_beta;
                nn_surr_ll = mg_ll;
            }
            if (mg_null_ll > -1e10 && mg_null_ll > nn_surr_ll) {
                nn_a = mg_null_a;
                nn_bin = mg_null_a;
                nn_bout = mg_null_a;
                nn_surr_ll = mg_null_ll;
            }
        }

        // ---------------------------------------------------------------------
        // Step C2: Fast Surrogate + Plug-In Optimization of M_toggle (free alpha, beta_in, beta_out)
        // ---------------------------------------------------------------------
        Scalar tg_a = mg_alpha, tg_bin = mg_beta, tg_bout = mg_beta;
        Scalar tg_surr_ll = mg_ll;
        {
            Scalar a_ref = settings.srv ? std::clamp<Scalar>(mg_alpha, 0.05, 50.0) : 1.0;
            std::vector<std::array<Scalar, 3>> tg_seeds = {
                {std::log(std::max<Scalar>(1e-4, mg_alpha)), std::log(std::max<Scalar>(1e-4, mg_beta)), std::log(std::max<Scalar>(1e-6, mg_beta))},
                {std::log(std::max<Scalar>(1e-4, nn_a)), std::log(std::max<Scalar>(1e-4, nn_bin)), std::log(std::max<Scalar>(1e-6, nn_bout))},
                {std::log(a_ref), std::log(5.0 * a_ref), std::log(0.05 * a_ref)},
                {std::log(a_ref), std::log(25.0 * a_ref), std::log(0.002 * a_ref)},
                {std::log(a_ref), std::log(25.0 * a_ref), std::log(1e-6)}
            };
            auto obj_tg_surr = [&](const std::array<Scalar, 3>& z) -> Scalar {
                Scalar a = settings.srv ? std::exp(z[0]) : 1.0;
                return -eval_surrogate_mix(a, std::exp(z[1]), std::exp(z[2]), best_cand_mask, mg_bg);
            };
            std::array<Scalar, 3> lb_tg = {settings.srv ? std::log(1e-4) : -0.01, std::log(1e-4), std::log(1e-6)};
            std::array<Scalar, 3> ub_tg = {settings.srv ? std::log(1000.0) : 0.01, std::log(1000.0), std::log(1000.0)};
            auto opt_tg = NelderMeadND<3>::minimize(obj_tg_surr, tg_seeds[0], lb_tg, ub_tg, 1e-4, 50, tg_seeds);
            tg_a = settings.srv ? std::exp(opt_tg.x[0]) : 1.0;
            tg_bin = std::exp(opt_tg.x[1]);
            tg_bout = std::exp(opt_tg.x[2]);
            tg_surr_ll = -opt_tg.f;
        }

        // ---------------------------------------------------------------------
        // Step D: Exact Option C1 Full Marginalized Mixture Evaluation & Polish
        // ---------------------------------------------------------------------
        const Scalar surr_delta_mg = 2.0 * (tg_surr_ll - mg_ll);
        const Scalar surr_delta_nn = 2.0 * (tg_surr_ll - nn_surr_ll);
        const bool needs_exact_polish =
            (tg_bin > tg_bout * 1.02 && (surr_delta_mg > 0.25 || (surr_delta_nn > 0.25 && tg_bin > tg_a)));

        Scalar best_nn_ll = mg_ll;
        Scalar best_tg_ll = mg_ll;
        Scalar best_post_active = 1.0 / static_cast<Scalar>(M_cand);
        uint32_t best_map_mask = diag.active_mask;
        Scalar best_map_post = best_post_active;
        Scalar nn_post_active = best_post_active;
        uint32_t nn_map_mask = diag.active_mask;
        Scalar nn_map_post = best_post_active;

        auto clamp_zero_escape_bout = [&]() {
            if ((obs_mask_all & ~best_map_mask) == 0 && tg_bout > 1e-6 && tg_bin > tg_bout) {
                Scalar z_post = 0.0, z_map_p = 0.0;
                uint32_t z_map_m = best_map_mask;
                Scalar z_ll = eval_exact_mix(tg_a, tg_bin, 1e-6, mg_bg, nullptr, -1e20, &z_post, &z_map_m, &z_map_p);
                if (z_ll >= best_tg_ll - 1e-5) {
                    tg_bout = 1e-6;
                    if (z_ll > best_tg_ll) {
                        best_tg_ll = z_ll;
                        best_post_active = z_post;
                        best_map_mask = z_map_m;
                        best_map_post = z_map_p;
                    }
                }
            }
        };

        if (!needs_exact_polish && !small_full_exact) {
            if (mg_beta > mg_alpha + 1e-6 &&
                std::abs(nn_bin - nn_bout) > 1e-5 * (1.0 + nn_a + nn_bin + nn_bout)) {
                best_nn_ll = eval_exact_mix(nn_a, nn_bin, nn_bout, nn_bg, nullptr, -1e20, &nn_post_active, &nn_map_mask, &nn_map_post);
            } else {
                nn_a = mg_alpha;
                nn_bin = mg_beta;
                nn_bout = mg_beta;
                best_nn_ll = mg_ll;
            }
            if (mg_null_ll > -1e10 && mg_null_ll > best_nn_ll) {
                nn_a = mg_null_a;
                nn_bin = mg_null_a;
                nn_bout = mg_null_a;
                best_nn_ll = mg_null_ll;
                nn_post_active = 1.0 / static_cast<Scalar>(M_cand);
                nn_map_mask = diag.active_mask;
                nn_map_post = nn_post_active;
            }
            tg_a = mg_alpha;
            tg_bin = mg_beta;
            tg_bout = mg_beta;
            best_tg_ll = mg_ll;
        } else if (!needs_exact_polish && small_full_exact) {
            if (std::abs(nn_bin - nn_bout) > 1e-5 * (1.0 + nn_a + nn_bin + nn_bout)) {
                best_nn_ll = eval_exact_mix(nn_a, nn_bin, nn_bout, nn_bg, nullptr, -1e20, &nn_post_active, &nn_map_mask, &nn_map_post);
            } else {
                best_nn_ll = eval_single_mask(nn_a, nn_bin, nn_bin, 0, nn_bg);
            }
            if (mg_beta <= mg_alpha + 1e-9 && mg_ll > best_nn_ll) {
                nn_a = mg_alpha;
                nn_bin = mg_beta;
                nn_bout = mg_beta;
                best_nn_ll = mg_ll;
                nn_post_active = 1.0 / static_cast<Scalar>(M_cand);
                nn_map_mask = diag.active_mask;
                nn_map_post = nn_post_active;
            }
            if (mg_null_ll > -1e10 && mg_null_ll > best_nn_ll) {
                nn_a = mg_null_a;
                nn_bin = mg_null_a;
                nn_bout = mg_null_a;
                best_nn_ll = mg_null_ll;
                nn_post_active = 1.0 / static_cast<Scalar>(M_cand);
                nn_map_mask = diag.active_mask;
                nn_map_post = nn_post_active;
            }
            if (std::abs(tg_bin - tg_bout) > 1e-5 * (1.0 + tg_a + tg_bin + tg_bout)) {
                best_tg_ll = eval_exact_mix(tg_a, tg_bin, tg_bout, mg_bg, nullptr, -1e20, &best_post_active, &best_map_mask, &best_map_post);
            } else {
                best_tg_ll = eval_single_mask(tg_a, tg_bin, tg_bin, 0, mg_bg);
            }
            clamp_zero_escape_bout();
        } else {
            std::vector<uint32_t> nn_support, tg_support;
            Scalar nn_tail_lse = -1e20, tg_tail_lse = -1e20;
            best_tg_ll = score_full_support(tg_a, tg_bin, tg_bout, mg_bg, tg_support, tg_tail_lse, best_post_active, best_map_mask, best_map_post);
            best_nn_ll = score_full_support(nn_a, nn_bin, nn_bout, nn_bg, nn_support, nn_tail_lse, nn_post_active, nn_map_mask, nn_map_post);

            if (mg_beta <= mg_alpha + 1e-9 && mg_ll > best_nn_ll) {
                nn_a = mg_alpha;
                nn_bin = mg_beta;
                nn_bout = mg_beta;
                best_nn_ll = mg_ll;
                nn_post_active = 1.0 / static_cast<Scalar>(M_cand);
                nn_map_mask = diag.active_mask;
                nn_map_post = nn_post_active;
            }
            if (mg_null_ll > -1e10 && mg_null_ll > best_nn_ll) {
                nn_a = mg_null_a;
                nn_bin = mg_null_a;
                nn_bout = mg_null_a;
                best_nn_ll = mg_null_ll;
                nn_post_active = 1.0 / static_cast<Scalar>(M_cand);
                nn_map_mask = diag.active_mask;
                nn_map_post = nn_post_active;
            }

            if (tg_support.empty()) {
                tg_support.push_back(best_cand_mask);
            }
            if (nn_support.empty()) {
                nn_support = tg_support;
                nn_tail_lse = -1e20;
            }

            const std::vector<uint32_t>* nn_pol_ptr = (nn_support.size() < M_cand) ? &nn_support : nullptr;
            {
                std::vector<std::array<Scalar, 3>> seeds = {
                    {std::log(std::max<Scalar>(1e-4, nn_a)),
                     std::clamp<Scalar>(nn_bin / std::max<Scalar>(1e-4, nn_a), 1e-4, 1.0),
                     std::log(std::max<Scalar>(1e-6, nn_bout))},
                    {std::log(std::max<Scalar>(1e-4, mg_alpha)),
                     std::clamp<Scalar>(mg_beta / std::max<Scalar>(1e-4, mg_alpha), 1e-4, 1.0),
                     std::log(std::max<Scalar>(1e-6, mg_beta))},
                    {std::log(std::max<Scalar>(1e-4, mg_null_a)), 1.0, std::log(std::max<Scalar>(1e-6, mg_null_a))}
                };
                auto obj_nn = [&](const std::array<Scalar, 3>& z) -> Scalar {
                    Scalar a = settings.srv ? std::exp(z[0]) : 1.0;
                    Scalar rho = std::clamp<Scalar>(z[1], 1e-4, 1.0);
                    return -eval_exact_mix(a, rho * a, std::exp(z[2]), mg_bg, nn_pol_ptr, nn_pol_ptr ? nn_tail_lse : -1e20);
                };
                std::array<Scalar, 3> lb_nn = {settings.srv ? std::log(1e-4) : -0.01, 1e-4, std::log(1e-6)};
                std::array<Scalar, 3> ub_nn = {settings.srv ? std::log(1000.0) : 0.01, 1.0, std::log(1000.0)};
                auto opt_nn = NelderMeadND<3>::minimize(obj_nn, seeds[0], lb_nn, ub_nn, 1e-4, 30, seeds);
                Scalar cand_a = settings.srv ? std::exp(opt_nn.x[0]) : 1.0;
                Scalar cand_bin = std::clamp<Scalar>(opt_nn.x[1], 1e-4, 1.0) * cand_a;
                Scalar cand_bout = std::exp(opt_nn.x[2]);
                Scalar cand_post = 0.0, cand_map_p = 0.0;
                uint32_t cand_map_m = diag.active_mask;
                Scalar cand_full_ll = eval_exact_mix(cand_a, cand_bin, cand_bout, mg_bg, nullptr, -1e20, &cand_post, &cand_map_m, &cand_map_p);
                if (cand_full_ll > best_nn_ll) {
                    nn_a = cand_a;
                    nn_bin = cand_bin;
                    nn_bout = cand_bout;
                    best_nn_ll = cand_full_ll;
                    nn_post_active = cand_post;
                    nn_map_mask = cand_map_m;
                    nn_map_post = cand_map_p;
                }
            }

            const std::vector<uint32_t>* tg_pol_ptr = (tg_support.size() < M_cand) ? &tg_support : nullptr;
            {
                Scalar a_ref = settings.srv ? std::clamp<Scalar>(mg_alpha, 0.05, 50.0) : 1.0;
                std::vector<std::array<Scalar, 3>> seeds = {
                    {std::log(std::max<Scalar>(1e-4, tg_a)), std::log(std::max<Scalar>(1e-4, tg_bin)), std::log(std::max<Scalar>(1e-6, tg_bout))},
                    {std::log(std::max<Scalar>(1e-4, nn_a)), std::log(std::max<Scalar>(1e-4, nn_bin)), std::log(std::max<Scalar>(1e-6, nn_bout))},
                    {std::log(std::max<Scalar>(1e-4, mg_alpha)), std::log(std::max<Scalar>(1e-4, mg_beta)), std::log(std::max<Scalar>(1e-6, mg_beta))},
                    {std::log(a_ref), std::log(12.0 * a_ref), std::log(0.01 * a_ref)},
                    {std::log(a_ref), std::log(12.0 * a_ref), std::log(1e-6)}
                };
                auto obj_tg = [&](const std::array<Scalar, 3>& z) -> Scalar {
                    Scalar a = settings.srv ? std::exp(z[0]) : 1.0;
                    return -eval_exact_mix(a, std::exp(z[1]), std::exp(z[2]), mg_bg, tg_pol_ptr, tg_pol_ptr ? tg_tail_lse : -1e20);
                };
                std::array<Scalar, 3> lb_tg = {settings.srv ? std::log(1e-4) : -0.01, std::log(1e-4), std::log(1e-6)};
                std::array<Scalar, 3> ub_tg = {settings.srv ? std::log(1000.0) : 0.01, std::log(1000.0), std::log(1000.0)};
                auto opt_tg = NelderMeadND<3>::minimize(obj_tg, seeds[0], lb_tg, ub_tg, 1e-4, 35, seeds);
                Scalar cand_a = settings.srv ? std::exp(opt_tg.x[0]) : 1.0;
                Scalar cand_bin = std::exp(opt_tg.x[1]);
                Scalar cand_bout = std::exp(opt_tg.x[2]);
                Scalar post_act = 0.0, cand_map_p = 0.0;
                uint32_t cand_map_m = diag.active_mask;
                Scalar cand_full_ll = eval_exact_mix(cand_a, cand_bin, cand_bout, mg_bg, nullptr, -1e20, &post_act, &cand_map_m, &cand_map_p);
                if (cand_full_ll > best_tg_ll) {
                    tg_a = cand_a;
                    tg_bin = cand_bin;
                    tg_bout = cand_bout;
                    best_tg_ll = cand_full_ll;
                    best_post_active = post_act;
                    best_map_mask = cand_map_m;
                    best_map_post = cand_map_p;
                }
            }
            clamp_zero_escape_bout();
        }

        // Strict nesting invariant: L_toggle >= max(L_null_neut, L_MG94)
        if (best_nn_ll > best_tg_ll) {
            tg_a = nn_a;
            tg_bin = nn_bin;
            tg_bout = nn_bout;
            best_tg_ll = best_nn_ll;
            best_post_active = nn_post_active;
            best_map_mask = nn_map_mask;
            best_map_post = nn_map_post;
        }
        if (mg_ll > best_tg_ll) {
            tg_a = mg_alpha;
            tg_bin = mg_beta;
            tg_bout = mg_beta;
            best_tg_ll = mg_ll;
            best_post_active = 1.0 / static_cast<Scalar>(M_cand);
            best_map_mask = diag.active_mask;
            best_map_post = best_post_active;
        }

        res.alpha = tg_a;
        res.beta_in = tg_bin;
        res.beta_out = tg_bout;
        Scalar a_floor = settings.srv
                             ? std::min<Scalar>(0.02, 0.05 / (1.0 + baseline_tested_tree_length))
                             : 1.0;
        Scalar a_denom = std::max<Scalar>(std::max<Scalar>(tg_a, 1e-4), a_floor);
        res.omega_in = tg_bin / a_denom;
        res.omega_out = tg_bout / a_denom;
        res.log_l_null_neut = best_nn_ll;
        res.log_l_toggle = best_tg_ll;
        res.posterior_active_set = best_post_active;

        // Refresh active_set and phylogenetic span diagnostics to the MAP repertoire when beta_in > beta_out
        if (res.beta_in > res.beta_out + 1e-4 && best_map_mask != 0 && best_map_mask != res.active_mask) {
            res.active_mask = best_map_mask;
            res.active_set = mask_to_aa_string(best_map_mask);
            res.posterior_active_set = best_map_post;
            MaskPhyloStats map_stats = compute_mask_phylo_stats(
                pattern, leaf_to_taxon, best_map_mask, aa_adj, diag.obs_codon_mask
            );
            res.is_1step_connected = map_stats.is_1step_connected;
            res.is_codon_1step_connected = map_stats.is_codon_1step_connected;
            res.parsimony_in = map_stats.parsimony_in;
            res.mrca_depth_shared = map_stats.mrca_depth_shared;
            res.frac_tree_depth_shared = map_stats.frac_tree_depth_shared;
            res.n_deep_clades_polymorphic = map_stats.n_deep_clades_polymorphic;
        }

        // If a non-top candidate dominated under Option C1, record posterior MAP set as active_set if higher posterior
        res.lrt_super = std::max<Scalar>(0.0, 2.0 * (res.log_l_toggle - res.log_l_null_neut));
        res.p_super = (res.beta_in > res.alpha + 1e-8 && res.lrt_super > 1e-9)
                          ? std::clamp<Scalar>(0.5 * stats::chi2_p_value(res.lrt_super, 1.0), 0.0, 1.0)
                          : 1.0;

        res.lrt_closed = std::max<Scalar>(0.0, 2.0 * (res.log_l_toggle - res.log_l_mg94));
        res.p_closed = (res.beta_in > res.beta_out + 1e-8 && res.lrt_closed > 1e-9)
                           ? std::clamp<Scalar>(0.5 * stats::chi2_p_value(res.lrt_closed, 1.0), 0.0, 1.0)
                           : 1.0;

        const bool closed_ltbs_dir = (res.omega_in > 1.0 && res.beta_in > res.beta_out && res.omega_out < 1.0);
        res.p_joint = closed_ltbs_dir ? std::max(res.p_super, res.p_closed) : 1.0;

        // Regime classification (Section 1 / 3.6)
        const Scalar alpha_sig = settings.p_value_threshold;
        const bool is_super = (res.p_super < alpha_sig && res.omega_in > 1.0);
        const bool is_closed = (res.p_closed < alpha_sig && res.omega_out < 1.0 && res.beta_in > res.beta_out);
        const bool is_deep = (res.frac_tree_depth_shared >= settings.min_depth_frac || res.n_deep_clades_polymorphic >= 2);
        const Scalar omega_mg = res.beta_mg94 / std::max<Scalar>(res.alpha_mg94, 1e-4);

        if (is_super && is_closed) {
            if (res.parsimony_in >= settings.min_parsimony_in && is_deep) {
                res.classification = "oligo_balancing";
            } else {
                res.classification = "shallow_ils";
            }
        } else if ((res.fel_p_value < alpha_sig && omega_mg > 1.0) ||
                   (is_super && !is_closed && res.omega_out >= 1.0)) {
            res.classification = "open_diversifying";
        } else if (res.fel_p_value < alpha_sig && omega_mg < 1.0) {
            res.classification = (res.p_closed < alpha_sig && res.omega_in <= 1.0 && res.parsimony_in >= 2)
                                     ? "neutral_constrained"
                                     : "purifying";
        } else if (res.beta_mg94 < 0.5 * std::max<Scalar>(res.alpha_mg94, 1e-4) && res.omega_in <= 1.0 &&
                   !(res.parsimony_in >= 2 && res.beta_out < 0.25 * std::max<Scalar>(res.alpha, 1e-4))) {
            res.classification = "purifying";
        } else {
            res.classification = "neutral_constrained";
        }
        return res;
    }

    void run(
        bool show_progress = false,
        const std::vector<ToggleSiteResult>* warm_mg94 = nullptr,
        const std::vector<size_t>* only_sites = nullptr
    ) {
        const size_t C = aln.num_codons;
        site_results.resize(C);
        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        auto aa_adj = build_aa_1step_adjacency(gcode);

        std::vector<size_t> work_list;
        if (only_sites != nullptr) {
            work_list = *only_sites;
        } else {
            work_list.resize(C);
            std::iota(work_list.begin(), work_list.end(), 0);
        }

        std::unique_ptr<ProgressBar> pb;
        if (show_progress) {
            pb = std::make_unique<ProgressBar>(work_list.size(), "TOGGLE-BS Inference", "sites");
        }
        size_t completed = 0;

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 1) if(!omp_in_parallel() && work_list.size() > 1)
        #endif
        for (size_t wi = 0; wi < work_list.size(); ++wi) {
            size_t c = work_list[wi];
            const ToggleSiteResult* warm_ptr =
                (warm_mg94 != nullptr && c < warm_mg94->size()) ? &((*warm_mg94)[c]) : nullptr;
            site_results[c] = analyze_site(c, leaf_to_taxon, aa_adj, warm_ptr);
            if (pb) {
                #ifdef _OPENMP
                #pragma omp critical
                #endif
                {
                    pb->update(++completed);
                }
            }
        }
        if (pb) pb->finish();

        // BH FDR adjustment on p_joint across non-invariable sites
        apply_bh_fdr(site_results);
    }

    static void apply_bh_fdr(std::vector<ToggleSiteResult>& results) {
        std::vector<size_t> idx;
        for (size_t i = 0; i < results.size(); ++i) {
            if (!results[i].invariable) {
                idx.push_back(i);
            } else {
                results[i].bh_q_value = 1.0;
            }
        }
        if (idx.empty()) return;
        std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) {
            return results[a].p_joint < results[b].p_joint;
        });
        const Scalar M = static_cast<Scalar>(idx.size());
        Scalar min_q = 1.0;
        for (int k = static_cast<int>(idx.size()) - 1; k >= 0; --k) {
            size_t i = idx[k];
            Scalar q = std::min<Scalar>(1.0, (results[i].p_joint * M) / static_cast<Scalar>(k + 1));
            min_q = std::min(min_q, q);
            results[i].bh_q_value = min_q;
        }
    }

    // Defined out-of-line in src/analyses/toggle.cpp
    nlohmann::json to_modern_json(const std::string& input_filepath = "", const std::string& tree_string = "", const Provenance& prov = Provenance{}, double runtime_seconds = 0.0) const;
    nlohmann::json to_legacy_json(const std::string& input_filepath = "", const std::string& tree_string = "", double runtime_seconds = 0.0) const;

private:
    void partition_branches() {
        auto sel = tree.select_branches(
            settings.test_branches, settings.test_branch_regex, settings.test_branch_names, true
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
            if (mgbg.scale_factor > 1e-12) bg_conv = 3.0 / mgbg.scale_factor;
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
    }

    void build_candidate_repertoires() {
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        auto adj = build_aa_1step_adjacency(gcode);
        candidate_masks.clear();
        if (settings.max_alleles <= 2) {
            for (int a = 0; a < 20; ++a) {
                for (int b = a + 1; b < 20; ++b) {
                    uint32_t m = (1u << static_cast<uint32_t>(a)) | (1u << static_cast<uint32_t>(b));
                    if (settings.multihit_in || is_mask_1step_aa_connected(m, adj)) {
                        candidate_masks.push_back(m);
                    }
                }
            }
        } else {
            for (int a = 0; a < 20; ++a) {
                for (int b = a + 1; b < 20; ++b) {
                    for (int c = b + 1; c < 20; ++c) {
                        uint32_t m = (1u << static_cast<uint32_t>(a)) |
                                     (1u << static_cast<uint32_t>(b)) |
                                     (1u << static_cast<uint32_t>(c));
                        if (settings.multihit_in || is_mask_1step_aa_connected(m, adj)) {
                            candidate_masks.push_back(m);
                        }
                    }
                }
            }
        }
    }

    void compute_tree_heights() {
        const size_t N_nodes = tree.num_nodes();
        node_height.assign(N_nodes, 0.0);
        node_depth.assign(N_nodes, 0.0);
        tree_height_subs = 0.0;
        if (N_nodes == 0 || tree.root_id < 0) return;

        // Convert scaled codon branch lengths back to baseline expected subs/codon site for height reporting
        const Scalar inv_test_conv = (conversion_factor > 1e-12) ? (1.0 / conversion_factor) : 1.0;
        const Scalar inv_bg_conv = (bg_conversion_factor > 1e-12) ? (1.0 / bg_conversion_factor) : inv_test_conv;

        // Top-down depth from root (using reverse post_order)
        for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
            int32_t nid = tree.post_order[i];
            const auto& nd = tree.nodes[nid];
            for (int32_t cid : nd.children) {
                const Scalar inv_c = (static_cast<size_t>(cid) < is_test_branch.size() && !is_test_branch[cid])
                    ? inv_bg_conv : inv_test_conv;
                node_depth[cid] = node_depth[nid] + tree.nodes[cid].branch_length * inv_c;
            }
        }

        // Bottom-up height from deepest descendant tip
        for (int32_t nid : tree.post_order) {
            const auto& nd = tree.nodes[nid];
            if (nd.is_leaf) {
                node_height[nid] = 0.0;
            } else {
                Scalar h_max = 0.0;
                for (int32_t cid : nd.children) {
                    const Scalar inv_c = (static_cast<size_t>(cid) < is_test_branch.size() && !is_test_branch[cid])
                        ? inv_bg_conv : inv_test_conv;
                    Scalar bl = tree.nodes[cid].branch_length * inv_c;
                    h_max = std::max(h_max, node_height[cid] + bl);
                }
                node_height[nid] = h_max;
            }
        }
        tree_height_subs = node_height[tree.root_id];
    }
};

} // namespace hyphy::analyses
