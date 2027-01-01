#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/ancestral.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "nlohmann/json.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/stats.hpp"

#include <vector>
#include <array>
#include <atomic>
#include <string>
#include <cmath>
#include <iostream>
#include <fstream>
#include <algorithm>
#include <unordered_map>
#include <chrono>
#include <iomanip>
#include <numeric>
#include <memory>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

struct ABSRELRateDistribution {
    std::vector<Scalar> rates;   // omega values
    std::vector<Scalar> weights; // mixture proportions summing to 1.0
};

struct ABSRELBranchResult {
    std::string branch_name;
    int32_t node_id = -1;
    Scalar baseline_omega = 1.0;
    Scalar baseline_branch_length = 0.0;
    int rate_classes = 1;
    ABSRELRateDistribution rate_distribution;
    Scalar full_branch_length = 0.0;
    Scalar full_es = 0.0; // synonymous subs/site
    Scalar full_en = 0.0; // nonsynonymous subs/site
    Scalar lrt = 0.0;
    Scalar uncorrected_p_value = 1.0;
    Scalar corrected_p_value = 1.0;
    bool is_tested = true;
    bool is_positive = false;
    int sites_ebf_100 = 0;
    std::vector<Scalar> site_ebf;
    std::vector<Scalar> tested_null_site_log_l;        // Length L when tested with max_omega > 1
    std::vector<std::vector<Scalar>> class_posteriors; // K x L posteriors when tested with K >= 2 and max_omega > 1
};

struct ABSRELFitSummary {
    Scalar log_likelihood = 0.0;
    size_t parameters = 0;
    Scalar aicc = 0.0;
};

struct ABSRELSettings {
    int max_rate_classes = 2;
    Scalar p_threshold = 0.05;
    std::string test_branches = "All"; // "All", "Internal", "Leaves"
    bool verbose = false;
};

struct ABSRELResult {
    struct SiteSubstitutionMap {
        std::string root_codon;
        std::vector<std::pair<std::string, std::string>> branch_codons; // (branch_name, child_codon)
    };

    ABSRELFitSummary gtr_fit;
    ABSRELFitSummary baseline_fit;
    ABSRELFitSummary full_adaptive_fit;
    GTRParameters gtr_params; // populated so the GTR fit can emit substitution rates
    std::unordered_map<std::string, ABSRELBranchResult> branches;
    std::vector<std::string> tested_branches;
    std::vector<std::string> positive_branches;
    Scalar p_threshold = 0.05;
    double runtime_seconds = 0.0;
    std::vector<Scalar> unconstrained_site_log_l;        // Length L under full adaptive model
    std::vector<SiteSubstitutionMap> site_substitutions; // Length L joint Viterbi ancestral substitutions

nlohmann::json to_legacy_json(const Tree& tree, const Alignment& aln, const Provenance& prov = {}) const;

nlohmann::json to_modern_json(const Tree& tree, const Alignment& aln, const Provenance& prov = {}) const;
    nlohmann::json to_json(
        const Tree& tree,
        const Alignment& aln,
        JSONFormat format = JSONFormat::ModernV3,
        const Provenance& prov = {}
    ) const {
        if (format == JSONFormat::Legacy) {
            return to_legacy_json(tree, aln, prov);
        }
        return to_modern_json(tree, aln, prov);
    }

    void save_json(
        const std::string& filepath,
        const Tree& tree,
        const Alignment& aln,
        JSONFormat format = JSONFormat::ModernV3,
        const Provenance& prov = {}
    ) const {
        std::ofstream out(filepath);
        if (!out.is_open()) {
            throw std::runtime_error("Could not open file for writing: " + filepath);
        }
        nlohmann::json j = to_json(tree, aln, format, prov);
        out << j.dump(2) << "\n";
        core::close_or_throw(out, filepath);
    }

};

class ABSRELAnalyzer {
public:
    Tree tree;
    Alignment aln;
    ABSRELSettings settings;

    const GeneticCode* gcode = nullptr;
    Eigen::Matrix<Scalar, 3, 4> pos_nuc_freqs;
    Vector codon_freqs;
    GTRParameters gtr_params;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;

    std::vector<size_t> leaf_to_taxon;

    // Per-branch parameters:
    // branch_syn_alpha[id]: synonymous rate multiplier alpha_b
    std::vector<Scalar> branch_alpha;
    // branch_omegas[id]: omega rate categories for branch id
    std::vector<std::vector<Scalar>> branch_omegas;
    // branch_weights[id]: mixture proportions for branch id
    std::vector<std::vector<Scalar>> branch_weights;

    struct GTRTemplates {
        GTRParameters gtr;
        Scalar syn_scale_factor = 1.0;
        Scalar nonsyn_scale_factor = 1.0;
        Matrix Q_syn_template;
        Matrix Q_nonsyn_template;
        Matrix S_syn_template;
        Matrix S_nonsyn_template;
    };

    // Scale factors and precomputed rate templates for Q(1, omega) = Q_syn + omega * Q_nonsyn
    Scalar syn_scale_factor = 1.0;
    Scalar nonsyn_scale_factor = 1.0;
    Matrix Q_syn_template;
    Matrix Q_nonsyn_template;
    Matrix S_syn_template;
    Matrix S_nonsyn_template;
    GTRTemplates gtr_templates_;
    Vector sqrt_pi_vec;
    Vector inv_sqrt_pi_vec;
    Vector pattern_weights_vec;

    std::vector<bool> is_test_branch;
    uint64_t instance_id = 0;

    static uint64_t next_instance_id() {
        static std::atomic<uint64_t> counter{1};
        return counter.fetch_add(1, std::memory_order_relaxed);
    }

    ABSRELAnalyzer(Tree t, Alignment a, ABSRELSettings s = ABSRELSettings{})
        : tree(std::move(t)), aln(std::move(a)), settings(s), instance_id(next_instance_id()) {
        gcode = aln.code ? aln.code.get() : GeneticCode::universal().get();
        pos_nuc_freqs = aln.pos_nuc_frequencies;
        codon_freqs = aln.codon_frequencies_f3x4;

        int S = gcode->num_sense_codons;
        sqrt_pi_vec.resize(S);
        inv_sqrt_pi_vec.resize(S);
        for (int i = 0; i < S; ++i) {
            sqrt_pi_vec(i) = std::sqrt(std::max(codon_freqs(i), 1e-12));
            inv_sqrt_pi_vec(i) = 1.0 / sqrt_pi_vec(i);
        }

        size_t num_patterns = aln.patterns.size();
        pattern_weights_vec.resize(num_patterns);
        for (size_t p = 0; p < num_patterns; ++p) {
            pattern_weights_vec(p) = LikelihoodEngine::pattern_weight(aln.patterns[p]);
        }

        auto sel = tree.select_branches(settings.test_branches, "", {}, false);
        is_test_branch = std::move(sel.is_selected);

        size_t num_nodes = tree.num_nodes();
        leaf_to_taxon.assign(num_nodes, static_cast<size_t>(-1));
        for (const auto& node : tree.nodes) {
            if (node.is_leaf) {
                leaf_to_taxon[node.id] = LikelihoodEngine::find_taxon_index(aln, node.name);
            }
        }

        branch_alpha.assign(num_nodes, 0.01);
        branch_omegas.resize(num_nodes);
        branch_weights.resize(num_nodes);
        for (size_t i = 0; i < num_nodes; ++i) {
            branch_omegas[i] = {0.5};
            branch_weights[i] = {1.0};
        }

        compute_syn_scale();
    }

    static ABSRELAnalyzer create(Tree t, Alignment a, ABSRELSettings s = ABSRELSettings{}) {
        return ABSRELAnalyzer(std::move(t), std::move(a), s);
    }

    GTRTemplates build_gtr_templates(const GTRParameters& gp) const {
        GTRTemplates tmpl;
        tmpl.gtr = gp;
        int S = gcode->num_sense_codons;
        Scalar r_nuc[4][4] = {
            {0.0, gp.theta_AC, 1.0, gp.theta_AT},
            {gp.theta_AC, 0.0, gp.theta_CG, gp.theta_CT},
            {1.0, gp.theta_CG, 0.0, gp.theta_GT},
            {gp.theta_AT, gp.theta_CT, gp.theta_GT, 0.0}
        };

        tmpl.Q_syn_template = Matrix::Zero(S, S);
        tmpl.Q_nonsyn_template = Matrix::Zero(S, S);

        for (int i = 0; i < S; ++i) {
            for (int j = 0; j < S; ++j) {
                if (i == j) continue;
                const auto& diff = gcode->diff_matrix[i][j];
                if (diff.num_diffs == 1) {
                    Scalar rate = r_nuc[diff.diff_from[0]][diff.diff_to[0]] *
                                  pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]);
                    if (diff.synonymous) {
                        tmpl.Q_syn_template(i, j) = rate;
                    } else {
                        tmpl.Q_nonsyn_template(i, j) = rate;
                    }
                }
            }
            tmpl.Q_syn_template(i, i) = -tmpl.Q_syn_template.row(i).sum();
            tmpl.Q_nonsyn_template(i, i) = -tmpl.Q_nonsyn_template.row(i).sum();
        }

        tmpl.syn_scale_factor = -(codon_freqs.array() * tmpl.Q_syn_template.diagonal().array()).sum();
        tmpl.nonsyn_scale_factor = -(codon_freqs.array() * tmpl.Q_nonsyn_template.diagonal().array()).sum();

        tmpl.S_syn_template = sqrt_pi_vec.asDiagonal() * tmpl.Q_syn_template * inv_sqrt_pi_vec.asDiagonal();
        tmpl.S_syn_template = 0.5 * (tmpl.S_syn_template + tmpl.S_syn_template.transpose());
        tmpl.S_nonsyn_template = sqrt_pi_vec.asDiagonal() * tmpl.Q_nonsyn_template * inv_sqrt_pi_vec.asDiagonal();
        tmpl.S_nonsyn_template = 0.5 * (tmpl.S_nonsyn_template + tmpl.S_nonsyn_template.transpose());
        return tmpl;
    }

    void compute_syn_scale() {
        gtr_templates_ = build_gtr_templates(gtr_params);
        syn_scale_factor = gtr_templates_.syn_scale_factor;
        nonsyn_scale_factor = gtr_templates_.nonsyn_scale_factor;
        Q_syn_template = gtr_templates_.Q_syn_template;
        Q_nonsyn_template = gtr_templates_.Q_nonsyn_template;
        S_syn_template = gtr_templates_.S_syn_template;
        S_nonsyn_template = gtr_templates_.S_nonsyn_template;
    }

    MG94Matrix build_q_matrix_uncached(const GTRTemplates& tmpl, Scalar omega) const {
        MG94Matrix mat;
        mat.pi = codon_freqs;
        mat.sqrt_pi = sqrt_pi_vec;
        mat.inv_sqrt_pi = inv_sqrt_pi_vec;
        mat.Q = tmpl.Q_syn_template + omega * tmpl.Q_nonsyn_template;
        mat.scale_factor = tmpl.syn_scale_factor + omega * tmpl.nonsyn_scale_factor;

        Matrix S_mat = tmpl.S_syn_template + omega * tmpl.S_nonsyn_template;
        Eigen::SelfAdjointEigenSolver<Matrix> solver(S_mat);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("MG94 eigendecomposition failed");
        }

        mat.eigenvalues = solver.eigenvalues().cwiseMin(0.0);
        mat.eigenvectors = solver.eigenvectors();
        mat.inv_eigenvectors = mat.eigenvectors.transpose();
        mat.U_pi = inv_sqrt_pi_vec.asDiagonal() * mat.eigenvectors;
        mat.V_pi = mat.inv_eigenvectors * sqrt_pi_vec.asDiagonal();
        mat.max_sym_scale = (sqrt_pi_vec.size() > 0) ? (sqrt_pi_vec.maxCoeff() * inv_sqrt_pi_vec.maxCoeff()) : Scalar(1.0);
        return mat;
    }

    const MG94Matrix& get_q_matrix_for(const GTRTemplates& tmpl, Scalar omega) const {
        struct CacheEntry {
            bool valid = false;
            uint64_t inst_id = 0;
            const void* analyzer_ptr = nullptr;
            const void* code_ptr = nullptr;
            size_t num_taxa = 0;
            size_t num_codons = 0;
            Scalar codon_f0 = 0.0;
            Scalar theta_AC = 0.0, theta_AT = 0.0, theta_CG = 0.0, theta_CT = 0.0, theta_GT = 0.0;
            Scalar omega = 0.0;
            uint64_t lru_tick = 0;
            MG94Matrix mat;
        };
        constexpr size_t CACHE_CAP = 64;
        struct ThreadCache {
            std::array<CacheEntry, CACHE_CAP> entries{};
            uint64_t clock = 0;
        };
        thread_local ThreadCache cache;

        const Scalar f0 = (codon_freqs.size() > 0) ? codon_freqs(0) : 0.0;
        const void* cptr = gcode;
        size_t free_idx = CACHE_CAP;
        size_t victim = 0;
        for (size_t i = 0; i < CACHE_CAP; ++i) {
            auto& e = cache.entries[i];
            if (!e.valid) {
                if (free_idx == CACHE_CAP) free_idx = i;
                continue;
            }
            if (e.inst_id == instance_id &&
                e.analyzer_ptr == this &&
                e.code_ptr == cptr &&
                e.num_taxa == aln.num_taxa &&
                e.num_codons == aln.num_codons &&
                e.codon_f0 == f0 &&
                e.theta_AC == tmpl.gtr.theta_AC &&
                e.theta_AT == tmpl.gtr.theta_AT &&
                e.theta_CG == tmpl.gtr.theta_CG &&
                e.theta_CT == tmpl.gtr.theta_CT &&
                e.theta_GT == tmpl.gtr.theta_GT &&
                e.omega == omega) {
                e.lru_tick = ++cache.clock;
                return e.mat;
            }
            if (e.lru_tick < cache.entries[victim].lru_tick) {
                victim = i;
            }
        }

        MG94Matrix built = build_q_matrix_uncached(tmpl, omega);
        CacheEntry& dst = cache.entries[(free_idx < CACHE_CAP) ? free_idx : victim];
        dst.valid = true;
        dst.inst_id = instance_id;
        dst.analyzer_ptr = this;
        dst.code_ptr = cptr;
        dst.num_taxa = aln.num_taxa;
        dst.num_codons = aln.num_codons;
        dst.codon_f0 = f0;
        dst.theta_AC = tmpl.gtr.theta_AC;
        dst.theta_AT = tmpl.gtr.theta_AT;
        dst.theta_CG = tmpl.gtr.theta_CG;
        dst.theta_CT = tmpl.gtr.theta_CT;
        dst.theta_GT = tmpl.gtr.theta_GT;
        dst.omega = omega;
        dst.lru_tick = ++cache.clock;
        dst.mat = std::move(built);
        return dst.mat;
    }

    const MG94Matrix& get_q_matrix(Scalar omega) const {
        return get_q_matrix_for(gtr_templates_, omega);
    }

    // Build rate matrix Q(1, omega) using pre-split synonymous and nonsynonymous templates
    MG94Matrix build_q_matrix(Scalar omega) const {
        return get_q_matrix(omega);
    }

    // Evaluate transition matrix for branch node_id given its current parameters
    Matrix compute_branch_transition_matrix(int32_t node_id, const GTRTemplates* tmpl_override = nullptr) const {
        int S = gcode->num_sense_codons;
        Scalar alpha = branch_alpha[node_id];
        const auto& omegas = branch_omegas[node_id];
        const auto& weights = branch_weights[node_id];
        const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
        size_t K = omegas.size();

        Matrix P_mix = Matrix::Zero(S, S);
        Matrix scratch_P;
        for (size_t k = 0; k < K; ++k) {
            const MG94Matrix& mat = get_q_matrix_for(tmpl, omegas[k]);
            mat.add_weighted_transition(weights[k], alpha, P_mix, scratch_P);
        }
        return P_mix;
    }

    // Precompute all branch transition matrices across the tree
    std::vector<Matrix> compute_all_branch_transition_matrices() const {
        return compute_all_branch_transition_matrices_with(branch_alpha, branch_omegas, branch_weights);
    }

    void compute_all_branch_transition_matrices_into(
        std::vector<Matrix>& P_branches,
        const std::vector<Scalar>& alphas,
        const std::vector<std::vector<Scalar>>& omegas,
        const std::vector<std::vector<Scalar>>& weights,
        const GTRTemplates* tmpl_override = nullptr
    ) const {
        size_t num_nodes = tree.num_nodes();
        int S = gcode->num_sense_codons;
        const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
        if (P_branches.size() != num_nodes) {
            P_branches.resize(num_nodes);
        }
        std::vector<int32_t> active_branches;
        active_branches.reserve(num_nodes);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                active_branches.push_back(node.id);
            }
        }
#ifdef _OPENMP
        const bool in_par = omp_in_parallel();
#else
        const bool in_par = false;
#endif
        int n_threads = (!in_par && active_branches.size() >= 16)
            ? LikelihoodEngine::optimal_omp_threads(active_branches.size(), 4)
            : 1;
        (void)n_threads;
        #pragma omp parallel num_threads(n_threads) if(n_threads > 1)
        {
            Matrix scratch_P;
            #pragma omp for schedule(static)
            for (size_t i = 0; i < active_branches.size(); ++i) {
                int32_t bid = active_branches[i];
                Scalar a = alphas[bid];
                P_branches[bid].setZero(S, S);
                for (size_t k = 0; k < omegas[bid].size(); ++k) {
                    const MG94Matrix& mat = get_q_matrix_for(tmpl, omegas[bid][k]);
                    mat.add_weighted_transition(weights[bid][k], a, P_branches[bid], scratch_P);
                }
            }
        }
    }

    std::vector<Matrix> compute_all_branch_transition_matrices_with(
        const std::vector<Scalar>& alphas,
        const std::vector<std::vector<Scalar>>& omegas,
        const std::vector<std::vector<Scalar>>& weights,
        const GTRTemplates* tmpl_override = nullptr
    ) const {
        std::vector<Matrix> P_branches;
        compute_all_branch_transition_matrices_into(P_branches, alphas, omegas, weights, tmpl_override);
        return P_branches;
    }

    int32_t detached_bridge_index(int32_t bid) const {
        for (size_t b = 0; b < tree.bridges.size(); ++b) {
            const auto& wb = tree.bridges[b];
            if (wb.bridge_node_id == bid && wb.bridge_node_id != wb.hub_node_id) {
                return static_cast<int32_t>(b);
            }
        }
        return -1;
    }

    bool is_active_absrel_branch(int32_t bid) const {
        if (bid < 0 || static_cast<size_t>(bid) >= tree.nodes.size()) return false;
        if (bid == tree.root_id) return false;
        if (tree.nodes[bid].parent_id != INVALID_INDEX) return true;
        return detached_bridge_index(bid) >= 0;
    }

    std::array<Scalar, 3> bridge_resolution_ratios(int32_t b_idx) const {
        const auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
        int32_t bid = wb.bridge_node_id;
        Scalar base_bl = (bid >= 0 && static_cast<size_t>(bid) < tree.nodes.size() &&
                          tree.nodes[bid].branch_length > 1e-8)
            ? tree.nodes[bid].branch_length
            : ((wb.branch_lengths[0] > 1e-8) ? wb.branch_lengths[0] : 1.0);
        return {
            wb.branch_lengths[0] / base_bl,
            wb.branch_lengths[1] / base_bl,
            wb.branch_lengths[2] / base_bl
        };
    }

    std::vector<std::array<Matrix, 3>> compute_all_bridge_transition_matrices() const {
        return compute_all_bridge_transition_matrices_with(branch_alpha, branch_omegas, branch_weights);
    }

    std::vector<std::array<Matrix, 3>> compute_all_bridge_transition_matrices_with(
        const std::vector<Scalar>& alphas,
        const std::vector<std::vector<Scalar>>& omegas,
        const std::vector<std::vector<Scalar>>& weights,
        const GTRTemplates* tmpl_override = nullptr
    ) const {
        std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.size());
        if (tree.bridges.empty()) return P_bridges;
        int S = gcode->num_sense_codons;
        const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
        Scalar syn_conv = 3.0 / std::max(tmpl.syn_scale_factor, Scalar(0.1));
        Matrix scratch_P;
        for (size_t b = 0; b < tree.bridges.size(); ++b) {
            const auto& wb = tree.bridges[b];
            bool is_detached_bridge = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id &&
                                       static_cast<size_t>(wb.bridge_node_id) < alphas.size());
            int32_t bid = is_detached_bridge ? wb.bridge_node_id : wb.hub_node_id;
            bool has_base_bl = is_detached_bridge ||
                               (bid >= 0 && static_cast<size_t>(bid) < tree.nodes.size() &&
                                tree.nodes[bid].branch_length > 1e-8 &&
                                static_cast<size_t>(bid) < alphas.size());
            std::array<Scalar, 3> ratios = has_base_bl
                ? bridge_resolution_ratios(static_cast<int32_t>(b))
                : std::array<Scalar, 3>{0.0, 0.0, 0.0};
            Scalar a_base = has_base_bl ? alphas[bid] : 0.0;
            std::vector<const MG94Matrix*> mats(omegas[bid].size());
            for (size_t k = 0; k < omegas[bid].size(); ++k) {
                mats[k] = &get_q_matrix_for(tmpl, omegas[bid][k]);
            }
            for (int r = 0; r < 3; ++r) {
                Scalar a_r = has_base_bl
                    ? (a_base * ratios[r])
                    : (wb.branch_lengths[r] * syn_conv);
                P_bridges[b][r] = Matrix::Zero(S, S);
                for (size_t k = 0; k < mats.size(); ++k) {
                    mats[k]->add_weighted_transition(weights[bid][k], a_r, P_bridges[b][r], scratch_P);
                }
            }
        }
        return P_bridges;
    }

    // Compute full tree log-likelihood
    Scalar compute_tree_log_likelihood(
        const std::vector<Matrix>& P_branches,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) const {
        int S = gcode->num_sense_codons;
        std::vector<std::array<Matrix, 3>> local_P_bridges;
        const std::vector<std::array<Matrix, 3>>* P_br_ptr = P_bridges;
        if (P_br_ptr == nullptr && !tree.bridges.empty()) {
            local_P_bridges = compute_all_bridge_transition_matrices();
            P_br_ptr = &local_P_bridges;
        }
        return LikelihoodEngine::compute_tree_log_likelihood_from_P(
            tree, aln, P_branches, codon_freqs, S, &leaf_to_taxon, P_br_ptr
        );
    }

    // Unweighted per-pattern log-likelihoods (thread-safe when called inside Phase 5 OMP loop)
    std::vector<Scalar> compute_pattern_unweighted_log_likelihoods(
        const std::vector<Matrix>& P_br,
        const std::vector<std::array<Matrix, 3>>* P_bridges_ptr = nullptr
    ) const {
        const int S = gcode->num_sense_codons;
        const size_t num_nodes = tree.num_nodes();
        const size_t num_patterns = aln.patterns.size();
        std::vector<Scalar> pat_ll(num_patterns, 0.0);
        if (num_patterns == 0) return pat_ll;

        const size_t tile_size = std::min<size_t>(64, num_patterns);
        const size_t num_tiles = (num_patterns + tile_size - 1) / tile_size;
        LikelihoodEngine::BatchedInsideWorkspace ws;
        ws.init(num_nodes, S, tile_size);

        for (size_t t = 0; t < num_tiles; ++t) {
            const size_t p_start = t * tile_size;
            const size_t p_end = std::min(num_patterns, p_start + tile_size);
            LikelihoodEngine::compute_inside_batch_in_place(
                tree, aln, p_start, p_end, leaf_to_taxon, P_br, codon_freqs, S, ws, P_bridges_ptr
            );
            for (size_t p = p_start; p < p_end; ++p) {
                pat_ll[p] = ws.root_log_L(static_cast<Eigen::Index>(p - p_start));
            }
        }
        return pat_ll;
    }

    // Compute expected branch length (substitutions per nucleotide site) for branch node_id
    Scalar compute_expected_branch_length(int32_t node_id) const {
        Scalar alpha = branch_alpha[node_id];
        const auto& omegas = branch_omegas[node_id];
        const auto& weights = branch_weights[node_id];
        Scalar total_sub_rate = 0.0;
        for (size_t k = 0; k < omegas.size(); ++k) {
            Scalar sf = syn_scale_factor + omegas[k] * nonsyn_scale_factor;
            total_sub_rate += weights[k] * (sf / 3.0);
        }
        return alpha * total_sub_rate;
    }

    // Compute synonymous and nonsynonymous component branch lengths
    std::pair<Scalar, Scalar> compute_es_en(int32_t node_id) const {
        Scalar alpha = branch_alpha[node_id];
        Scalar syn_rate = syn_scale_factor / 3.0;
        Scalar es = alpha * syn_rate;

        Scalar total_len = compute_expected_branch_length(node_id);
        Scalar en = std::max(0.0, total_len - es);
        return {es, en};
    }

    // AICc helper: N = num_sequences * num_codons
    Scalar compute_aicc(Scalar log_l, size_t num_params) const {
        return hyphy::core::stats::compute_aicc(log_l, num_params, aln.num_taxa * aln.num_codons);
    }

    // Asymptotic p-value for mixture distribution: 0.5 * [0.4 * chi2_1 + 0.6 * chi2_2]
    static Scalar compute_mixture_p_value(Scalar lrt) {
        return hyphy::core::stats::mixture_chi2_p_value(lrt, 0.20, 0.30);
    }

    // Vectorized evaluation of branch log-likelihood from packed [S x num_patterns] V_mat and D_mat
    Scalar eval_branch_ll_from_matrices(
        const Matrix& P_b,
        const Matrix& V_mat,
        const Matrix& D_mat,
        Scalar log_scale_offset,
        Matrix& PD_scratch
    ) const {
        PD_scratch.noalias() = P_b * D_mat;
        size_t num_patterns = aln.patterns.size();
        Scalar ll = log_scale_offset;
        Scalar c_ll = 0.0;
        for (size_t p = 0; p < num_patterns; ++p) {
            Scalar Lp = V_mat.col(p).dot(PD_scratch.col(p));
            Scalar term = (Lp > 0.0) ? (pattern_weights_vec(p) * std::log(Lp)) : (pattern_weights_vec(p) * (-1e20));
            LikelihoodEngine::neumaier_acc(ll, c_ll, term);
        }
        return ll + c_ll;
    }

    // Spectral Hadamard cavity contraction C_k = (U_pi^T V) .* (V_pi D) in [S x num_patterns]
    void compute_spectral_hadamard(
        const MG94Matrix& mat,
        const Matrix& V_mat,
        const Matrix& D_mat,
        Matrix& C_out,
        Matrix& UV_scratch,
        Matrix& VD_scratch
    ) const {
        UV_scratch.noalias() = mat.U_pi.transpose() * V_mat;
        VD_scratch.noalias() = mat.V_pi * D_mat;
        C_out = UV_scratch.cwiseProduct(VD_scratch);
    }

    // Evaluate L_p(a) = v_p^T P(a) d_p in O(S*P) via spectral Hadamard contraction when standard,
    // falling back to exact .cwiseMax(0.0) transition_matrix_into near the <= 0 cliff or on 3*S bridges.
    void eval_hadamard_class_L(
        int32_t bid,
        const MG94Matrix& mat,
        const Matrix& C_mat,
        Scalar a,
        const Matrix& V_mat,
        const Matrix& D_mat,
        Vector& L_out,
        Matrix& PD_scratch
    ) const {
        int S = gcode->num_sense_codons;
        if (D_mat.rows() == S && C_mat.rows() == S && C_mat.cols() == V_mat.cols()) {
            Vector exp_lam = (mat.eigenvalues * a).array().exp().matrix();
            L_out.noalias() = C_mat.transpose() * exp_lam;
            if (L_out.size() > 0 && L_out.minCoeff() <= 1e-13) {
                apply_node_class_transition(bid, mat, a, D_mat, PD_scratch);
                L_out = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
            }
            return;
        }
        apply_node_class_transition(bid, mat, a, D_mat, PD_scratch);
        L_out = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
    }

    Scalar reduce_pattern_ll_exact(const Vector& L_vec, Scalar log_scale_offset) const {
        Scalar ll = log_scale_offset;
        Scalar c_ll = 0.0;
        for (Eigen::Index p = 0; p < L_vec.size(); ++p) {
            Scalar Lp = L_vec(p);
            Scalar term = (Lp > 0.0) ? (pattern_weights_vec(p) * std::log(Lp)) : (pattern_weights_vec(p) * (-1e20));
            LikelihoodEngine::neumaier_acc(ll, c_ll, term);
        }
        return ll + c_ll;
    }

    Scalar reduce_pattern_ll_grid_fast(const Vector& L_vec, Scalar log_scale_offset) const {
        auto log_L = (L_vec.array() > 0.0).select(L_vec.array().max(1e-300).log(), -1e20);
        return log_scale_offset + pattern_weights_vec.dot(log_L.matrix());
    }

    // Apply single-class transition matrix P(a) (or 3-resolution block-diagonal P(a * ratio_r) for a detached Wheatstone bridge)
    void apply_node_class_transition(
        int32_t bid,
        const MG94Matrix& mat,
        Scalar a,
        const Matrix& D_mat,
        Matrix& PD_out
    ) const {
        int S = gcode->num_sense_codons;
        int32_t b_idx = detached_bridge_index(bid);
        thread_local Matrix P_tmp;
        if (b_idx < 0 || D_mat.rows() == S) {
            PD_out.resize(S, D_mat.cols());
            mat.transition_matrix_into(a, P_tmp);
            PD_out.noalias() = P_tmp * D_mat;
        } else {
            PD_out.resize(3 * S, D_mat.cols());
            auto ratios = bridge_resolution_ratios(b_idx);
            for (int r = 0; r < 3; ++r) {
                mat.transition_matrix_into(a * ratios[r], P_tmp);
                PD_out.middleRows(r * S, S).noalias() =
                    P_tmp * D_mat.middleRows(r * S, S);
            }
        }
    }

    Scalar eval_node_single_class_ll(
        int32_t bid,
        const MG94Matrix& mat,
        Scalar a,
        const Matrix& V_mat,
        const Matrix& D_mat,
        Scalar log_scale_offset,
        Matrix& PD_scratch
    ) const {
        apply_node_class_transition(bid, mat, a, D_mat, PD_scratch);
        size_t num_patterns = aln.patterns.size();
        Scalar ll = log_scale_offset;
        Scalar c_ll = 0.0;
        for (size_t p = 0; p < num_patterns; ++p) {
            Scalar Lp = V_mat.col(p).dot(PD_scratch.col(p));
            Scalar term = (Lp > 0.0) ? (pattern_weights_vec(p) * std::log(Lp)) : (pattern_weights_vec(p) * (-1e20));
            LikelihoodEngine::neumaier_acc(ll, c_ll, term);
        }
        return ll + c_ll;
    }

    Scalar eval_node_two_class_ll(
        int32_t bid,
        const MG94Matrix& mat1,
        Scalar p1,
        const MG94Matrix& mat2,
        Scalar p2,
        Scalar a,
        const Matrix& V_mat,
        const Matrix& D_mat,
        Scalar log_scale_offset,
        Matrix& PD_scratch
    ) const {
        int S = gcode->num_sense_codons;
        int32_t b_idx = detached_bridge_index(bid);
        thread_local Matrix P_mix, scratch_P;
        if (b_idx < 0 || D_mat.rows() == S) {
            PD_scratch.resize(S, D_mat.cols());
            mat1.transition_matrix_into(a, P_mix);
            P_mix *= p1;
            mat2.add_weighted_transition(p2, a, P_mix, scratch_P);
            return eval_branch_ll_from_matrices(P_mix, V_mat, D_mat, log_scale_offset, PD_scratch);
        }
        PD_scratch.resize(3 * S, D_mat.cols());
        auto ratios = bridge_resolution_ratios(b_idx);
        for (int r = 0; r < 3; ++r) {
            Scalar a_r = a * ratios[r];
            mat1.transition_matrix_into(a_r, P_mix);
            P_mix *= p1;
            mat2.add_weighted_transition(p2, a_r, P_mix, scratch_P);
            PD_scratch.middleRows(r * S, S).noalias() = P_mix * D_mat.middleRows(r * S, S);
        }
        size_t num_patterns = aln.patterns.size();
        Scalar ll = log_scale_offset;
        Scalar c_ll = 0.0;
        for (size_t p = 0; p < num_patterns; ++p) {
            Scalar Lp = V_mat.col(p).dot(PD_scratch.col(p));
            Scalar term = (Lp > 0.0) ? (pattern_weights_vec(p) * std::log(Lp)) : (pattern_weights_vec(p) * (-1e20));
            LikelihoodEngine::neumaier_acc(ll, c_ll, term);
        }
        return ll + c_ll;
    }

    Scalar eval_node_current_mixture_ll(
        int32_t bid,
        Scalar a,
        const std::vector<Scalar>& omegas,
        const std::vector<Scalar>& weights,
        const Matrix& V_mat,
        const Matrix& D_mat,
        Scalar log_scale_offset,
        Matrix& PD_scratch,
        const GTRTemplates* tmpl_override = nullptr
    ) const {
        int S = gcode->num_sense_codons;
        int32_t b_idx = detached_bridge_index(bid);
        const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
        std::vector<const MG94Matrix*> mats(omegas.size());
        for (size_t k = 0; k < omegas.size(); ++k) {
            mats[k] = &get_q_matrix_for(tmpl, omegas[k]);
        }
        Matrix P_mix(S, S), scratch_P;
        if (b_idx < 0 || D_mat.rows() == S) {
            PD_scratch.resize(S, D_mat.cols());
            P_mix.setZero();
            for (size_t k = 0; k < mats.size(); ++k) {
                mats[k]->add_weighted_transition(weights[k], a, P_mix, scratch_P);
            }
            return eval_branch_ll_from_matrices(P_mix, V_mat, D_mat, log_scale_offset, PD_scratch);
        }
        PD_scratch.resize(3 * S, D_mat.cols());
        auto ratios = bridge_resolution_ratios(b_idx);
        for (int r = 0; r < 3; ++r) {
            Scalar a_r = a * ratios[r];
            P_mix.setZero();
            for (size_t k = 0; k < mats.size(); ++k) {
                mats[k]->add_weighted_transition(weights[k], a_r, P_mix, scratch_P);
            }
            PD_scratch.middleRows(r * S, S).noalias() = P_mix * D_mat.middleRows(r * S, S);
        }
        size_t num_patterns = aln.patterns.size();
        Scalar ll = log_scale_offset;
        Scalar c_ll = 0.0;
        for (size_t p = 0; p < num_patterns; ++p) {
            Scalar Lp = V_mat.col(p).dot(PD_scratch.col(p));
            Scalar term = (Lp > 0.0) ? (pattern_weights_vec(p) * std::log(Lp)) : (pattern_weights_vec(p) * (-1e20));
            LikelihoodEngine::neumaier_acc(ll, c_ll, term);
        }
        return ll + c_ll;
    }

    // Re-estimate all 3 quartet resolution lengths (and hence the 1 : ratio_1 : ratio_2 shape)
    // for a detached Wheatstone bridge using its [3*S x num_patterns] cavity (V_mat, D_mat)
    Scalar refine_bridge_resolution_lengths(
        int32_t b_idx,
        std::vector<Scalar>& alphas,
        const std::vector<std::vector<Scalar>>& omegas,
        const std::vector<std::vector<Scalar>>& weights,
        const Matrix& V_mat,
        const Matrix& D_mat,
        Scalar log_scale_offset,
        Scalar cur_ll,
        const GTRTemplates* tmpl_override = nullptr
    ) {
        if (b_idx < 0 || static_cast<size_t>(b_idx) >= tree.bridges.size()) return cur_ll;
        auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
        int32_t bid = wb.bridge_node_id;
        if (bid < 0 || bid == wb.hub_node_id || static_cast<size_t>(bid) >= alphas.size()) return cur_ll;
        int S = gcode->num_sense_codons;
        if (V_mat.rows() != 3 * S || D_mat.rows() != 3 * S) return cur_ll;

        size_t num_patterns = aln.patterns.size();
        auto ratios = bridge_resolution_ratios(b_idx);
        Scalar a_base = std::max(alphas[bid], Scalar(1e-6));
        std::array<Scalar, 3> a_res = {
            std::max(a_base * ratios[0], Scalar(1e-6)),
            std::max(a_base * ratios[1], Scalar(1e-6)),
            std::max(a_base * ratios[2], Scalar(1e-6))
        };

        const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
        std::vector<const MG94Matrix*> mats(omegas[bid].size());
        for (size_t k = 0; k < omegas[bid].size(); ++k) {
            mats[k] = &get_q_matrix_for(tmpl, omegas[bid][k]);
        }

        Matrix P_mix_r(S, S), scratch_P;
        auto eval_res_contrib = [&](int r, Scalar a_r, Vector& contrib_out, Matrix& PD_r) {
            P_mix_r.setZero();
            for (size_t k = 0; k < mats.size(); ++k) {
                mats[k]->add_weighted_transition(weights[bid][k], a_r, P_mix_r, scratch_P);
            }
            PD_r.noalias() = P_mix_r * D_mat.middleRows(r * S, S);
            for (size_t p = 0; p < num_patterns; ++p) {
                contrib_out(static_cast<Eigen::Index>(p)) =
                    V_mat.block(r * S, static_cast<Eigen::Index>(p), S, 1).col(0).dot(PD_r.col(static_cast<Eigen::Index>(p)));
            }
        };

        std::array<Vector, 3> contrib;
        Matrix PD_r(S, num_patterns);
        for (int r = 0; r < 3; ++r) {
            contrib[r] = Vector::Zero(num_patterns);
            if (wb.weights[r] > 1e-12) {
                eval_res_contrib(r, a_res[r], contrib[r], PD_r);
            }
        }

        Vector L_other(num_patterns), contrib_cand(num_patterns);
        for (int r = 0; r < 3; ++r) {
            if (wb.weights[r] <= 1e-12) continue;
            L_other.setZero();
            for (int r_o = 0; r_o < 3; ++r_o) {
                if (r_o != r && wb.weights[r_o] > 1e-12) {
                    L_other += contrib[r_o];
                }
            }
            auto obj_r = [&](Scalar cand_a_r) -> Scalar {
                eval_res_contrib(r, cand_a_r, contrib_cand, PD_r);
                Scalar ll = log_scale_offset;
                Scalar c_ll = 0.0;
                for (size_t p = 0; p < num_patterns; ++p) {
                    Scalar Lp = L_other(static_cast<Eigen::Index>(p)) + contrib_cand(static_cast<Eigen::Index>(p));
                    Scalar term = (Lp > 0.0) ? (pattern_weights_vec(p) * std::log(Lp)) : (pattern_weights_vec(p) * (-1e20));
                    LikelihoodEngine::neumaier_acc(ll, c_ll, term);
                }
                return -(ll + c_ll);
            };
            Scalar init_ar = std::clamp(a_res[r], Scalar(1e-5), Scalar(20.0));
            auto [best_ar, best_f] = Brent1D::minimize(obj_r, 1e-6, init_ar, 50.0, 1e-5, 64);
            if (-best_f >= cur_ll) {
                a_res[r] = best_ar;
                eval_res_contrib(r, a_res[r], contrib[r], PD_r);
                cur_ll = -best_f;
            }
        }

        Scalar syn_to_bl = std::max(tmpl.syn_scale_factor, Scalar(0.1)) / 3.0;
        alphas[bid] = std::max(a_res[0], Scalar(1e-6));
        for (int r = 0; r < 3; ++r) {
            wb.branch_lengths[r] = std::max(a_res[r] * syn_to_bl, Scalar(1e-8));
        }
        if (static_cast<size_t>(bid) < tree.nodes.size()) {
            tree.nodes[bid].branch_length = wb.branch_lengths[0];
        }
        return cur_ll;
    }

    // Extract 3-resolution stacked [3*S x B] cavity matrices for a detached Wheatstone bridge
    void extract_bridge_cavity_tile(
        int32_t b_idx,
        size_t p_start,
        size_t B,
        const LikelihoodEngine::BatchedInsideOutsideWorkspace& ws,
        Matrix& V_bridge_out,
        Matrix& D_bridge_out
    ) const {
        int S = gcode->num_sense_codons;
        const auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
        int32_t uid = wb.hub_node_id;
        int32_t id_A = wb.children[0];
        int32_t id_B = wb.children[1];
        int32_t id_C = wb.children[2];

        auto M_A = ws.P_D[id_A].leftCols(B);
        auto M_B = ws.P_D[id_B].leftCols(B);
        auto M_C = ws.P_D[id_C].leftCols(B);
        Matrix U_boosted = ws.U[uid].leftCols(B);
        for (Eigen::Index b = 0; b < static_cast<Eigen::Index>(B); ++b) {
            int net_boost = ws.boost_counts(uid, b);
            while (net_boost > 0) {
                U_boosted.col(b) *= hyphy::core::kLikelihoodScalerUp;
                net_boost--;
            }
            while (net_boost < 0) {
                U_boosted.col(b) *= hyphy::core::kLikelihoodScalerDown;
                net_boost++;
            }
        }

        // Resolution 0: (A, B) | C
        D_bridge_out.block(0, p_start, S, B).array() = M_A.array() * M_B.array();
        V_bridge_out.block(0, p_start, S, B).array() = wb.weights[0] * (U_boosted.array() * M_C.array());

        // Resolution 1: (A, C) | B
        D_bridge_out.block(S, p_start, S, B).array() = M_A.array() * M_C.array();
        V_bridge_out.block(S, p_start, S, B).array() = wb.weights[1] * (U_boosted.array() * M_B.array());

        // Resolution 2: (B, C) | A
        D_bridge_out.block(2 * S, p_start, S, B).array() = M_B.array() * M_C.array();
        V_bridge_out.block(2 * S, p_start, S, B).array() = wb.weights[2] * (U_boosted.array() * M_A.array());
    }

    // Exact O(B * P * S^2) incremental Euler-tour DFS Gauss-Seidel cavity sweep (trees without bridges).
    // Visits every branch in top-down Euler order, providing exact updated cavity (V, D, log_scale_offset)
    // reflecting all prior branch updates without full-tree IO recomputation.
    template <typename OptimizeBranchFn>
    Scalar sweep_cavity_dfs(
        std::vector<Matrix>& P_b,
        OptimizeBranchFn&& opt_fn
    ) const {
        const int S = gcode->num_sense_codons;
        const size_t num_patterns = aln.patterns.size();
        const size_t num_nodes = tree.num_nodes();
        if (num_nodes == 0 || num_patterns == 0 || tree.root_id < 0) {
            return 0.0;
        }

        const Scalar S_LO = 1e-50;
        const Scalar S_HI = 1e50;
        const Scalar S_UP = 1e100;
        const Scalar S_DN = 1e-100;
        const Scalar LOG_S = 100.0 * std::log(10.0);

        auto normalize_cols = [&](Matrix& M, Eigen::RowVectorXd& log_scale) {
            const Eigen::Index n_cols = M.cols();
            for (Eigen::Index p = 0; p < n_cols; ++p) {
                Scalar m = M.col(p).maxCoeff();
                if (m <= 0.0) continue;
                int down_cnt = 0;
                while (m > S_HI) {
                    M.col(p) *= S_DN;
                    m *= S_DN;
                    down_cnt++;
                }
                if (down_cnt > 0) log_scale(p) += down_cnt * LOG_S;
                int up_cnt = 0;
                while (m < S_LO && m > 0.0) {
                    M.col(p) *= S_UP;
                    m *= S_UP;
                    up_cnt++;
                }
                if (up_cnt > 0) log_scale(p) -= up_cnt * LOG_S;
            }
        };

        struct CavityDFSWorkspace {
            std::vector<Matrix> D;
            std::vector<Matrix> P_D;
            std::vector<Matrix> U;
            std::vector<Eigen::RowVectorXd> d_scale;
            std::vector<Eigen::RowVectorXd> pd_scale;
            std::vector<Eigen::RowVectorXd> u_scale;
            std::vector<std::vector<Matrix>> suff_by_depth;
            std::vector<std::vector<Eigen::RowVectorXd>> suff_scale_by_depth;
            std::vector<Matrix> pref_by_depth;
            std::vector<Eigen::RowVectorXd> pref_scale_by_depth;
            Matrix V_cid;
            Eigen::RowVectorXd v_scale;
            Vector row_sum_scratch;

            void init(size_t num_nodes, int S, size_t num_patterns) {
                if (D.size() != num_nodes || (num_nodes > 0 && (D[0].rows() != S || static_cast<size_t>(D[0].cols()) != num_patterns))) {
                    D.assign(num_nodes, Matrix::Zero(S, num_patterns));
                    P_D.assign(num_nodes, Matrix::Zero(S, num_patterns));
                    U.resize(num_nodes);
                    d_scale.assign(num_nodes, Eigen::RowVectorXd::Zero(num_patterns));
                    pd_scale.assign(num_nodes, Eigen::RowVectorXd::Zero(num_patterns));
                    u_scale.assign(num_nodes, Eigen::RowVectorXd::Zero(num_patterns));
                    V_cid.resize(S, num_patterns);
                    v_scale.resize(num_patterns);
                    row_sum_scratch.resize(S);
                    suff_by_depth.assign(num_nodes, {});
                    suff_scale_by_depth.assign(num_nodes, {});
                    pref_by_depth.assign(num_nodes, Matrix());
                    pref_scale_by_depth.assign(num_nodes, Eigen::RowVectorXd());
                } else {
                    for (size_t i = 0; i < num_nodes; ++i) {
                        d_scale[i].setZero();
                        pd_scale[i].setZero();
                        u_scale[i].setZero();
                    }
                }
            }
        };
        thread_local CavityDFSWorkspace tl_dfs;
        tl_dfs.init(num_nodes, S, num_patterns);
        auto& D = tl_dfs.D;
        auto& P_D = tl_dfs.P_D;
        auto& U = tl_dfs.U;
        auto& d_scale = tl_dfs.d_scale;
        auto& pd_scale = tl_dfs.pd_scale;
        auto& u_scale = tl_dfs.u_scale;
        auto& row_sum_scratch = tl_dfs.row_sum_scratch;

        // 1. Initial bottom-up Inside pass
        for (int32_t nid : tree.post_order) {
            const auto& node = tree.nodes[nid];
            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[nid];
                for (size_t p = 0; p < num_patterns; ++p) {
                    auto col = D[nid].col(static_cast<Eigen::Index>(p));
                    LikelihoodEngine::init_leaf_likelihood(aln.patterns[p], t_idx, S, col);
                }
                d_scale[nid].setZero();
                if (nid != tree.root_id) {
                    LikelihoodEngine::compute_leaf_P_D_batch(
                        P_b[nid], aln, 0, static_cast<Eigen::Index>(num_patterns),
                        t_idx, S, P_D[nid], row_sum_scratch
                    );
                    pd_scale[nid].setZero();
                    normalize_cols(P_D[nid], pd_scale[nid]);
                }
            } else {
                const auto& ch = node.children;
                if (ch.empty()) {
                    D[nid].setOnes();
                    d_scale[nid].setZero();
                } else {
                    D[nid] = P_D[ch[0]];
                    d_scale[nid] = pd_scale[ch[0]];
                    for (size_t i = 1; i < ch.size(); ++i) {
                        D[nid].array() *= P_D[ch[i]].array();
                        d_scale[nid] += pd_scale[ch[i]];
                        normalize_cols(D[nid], d_scale[nid]);
                    }
                }
                if (nid != tree.root_id) {
                    P_D[nid].noalias() = P_b[nid] * D[nid];
                    pd_scale[nid] = d_scale[nid];
                    normalize_cols(P_D[nid], pd_scale[nid]);
                }
            }
        }

        // 2. Top-down Euler-tour DFS sweep maintaining exact Gauss-Seidel cavities
        U[tree.root_id] = codon_freqs.replicate(1, num_patterns);
        u_scale[tree.root_id].setZero();

        auto& V_cid = tl_dfs.V_cid;
        auto& v_scale = tl_dfs.v_scale;

        auto dfs = [&](auto& self, int32_t uid, size_t depth) -> void {
            const auto& ch = tree.nodes[uid].children;
            const size_t K_ch = ch.size();
            if (K_ch == 0) return;

            if (tl_dfs.suff_by_depth.size() <= depth) {
                tl_dfs.suff_by_depth.resize(depth + 1);
                tl_dfs.suff_scale_by_depth.resize(depth + 1);
                tl_dfs.pref_by_depth.resize(depth + 1);
                tl_dfs.pref_scale_by_depth.resize(depth + 1);
            }
            auto& suff = tl_dfs.suff_by_depth[depth];
            auto& suff_scale = tl_dfs.suff_scale_by_depth[depth];
            if (suff.size() < K_ch) {
                suff.resize(K_ch);
                suff_scale.resize(K_ch);
            }
            if (K_ch >= 2) {
                suff[K_ch - 1] = P_D[ch[K_ch - 1]];
                suff_scale[K_ch - 1] = pd_scale[ch[K_ch - 1]];
                for (size_t idx = K_ch - 2; idx >= 1; --idx) {
                    suff[idx].resize(S, num_patterns);
                    suff[idx].array() = suff[idx + 1].array() * P_D[ch[idx]].array();
                    suff_scale[idx] = suff_scale[idx + 1] + pd_scale[ch[idx]];
                    normalize_cols(suff[idx], suff_scale[idx]);
                }
            }

            auto& pref = tl_dfs.pref_by_depth[depth];
            auto& pref_scale = tl_dfs.pref_scale_by_depth[depth];
            pref = U[uid];
            pref_scale = u_scale[uid];
            bool any_child_updated = false;

            for (size_t idx = 0; idx < K_ch; ++idx) {
                int32_t cid = ch[idx];
                if (idx + 1 < K_ch) {
                    V_cid.array() = pref.array() * suff[idx + 1].array();
                    v_scale = pref_scale + suff_scale[idx + 1];
                    normalize_cols(V_cid, v_scale);
                } else {
                    V_cid = pref;
                    v_scale = pref_scale;
                }

                Scalar log_scale_offset = 0.0;
                Scalar c_off = 0.0;
                for (size_t p = 0; p < num_patterns; ++p) {
                    const Eigen::Index ep = static_cast<Eigen::Index>(p);
                    LikelihoodEngine::neumaier_acc(log_scale_offset, c_off, pattern_weights_vec(ep) * (v_scale(ep) + d_scale[cid](ep)));
                }
                log_scale_offset += c_off;

                bool modified = false;
                if (is_active_absrel_branch(cid)) {
                    opt_fn(cid, V_cid, D[cid], log_scale_offset, P_b[cid], modified);
                }

                const bool recurse = (!tree.nodes[cid].is_leaf && !tree.nodes[cid].children.empty());
                if (recurse) {
                    U[cid].resize(S, num_patterns);
                    U[cid].noalias() = P_b[cid].transpose() * V_cid;
                    u_scale[cid] = v_scale;
                    normalize_cols(U[cid], u_scale[cid]);
                    self(self, cid, depth + 1);
                }

                if (modified || recurse) {
                    any_child_updated = true;
                    if (tree.nodes[cid].is_leaf) {
                        LikelihoodEngine::compute_leaf_P_D_batch(
                            P_b[cid], aln, 0, static_cast<Eigen::Index>(num_patterns),
                            leaf_to_taxon[cid], S, P_D[cid], row_sum_scratch
                        );
                    } else {
                        P_D[cid].noalias() = P_b[cid] * D[cid];
                    }
                    pd_scale[cid] = d_scale[cid];
                    normalize_cols(P_D[cid], pd_scale[cid]);
                }

                if (idx + 1 < K_ch) {
                    pref.array() *= P_D[cid].array();
                    pref_scale += pd_scale[cid];
                    normalize_cols(pref, pref_scale);
                }
            }

            if (any_child_updated) {
                D[uid] = P_D[ch[0]];
                d_scale[uid] = pd_scale[ch[0]];
                for (size_t i = 1; i < K_ch; ++i) {
                    D[uid].array() *= P_D[ch[i]].array();
                    d_scale[uid] += pd_scale[ch[i]];
                    normalize_cols(D[uid], d_scale[uid]);
                }
            }
        };

        dfs(dfs, tree.root_id, 0);

        Vector root_L = D[tree.root_id].transpose() * codon_freqs;
        Scalar total_ll = 0.0;
        Scalar c_ll = 0.0;
        for (size_t p = 0; p < num_patterns; ++p) {
            const Eigen::Index ep = static_cast<Eigen::Index>(p);
            Scalar Lp = root_L(ep);
            Scalar term = (Lp > 0.0)
                ? pattern_weights_vec(ep) * (std::log(Lp) + d_scale[tree.root_id](ep))
                : pattern_weights_vec(ep) * (-1e20);
            LikelihoodEngine::neumaier_acc(total_ll, c_ll, term);
        }
        return total_ll + c_ll;
    }

    // Zero-allocation helper to compute V_mat [S x P] (or [3*S x P] for detached bridges), D_mat, and log_scale_offset for a single branch
    void compute_branch_context_matrices(
        int32_t bid,
        const std::vector<Matrix>& P_branches,
        Matrix& V_mat,
        Matrix& D_mat,
        Scalar& log_scale_offset,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) const {
        int S = gcode->num_sense_codons;
        size_t num_patterns = aln.patterns.size();
        size_t num_nodes = tree.num_nodes();
        int32_t b_idx = detached_bridge_index(bid);
        int rows_needed = (b_idx >= 0) ? (3 * S) : S;
        V_mat.resize(rows_needed, num_patterns);
        D_mat.resize(rows_needed, num_patterns);
        std::vector<Scalar> scale_offsets(num_patterns, 0.0);

        std::vector<std::array<Matrix, 3>> local_P_bridges;
        const std::vector<std::array<Matrix, 3>>* P_br_ptr = P_bridges;
        if (P_br_ptr == nullptr && !tree.bridges.empty()) {
            local_P_bridges = compute_all_bridge_transition_matrices();
            P_br_ptr = &local_P_bridges;
        }

#ifdef _OPENMP
        const bool in_par = omp_in_parallel();
#else
        const bool in_par = false;
#endif
        int n_threads = in_par ? 1 : LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
        (void)n_threads;
        constexpr size_t B_TILE = 256;
        size_t num_tiles = (num_patterns + B_TILE - 1) / B_TILE;

        #pragma omp parallel num_threads(n_threads) if(n_threads > 1)
        {
            thread_local LikelihoodEngine::BatchedInsideOutsideWorkspace ws;
            ws.init(num_nodes, S, std::min(num_patterns, B_TILE));

            #pragma omp for schedule(static)
            for (size_t t = 0; t < num_tiles; ++t) {
                size_t p_start = t * B_TILE;
                size_t p_end = std::min(p_start + B_TILE, num_patterns);
                size_t B = p_end - p_start;
                LikelihoodEngine::compute_inside_outside_batch_in_place(
                    tree, aln, p_start, p_end, leaf_to_taxon, P_branches, codon_freqs, S, ws, P_br_ptr
                );
                if (b_idx >= 0) {
                    extract_bridge_cavity_tile(b_idx, p_start, B, ws, V_mat, D_mat);
                } else {
                    V_mat.middleCols(p_start, B) = ws.V[bid].leftCols(B);
                    D_mat.middleCols(p_start, B) = ws.D[bid].leftCols(B);
                }
                for (size_t b = 0; b < B; ++b) {
                    size_t p = p_start + b;
                    if (ws.likelihood(b) > 0.0) {
                        scale_offsets[p] = LikelihoodEngine::pattern_weight(aln.patterns[p]) * (ws.log_likelihood(b) - std::log(ws.likelihood(b)));
                    }
                }
            }
        }

        log_scale_offset = LikelihoodEngine::neumaier_sum(scale_offsets);
    }

    // Phase 1: Fit GTR
    void fit_gtr() {
        GTRFitter gtr_fitter(tree, aln);
        auto gtr_res = gtr_fitter.fit();
        gtr_params = gtr_res.params;
        gtr_log_l = gtr_res.log_likelihood;
        gtr_aicc = gtr_res.aicc;
        tree.bridges = gtr_res.tree.bridges;

        compute_syn_scale();

        // Initialize branch alpha using nucleotide branch lengths
        for (const auto& node : gtr_res.tree.nodes) {
            if (static_cast<size_t>(node.id) < tree.nodes.size()) {
                tree.nodes[node.id].branch_length = node.branch_length;
            }
            if (node.id != tree.root_id) {
                // Initial conversion from nucleotide substitutions to synonymous time
                Scalar bl = std::max(node.branch_length, 1e-4);
                branch_alpha[node.id] = bl * (3.0 / std::max(syn_scale_factor, 0.1));
                branch_omegas[node.id] = {0.3};
                branch_weights[node.id] = {1.0};
            }
        }
    }

    // Phase 2: Fit Baseline MG94xREV Model (each branch has 1 omega)
    ABSRELFitSummary fit_baseline(
        int max_cycles = 8,
        bool show_progress = false,
        bool force_progress = false,
        std::function<void(const std::string&, double)> progress_cb = nullptr
    ) {
        int S = gcode->num_sense_codons;
        size_t num_patterns = aln.patterns.size();
        size_t num_nodes = tree.num_nodes();

        std::vector<int32_t> branch_ids;
        branch_ids.reserve(num_nodes);
        for (const auto& node : tree.nodes) {
            if (is_active_absrel_branch(node.id)) {
                branch_ids.push_back(node.id);
            }
        }
        size_t num_branches = branch_ids.size();

        std::unique_ptr<ProgressBar> pbar_p2;
        if (show_progress && (force_progress || ProgressBar::is_terminal())) {
            pbar_p2 = std::make_unique<ProgressBar>(
                max_cycles * num_branches,
                "[aBSREL] Baseline Model",
                "branches",
                force_progress,
                ProgressBar::Style::SmoothBlocks
            );
        }

        std::vector<Matrix> P_branches = compute_all_branch_transition_matrices();
        Scalar prev_ll = compute_tree_log_likelihood(P_branches);

        std::vector<Matrix> V_all(num_nodes);
        std::vector<Matrix> D_all(num_nodes);
        for (int32_t bid : branch_ids) {
            int rows_needed = (detached_bridge_index(bid) >= 0) ? (3 * S) : S;
            V_all[bid] = Matrix::Zero(rows_needed, num_patterns);
            D_all[bid] = Matrix::Zero(rows_needed, num_patterns);
        }

        for (int cycle = 0; cycle < max_cycles; ++cycle) {
            // 1. Batched GEMM Inside-Outside pass for all patterns across entire tree
            std::vector<std::array<Matrix, 3>> P_bridges = compute_all_bridge_transition_matrices();
            const auto* P_bridges_ptr = tree.bridges.empty() ? nullptr : &P_bridges;
#ifdef _OPENMP
            const bool in_par_p2 = omp_in_parallel();
#else
            const bool in_par_p2 = false;
#endif
            int io_threads = in_par_p2 ? 1 : LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
            (void)io_threads;
            constexpr size_t B_TILE = 256;
            size_t num_tiles = (num_patterns + B_TILE - 1) / B_TILE;

            #pragma omp parallel num_threads(io_threads) if(io_threads > 1)
            {
                thread_local LikelihoodEngine::BatchedInsideOutsideWorkspace ws;
                ws.init(num_nodes, S, std::min(num_patterns, B_TILE));

                #pragma omp for schedule(static)
                for (size_t t = 0; t < num_tiles; ++t) {
                    size_t p_start = t * B_TILE;
                    size_t p_end = std::min(p_start + B_TILE, num_patterns);
                    size_t B = p_end - p_start;
                    LikelihoodEngine::compute_inside_outside_batch_in_place(
                        tree, aln, p_start, p_end, leaf_to_taxon, P_branches, codon_freqs, S, ws, P_bridges_ptr
                    );
                    for (int32_t bid : branch_ids) {
                        int32_t b_idx = detached_bridge_index(bid);
                        if (b_idx >= 0) {
                            extract_bridge_cavity_tile(b_idx, p_start, B, ws, V_all[bid], D_all[bid]);
                        } else {
                            V_all[bid].middleCols(p_start, B) = ws.V[bid].leftCols(B);
                            D_all[bid].middleCols(p_start, B) = ws.D[bid].leftCols(B);
                        }
                    }
                }
            }

            std::vector<Scalar> new_alpha(num_nodes);
            std::vector<Scalar> new_omega(num_nodes);

            // 2. Parallel branch optimization using cached Inside-Outside context matrices
            int br_threads = in_par_p2 ? 1 : LikelihoodEngine::optimal_omp_threads(branch_ids.size(), 2);
            (void)br_threads;
            #pragma omp parallel num_threads(br_threads) if(br_threads > 1)
            {
                Matrix PD_scratch;
                Matrix UV_scratch, VD_scratch, C_cached;
                Vector L_tmp;
                #pragma omp for schedule(static)
                for (size_t bi = 0; bi < branch_ids.size(); ++bi) {
                    int32_t bid = branch_ids[bi];
                    const auto& node = tree.nodes[bid];
                    const bool is_std = (detached_bridge_index(bid) < 0 && D_all[bid].rows() == S);
                    Scalar last_w = -1.0, prev_w = -1.0;
                    bool has_C = false;

                    auto branch_obj = [&](Scalar log_alpha, Scalar log_omega) -> Scalar {
                        Scalar cur_alpha = std::exp(log_alpha);
                        Scalar cur_omega = std::exp(log_omega);
                        if (cur_alpha > 50.0 || cur_omega > 5000.0) return 1e20;

                        const MG94Matrix& mat = get_q_matrix(cur_omega);
                        if (is_std) {
                            if (has_C && cur_omega == last_w) {
                                eval_hadamard_class_L(bid, mat, C_cached, cur_alpha, V_all[bid], D_all[bid], L_tmp, PD_scratch);
                                return -reduce_pattern_ll_exact(L_tmp, 0.0);
                            }
                            if (cur_omega == prev_w || static_cast<int>(2 * num_patterns) <= S) {
                                compute_spectral_hadamard(mat, V_all[bid], D_all[bid], C_cached, UV_scratch, VD_scratch);
                                last_w = cur_omega;
                                has_C = true;
                                eval_hadamard_class_L(bid, mat, C_cached, cur_alpha, V_all[bid], D_all[bid], L_tmp, PD_scratch);
                                return -reduce_pattern_ll_exact(L_tmp, 0.0);
                            }
                            prev_w = cur_omega;
                        }
                        return -eval_node_single_class_ll(bid, mat, cur_alpha, V_all[bid], D_all[bid], 0.0, PD_scratch);
                    };

                    Scalar init_log_alpha = std::log(std::clamp(branch_alpha[bid], 1e-4, 20.0));
                    Scalar init_log_omega = std::log(std::clamp(branch_omegas[bid][0], 1e-3, 50.0));

                    auto opt_res = NelderMead2D::minimize(branch_obj, init_log_alpha, init_log_omega, -10.0, 10.0, 1e-4, 80);
                    new_alpha[bid] = std::exp(opt_res.a);
                    new_omega[bid] = std::exp(opt_res.b);

                    if (pbar_p2) {
                        pbar_p2->tick();
                        std::ostringstream ss;
                        ss << node.name << " (c" << (cycle + 1) << "/" << max_cycles << " w=" << std::fixed << std::setprecision(2) << new_omega[bid] << ")";
                        pbar_p2->set_status(ss.str());
                    }
                }
            }

            // F-052: Monotonicity guard on Jacobi update (damped log-space backtracking, then Gauss-Seidel fallback)
            std::vector<Scalar> prev_alpha = branch_alpha;
            std::vector<Scalar> prev_omega_0(num_nodes, 0.5);
            for (int32_t bid : branch_ids) {
                prev_omega_0[bid] = branch_omegas[bid][0];
            }

            Scalar cur_ll = -std::numeric_limits<Scalar>::infinity();
            Scalar step = 1.0;
            bool accepted = false;
            for (int ls = 0; ls < 5; ++ls) {
                for (int32_t bid : branch_ids) {
                    Scalar la_prev = std::log(std::max(1e-8, prev_alpha[bid]));
                    Scalar lw_prev = std::log(std::max(1e-8, prev_omega_0[bid]));
                    Scalar la_new = std::log(std::max(1e-8, new_alpha[bid]));
                    Scalar lw_new = std::log(std::max(1e-8, new_omega[bid]));
                    branch_alpha[bid] = std::exp(la_prev + step * (la_new - la_prev));
                    branch_omegas[bid][0] = std::exp(lw_prev + step * (lw_new - lw_prev));
                    branch_weights[bid][0] = 1.0;
                }
                P_branches = compute_all_branch_transition_matrices();
                cur_ll = compute_tree_log_likelihood(P_branches);
                if (cur_ll >= prev_ll) {
                    accepted = true;
                    break;
                }
                step *= 0.5;
            }
            if (!accepted) {
                // Roll back Jacobi step and perform an exact Gauss-Seidel sweep so Phase 2 continues making monotone progress
                for (int32_t bid : branch_ids) {
                    branch_alpha[bid] = prev_alpha[bid];
                    branch_omegas[bid][0] = prev_omega_0[bid];
                    branch_weights[bid][0] = 1.0;
                }
                P_branches = compute_all_branch_transition_matrices();
                cur_ll = prev_ll;
                if (tree.bridges.empty()) {
                    Matrix PD_gs;
                    cur_ll = sweep_cavity_dfs(P_branches, [&](int32_t bid, const Matrix& V_gs, const Matrix& D_gs, Scalar gs_offset, Matrix& P_b_slot, bool& modified) {
                        auto gs_obj = [&](Scalar log_alpha, Scalar log_omega) -> Scalar {
                            Scalar ca = std::exp(log_alpha);
                            Scalar cw = std::exp(log_omega);
                            if (ca > 50.0 || cw > 5000.0) return 1e20;
                            const MG94Matrix& mat = get_q_matrix(cw);
                            return -eval_node_single_class_ll(bid, mat, ca, V_gs, D_gs, gs_offset, PD_gs);
                        };
                        Scalar init_la = std::log(std::clamp(branch_alpha[bid], 1e-4, 20.0));
                        Scalar init_lw = std::log(std::clamp(branch_omegas[bid][0], 1e-3, 50.0));
                        auto opt_gs = NelderMead2D::minimize(gs_obj, init_la, init_lw, -10.0, 10.0, 1e-4, 60);
                        if (-opt_gs.f >= cur_ll) {
                            branch_alpha[bid] = std::exp(opt_gs.a);
                            branch_omegas[bid][0] = std::exp(opt_gs.b);
                            get_q_matrix(branch_omegas[bid][0]).transition_matrix_into(branch_alpha[bid], P_b_slot);
                            cur_ll = -opt_gs.f;
                            modified = true;
                        }
                    });
                } else {
                    Matrix V_gs, D_gs, PD_gs;
                    for (int32_t bid : branch_ids) {
                        Scalar gs_offset = 0.0;
                        compute_branch_context_matrices(bid, P_branches, V_gs, D_gs, gs_offset);
                        auto gs_obj = [&](Scalar log_alpha, Scalar log_omega) -> Scalar {
                            Scalar ca = std::exp(log_alpha);
                            Scalar cw = std::exp(log_omega);
                            if (ca > 50.0 || cw > 5000.0) return 1e20;
                            const MG94Matrix& mat = get_q_matrix(cw);
                            return -eval_node_single_class_ll(bid, mat, ca, V_gs, D_gs, gs_offset, PD_gs);
                        };
                        Scalar init_la = std::log(std::clamp(branch_alpha[bid], 1e-4, 20.0));
                        Scalar init_lw = std::log(std::clamp(branch_omegas[bid][0], 1e-3, 50.0));
                        auto opt_gs = NelderMead2D::minimize(gs_obj, init_la, init_lw, -10.0, 10.0, 1e-4, 60);
                        if (-opt_gs.f >= cur_ll) {
                            branch_alpha[bid] = std::exp(opt_gs.a);
                            branch_omegas[bid][0] = std::exp(opt_gs.b);
                            get_q_matrix(branch_omegas[bid][0]).transition_matrix_into(branch_alpha[bid], P_branches[bid]);
                            cur_ll = -opt_gs.f;
                        }
                    }
                }
            }

            // Re-estimate per-resolution lengths (1 : ratio_1 : ratio_2 shape) for any detached Wheatstone bridge
            if (!tree.bridges.empty()) {
                Matrix V_br, D_br;
                for (size_t b = 0; b < tree.bridges.size(); ++b) {
                    int32_t bid = tree.bridges[b].bridge_node_id;
                    if (bid >= 0 && bid != tree.bridges[b].hub_node_id && is_active_absrel_branch(bid)) {
                        Scalar br_offset = 0.0;
                        compute_branch_context_matrices(bid, P_branches, V_br, D_br, br_offset);
                        cur_ll = refine_bridge_resolution_lengths(
                            static_cast<int32_t>(b), branch_alpha, branch_omegas, branch_weights,
                            V_br, D_br, br_offset, cur_ll
                        );
                        get_q_matrix(branch_omegas[bid][0]).transition_matrix_into(branch_alpha[bid], P_branches[bid]);
                    }
                }
            }

            if (progress_cb) {
                double cycle_frac = static_cast<double>(cycle + 1) / static_cast<double>(max_cycles);
                progress_cb("Phase 2: Baseline Model (cycle " + std::to_string(cycle + 1) + "/" + std::to_string(max_cycles) + ")", 0.20 + 0.20 * cycle_frac);
            }

            if (std::abs(cur_ll - prev_ll) < 1e-3) {
                prev_ll = cur_ll;
                break;
            }
            prev_ll = cur_ll;
        }

        size_t baseline_params = 5 + 9 + 2 * num_branches;
        Scalar baseline_aicc = compute_aicc(prev_ll, baseline_params);

        if (pbar_p2) {
            pbar_p2->set_total(pbar_p2->completed());
            std::ostringstream summary;
            summary << "Baseline fit complete: lnL = " << std::fixed << std::setprecision(2) << prev_ll
                    << " (AICc = " << baseline_aicc << ")";
            pbar_p2->finish(summary.str());
        }

        return {prev_ll, baseline_params, baseline_aicc};
    }

    // Optimize a single branch for M rate classes using local Inside-Outside cache
    // Returns: {best_log_l, best_omegas, best_weights, best_alpha}
    struct LocalBranchFit {
        Scalar log_l = -1e20;
        std::vector<Scalar> omegas;
        std::vector<Scalar> weights;
        Scalar alpha = 0.01;
    };

    LocalBranchFit optimize_branch_mixture_mat(
        int32_t bid,
        int M,
        const Matrix& V_mat,
        const Matrix& D_mat,
        bool constrain_null = false,
        Scalar override_alpha = -1.0,
        const std::vector<Scalar>* override_omegas = nullptr,
        const std::vector<Scalar>* override_weights = nullptr,
        Scalar log_scale_offset = 0.0,
        const GTRTemplates* tmpl_override = nullptr,
        bool skip_cold_grid = false
    ) const {
        const int S = gcode->num_sense_codons;
        const size_t num_patterns = aln.patterns.size();
        const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
        Scalar cur_alpha = (override_alpha > 0.0) ? override_alpha : std::max(1e-5, branch_alpha[bid]);
        const auto& cur_omegas = (override_omegas != nullptr) ? *override_omegas : branch_omegas[bid];
        const auto& cur_weights = (override_weights != nullptr) ? *override_weights : branch_weights[bid];

        if (M >= 3) {
            LocalBranchFit res;
            res.log_l = -1e20;
            return res;
        }

        const bool is_std = (detached_bridge_index(bid) < 0 && D_mat.rows() == S);
        Matrix PD_scratch(D_mat.rows(), num_patterns);
        Matrix UV_scratch, VD_scratch;
        Vector L1_tmp, L2_tmp, Lp_scratch(num_patterns);

        // Small 4-entry Hadamard contraction LRU cache for repeating/fixed omegas inside a single branch fit
        struct HadamardSlot {
            bool valid = false;
            Scalar omega = 0.0;
            uint64_t tick = 0;
            const MG94Matrix* mat = nullptr;
            Matrix C;
        };
        constexpr size_t HC_CAP = 6;
        std::array<HadamardSlot, HC_CAP> hc_slots{};
        uint64_t hc_clock = 0;

        auto get_or_build_C = [&](Scalar w, const MG94Matrix& mat) -> const Matrix* {
            if (!is_std) return nullptr;
            size_t free_i = HC_CAP;
            size_t vic_i = 0;
            for (size_t i = 0; i < HC_CAP; ++i) {
                if (!hc_slots[i].valid) {
                    if (free_i == HC_CAP) free_i = i;
                    continue;
                }
                if (hc_slots[i].omega == w && hc_slots[i].mat == &mat) {
                    hc_slots[i].tick = ++hc_clock;
                    return &hc_slots[i].C;
                }
                if (hc_slots[i].tick < hc_slots[vic_i].tick) vic_i = i;
            }
            HadamardSlot& dst = hc_slots[(free_i < HC_CAP) ? free_i : vic_i];
            dst.valid = true;
            dst.omega = w;
            dst.mat = &mat;
            dst.tick = ++hc_clock;
            compute_spectral_hadamard(mat, V_mat, D_mat, dst.C, UV_scratch, VD_scratch);
            return &dst.C;
        };

        auto find_cached_C = [&](Scalar w, const MG94Matrix& mat) -> const Matrix* {
            if (!is_std) return nullptr;
            for (size_t i = 0; i < HC_CAP; ++i) {
                if (hc_slots[i].valid && hc_slots[i].omega == w && hc_slots[i].mat == &mat) {
                    hc_slots[i].tick = ++hc_clock;
                    return &hc_slots[i].C;
                }
            }
            return nullptr;
        };

        if (M == 1) {
            const MG94Matrix& mat_w1 = get_q_matrix_for(tmpl, 1.0);
            Matrix C_w1;
            if (constrain_null && is_std) {
                compute_spectral_hadamard(mat_w1, V_mat, D_mat, C_w1, UV_scratch, VD_scratch);
            }
            Scalar prev_w_seen = -1.0;

            auto obj_1d = [&](Scalar log_a, Scalar log_w) -> Scalar {
                Scalar a = std::exp(log_a);
                if (constrain_null) {
                    if (is_std) {
                        eval_hadamard_class_L(bid, mat_w1, C_w1, a, V_mat, D_mat, L1_tmp, PD_scratch);
                        return -reduce_pattern_ll_exact(L1_tmp, log_scale_offset);
                    }
                    return -eval_node_single_class_ll(bid, mat_w1, a, V_mat, D_mat, log_scale_offset, PD_scratch);
                }
                Scalar w = std::exp(log_w);
                const MG94Matrix& mat_w = get_q_matrix_for(tmpl, w);
                if (is_std) {
                    const Matrix* C_ptr = find_cached_C(w, mat_w);
                    if (!C_ptr && (w == prev_w_seen || static_cast<int>(2 * num_patterns) <= S)) {
                        C_ptr = get_or_build_C(w, mat_w);
                    }
                    prev_w_seen = w;
                    if (C_ptr) {
                        eval_hadamard_class_L(bid, mat_w, *C_ptr, a, V_mat, D_mat, L1_tmp, PD_scratch);
                        return -reduce_pattern_ll_exact(L1_tmp, log_scale_offset);
                    }
                }
                return -eval_node_single_class_ll(bid, mat_w, a, V_mat, D_mat, log_scale_offset, PD_scratch);
            };

            LocalBranchFit res;
            if (constrain_null) {
                auto obj_a = [&](Scalar log_a) -> Scalar {
                    return obj_1d(log_a, 0.0);
                };
                Scalar scaled_alpha = cur_alpha;
                if (!cur_omegas.empty() && cur_omegas[0] > 1.0) {
                    Scalar cur_exp = tmpl.syn_scale_factor + cur_omegas[0] * tmpl.nonsyn_scale_factor;
                    Scalar null_exp = tmpl.syn_scale_factor + tmpl.nonsyn_scale_factor;
                    if (null_exp > 1e-12) {
                        scaled_alpha = cur_alpha * (cur_exp / null_exp);
                    }
                }
                Scalar init_log_a = std::log(std::clamp(scaled_alpha, 1e-6, 50.0));
                auto [best_log_a, best_nll] = Brent1D::minimize(obj_a, init_log_a - 6.0, init_log_a, init_log_a + 6.0, 1e-4, 80);
                res.log_l = -best_nll;
                res.omegas = {1.0};
                res.weights = {1.0};
                res.alpha = std::exp(best_log_a);
            } else {
                Scalar init_log_a = std::log(cur_alpha);
                Scalar init_log_w = std::log(std::max(1e-4, cur_omegas.empty() ? 0.5 : cur_omegas[0]));
                auto opt = NelderMead2D::minimize(obj_1d, init_log_a, init_log_w, -12.0, 10.0, 1e-4, 80);
                res.log_l = -opt.f;
                res.omegas = {std::exp(opt.b)};
                res.weights = {1.0};
                res.alpha = std::exp(opt.a);
            }
            return res;
        }

        // M == 2 classes:
        // Parameters:
        // x[0] = log(alpha)
        // x[1] = logit(p1): p1 = 1 / (1 + exp(-x[1]))
        // x[2] = logit(omega1): omega1 = 1 / (1 + exp(-x[2])) in [0, 1]
        // x[3] = log(omega2): omega2 = exp(x[3]) in [0, 10000]
        if (constrain_null) {
            const MG94Matrix& mat_w2_one = get_q_matrix_for(tmpl, 1.0);
            Matrix C_w2_one;
            if (is_std) {
                compute_spectral_hadamard(mat_w2_one, V_mat, D_mat, C_w2_one, UV_scratch, VD_scratch);
            }
            Scalar prev_w1_seen = -1.0;

            // 3D optimization: log(alpha), logit(p1), logit(omega1) with omega2 = 1.0 fixed
            auto obj_3d = [&](const std::array<Scalar, 3>& x) -> Scalar {
                Scalar a = std::exp(x[0]);
                Scalar p1 = 1.0 / (1.0 + std::exp(-x[1]));
                Scalar p2 = 1.0 - p1;
                Scalar w1 = 1.0 / (1.0 + std::exp(-x[2]));

                const MG94Matrix& mat1 = get_q_matrix_for(tmpl, w1);
                if (is_std) {
                    eval_hadamard_class_L(bid, mat_w2_one, C_w2_one, a, V_mat, D_mat, L2_tmp, PD_scratch);
                    const Matrix* C1_ptr = find_cached_C(w1, mat1);
                    if (!C1_ptr && (w1 == prev_w1_seen || static_cast<int>(2 * num_patterns) <= S)) {
                        C1_ptr = get_or_build_C(w1, mat1);
                    }
                    prev_w1_seen = w1;
                    if (C1_ptr) {
                        eval_hadamard_class_L(bid, mat1, *C1_ptr, a, V_mat, D_mat, L1_tmp, PD_scratch);
                    } else {
                        apply_node_class_transition(bid, mat1, a, D_mat, PD_scratch);
                        L1_tmp = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
                    }
                    Lp_scratch.noalias() = p1 * L1_tmp + p2 * L2_tmp;
                    return -reduce_pattern_ll_exact(Lp_scratch, log_scale_offset);
                }
                return -eval_node_two_class_ll(bid, mat1, p1, mat_w2_one, p2, a, V_mat, D_mat, log_scale_offset, PD_scratch);
            };

            Scalar init_log_a = std::log(cur_alpha);
            std::array<Scalar, 3> lb = {init_log_a - 5.0, -6.0, -14.0};
            std::array<Scalar, 3> ub = {init_log_a + 6.0,  6.0,   6.0};

            // Warm-start from current branch state if available
            Scalar cur_p1 = cur_weights.empty() ? 0.90 : cur_weights[0];
            Scalar cur_w1 = cur_omegas.empty() ? 0.20 : cur_omegas[0];
            cur_p1 = std::clamp(cur_p1, 0.005, 0.995);
            cur_w1 = std::clamp(cur_w1, 1e-6, 0.995);
            std::array<Scalar, 3> best_pt = {
                init_log_a,
                std::log(cur_p1 / (1.0 - cur_p1)),
                std::log(cur_w1 / (1.0 - cur_w1))
            };
            Scalar best_sc = obj_3d(best_pt);

            if (!skip_cold_grid) {
                constexpr std::array<Scalar, 6> a_grid = {0.25, 0.5, 1.0, 2.0, 4.0, 8.0};
                constexpr std::array<Scalar, 5> p1_grid = {0.98, 0.90, 0.75, 0.50, 0.20};
                constexpr std::array<Scalar, 6> w1_grid = {0.0, 0.05, 0.20, 0.40, 0.60, 0.80};

                std::array<const MG94Matrix*, 6> mat_w1_grid{};
                std::array<Matrix, 6> C_w1_grid;
                std::array<Scalar, 6> x2_grid{};
                for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                    Scalar w1_c = std::clamp(w1_grid[iw1], 1.0 / (1.0 + std::exp(14.0)), 1.0 / (1.0 + std::exp(-6.0)));
                    Scalar x2 = std::log(w1_c / (1.0 - w1_c));
                    x2_grid[iw1] = x2;
                    Scalar w1_exact = 1.0 / (1.0 + std::exp(-x2));
                    mat_w1_grid[iw1] = &get_q_matrix_for(tmpl, w1_exact);
                    if (is_std) {
                        compute_spectral_hadamard(*mat_w1_grid[iw1], V_mat, D_mat, C_w1_grid[iw1], UV_scratch, VD_scratch);
                    }
                }

                Vector L_w2(num_patterns);
                std::array<Vector, 6> L_w1;
                for (size_t iw1 = 0; iw1 < 6; ++iw1) L_w1[iw1].resize(num_patterns);

                Scalar grid_best_sc = std::numeric_limits<Scalar>::infinity();
                std::array<Scalar, 3> grid_best_pt = best_pt;

                for (Scalar a_mult : a_grid) {
                    Scalar cand_log_a = std::log(cur_alpha * a_mult);
                    Scalar a = std::exp(cand_log_a);

                    if (is_std) {
                        eval_hadamard_class_L(bid, mat_w2_one, C_w2_one, a, V_mat, D_mat, L_w2, PD_scratch);
                        for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                            eval_hadamard_class_L(bid, *mat_w1_grid[iw1], C_w1_grid[iw1], a, V_mat, D_mat, L_w1[iw1], PD_scratch);
                        }
                    } else {
                        apply_node_class_transition(bid, mat_w2_one, a, D_mat, PD_scratch);
                        L_w2 = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
                        for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                            apply_node_class_transition(bid, *mat_w1_grid[iw1], a, D_mat, PD_scratch);
                            L_w1[iw1] = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
                        }
                    }

                    for (Scalar p1_val : p1_grid) {
                        Scalar cand_x1 = std::log(p1_val / (1.0 - p1_val));
                        Scalar p1 = 1.0 / (1.0 + std::exp(-cand_x1));
                        Scalar p2 = 1.0 - p1;
                        for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                            Lp_scratch.noalias() = p1 * L_w1[iw1] + p2 * L_w2;
                            Scalar sc = -reduce_pattern_ll_grid_fast(Lp_scratch, log_scale_offset);
                            if (sc < grid_best_sc) {
                                grid_best_sc = sc;
                                grid_best_pt = {cand_log_a, cand_x1, x2_grid[iw1]};
                            }
                        }
                    }
                }
                Scalar exact_grid_sc = obj_3d(grid_best_pt);
                if (exact_grid_sc < best_sc) {
                    best_sc = exact_grid_sc;
                    best_pt = grid_best_pt;
                }
            } else {
                // Compact warm-started perturbation probe
                for (Scalar am : {0.5, 1.0, 2.0}) {
                    for (Scalar dx1 : {-1.0, 0.0, 1.0}) {
                        std::array<Scalar, 3> cand = {
                            std::clamp(best_pt[0] + std::log(am), lb[0], ub[0]),
                            std::clamp(best_pt[1] + dx1, lb[1], ub[1]),
                            best_pt[2]
                        };
                        Scalar sc = obj_3d(cand);
                        if (sc < best_sc) {
                            best_sc = sc;
                            best_pt = cand;
                        }
                    }
                }
            }

            auto opt = NelderMeadND<3>::minimize(obj_3d, best_pt, lb, ub, 1e-4, 120);
            Scalar opt_a = std::exp(opt.x[0]);
            Scalar opt_p1 = 1.0 / (1.0 + std::exp(-opt.x[1]));
            Scalar opt_w1 = 1.0 / (1.0 + std::exp(-opt.x[2]));

            LocalBranchFit res;
            res.log_l = -opt.f;
            res.alpha = opt_a;
            res.omegas = {opt_w1, 1.0};
            res.weights = {opt_p1, 1.0 - opt_p1};
            return res;
        } else {
            Scalar prev_w1_seen = -1.0;
            Scalar prev_w2_seen = -1.0;

            // 4D optimization: log(alpha), logit(p1), logit(omega1), log(omega2)
            auto obj_4d = [&](const std::array<Scalar, 4>& x) -> Scalar {
                Scalar a = std::exp(x[0]);
                Scalar p1 = 1.0 / (1.0 + std::exp(-x[1]));
                Scalar p2 = 1.0 - p1;
                Scalar w1 = 1.0 / (1.0 + std::exp(-x[2]));
                Scalar w2 = std::exp(x[3]);

                const MG94Matrix& mat1 = get_q_matrix_for(tmpl, w1);
                const MG94Matrix& mat2 = get_q_matrix_for(tmpl, w2);
                if (is_std) {
                    const Matrix* C1_ptr = find_cached_C(w1, mat1);
                    if (!C1_ptr && (w1 == prev_w1_seen || static_cast<int>(2 * num_patterns) <= S)) {
                        C1_ptr = get_or_build_C(w1, mat1);
                    }
                    prev_w1_seen = w1;
                    const Matrix* C2_ptr = find_cached_C(w2, mat2);
                    if (!C2_ptr && (w2 == prev_w2_seen || static_cast<int>(2 * num_patterns) <= S)) {
                        C2_ptr = get_or_build_C(w2, mat2);
                    }
                    prev_w2_seen = w2;

                    if (C1_ptr && C2_ptr) {
                        eval_hadamard_class_L(bid, mat1, *C1_ptr, a, V_mat, D_mat, L1_tmp, PD_scratch);
                        eval_hadamard_class_L(bid, mat2, *C2_ptr, a, V_mat, D_mat, L2_tmp, PD_scratch);
                        Lp_scratch.noalias() = p1 * L1_tmp + p2 * L2_tmp;
                        return -reduce_pattern_ll_exact(Lp_scratch, log_scale_offset);
                    }
                    if (C1_ptr) {
                        eval_hadamard_class_L(bid, mat1, *C1_ptr, a, V_mat, D_mat, L1_tmp, PD_scratch);
                        apply_node_class_transition(bid, mat2, a, D_mat, PD_scratch);
                        L2_tmp = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
                        Lp_scratch.noalias() = p1 * L1_tmp + p2 * L2_tmp;
                        return -reduce_pattern_ll_exact(Lp_scratch, log_scale_offset);
                    }
                    if (C2_ptr) {
                        apply_node_class_transition(bid, mat1, a, D_mat, PD_scratch);
                        L1_tmp = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
                        eval_hadamard_class_L(bid, mat2, *C2_ptr, a, V_mat, D_mat, L2_tmp, PD_scratch);
                        Lp_scratch.noalias() = p1 * L1_tmp + p2 * L2_tmp;
                        return -reduce_pattern_ll_exact(Lp_scratch, log_scale_offset);
                    }
                }
                return -eval_node_two_class_ll(bid, mat1, p1, mat2, p2, a, V_mat, D_mat, log_scale_offset, PD_scratch);
            };

            Scalar init_log_a = std::log(cur_alpha);
            std::array<Scalar, 4> lb = {init_log_a - 5.0, -6.0, -14.0, -2.3};
            std::array<Scalar, 4> ub = {init_log_a + 8.0,  6.0,   6.0, 10.0};

            // Warm-start from current branch state if available
            Scalar cur_p1 = cur_weights.empty() ? 0.90 : cur_weights[0];
            Scalar cur_w1 = cur_omegas.empty() ? 0.20 : cur_omegas[0];
            Scalar cur_w2 = cur_omegas.size() > 1 ? cur_omegas[1] : 5.0;
            cur_p1 = std::clamp(cur_p1, 0.005, 0.995);
            cur_w1 = std::clamp(cur_w1, 1e-6, 0.995);
            cur_w2 = std::clamp(cur_w2, 0.1, 20000.0);

            std::array<Scalar, 4> best_pt = {
                init_log_a,
                std::log(cur_p1 / (1.0 - cur_p1)),
                std::log(cur_w1 / (1.0 - cur_w1)),
                std::log(cur_w2)
            };
            Scalar best_sc = obj_4d(best_pt);

            const bool run_cold_grid = (override_omegas == nullptr && !skip_cold_grid);
            if (run_cold_grid) {
                // F-053: Factorized 5 x 5 x 6 x 10 = 1500-point 4D grid search spanning HyPhy's aBSREL.bf:1068-1071 ranges
                constexpr std::array<Scalar, 5> a_grid = {0.25, 0.5, 1.0, 2.0, 6.0};
                constexpr std::array<Scalar, 5> p1_grid = {0.98, 0.95, 0.90, 0.75, 0.50};
                constexpr std::array<Scalar, 6> w1_grid = {0.0, 0.05, 0.20, 0.40, 0.60, 0.80};
                constexpr std::array<Scalar, 10> w2_grid = {0.25, 0.5, 0.75, 1.0, 1.5, 4.0, 15.0, 80.0, 500.0, 2500.0};

                std::array<const MG94Matrix*, 6> mat_w1_grid{};
                std::array<Matrix, 6> C_w1_grid;
                std::array<Scalar, 6> x2_grid{};
                for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                    Scalar w1_c = std::clamp(w1_grid[iw1], 1.0 / (1.0 + std::exp(14.0)), 1.0 / (1.0 + std::exp(-6.0)));
                    Scalar x2 = std::log(w1_c / (1.0 - w1_c));
                    x2_grid[iw1] = x2;
                    Scalar w1_exact = 1.0 / (1.0 + std::exp(-x2));
                    mat_w1_grid[iw1] = &get_q_matrix_for(tmpl, w1_exact);
                    if (is_std) {
                        compute_spectral_hadamard(*mat_w1_grid[iw1], V_mat, D_mat, C_w1_grid[iw1], UV_scratch, VD_scratch);
                    }
                }

                std::array<const MG94Matrix*, 10> mat_w2_grid{};
                std::array<Matrix, 10> C_w2_grid;
                std::array<Scalar, 10> x3_grid{};
                for (size_t iw2 = 0; iw2 < 10; ++iw2) {
                    Scalar x3 = std::log(w2_grid[iw2]);
                    x3_grid[iw2] = x3;
                    Scalar w2_exact = std::exp(x3);
                    mat_w2_grid[iw2] = &get_q_matrix_for(tmpl, w2_exact);
                    if (is_std) {
                        compute_spectral_hadamard(*mat_w2_grid[iw2], V_mat, D_mat, C_w2_grid[iw2], UV_scratch, VD_scratch);
                    }
                }

                std::array<Vector, 6> L_w1;
                std::array<Vector, 10> L_w2;
                for (size_t iw1 = 0; iw1 < 6; ++iw1) L_w1[iw1].resize(num_patterns);
                for (size_t iw2 = 0; iw2 < 10; ++iw2) L_w2[iw2].resize(num_patterns);

                Scalar grid_best_sc = std::numeric_limits<Scalar>::infinity();
                std::array<Scalar, 4> grid_best_pt = best_pt;

                for (Scalar a_mult : a_grid) {
                    Scalar cand_log_a = std::log(cur_alpha * a_mult);
                    Scalar a = std::exp(cand_log_a);

                    if (is_std) {
                        for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                            eval_hadamard_class_L(bid, *mat_w1_grid[iw1], C_w1_grid[iw1], a, V_mat, D_mat, L_w1[iw1], PD_scratch);
                        }
                        for (size_t iw2 = 0; iw2 < 10; ++iw2) {
                            eval_hadamard_class_L(bid, *mat_w2_grid[iw2], C_w2_grid[iw2], a, V_mat, D_mat, L_w2[iw2], PD_scratch);
                        }
                    } else {
                        for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                            apply_node_class_transition(bid, *mat_w1_grid[iw1], a, D_mat, PD_scratch);
                            L_w1[iw1] = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
                        }
                        for (size_t iw2 = 0; iw2 < 10; ++iw2) {
                            apply_node_class_transition(bid, *mat_w2_grid[iw2], a, D_mat, PD_scratch);
                            L_w2[iw2] = (V_mat.cwiseProduct(PD_scratch)).colwise().sum().transpose();
                        }
                    }

                    for (Scalar p1_val : p1_grid) {
                        Scalar cand_x1 = std::log(p1_val / (1.0 - p1_val));
                        Scalar p1 = 1.0 / (1.0 + std::exp(-cand_x1));
                        Scalar p2 = 1.0 - p1;
                        for (size_t iw1 = 0; iw1 < 6; ++iw1) {
                            for (size_t iw2 = 0; iw2 < 10; ++iw2) {
                                Lp_scratch.noalias() = p1 * L_w1[iw1] + p2 * L_w2[iw2];
                                Scalar sc = -reduce_pattern_ll_grid_fast(Lp_scratch, log_scale_offset);
                                if (sc < grid_best_sc) {
                                    grid_best_sc = sc;
                                    grid_best_pt = {cand_log_a, cand_x1, x2_grid[iw1], x3_grid[iw2]};
                                }
                            }
                        }
                    }
                }
                Scalar exact_grid_sc = obj_4d(grid_best_pt);
                if (exact_grid_sc < best_sc) {
                    best_sc = exact_grid_sc;
                    best_pt = grid_best_pt;
                }
            } else {
                // Warm-started perturbation search around incumbent (O(27) evals instead of 1500-point cold grid)
                const std::array<Scalar, 4> base_pt = best_pt;
                Scalar cur_w1_val = 1.0 / (1.0 + std::exp(-base_pt[2]));
                if (is_std) {
                    get_or_build_C(cur_w1_val, get_q_matrix_for(tmpl, cur_w1_val));
                }
                for (Scalar dx3 : {-0.8, 0.0, 0.8}) {
                    Scalar cx3 = std::clamp(base_pt[3] + dx3, lb[3], ub[3]);
                    if (is_std) {
                        Scalar w2v = std::exp(cx3);
                        get_or_build_C(w2v, get_q_matrix_for(tmpl, w2v));
                    }
                    for (Scalar am : {0.5, 1.0, 2.0}) {
                        for (Scalar dx1 : {-1.0, 0.0, 1.0}) {
                            std::array<Scalar, 4> cand = {
                                std::clamp(base_pt[0] + std::log(am), lb[0], ub[0]),
                                std::clamp(base_pt[1] + dx1, lb[1], ub[1]),
                                base_pt[2],
                                cx3
                            };
                            Scalar sc = obj_4d(cand);
                            if (sc < best_sc) {
                                best_sc = sc;
                                best_pt = cand;
                            }
                        }
                    }
                }
                // Escape hatch if warm-started omega_2 sat at <= 1.05 (e.g. after F-080 null restart)
                if (cur_w2 <= 1.05) {
                    for (Scalar esc_w2 : {1.5, 4.0, 15.0, 80.0, 500.0}) {
                        Scalar cx3 = std::clamp(std::log(esc_w2), lb[3], ub[3]);
                        if (is_std) {
                            Scalar w2v = std::exp(cx3);
                            get_or_build_C(w2v, get_q_matrix_for(tmpl, w2v));
                        }
                        for (Scalar am : {0.5, 1.0, 2.0}) {
                            for (Scalar p1_val : {0.95, 0.80}) {
                                std::array<Scalar, 4> cand = {
                                    std::clamp(base_pt[0] + std::log(am), lb[0], ub[0]),
                                    std::log(p1_val / (1.0 - p1_val)),
                                    base_pt[2],
                                    cx3
                                };
                                Scalar sc = obj_4d(cand);
                                if (sc < best_sc) {
                                    best_sc = sc;
                                    best_pt = cand;
                                }
                            }
                        }
                    }
                }
            }

            auto opt = NelderMeadND<4>::minimize(obj_4d, best_pt, lb, ub, 1e-4, 150);
            Scalar opt_a = std::exp(opt.x[0]);
            Scalar opt_p1 = 1.0 / (1.0 + std::exp(-opt.x[1]));
            Scalar opt_w1 = 1.0 / (1.0 + std::exp(-opt.x[2]));
            Scalar opt_w2 = std::exp(opt.x[3]);

            LocalBranchFit res;
            res.log_l = -opt.f;
            res.alpha = opt_a;
            if (opt_w1 <= opt_w2) {
                res.omegas = {opt_w1, opt_w2};
                res.weights = {opt_p1, 1.0 - opt_p1};
            } else {
                res.omegas = {opt_w2, opt_w1};
                res.weights = {1.0 - opt_p1, opt_p1};
            }
            return res;
        }
    }

    LocalBranchFit optimize_branch_mixture(
        int32_t bid,
        int M,
        const std::vector<Vector>& V_patterns,
        const std::vector<Vector>& D_patterns,
        bool constrain_null = false,
        Scalar override_alpha = -1.0,
        const std::vector<Scalar>* override_omegas = nullptr,
        const std::vector<Scalar>* override_weights = nullptr,
        Scalar log_scale_offset = 0.0
    ) const {
        int S = gcode->num_sense_codons;
        size_t num_patterns = aln.patterns.size();
        Matrix V_mat(S, num_patterns);
        Matrix D_mat(S, num_patterns);
        for (size_t p = 0; p < num_patterns; ++p) {
            V_mat.col(p) = V_patterns[p];
            D_mat.col(p) = D_patterns[p];
        }
        return optimize_branch_mixture_mat(
            bid, M, V_mat, D_mat, constrain_null, override_alpha, override_omegas, override_weights, log_scale_offset
        );
    }

    // Run complete aBSREL analysis
    ABSRELResult run(
        std::function<void(const std::string&, double)> progress_cb = nullptr,
        bool show_progress = false,
        bool force_progress = false
    ) {
        auto t_start = std::chrono::high_resolution_clock::now();
        ABSRELResult result;
        result.p_threshold = settings.p_threshold;

        // Phase 1: GTR
        if (progress_cb) progress_cb("Phase 1: Fitting Nucleotide GTR Model", 0.05);
        fit_gtr();
        size_t num_gtr_branches = 0;
        for (const auto& node : tree.nodes) {
            if (is_active_absrel_branch(node.id)) {
                num_gtr_branches++;
            }
        }
        result.gtr_params = gtr_params;
        result.gtr_fit = {gtr_log_l, 5 + 3 + num_gtr_branches, gtr_aicc};

        // Phase 2: Baseline MG94xREV
        if (progress_cb) progress_cb("Phase 2: Fitting Baseline MG94xREV Model", 0.20);
        auto base_summary = fit_baseline(8, show_progress, force_progress, progress_cb);
        result.baseline_fit = base_summary;

        // Record baseline results per branch
        for (const auto& node : tree.nodes) {
            if (!is_active_absrel_branch(node.id)) continue;
            ABSRELBranchResult bres;
            bres.branch_name = node.name;
            bres.node_id = node.id;
            bres.baseline_omega = branch_omegas[node.id][0];
            bres.baseline_branch_length = compute_expected_branch_length(node.id);
            bres.rate_classes = 1;
            bres.rate_distribution.rates = branch_omegas[node.id];
            bres.rate_distribution.weights = branch_weights[node.id];
            result.branches[node.name] = bres;
        }

        // Phase 3: Step-up complexity analysis
        if (progress_cb) progress_cb("Phase 3: Branch Complexity Model Selection", 0.40);
        size_t num_patterns = aln.patterns.size();
        int S = gcode->num_sense_codons;

        // Sort branches by baseline length descending (with deterministic tie-breaker by node id)
        std::vector<int32_t> sorted_branches;
        for (const auto& node : tree.nodes) {
            if (is_active_absrel_branch(node.id)) {
                sorted_branches.push_back(node.id);
            }
        }
        std::sort(sorted_branches.begin(), sorted_branches.end(), [&](int32_t a, int32_t b) {
            Scalar la = result.branches[tree.nodes[a].name].baseline_branch_length;
            Scalar lb = result.branches[tree.nodes[b].name].baseline_branch_length;
            if (std::abs(la - lb) > 1e-12) return la > lb;
            return a < b;
        });

        Scalar current_best_aicc = base_summary.aicc;
        size_t current_params = base_summary.parameters;

        std::vector<Matrix> P_branches = compute_all_branch_transition_matrices();

        std::unique_ptr<ProgressBar> pbar_p3;
        if (show_progress && (force_progress || ProgressBar::is_terminal())) {
            pbar_p3 = std::make_unique<ProgressBar>(
                sorted_branches.size(),
                "[aBSREL] Complexity Selection",
                "branches",
                force_progress,
                ProgressBar::Style::SmoothBlocks
            );
        }

        std::vector<Matrix> V_p3_all(tree.num_nodes());
        std::vector<Matrix> D_p3_all(tree.num_nodes());
        for (int32_t bid_p3 : sorted_branches) {
            int rows_needed = (detached_bridge_index(bid_p3) >= 0) ? (3 * S) : S;
            V_p3_all[bid_p3] = Matrix::Zero(rows_needed, num_patterns);
            D_p3_all[bid_p3] = Matrix::Zero(rows_needed, num_patterns);
        }
        Scalar p3_scale_offset = 0.0;
        bool p3_io_dirty = true;
        auto ensure_p3_io_cache = [&]() {
            if (!p3_io_dirty) return;
            std::vector<std::array<Matrix, 3>> P_bridges_p3 = compute_all_bridge_transition_matrices();
            const auto* P_bridges_ptr = tree.bridges.empty() ? nullptr : &P_bridges_p3;
            std::vector<Scalar> scale_offsets(num_patterns, 0.0);
#ifdef _OPENMP
            const bool in_par_p3 = omp_in_parallel();
#else
            const bool in_par_p3 = false;
#endif
            int io_threads_p3 = in_par_p3 ? 1 : LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
            (void)io_threads_p3;
            constexpr size_t B_TILE = 256;
            size_t num_tiles = (num_patterns + B_TILE - 1) / B_TILE;

            #pragma omp parallel num_threads(io_threads_p3) if(io_threads_p3 > 1)
            {
                thread_local LikelihoodEngine::BatchedInsideOutsideWorkspace ws;
                ws.init(tree.num_nodes(), S, std::min(num_patterns, B_TILE));

                #pragma omp for schedule(static)
                for (size_t t = 0; t < num_tiles; ++t) {
                    size_t p_start = t * B_TILE;
                    size_t p_end = std::min(p_start + B_TILE, num_patterns);
                    size_t B = p_end - p_start;
                    LikelihoodEngine::compute_inside_outside_batch_in_place(
                        tree, aln, p_start, p_end, leaf_to_taxon, P_branches, codon_freqs, S, ws, P_bridges_ptr
                    );
                    for (int32_t bid_node : sorted_branches) {
                        int32_t b_idx_br = detached_bridge_index(bid_node);
                        if (b_idx_br >= 0) {
                            extract_bridge_cavity_tile(b_idx_br, p_start, B, ws, V_p3_all[bid_node], D_p3_all[bid_node]);
                        } else {
                            V_p3_all[bid_node].middleCols(p_start, B) = ws.V[bid_node].leftCols(B);
                            D_p3_all[bid_node].middleCols(p_start, B) = ws.D[bid_node].leftCols(B);
                        }
                    }
                    for (size_t b = 0; b < B; ++b) {
                        size_t p = p_start + b;
                        if (ws.likelihood(b) > 0.0) {
                            scale_offsets[p] = LikelihoodEngine::pattern_weight(aln.patterns[p]) * (ws.log_likelihood(b) - std::log(ws.likelihood(b)));
                        }
                    }
                }
            }
            p3_scale_offset = LikelihoodEngine::neumaier_sum(scale_offsets);
            p3_io_dirty = false;
        };

        const int max_supported_M = std::min(settings.max_rate_classes, 2);
        if (settings.max_rate_classes > 2) {
            std::cerr << "[aBSREL] Warning: requested max_rate_classes=" << settings.max_rate_classes
                      << " exceeds currently supported maximum of 2; capping at 2.\n";
        }

        for (size_t b_idx = 0; b_idx < sorted_branches.size(); ++b_idx) {
            int32_t bid = sorted_branches[b_idx];
            const std::string& bname = tree.nodes[bid].name;

            if (pbar_p3) {
                pbar_p3->set_status(bname + ": testing complexity (M=1.." + std::to_string(max_supported_M) + ")");
            }

            // Lazily refresh whole-tree (V, D) context cache only when a previous branch accepted M > 1
            ensure_p3_io_cache();

            int current_classes = 1;
            LocalBranchFit best_fit;
            best_fit.omegas = branch_omegas[bid];
            best_fit.weights = branch_weights[bid];
            best_fit.alpha = branch_alpha[bid];

            for (int M = 2; M <= max_supported_M; ++M) {
                if (pbar_p3) {
                    pbar_p3->set_status(bname + ": evaluating M=" + std::to_string(M) + " rate classes...");
                }
                LocalBranchFit cand_fit = optimize_branch_mixture_mat(
                    bid, M, V_p3_all[bid], D_p3_all[bid], false, -1.0, nullptr, nullptr, p3_scale_offset, &gtr_templates_, false
                );
                size_t cand_params = current_params + 2;
                Scalar cand_aicc = compute_aicc(cand_fit.log_l, cand_params);

                if (cand_aicc < current_best_aicc) {
                    current_best_aicc = cand_aicc;
                    current_params = cand_params;
                    current_classes = M;
                    best_fit = cand_fit;
                } else {
                    break;
                }
            }

            if (current_classes > 1) {
                branch_alpha[bid] = best_fit.alpha;
                branch_omegas[bid] = best_fit.omegas;
                branch_weights[bid] = best_fit.weights;
                P_branches[bid] = compute_branch_transition_matrix(bid);
                result.branches[bname].rate_classes = current_classes;
                result.branches[bname].rate_distribution.rates = best_fit.omegas;
                result.branches[bname].rate_distribution.weights = best_fit.weights;
                p3_io_dirty = true;
            }

            if (pbar_p3) {
                std::string stat = bname + ": " + std::to_string(current_classes) + " rate class" + (current_classes > 1 ? "es" : "");
                pbar_p3->set_status(stat);
                pbar_p3->tick();
            }

            if (progress_cb) {
                double frac = 0.40 + 0.25 * (static_cast<double>(b_idx + 1) / static_cast<double>(sorted_branches.size()));
                std::string msg = "Phase 3: Branch Complexity (" + bname + " -> " + std::to_string(current_classes) + " rate class" + (current_classes > 1 ? "es" : "") + ")";
                progress_cb(msg, frac);
            }
        }

        if (pbar_p3) {
            size_t multi_rate_count = 0;
            for (const auto& pair : result.branches) {
                if (pair.second.rate_classes > 1) multi_rate_count++;
            }
            std::ostringstream summary;
            summary << "Model selection complete (" << multi_rate_count << " branch(es) with >1 rate class)";
            pbar_p3->finish(summary.str());
        }

        // Phase 4: Full Adaptive Model Fitting
        if (progress_cb) progress_cb("Phase 4: Full Adaptive Model Fitting", 0.65);

        // Joint full model optimization:
        // 1. Joint L-BFGS on all branch lengths using analytical Inside-Outside gradients
        // 2. GTR nucleotide exchangeability rate optimization (analytical Fréchet L-BFGS-B or Brent 1D for bridges)
        // 3. Branch mixture parameter refinement (Euler-tour DFS cavity sweep + spectral Hadamard)
        std::vector<int32_t> all_branches;
        for (const auto& node : tree.nodes) {
            if (is_active_absrel_branch(node.id)) {
                all_branches.push_back(node.id);
            }
        }
        size_t n_b = all_branches.size();

        auto run_joint_branch_length_lbfgs_with_params = [&](
            std::vector<Scalar>& cur_alpha,
            const std::vector<std::vector<Scalar>>& cur_omegas,
            const std::vector<std::vector<Scalar>>& cur_weights,
            const GTRTemplates* tmpl_override = nullptr,
            int max_lbfgs_iters = 35
        ) -> Scalar {
            const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
            size_t num_nodes = tree.num_nodes();

            // Deduplicate unique omega values into local owning storage so multi-threaded workers
            // never contend on or evict from thread_local caches even for arbitrarily large trees.
            std::vector<Scalar> unique_omegas;
            std::vector<MG94Matrix> unique_mgs;
            std::vector<std::vector<size_t>> branch_mg_idx(num_nodes);
            for (size_t bid = 0; bid < num_nodes; ++bid) {
                size_t K_b = cur_omegas[bid].size();
                branch_mg_idx[bid].resize(K_b);
                for (size_t k = 0; k < K_b; ++k) {
                    Scalar w = cur_omegas[bid][k];
                    size_t idx = 0;
                    for (; idx < unique_omegas.size(); ++idx) {
                        if (unique_omegas[idx] == w) break;
                    }
                    if (idx == unique_omegas.size()) {
                        unique_omegas.push_back(w);
                        unique_mgs.push_back(get_q_matrix_for(tmpl, w));
                    }
                    branch_mg_idx[bid][k] = idx;
                }
            }

            struct BranchObjective {
                const ABSRELAnalyzer& abs;
                const GTRTemplates& tmpl_ref;
                const std::vector<int32_t>& nodes;
                int S_val;
                size_t n_pat;
                std::vector<Scalar>& alpha_ref;
                const std::vector<std::vector<Scalar>>& weights_ref;
                const std::vector<MG94Matrix>& mgs;
                const std::vector<std::vector<size_t>>& mg_idx;
                std::vector<Matrix> P_b;
                std::vector<Matrix> dP_branches;
                std::vector<std::array<Matrix, 3>> P_bridges;
                std::vector<std::array<Matrix, 3>> dP_bridges;
                std::vector<Scalar> pattern_ll;
                Matrix pattern_dL;
                Scalar best_fx = std::numeric_limits<Scalar>::infinity();
                std::vector<Scalar> best_alpha;

                Scalar operator()(const Vector& y, Vector& grad) {
                    size_t n = nodes.size();
                    for (size_t i = 0; i < n; ++i) {
                        alpha_ref[nodes[i]] = std::exp(y(i));
                    }

                    size_t num_nodes = abs.tree.num_nodes();
                    if (P_b.size() != num_nodes) {
                        P_b.assign(num_nodes, Matrix());
                        dP_branches.assign(num_nodes, Matrix());
                    }

#ifdef _OPENMP
                    const bool in_par = omp_in_parallel();
#else
                    const bool in_par = false;
#endif
                    int br_threads = (!in_par && n >= 16) ? LikelihoodEngine::optimal_omp_threads(n, 4) : 1;
                    (void)br_threads;
                    #pragma omp parallel num_threads(br_threads) if(br_threads > 1)
                    {
                        Matrix scratch_P, scratch_dP;
                        #pragma omp for schedule(static)
                        for (size_t i = 0; i < n; ++i) {
                            int32_t bid = nodes[i];
                            Scalar alpha = alpha_ref[bid];
                            P_b[bid].resize(S_val, S_val);
                            dP_branches[bid].resize(S_val, S_val);
                            P_b[bid].setZero();
                            dP_branches[bid].setZero();
                            for (size_t k = 0; k < mg_idx[bid].size(); ++k) {
                                Scalar p = weights_ref[bid][k];
                                const MG94Matrix& mat = mgs[mg_idx[bid][k]];
                                mat.add_weighted_transition_and_derivative(p, alpha, 1.0, P_b[bid], dP_branches[bid], scratch_P, scratch_dP);
                            }
                        }
                    }

                    if (!abs.tree.bridges.empty()) {
                        if (P_bridges.size() != abs.tree.bridges.size()) {
                            P_bridges.resize(abs.tree.bridges.size());
                            dP_bridges.resize(abs.tree.bridges.size());
                        }
                        Scalar syn_conv = 3.0 / std::max(tmpl_ref.syn_scale_factor, Scalar(0.1));
                        Matrix scratch_P, scratch_dP;
                        for (size_t b_idx = 0; b_idx < abs.tree.bridges.size(); ++b_idx) {
                            const auto& wb = abs.tree.bridges[b_idx];
                            bool is_detached_bridge = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id &&
                                                       static_cast<size_t>(wb.bridge_node_id) < alpha_ref.size());
                            int32_t bid = is_detached_bridge ? wb.bridge_node_id : wb.hub_node_id;
                            bool has_base_bl = is_detached_bridge ||
                                               (bid >= 0 && static_cast<size_t>(bid) < abs.tree.nodes.size() &&
                                                abs.tree.nodes[bid].branch_length > 1e-8 &&
                                                static_cast<size_t>(bid) < alpha_ref.size());
                            std::array<Scalar, 3> ratios = has_base_bl
                                ? abs.bridge_resolution_ratios(static_cast<int32_t>(b_idx))
                                : std::array<Scalar, 3>{0.0, 0.0, 0.0};
                            Scalar a_base = has_base_bl ? alpha_ref[bid] : 0.0;
                            for (int r = 0; r < 3; ++r) {
                                Scalar ratio = ratios[r];
                                Scalar a_r = has_base_bl ? (a_base * ratio) : (wb.branch_lengths[r] * syn_conv);
                                P_bridges[b_idx][r].resize(S_val, S_val);
                                dP_bridges[b_idx][r].resize(S_val, S_val);
                                P_bridges[b_idx][r].setZero();
                                dP_bridges[b_idx][r].setZero();
                                for (size_t k = 0; k < mg_idx[bid].size(); ++k) {
                                    Scalar p = weights_ref[bid][k];
                                    const MG94Matrix& mat = mgs[mg_idx[bid][k]];
                                    mat.add_weighted_transition_and_derivative(p, a_r, ratio, P_bridges[b_idx][r], dP_bridges[b_idx][r], scratch_P, scratch_dP);
                                }
                            }
                        }
                    }
                    const auto* P_bridges_ptr = abs.tree.bridges.empty() ? nullptr : &P_bridges;

                    if (pattern_ll.size() != n_pat) pattern_ll.resize(n_pat);
                    if (pattern_dL.rows() != static_cast<Eigen::Index>(num_nodes) ||
                        pattern_dL.cols() != static_cast<Eigen::Index>(n_pat)) {
                        pattern_dL.resize(num_nodes, n_pat);
                    }
                    std::fill(pattern_ll.begin(), pattern_ll.end(), 0.0);
                    pattern_dL.setZero();

                    int pat_threads = in_par ? 1 : LikelihoodEngine::optimal_omp_threads(n_pat, 16);
                    (void)pat_threads;
                    constexpr size_t B_TILE = 256;
                    size_t num_tiles = (n_pat + B_TILE - 1) / B_TILE;

                    #pragma omp parallel num_threads(pat_threads) if(pat_threads > 1)
                    {
                        thread_local LikelihoodEngine::BatchedInsideOutsideWorkspace ws;
                        ws.init(num_nodes, S_val, std::min(n_pat, B_TILE));
                        thread_local Matrix tmp_mat;
                        if (tmp_mat.rows() != S_val || static_cast<size_t>(tmp_mat.cols()) < std::min(n_pat, B_TILE)) {
                            tmp_mat.resize(S_val, std::min(n_pat, B_TILE));
                        }
                        thread_local Eigen::RowVectorXd inv_L_row;
                        if (static_cast<size_t>(inv_L_row.size()) < std::min(n_pat, B_TILE)) {
                            inv_L_row.resize(std::min(n_pat, B_TILE));
                        }

                        #pragma omp for schedule(static)
                        for (size_t t = 0; t < num_tiles; ++t) {
                            size_t p_start = t * B_TILE;
                            size_t p_end = std::min(p_start + B_TILE, n_pat);
                            size_t B = p_end - p_start;
                            LikelihoodEngine::compute_inside_outside_batch_in_place(
                                abs.tree, abs.aln, p_start, p_end, abs.leaf_to_taxon, P_b, abs.codon_freqs, S_val, ws, P_bridges_ptr
                            );
                            for (size_t b = 0; b < B; ++b) {
                                size_t p = p_start + b;
                                Scalar L = ws.likelihood(b);
                                if (L > 0.0) {
                                    pattern_ll[p] = LikelihoodEngine::pattern_weight(abs.aln.patterns[p]) * ws.log_likelihood(b);
                                    inv_L_row(b) = LikelihoodEngine::pattern_weight(abs.aln.patterns[p]) / L;
                                } else {
                                    inv_L_row(b) = 0.0;
                                }
                            }
                            for (int32_t bid : nodes) {
                                const auto& nd = abs.tree.nodes[bid];
                                if (nd.parent_id == INVALID_INDEX) continue;
                                auto dP_D = tmp_mat.leftCols(B);
                                if (nd.is_leaf) {
                                    LikelihoodEngine::compute_leaf_P_D_batch(
                                        dP_branches[bid], abs.aln, p_start, static_cast<Eigen::Index>(B),
                                        abs.leaf_to_taxon[bid], S_val, dP_D, ws.row_sum_scratch
                                    );
                                } else {
                                    dP_D.noalias() = dP_branches[bid] * ws.D[bid].leftCols(B);
                                }
                                pattern_dL.row(bid).segment(p_start, B).array() =
                                    (ws.V[bid].leftCols(B).cwiseProduct(dP_D).colwise().sum()).array() *
                                    inv_L_row.head(B).array();
                            }
                            if (!abs.tree.bridges.empty()) {
                                Matrix Y_br(S_val, B), dPB_Y(S_val, B), dD_hub(S_val, B);
                                for (size_t b_idx = 0; b_idx < abs.tree.bridges.size(); ++b_idx) {
                                    const auto& wb = abs.tree.bridges[b_idx];
                                    int32_t uid = wb.hub_node_id;
                                    int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != uid &&
                                                   static_cast<size_t>(wb.bridge_node_id) < num_nodes)
                                        ? wb.bridge_node_id
                                        : uid;
                                    int32_t id_A = wb.children[0];
                                    int32_t id_B = wb.children[1];
                                    int32_t id_C = wb.children[2];
                                    auto M_A = ws.P_D[id_A].leftCols(B);
                                    auto M_B = ws.P_D[id_B].leftCols(B);
                                    auto M_C = ws.P_D[id_C].leftCols(B);
                                    dD_hub.setZero();
                                    if (wb.weights[0] > 0.0) {
                                        Y_br.array() = M_A.array() * M_B.array();
                                        dPB_Y.noalias() = dP_bridges[b_idx][0] * Y_br;
                                        dD_hub.array() += wb.weights[0] * (dPB_Y.array() * M_C.array());
                                    }
                                    if (wb.weights[1] > 0.0) {
                                        Y_br.array() = M_A.array() * M_C.array();
                                        dPB_Y.noalias() = dP_bridges[b_idx][1] * Y_br;
                                        dD_hub.array() += wb.weights[1] * (dPB_Y.array() * M_B.array());
                                    }
                                    if (wb.weights[2] > 0.0) {
                                        Y_br.array() = M_B.array() * M_C.array();
                                        dPB_Y.noalias() = dP_bridges[b_idx][2] * Y_br;
                                        dD_hub.array() += wb.weights[2] * (dPB_Y.array() * M_A.array());
                                    }
                                    for (size_t b = 0; b < B; ++b) {
                                        int net_boost = ws.boost_counts(uid, static_cast<Eigen::Index>(b));
                                        while (net_boost > 0) {
                                            dD_hub.col(static_cast<Eigen::Index>(b)) *= hyphy::core::kLikelihoodScalerUp;
                                            net_boost--;
                                        }
                                        while (net_boost < 0) {
                                            dD_hub.col(static_cast<Eigen::Index>(b)) *= hyphy::core::kLikelihoodScalerDown;
                                            net_boost++;
                                        }
                                    }
                                    pattern_dL.row(bid).segment(p_start, B).array() +=
                                        (ws.U[uid].leftCols(B).cwiseProduct(dD_hub).colwise().sum()).array() *
                                        inv_L_row.head(B).array();
                                }
                            }
                        }
                    }

                    Scalar total_ll = LikelihoodEngine::neumaier_sum(pattern_ll);

                    grad.resize(n);
                    for (size_t i = 0; i < n; ++i) {
                        int32_t bid = nodes[i];
                        Scalar dL_sum = 0.0;
                        Scalar c_dL = 0.0;
                        for (size_t p = 0; p < n_pat; ++p) {
                            LikelihoodEngine::neumaier_acc(dL_sum, c_dL, pattern_dL(bid, p));
                        }
                        Scalar alpha = alpha_ref[bid];
                        grad(i) = -alpha * (dL_sum + c_dL);
                    }

                    Scalar cur_fx = -total_ll;
                    if (std::isfinite(cur_fx) && cur_fx < best_fx) {
                        best_fx = cur_fx;
                        best_alpha = alpha_ref;
                    }

                    return cur_fx;
                }
            };

            BranchObjective b_obj{
                *this, tmpl, all_branches, S, num_patterns, cur_alpha, cur_weights,
                unique_mgs, branch_mg_idx, {}, {}, {}, {}, {}, {},
                std::numeric_limits<Scalar>::infinity(), cur_alpha
            };
            Vector y(n_b), lb(n_b), ub(n_b);
            const Scalar log_max_alpha = std::log(1000.0);
            for (size_t i = 0; i < n_b; ++i) {
                y(i) = std::log(std::clamp(cur_alpha[all_branches[i]], 1e-6, 1000.0));
                lb(i) = -14.0;
                ub(i) = log_max_alpha;
            }

            LBFGSpp::LBFGSBParam<Scalar> opt_param;
            opt_param.m = 6;
            opt_param.epsilon = 1e-4;
            opt_param.max_iterations = max_lbfgs_iters;

            LBFGSpp::LBFGSBSolver<Scalar> solver(opt_param);
            Scalar fx = 0.0;
            try {
                solver.minimize(b_obj, y, fx, lb, ub);
            } catch (...) {}

            // F-099: Always restore alpha_ref to best_alpha so a rejected line-search trial never corrupts state
            if (!b_obj.best_alpha.empty()) {
                cur_alpha = b_obj.best_alpha;
            }
            if (std::isfinite(b_obj.best_fx)) {
                return -b_obj.best_fx;
            }
            auto P_b = compute_all_branch_transition_matrices_with(cur_alpha, cur_omegas, cur_weights, &tmpl);
            auto P_br = compute_all_bridge_transition_matrices_with(cur_alpha, cur_omegas, cur_weights, &tmpl);
            return compute_tree_log_likelihood(P_b, tree.bridges.empty() ? nullptr : &P_br);
        };

        auto run_joint_branch_length_lbfgs = [&]() {
            return run_joint_branch_length_lbfgs_with_params(branch_alpha, branch_omegas, branch_weights, &gtr_templates_);
        };

        auto run_gtr_optimization_with_params = [&](
            GTRParameters& gtr_p,
            const std::vector<Scalar>& cur_alpha,
            const std::vector<std::vector<Scalar>>& cur_omegas,
            const std::vector<std::vector<Scalar>>& cur_weights
        ) -> Scalar {
            if (!tree.bridges.empty()) {
                // Wheatstone bridge fallback: pure local GTRTemplates Brent 1D (never mutates `this`)
                GTRParameters work_gtr = gtr_p;
                auto eval_with_gtr = [&](const GTRParameters& gp) -> Scalar {
                    GTRTemplates tmpl = build_gtr_templates(gp);
                    auto P_b = compute_all_branch_transition_matrices_with(cur_alpha, cur_omegas, cur_weights, &tmpl);
                    auto P_br = compute_all_bridge_transition_matrices_with(cur_alpha, cur_omegas, cur_weights, &tmpl);
                    return compute_tree_log_likelihood(P_b, &P_br);
                };
                auto opt_rate = [&](Scalar GTRParameters::* member) {
                    Scalar cur_val = work_gtr.*member;
                    Scalar cur_nll = -eval_with_gtr(work_gtr);
                    auto rate_obj = [&](Scalar val) -> Scalar {
                        GTRParameters cand = work_gtr;
                        cand.*member = val;
                        return -eval_with_gtr(cand);
                    };
                    auto [best_r, best_nll] = Brent1D::minimize(rate_obj, 1e-4, cur_val, 20.0, 1e-3, 15);
                    if (best_nll < cur_nll) {
                        work_gtr.*member = best_r;
                    }
                };
                opt_rate(&GTRParameters::theta_AC);
                opt_rate(&GTRParameters::theta_AT);
                opt_rate(&GTRParameters::theta_CG);
                opt_rate(&GTRParameters::theta_CT);
                opt_rate(&GTRParameters::theta_GT);
                gtr_p = work_gtr;
                return eval_with_gtr(gtr_p);
            }

            // Analytical 5D Fréchet L-BFGS-B over log(theta_AC, theta_AT, theta_CG, theta_CT, theta_GT)
            const size_t num_nodes = tree.num_nodes();
            auto pair_to_theta_idx = [](int u, int v) -> int {
                const int lo = std::min(u, v);
                const int hi = std::max(u, v);
                if (lo == 0 && hi == 1) return 0; // AC
                if (lo == 0 && hi == 3) return 1; // AT
                if (lo == 1 && hi == 2) return 2; // CG
                if (lo == 1 && hi == 3) return 3; // CT
                if (lo == 2 && hi == 3) return 4; // GT
                return -1;
            };

            struct GtrObjective {
                const ABSRELAnalyzer& abs;
                const std::vector<int32_t>& nodes;
                int S_val;
                size_t n_pat;
                size_t n_nodes;
                const std::vector<Scalar>& alpha_ref;
                const std::vector<std::vector<Scalar>>& omegas_ref;
                const std::vector<std::vector<Scalar>>& weights_ref;
                const GTRParameters& template_gtr;
                Scalar best_fx = std::numeric_limits<Scalar>::infinity();
                GTRParameters best_gtr;
                const std::function<int(int, int)>& pair_map;
                std::vector<Matrix> P_b_buf;

                Scalar operator()(const Vector& x, Vector& grad) {
                    GTRParameters cand_gtr = template_gtr;
                    cand_gtr.theta_AC = std::exp(x(0));
                    cand_gtr.theta_AT = std::exp(x(1));
                    cand_gtr.theta_CG = std::exp(x(2));
                    cand_gtr.theta_CT = std::exp(x(3));
                    cand_gtr.theta_GT = std::exp(x(4));
                    const Scalar cand_theta[5] = {
                        cand_gtr.theta_AC, cand_gtr.theta_AT, cand_gtr.theta_CG, cand_gtr.theta_CT, cand_gtr.theta_GT
                    };

                    GTRTemplates cand_tmpl = abs.build_gtr_templates(cand_gtr);
                    abs.compute_all_branch_transition_matrices_into(P_b_buf, alpha_ref, omegas_ref, weights_ref, &cand_tmpl);
                    auto& P_b = P_b_buf;

#ifdef _OPENMP
                    const bool in_par = omp_in_parallel();
#else
                    const bool in_par = false;
#endif
                    const int pat_threads = in_par ? 1 : LikelihoodEngine::optimal_omp_threads(n_pat, 16);
                    (void)pat_threads;
                    constexpr size_t B_TILE = 256;
                    const size_t num_tiles = (n_pat + B_TILE - 1) / B_TILE;
                    std::vector<Scalar> pattern_ll(n_pat, 0.0);
                    std::vector<std::vector<Matrix>> thr_A(static_cast<size_t>(pat_threads));

                    if (n_pat > 0) {
                        #pragma omp parallel num_threads(pat_threads) if(pat_threads > 1)
                        {
#ifdef _OPENMP
                            const int tid = (pat_threads > 1) ? omp_get_thread_num() : 0;
#else
                            const int tid = 0;
#endif
                            auto& loc_A = thr_A[static_cast<size_t>(tid)];
                            loc_A.assign(n_nodes, Matrix());
                            for (int32_t bid : nodes) {
                                loc_A[bid] = Matrix::Zero(S_val, S_val);
                            }

                            thread_local LikelihoodEngine::BatchedInsideOutsideWorkspace ws;
                            ws.init(n_nodes, S_val, std::min(n_pat, B_TILE));
                            thread_local Matrix V_scaled;
                            if (V_scaled.rows() != S_val || static_cast<size_t>(V_scaled.cols()) < std::min(n_pat, B_TILE)) {
                                V_scaled.resize(S_val, std::min(n_pat, B_TILE));
                            }
                            thread_local Vector inv_L_vec;
                            if (static_cast<size_t>(inv_L_vec.size()) < std::min(n_pat, B_TILE)) {
                                inv_L_vec.resize(std::min(n_pat, B_TILE));
                            }

                            #pragma omp for schedule(static)
                            for (size_t t = 0; t < num_tiles; ++t) {
                                size_t p_start = t * B_TILE;
                                size_t p_end = std::min(p_start + B_TILE, n_pat);
                                Eigen::Index B = static_cast<Eigen::Index>(p_end - p_start);

                                LikelihoodEngine::compute_inside_outside_batch_in_place(
                                    abs.tree, abs.aln, p_start, p_end, abs.leaf_to_taxon, P_b, abs.codon_freqs, S_val, ws, nullptr
                                );

                                for (Eigen::Index b = 0; b < B; ++b) {
                                    size_t p = p_start + static_cast<size_t>(b);
                                    Scalar L = ws.likelihood(b);
                                    if (L > 0.0) {
                                        pattern_ll[p] = LikelihoodEngine::pattern_weight(abs.aln.patterns[p]) * ws.log_likelihood(b);
                                        inv_L_vec(b) = LikelihoodEngine::pattern_weight(abs.aln.patterns[p]) / L;
                                    } else {
                                        pattern_ll[p] = LikelihoodEngine::pattern_weight(abs.aln.patterns[p]) * (-1e20);
                                        inv_L_vec(b) = 0.0;
                                    }
                                }

                                for (int32_t bid : nodes) {
                                    LikelihoodEngine::accum_node_outer_product_tile(
                                        abs.tree, abs.aln, abs.leaf_to_taxon, bid, p_start, B, S_val,
                                        ws.V[bid].leftCols(B), ws.D[bid].leftCols(B), inv_L_vec,
                                        V_scaled, loc_A[bid]
                                    );
                                }
                            }
                        }
                    }

                    Scalar total_ll = LikelihoodEngine::neumaier_sum(pattern_ll);

                    std::vector<Matrix> A_branches(n_nodes);
                    for (int32_t bid : nodes) {
                        A_branches[bid] = Matrix::Zero(S_val, S_val);
                        for (int t = 0; t < pat_threads; ++t) {
                            if (static_cast<size_t>(bid) < thr_A[static_cast<size_t>(t)].size() &&
                                thr_A[static_cast<size_t>(t)][bid].size() > 0) {
                                A_branches[bid].noalias() += thr_A[static_cast<size_t>(t)][bid];
                            }
                        }
                    }

                    // Group active (branch, class) pairs by exact omega so back-projection W = V_pi^T H U_pi^T runs once per unique omega
                    struct OmegaAccum {
                        Scalar omega = 0.0;
                        const MG94Matrix* mg = nullptr;
                        Matrix H;
                    };
                    std::vector<OmegaAccum> accum;
                    Matrix E_loewner(S_val, S_val), A_tilde(S_val, S_val);

                    for (int32_t bid : nodes) {
                        const Scalar a = alpha_ref[bid];
                        for (size_t k = 0; k < omegas_ref[bid].size(); ++k) {
                            const Scalar w_mix = weights_ref[bid][k];
                            if (w_mix <= 0.0) continue;
                            const Scalar om = omegas_ref[bid][k];
                            size_t u_idx = 0;
                            for (; u_idx < accum.size(); ++u_idx) {
                                if (accum[u_idx].omega == om) break;
                            }
                            if (u_idx == accum.size()) {
                                accum.push_back({om, &abs.get_q_matrix_for(cand_tmpl, om), Matrix::Zero(S_val, S_val)});
                            }
                            const MG94Matrix& mg = *accum[u_idx].mg;
                            A_tilde.noalias() = mg.U_pi.transpose() * A_branches[bid] * mg.V_pi.transpose();
                            LikelihoodEngine::compute_symmetric_loewner(mg.eigenvalues, a, E_loewner);
                            accum[u_idx].H.noalias() += w_mix * A_tilde.cwiseProduct(E_loewner);
                        }
                    }

                    Matrix G_syn = Matrix::Zero(S_val, S_val);
                    Matrix G_nonsyn = Matrix::Zero(S_val, S_val);
                    Matrix W(S_val, S_val);
                    for (const auto& ua : accum) {
                        const MG94Matrix& mg = *ua.mg;
                        W.noalias() = mg.V_pi.transpose() * ua.H * mg.U_pi.transpose();
                        G_syn.noalias() += W;
                        G_nonsyn.noalias() += ua.omega * W;
                    }

                    std::array<Scalar, 5> dL_dtheta{0.0, 0.0, 0.0, 0.0, 0.0};
                    for (int i = 0; i < S_val; ++i) {
                        const Scalar gs_ii = G_syn(i, i);
                        const Scalar gn_ii = G_nonsyn(i, i);
                        for (int j = 0; j < S_val; ++j) {
                            if (i == j) continue;
                            const auto& diff = abs.gcode->diff_matrix[i][j];
                            if (diff.num_diffs != 1) continue;
                            const int th_idx = pair_map(diff.diff_from[0], diff.diff_to[0]);
                            if (th_idx < 0) continue;
                            const Scalar target_freq = abs.pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]);
                            const Scalar dw = diff.synonymous ? (G_syn(i, j) - gs_ii) : (G_nonsyn(i, j) - gn_ii);
                            dL_dtheta[th_idx] += target_freq * dw;
                        }
                    }

                    grad.resize(5);
                    for (int r = 0; r < 5; ++r) {
                        grad(r) = -cand_theta[r] * dL_dtheta[r];
                    }

                    Scalar cur_fx = -total_ll;
                    if (std::isfinite(cur_fx) && cur_fx < best_fx) {
                        best_fx = cur_fx;
                        best_gtr = cand_gtr;
                    }
                    return cur_fx;
                }
            };

            std::function<int(int, int)> pair_fn = pair_to_theta_idx;
            GtrObjective g_obj{
                *this, all_branches, S, num_patterns, num_nodes,
                cur_alpha, cur_omegas, cur_weights, gtr_p,
                std::numeric_limits<Scalar>::infinity(), gtr_p, pair_fn, {}
            };
            Vector x(5), lb(5), ub(5);
            const Scalar lo = std::log(1e-4);
            const Scalar hi = std::log(20.0);
            x(0) = std::log(std::clamp(gtr_p.theta_AC, 1e-4, 20.0));
            x(1) = std::log(std::clamp(gtr_p.theta_AT, 1e-4, 20.0));
            x(2) = std::log(std::clamp(gtr_p.theta_CG, 1e-4, 20.0));
            x(3) = std::log(std::clamp(gtr_p.theta_CT, 1e-4, 20.0));
            x(4) = std::log(std::clamp(gtr_p.theta_GT, 1e-4, 20.0));
            lb.setConstant(lo);
            ub.setConstant(hi);

            Vector g_dummy(5);
            g_obj(x, g_dummy);

            LBFGSpp::LBFGSBParam<Scalar> opt_param;
            opt_param.m = 5;
            opt_param.epsilon = 1e-4;
            opt_param.max_iterations = 10;

            LBFGSpp::LBFGSBSolver<Scalar> solver(opt_param);
            Scalar fx = 0.0;
            try {
                solver.minimize(g_obj, x, fx, lb, ub);
            } catch (...) {}

            gtr_p = g_obj.best_gtr;
            return std::isfinite(g_obj.best_fx) ? -g_obj.best_fx : -fx;
        };

        auto run_gtr_optimization = [&]() {
            Scalar lnl = run_gtr_optimization_with_params(gtr_params, branch_alpha, branch_omegas, branch_weights);
            compute_syn_scale();
            return lnl;
        };

        auto run_mixture_refinement_with_params = [&](
            std::vector<Scalar>& cur_alpha,
            std::vector<std::vector<Scalar>>& cur_omegas,
            std::vector<std::vector<Scalar>>& cur_weights,
            int32_t constrained_bid = -1,
            bool update_result_branches = false,
            const GTRTemplates* tmpl_override = nullptr
        ) -> Scalar {
            const GTRTemplates& tmpl = tmpl_override ? *tmpl_override : gtr_templates_;
            auto P_b = compute_all_branch_transition_matrices_with(cur_alpha, cur_omegas, cur_weights, &tmpl);
            if (tree.bridges.empty()) {
                Matrix scratch_P;
                return sweep_cavity_dfs(P_b, [&](int32_t bid_iter, const Matrix& V_cid, const Matrix& D_cid, Scalar log_scale_offset, Matrix& P_b_slot, bool& modified) {
                    int M = static_cast<int>(cur_omegas[bid_iter].size());
                    bool is_constrained = (bid_iter == constrained_bid);
                    if (is_constrained && M == 1) {
                        return;
                    }
                    Matrix PD_scratch;
                    Scalar prev_b_ll = eval_node_current_mixture_ll(
                        bid_iter, cur_alpha[bid_iter], cur_omegas[bid_iter], cur_weights[bid_iter],
                        V_cid, D_cid, log_scale_offset, PD_scratch, &tmpl
                    );
                    auto refined_fit = optimize_branch_mixture_mat(
                        bid_iter, M, V_cid, D_cid, is_constrained,
                        cur_alpha[bid_iter], &cur_omegas[bid_iter], &cur_weights[bid_iter],
                        log_scale_offset, &tmpl, true
                    );
                    if (refined_fit.log_l >= prev_b_ll) {
                        cur_alpha[bid_iter] = refined_fit.alpha;
                        cur_omegas[bid_iter] = refined_fit.omegas;
                        cur_weights[bid_iter] = refined_fit.weights;
                        if (update_result_branches) {
                            result.branches[tree.nodes[bid_iter].name].rate_distribution.rates = refined_fit.omegas;
                            result.branches[tree.nodes[bid_iter].name].rate_distribution.weights = refined_fit.weights;
                        }
                        P_b_slot.setZero(S, S);
                        for (size_t k = 0; k < cur_omegas[bid_iter].size(); ++k) {
                            get_q_matrix_for(tmpl, cur_omegas[bid_iter][k]).add_weighted_transition(
                                cur_weights[bid_iter][k], cur_alpha[bid_iter], P_b_slot, scratch_P
                            );
                        }
                        modified = true;
                    }
                });
            }

            auto P_br = compute_all_bridge_transition_matrices_with(cur_alpha, cur_omegas, cur_weights, &tmpl);
            Matrix V_mat_ref, D_mat_ref, scratch_P;
            for (int32_t bid_iter : all_branches) {
                if (!is_active_absrel_branch(bid_iter)) continue;
                int M = static_cast<int>(cur_omegas[bid_iter].size());
                bool is_constrained = (bid_iter == constrained_bid);
                if (is_constrained && M == 1) {
                    continue;
                }
                Scalar log_scale_offset = 0.0;
                compute_branch_context_matrices(bid_iter, P_b, V_mat_ref, D_mat_ref, log_scale_offset, &P_br);

                Matrix PD_scratch;
                Scalar prev_b_ll = eval_node_current_mixture_ll(
                    bid_iter, cur_alpha[bid_iter], cur_omegas[bid_iter], cur_weights[bid_iter],
                    V_mat_ref, D_mat_ref, log_scale_offset, PD_scratch, &tmpl
                );

                auto refined_fit = optimize_branch_mixture_mat(
                    bid_iter, M, V_mat_ref, D_mat_ref, is_constrained,
                    cur_alpha[bid_iter], &cur_omegas[bid_iter], &cur_weights[bid_iter],
                    log_scale_offset, &tmpl, true
                );
                if (refined_fit.log_l >= prev_b_ll) {
                    cur_alpha[bid_iter] = refined_fit.alpha;
                    cur_omegas[bid_iter] = refined_fit.omegas;
                    cur_weights[bid_iter] = refined_fit.weights;
                    prev_b_ll = refined_fit.log_l;
                    if (update_result_branches) {
                        result.branches[tree.nodes[bid_iter].name].rate_distribution.rates = refined_fit.omegas;
                        result.branches[tree.nodes[bid_iter].name].rate_distribution.weights = refined_fit.weights;
                    }
                }
                int32_t b_idx = detached_bridge_index(bid_iter);
                if (b_idx >= 0 && constrained_bid == -1 && update_result_branches) {
                    prev_b_ll = refine_bridge_resolution_lengths(
                        b_idx, cur_alpha, cur_omegas, cur_weights,
                        V_mat_ref, D_mat_ref, log_scale_offset, prev_b_ll, &tmpl
                    );
                }
                P_b[bid_iter].setZero(S, S);
                for (size_t k = 0; k < cur_omegas[bid_iter].size(); ++k) {
                    get_q_matrix_for(tmpl, cur_omegas[bid_iter][k]).add_weighted_transition(
                        cur_weights[bid_iter][k], cur_alpha[bid_iter], P_b[bid_iter], scratch_P
                    );
                }
                P_br = compute_all_bridge_transition_matrices_with(cur_alpha, cur_omegas, cur_weights, &tmpl);
            }
            return compute_tree_log_likelihood(P_b, &P_br);
        };

        auto run_mixture_refinement = [&]() {
            return run_mixture_refinement_with_params(branch_alpha, branch_omegas, branch_weights, -1, true, &gtr_templates_);
        };

        Scalar prev_full_ll = compute_tree_log_likelihood(P_branches);
        const int max_joint_passes = 15;
        std::unique_ptr<ProgressBar> pbar_p4;
        if (show_progress && (force_progress || ProgressBar::is_terminal())) {
            pbar_p4 = std::make_unique<ProgressBar>(
                max_joint_passes,
                "[aBSREL] Full Model Refinement",
                "passes",
                force_progress,
                ProgressBar::Style::SmoothBlocks
            );
        }

        for (int iter = 0; iter < max_joint_passes; ++iter) {
            run_joint_branch_length_lbfgs();
            run_gtr_optimization();
            Scalar cur_full_ll = run_mixture_refinement();

            if (settings.verbose) {
                std::cout << "  [Phase 4 Joint Pass " << iter << "] Log(L) = " << cur_full_ll << " (delta = " << cur_full_ll - prev_full_ll << ")\n";
            }
            if (pbar_p4) {
                std::ostringstream stat;
                stat << "Pass " << (iter + 1) << "/" << max_joint_passes << ": lnL = "
                     << std::fixed << std::setprecision(2) << cur_full_ll;
                pbar_p4->set_status(stat.str());
                pbar_p4->tick();
            }
            if (std::abs(cur_full_ll - prev_full_ll) < 2e-4) {
                break;
            }
            prev_full_ll = cur_full_ll;
        }

        {
            auto saved_alpha = branch_alpha;
            Scalar pre_polish_ll = prev_full_ll;
            Scalar polished_ll = run_joint_branch_length_lbfgs();
            if (!std::isfinite(polished_ll) || polished_ll < pre_polish_ll) {
                branch_alpha = std::move(saved_alpha);
            }
        }

        P_branches = compute_all_branch_transition_matrices();
        Scalar full_ll = compute_tree_log_likelihood(P_branches);
        Scalar full_aicc = compute_aicc(full_ll, current_params);
        result.full_adaptive_fit = {full_ll, current_params, full_aicc};

        if (pbar_p4) {
            std::ostringstream summary;
            summary << "Refinement complete: lnL = " << std::fixed << std::setprecision(2) << full_ll
                    << " (AICc = " << full_aicc << ")";
            pbar_p4->finish(summary.str());
        }

        auto update_full_branch_summaries = [&]() {
            for (const auto& node : tree.nodes) {
                if (!is_active_absrel_branch(node.id)) continue;
                int32_t bid_node = node.id;
                const std::string& bname_node = node.name;
                result.branches[bname_node].rate_distribution.rates = branch_omegas[bid_node];
                result.branches[bname_node].rate_distribution.weights = branch_weights[bid_node];
                result.branches[bname_node].full_branch_length = compute_expected_branch_length(bid_node);
                auto [es, en] = compute_es_en(bid_node);
                result.branches[bname_node].full_es = es;
                result.branches[bname_node].full_en = en;
            }
        };
        update_full_branch_summaries();

        // Phase 5: Testing Selected Branches for Positive Selection
        if (progress_cb) progress_cb("Phase 5: Hypothesis Testing for Selection", 0.80);
        std::vector<std::string> to_test;
        for (const auto& node : tree.nodes) {
            if (!is_active_absrel_branch(node.id)) continue;
            bool test_this = (static_cast<size_t>(node.id) < is_test_branch.size()) ? is_test_branch[node.id] : true;
            if (test_this) {
                to_test.push_back(node.name);
            } else {
                result.branches[node.name].is_tested = false;
            }
        }
        result.tested_branches = to_test;

        std::unique_ptr<ProgressBar> pbar_p5;
        std::atomic<size_t> cand_pos_count{0};
        if (show_progress && (force_progress || ProgressBar::is_terminal())) {
            pbar_p5 = std::make_unique<ProgressBar>(
                to_test.size(),
                "[aBSREL] Selection Testing",
                "branches",
                force_progress,
                ProgressBar::Style::SmoothBlocks
            );
        }

        // Precompute full-model Inside-Outside context ONCE across the tree for all branches
        size_t num_nodes_total = tree.num_nodes();
        std::vector<Matrix> V_full_all(num_nodes_total);
        std::vector<Matrix> D_full_all(num_nodes_total);
        for (int32_t bid_node : all_branches) {
            int rows_needed = (detached_bridge_index(bid_node) >= 0) ? (3 * S) : S;
            V_full_all[bid_node] = Matrix::Zero(rows_needed, num_patterns);
            D_full_all[bid_node] = Matrix::Zero(rows_needed, num_patterns);
        }
        Scalar full_log_scale_offset = 0.0;
        std::vector<Scalar> full_pattern_ll(num_patterns, 0.0);
        auto recompute_full_io_cache = [&]() {
            std::vector<std::array<Matrix, 3>> P_bridges = compute_all_bridge_transition_matrices();
            const auto* P_bridges_ptr = tree.bridges.empty() ? nullptr : &P_bridges;
            std::vector<Scalar> scale_offsets(num_patterns, 0.0);
#ifdef _OPENMP
            const bool in_par_full = omp_in_parallel();
#else
            const bool in_par_full = false;
#endif
            int io_threads = in_par_full ? 1 : LikelihoodEngine::optimal_omp_threads(num_patterns, 16);
            (void)io_threads;
            constexpr size_t B_TILE = 256;
            size_t num_tiles = (num_patterns + B_TILE - 1) / B_TILE;

            #pragma omp parallel num_threads(io_threads) if(!in_par_full && io_threads > 1)
            {
                thread_local LikelihoodEngine::BatchedInsideOutsideWorkspace ws;
                ws.init(num_nodes_total, S, std::min(num_patterns, B_TILE));

                #pragma omp for schedule(static)
                for (size_t t = 0; t < num_tiles; ++t) {
                    size_t p_start = t * B_TILE;
                    size_t p_end = std::min(p_start + B_TILE, num_patterns);
                    size_t B = p_end - p_start;
                    LikelihoodEngine::compute_inside_outside_batch_in_place(
                        tree, aln, p_start, p_end, leaf_to_taxon, P_branches, codon_freqs, S, ws, P_bridges_ptr
                    );
                    for (int32_t bid_node : all_branches) {
                        int32_t b_idx = detached_bridge_index(bid_node);
                        if (b_idx >= 0) {
                            extract_bridge_cavity_tile(b_idx, p_start, B, ws, V_full_all[bid_node], D_full_all[bid_node]);
                        } else {
                            V_full_all[bid_node].middleCols(p_start, B) = ws.V[bid_node].leftCols(B);
                            D_full_all[bid_node].middleCols(p_start, B) = ws.D[bid_node].leftCols(B);
                        }
                    }
                    for (size_t b = 0; b < B; ++b) {
                        size_t p = p_start + b;
                        full_pattern_ll[p] = ws.log_likelihood(b);
                        if (ws.likelihood(b) > 0.0) {
                            scale_offsets[p] = LikelihoodEngine::pattern_weight(aln.patterns[p]) * (ws.log_likelihood(b) - std::log(ws.likelihood(b)));
                        }
                    }
                }
            }
            full_log_scale_offset = LikelihoodEngine::neumaier_sum(scale_offsets);
        };
        recompute_full_io_cache();

        struct Phase5BranchTrial {
            bool evaluated = false;
            Scalar null_ll = -1e20;
            std::vector<Scalar> null_alpha;
            std::vector<std::vector<Scalar>> null_omegas;
            std::vector<std::vector<Scalar>> null_weights;
            GTRParameters null_gtr;
            std::vector<Scalar> null_pattern_ll;
        };

        const int max_p5_restarts = std::max<int>(10, static_cast<int>(to_test.size()) + 2);
        for (int p5_restart = 0; p5_restart <= max_p5_restarts; ++p5_restart) {
            bool full_model_improved = false;

            std::vector<size_t> active_test_indices;
            active_test_indices.reserve(to_test.size());
            std::vector<Phase5BranchTrial> trials(to_test.size());

            for (size_t t_i = 0; t_i < to_test.size(); ++t_i) {
                const auto& bname = to_test[t_i];
                int32_t bid = result.branches[bname].node_id;
                Scalar max_omega = *std::max_element(branch_omegas[bid].begin(), branch_omegas[bid].end());
                if (max_omega > 1.0) {
                    active_test_indices.push_back(t_i);
                }
            }

            // Evaluate constrained-null optimizations across active branches in parallel (deterministic: no shared writes)
            int p5_threads = LikelihoodEngine::optimal_omp_threads(active_test_indices.size(), 1);
            (void)p5_threads;
            #pragma omp parallel num_threads(p5_threads) if(p5_threads > 1)
            {
                Matrix V_null_mat(S, num_patterns);
                Matrix D_null_mat(S, num_patterns);
                #pragma omp for schedule(dynamic, 1)
                for (size_t ai = 0; ai < active_test_indices.size(); ++ai) {
                    size_t t_idx = active_test_indices[ai];
                    const std::string& bname = to_test[t_idx];
                    const auto& bres_const = result.branches.at(bname);
                    int32_t bid = bres_const.node_id;

                    Phase5BranchTrial& tr = trials[t_idx];
                    tr.evaluated = true;
                    tr.null_alpha = branch_alpha;
                    tr.null_omegas = branch_omegas;
                    tr.null_weights = branch_weights;
                    tr.null_gtr = gtr_params;
                    tr.null_ll = -1e20;
                    GTRTemplates null_tmpl = gtr_templates_;

                    bool screened_low_lrt = false;
                    if (bres_const.rate_classes == 1) {
                        Scalar full_omega = tr.null_omegas[bid][0];
                        tr.null_omegas[bid] = {1.0};
                        tr.null_weights[bid] = {1.0};

                        Scalar cur_exp = null_tmpl.syn_scale_factor + full_omega * null_tmpl.nonsyn_scale_factor;
                        Scalar null_exp = null_tmpl.syn_scale_factor + null_tmpl.nonsyn_scale_factor;
                        if (null_exp > 1e-12) {
                            tr.null_alpha[bid] = std::clamp(branch_alpha[bid] * (cur_exp / null_exp), 1e-6, 1000.0);
                        }

                        const int max_null_passes = 6;
                        Scalar prev_nll = -1e20;
                        for (int n_pass = 0; n_pass < max_null_passes; ++n_pass) {
                            const Matrix* V_ctx = &V_full_all[bid];
                            const Matrix* D_ctx = &D_full_all[bid];
                            Scalar null_scale_offset = full_log_scale_offset;
                            if (n_pass > 0) {
                                auto P_null = compute_all_branch_transition_matrices_with(tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl);
                                auto P_null_br = compute_all_bridge_transition_matrices_with(tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl);
                                compute_branch_context_matrices(
                                    bid, P_null, V_null_mat, D_null_mat, null_scale_offset,
                                    tree.bridges.empty() ? nullptr : &P_null_br
                                );
                                V_ctx = &V_null_mat;
                                D_ctx = &D_null_mat;
                            }
                            LocalBranchFit fit = optimize_branch_mixture_mat(
                                bid, 1, *V_ctx, *D_ctx, true,
                                tr.null_alpha[bid], &tr.null_omegas[bid], &tr.null_weights[bid],
                                null_scale_offset, &null_tmpl, (n_pass > 0)
                            );
                            tr.null_alpha[bid] = fit.alpha;
                            tr.null_omegas[bid] = fit.omegas;
                            tr.null_weights[bid] = fit.weights;

                            if (n_pass == 0 && std::isfinite(fit.log_l) && fit.log_l <= full_ll + 1e-4 &&
                                2.0 * (full_ll - fit.log_l) < 0.25) {
                                Scalar cur_nll = run_joint_branch_length_lbfgs_with_params(
                                    tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl, 8
                                );
                                tr.null_ll = std::max(fit.log_l, cur_nll);
                                screened_low_lrt = (tr.null_ll <= full_ll + 1e-4);
                                break;
                            }

                            Scalar cur_nll = run_joint_branch_length_lbfgs_with_params(tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl);
                            if (n_pass > 0 && std::abs(cur_nll - prev_nll) < 1e-3) {
                                tr.null_ll = cur_nll;
                                break;
                            }
                            tr.null_ll = cur_nll;
                            prev_nll = cur_nll;
                        }
                    } else {
                        Scalar full_omega_max = tr.null_omegas[bid].back();
                        tr.null_omegas[bid].back() = 1.0;
                        if (full_omega_max > 2.0) {
                            Scalar cur_exp = null_tmpl.syn_scale_factor + full_omega_max * null_tmpl.nonsyn_scale_factor;
                            Scalar null_exp = null_tmpl.syn_scale_factor + null_tmpl.nonsyn_scale_factor;
                            Scalar p_max = tr.null_weights[bid].back();
                            if (null_exp > 1e-12 && p_max > 0.05) {
                                Scalar scale_ratio = 1.0 + p_max * (cur_exp / null_exp - 1.0);
                                scale_ratio = std::clamp(scale_ratio, 1.0, 10.0);
                                tr.null_alpha[bid] = std::clamp(branch_alpha[bid] * scale_ratio, 1e-6, 1000.0);
                            }
                        }

                        const int max_null_passes = 6;
                        Scalar prev_nll = -1e20;
                        for (int n_pass = 0; n_pass < max_null_passes; ++n_pass) {
                            const Matrix* V_ctx = &V_full_all[bid];
                            const Matrix* D_ctx = &D_full_all[bid];
                            Scalar null_scale_offset = full_log_scale_offset;
                            if (n_pass > 0) {
                                auto P_null = compute_all_branch_transition_matrices_with(tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl);
                                auto P_null_br = compute_all_bridge_transition_matrices_with(tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl);
                                compute_branch_context_matrices(
                                    bid, P_null, V_null_mat, D_null_mat, null_scale_offset,
                                    tree.bridges.empty() ? nullptr : &P_null_br
                                );
                                V_ctx = &V_null_mat;
                                D_ctx = &D_null_mat;
                            }

                            LocalBranchFit fit = optimize_branch_mixture_mat(
                                bid, bres_const.rate_classes, *V_ctx, *D_ctx, true,
                                tr.null_alpha[bid], &tr.null_omegas[bid], &tr.null_weights[bid],
                                null_scale_offset, &null_tmpl, (n_pass > 0)
                            );
                            tr.null_alpha[bid] = fit.alpha;
                            tr.null_omegas[bid] = fit.omegas;
                            tr.null_weights[bid] = fit.weights;

                            if (n_pass == 0 && std::isfinite(fit.log_l) && fit.log_l <= full_ll + 1e-4 &&
                                2.0 * (full_ll - fit.log_l) < 0.25) {
                                Scalar cur_nll = run_joint_branch_length_lbfgs_with_params(
                                    tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl, 8
                                );
                                tr.null_ll = std::max(fit.log_l, cur_nll);
                                screened_low_lrt = (tr.null_ll <= full_ll + 1e-4);
                                break;
                            }

                            Scalar cur_nll = run_joint_branch_length_lbfgs_with_params(tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl);
                            if (n_pass > 0 && std::abs(cur_nll - prev_nll) < 1e-3) {
                                tr.null_ll = cur_nll;
                                break;
                            }
                            tr.null_ll = cur_nll;
                            prev_nll = cur_nll;
                        }
                    }

                    // Relax GTR rates and non-tested branches' mixtures inside the null loop (pure local null_tmpl, never mutating this)
                    // Tier-2 exact upper-bound gate: skip when guaranteed upper bound on LRT is < 1.5
                    if (!screened_low_lrt && std::isfinite(tr.null_ll) &&
                        (tr.null_ll > full_ll + 1e-4 || 2.0 * (full_ll - tr.null_ll) >= 1.5)) {
                        Scalar prev_full_null_ll = tr.null_ll;
                        const int max_full_null_passes = 6;
                        for (int n_pass = 0; n_pass < max_full_null_passes; ++n_pass) {
                            run_gtr_optimization_with_params(tr.null_gtr, tr.null_alpha, tr.null_omegas, tr.null_weights);
                            null_tmpl = build_gtr_templates(tr.null_gtr);
                            run_mixture_refinement_with_params(tr.null_alpha, tr.null_omegas, tr.null_weights, bid, false, &null_tmpl);
                            Scalar cur_nll = run_joint_branch_length_lbfgs_with_params(tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl);
                            if (cur_nll > tr.null_ll) {
                                tr.null_ll = cur_nll;
                            }
                            if (std::abs(cur_nll - prev_full_null_ll) < 1e-3) {
                                break;
                            }
                            prev_full_null_ll = cur_nll;
                        }
                    }

                    auto P_null_final = compute_all_branch_transition_matrices_with(
                        tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl
                    );
                    auto P_null_br_final = compute_all_bridge_transition_matrices_with(
                        tr.null_alpha, tr.null_omegas, tr.null_weights, &null_tmpl
                    );
                    tr.null_pattern_ll = compute_pattern_unweighted_log_likelihoods(
                        P_null_final, tree.bridges.empty() ? nullptr : &P_null_br_final
                    );
                }
            }

            for (size_t t_idx = 0; t_idx < to_test.size(); ++t_idx) {
                const std::string& bname = to_test[t_idx];
                auto& bres = result.branches[bname];
                int32_t bid = bres.node_id;

                if (pbar_p5 && p5_restart == 0) {
                    size_t cpos = cand_pos_count.load(std::memory_order_relaxed);
                    std::string tag = (cpos > 0) ? (" (+" + std::to_string(cpos) + " pos)") : "";
                    pbar_p5->set_status(bname + tag);
                }

                if (!trials[t_idx].evaluated) {
                    bres.lrt = 0.0;
                    bres.uncorrected_p_value = 1.0;
                    bres.sites_ebf_100 = 0;
                    bres.tested_null_site_log_l.clear();
                    bres.class_posteriors.clear();
                    if (pbar_p5 && p5_restart == 0) {
                        pbar_p5->tick();
                    }
                    if (progress_cb && p5_restart == 0) {
                        double frac = 0.80 + 0.15 * (static_cast<double>(t_idx + 1) / static_cast<double>(to_test.size()));
                        progress_cb("Phase 5: Hypothesis Testing (" + bname + ": w_max <= 1)", frac);
                    }
                    continue;
                }

                if (trials[t_idx].null_pattern_ll.size() == num_patterns) {
                    bres.tested_null_site_log_l.resize(aln.num_codons);
                    for (size_t s = 0; s < aln.num_codons; ++s) {
                        bres.tested_null_site_log_l[s] = trials[t_idx].null_pattern_ll[aln.site_to_pattern[s]];
                    }
                } else {
                    bres.tested_null_site_log_l.clear();
                }

                Scalar null_ll = trials[t_idx].null_ll;

                // F-080: If null_ll > full_ll + 1e-4, warm-start the full model from the null configuration
                if (p5_restart < max_p5_restarts && std::isfinite(null_ll) && null_ll > -1e19 && null_ll > full_ll + 1e-4) {
                    auto saved_alpha = branch_alpha;
                    auto saved_omegas = branch_omegas;
                    auto saved_weights = branch_weights;
                    GTRParameters saved_gtr = gtr_params;

                    branch_alpha = trials[t_idx].null_alpha;
                    branch_omegas = trials[t_idx].null_omegas;
                    branch_weights = trials[t_idx].null_weights;
                    gtr_params = trials[t_idx].null_gtr;
                    compute_syn_scale();

                    Scalar prev_ws_ll = null_ll;
                    for (int ws_pass = 0; ws_pass < 15; ++ws_pass) {
                        run_joint_branch_length_lbfgs();
                        run_gtr_optimization();
                        Scalar cur_ws_ll = run_mixture_refinement();
                        if (std::abs(cur_ws_ll - prev_ws_ll) < 1e-3) break;
                        prev_ws_ll = cur_ws_ll;
                    }
                    P_branches = compute_all_branch_transition_matrices();
                    Scalar new_full_ll = compute_tree_log_likelihood(P_branches);
                    if (new_full_ll < null_ll || !std::isfinite(new_full_ll)) {
                        branch_alpha = trials[t_idx].null_alpha;
                        branch_omegas = trials[t_idx].null_omegas;
                        branch_weights = trials[t_idx].null_weights;
                        gtr_params = trials[t_idx].null_gtr;
                        compute_syn_scale();
                        P_branches = compute_all_branch_transition_matrices();
                        new_full_ll = compute_tree_log_likelihood(P_branches);
                    }
                    if (std::isfinite(new_full_ll) && new_full_ll > full_ll) {
                        full_ll = new_full_ll;
                        full_aicc = compute_aicc(full_ll, current_params);
                        result.full_adaptive_fit = {full_ll, current_params, full_aicc};
                        update_full_branch_summaries();
                        recompute_full_io_cache();
                        full_model_improved = true;
                        break; // Restart Phase 5 in deterministic order
                    } else {
                        branch_alpha = std::move(saved_alpha);
                        branch_omegas = std::move(saved_omegas);
                        branch_weights = std::move(saved_weights);
                        gtr_params = saved_gtr;
                        compute_syn_scale();
                        P_branches = compute_all_branch_transition_matrices();
                    }
                }

                const Matrix& V_branch_full = V_full_all[bid];
                const Matrix& D_branch_full = D_full_all[bid];

                const bool valid_lls = std::isfinite(null_ll) && std::isfinite(full_ll) &&
                                       null_ll > -1e19 && full_ll > -1e19;
                Scalar lrt = valid_lls ? 2.0 * (full_ll - null_ll) : 0.0;
                if (!valid_lls || lrt <= 0.0 || !std::isfinite(lrt)) {
                    lrt = 0.0;
                    bres.lrt = 0.0;
                    // F-080: When a tested branch had unconstrained omega_K > 1 and lrt == 0.0, set p_value = 0.5 (matching aBSREL.bf:938)
                    bres.uncorrected_p_value = 0.5;
                } else {
                    bres.lrt = lrt;
                    bres.uncorrected_p_value = compute_mixture_p_value(lrt);
                }

                // Compute Empirical Bayes Factors per site
                size_t K = bres.rate_classes;
                Scalar p_pos = bres.rate_distribution.weights.back();
                Scalar prior_odds = (p_pos > 0.0 && p_pos < 1.0) ? (p_pos / (1.0 - p_pos)) : 1.0;

                int sites_ebf_count = 0;
                bres.site_ebf.assign(aln.num_codons, 1.0);

                // Compute pattern EBFs and class posteriors
                std::vector<Scalar> pattern_ebf(num_patterns, 1.0);
                const bool emit_class_posteriors =
                    (K >= 2 && !bres.rate_distribution.rates.empty() && bres.rate_distribution.rates.back() > 1.0);
                std::vector<std::vector<Scalar>> pattern_post;
                if (emit_class_posteriors) {
                    pattern_post.assign(K, std::vector<Scalar>(num_patterns, 0.0));
                }
                Scalar alpha = branch_alpha[bid];
                std::vector<Matrix> PD_comps(K);
                for (size_t k = 0; k < K; ++k) {
                    const MG94Matrix& mat = get_q_matrix(bres.rate_distribution.rates[k]);
                    apply_node_class_transition(bid, mat, alpha, D_branch_full, PD_comps[k]);
                }

                for (size_t p = 0; p < num_patterns; ++p) {
                    std::vector<Scalar> comp_L(K);
                    Scalar denom = 0.0;
                    for (size_t k = 0; k < K; ++k) {
                        Scalar L_k = V_branch_full.col(p).dot(PD_comps[k].col(p));
                        comp_L[k] = bres.rate_distribution.weights[k] * L_k;
                        denom += comp_L[k];
                    }
                    if (emit_class_posteriors) {
                        if (denom > 1e-300) {
                            for (size_t k = 0; k < K; ++k) {
                                pattern_post[k][p] = comp_L[k] / denom;
                            }
                        } else {
                            for (size_t k = 0; k < K; ++k) {
                                pattern_post[k][p] = bres.rate_distribution.weights[k];
                            }
                        }
                    }
                    if (denom > 1e-300 && p_pos < 1.0) {
                        Scalar post_pos = comp_L.back() / denom;
                        Scalar one_minus_post = std::max<Scalar>(1e-300, 1.0 - post_pos);
                        Scalar post_odds = post_pos / one_minus_post;
                        pattern_ebf[p] = post_odds / prior_odds;
                    }
                }

                // Map pattern EBF and class posteriors to sites
                for (size_t s = 0; s < aln.num_codons; ++s) {
                    size_t p = aln.site_to_pattern[s];
                    Scalar ebf = pattern_ebf[p];
                    bres.site_ebf[s] = ebf;
                    if (ebf >= 100.0) {
                        sites_ebf_count++;
                    }
                }
                bres.sites_ebf_100 = sites_ebf_count;
                if (emit_class_posteriors) {
                    bres.class_posteriors.assign(K, std::vector<Scalar>(aln.num_codons, 0.0));
                    for (size_t k = 0; k < K; ++k) {
                        for (size_t s = 0; s < aln.num_codons; ++s) {
                            bres.class_posteriors[k][s] = pattern_post[k][aln.site_to_pattern[s]];
                        }
                    }
                } else {
                    bres.class_posteriors.clear();
                }

                if (bres.uncorrected_p_value <= settings.p_threshold) {
                    cand_pos_count.fetch_add(1, std::memory_order_relaxed);
                }
                if (pbar_p5 && p5_restart == 0) {
                    size_t cpos = cand_pos_count.load(std::memory_order_relaxed);
                    if (cpos > 0) {
                        pbar_p5->set_status("\033[1;32m+" + std::to_string(cpos) + "\033[0m candidate positive (" + bname + ")");
                    } else {
                        pbar_p5->set_status(bname);
                    }
                    pbar_p5->tick();
                }

                if (progress_cb && p5_restart == 0) {
                    double frac = 0.80 + 0.15 * (static_cast<double>(t_idx + 1) / static_cast<double>(to_test.size()));
                    progress_cb("Phase 5: Hypothesis Testing (" + bname + ": p=" + std::to_string(bres.uncorrected_p_value).substr(0, 6) + ")", frac);
                }
            }
            if (!full_model_improved) break;
        }

        // Map full-model pattern log-likelihoods and Viterbi ancestral substitutions to sites
        result.unconstrained_site_log_l.resize(aln.num_codons);
        for (size_t s = 0; s < aln.num_codons; ++s) {
            result.unconstrained_site_log_l[s] = full_pattern_ll[aln.site_to_pattern[s]];
        }

        std::vector<ABSRELResult::SiteSubstitutionMap> pat_subs(num_patterns);
        int anc_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 4);
        (void)anc_threads;
        #pragma omp parallel num_threads(anc_threads) if(anc_threads > 1 && num_patterns > 1)
        {
            #pragma omp for schedule(dynamic, 4)
            for (size_t p = 0; p < num_patterns; ++p) {
                auto vit = hyphy::core::ancestral::reconstruct_viterbi_states(
                    tree, aln.patterns[p], leaf_to_taxon, P_branches, codon_freqs, S
                );
                auto& dst = pat_subs[p];
                dst.root_codon = (vit.root_state >= 0 && vit.root_state < S)
                    ? gcode->sense_codons[vit.root_state]
                    : std::string("---");
                if (!vit.is_constant) {
                    for (size_t nid = 0; nid < num_nodes_total; ++nid) {
                        if (static_cast<int32_t>(nid) == tree.root_id) continue;
                        const auto& nd = tree.nodes[nid];
                        if (nd.parent_id < 0 || static_cast<size_t>(nd.parent_id) >= num_nodes_total) continue;
                        const int8_t pst = vit.node_states[nd.parent_id];
                        const int8_t cst = vit.node_states[nid];
                        if (pst != cst && pst >= 0 && cst >= 0 && pst < S && cst < S && !nd.name.empty()) {
                            dst.branch_codons.emplace_back(nd.name, gcode->sense_codons[cst]);
                        }
                    }
                }
            }
        }
        result.site_substitutions.resize(aln.num_codons);
        for (size_t s = 0; s < aln.num_codons; ++s) {
            result.site_substitutions[s] = pat_subs[aln.site_to_pattern[s]];
        }

        // Phase 6: Holm-Bonferroni correction
        if (progress_cb) progress_cb("Phase 6: Multiple Testing Correction", 0.95);
        size_t m = to_test.size();
        std::vector<Scalar> raw_p_vals(m);
        for (size_t i = 0; i < m; ++i) {
            raw_p_vals[i] = result.branches[to_test[i]].uncorrected_p_value;
        }
        std::vector<Scalar> corr_p_vals = hyphy::core::stats::holm_bonferroni(raw_p_vals);
        for (size_t i = 0; i < m; ++i) {
            const std::string& bname = to_test[i];
            Scalar final_p = corr_p_vals[i];
            result.branches[bname].corrected_p_value = final_p;
            if (final_p <= settings.p_threshold) {
                result.branches[bname].is_positive = true;
                result.positive_branches.push_back(bname);
            }
        }

        if (pbar_p5) {
            std::ostringstream summary;
            summary << "\033[1;32m" << result.positive_branches.size()
                    << " branch(es) under episodic diversifying selection\033[0m (p ≤ "
                    << std::fixed << std::setprecision(2) << settings.p_threshold << ")";
            pbar_p5->finish(summary.str());
        }

        auto t_end = std::chrono::high_resolution_clock::now();
        result.runtime_seconds = std::chrono::duration<double>(t_end - t_start).count();
        if (progress_cb) progress_cb("Analysis Complete", 1.0);

        return result;
    }
};

} // namespace hyphy::analyses
