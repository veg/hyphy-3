#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include <vector>
#include <cmath>
#include <iostream>
#include <cctype>
#include <algorithm>
#include <atomic>
#include <bit>
#if defined(__APPLE__) && defined(EIGEN_USE_BLAS) && !defined(__EMSCRIPTEN__)
#if __has_include(<vecLib/thread_api.h>)
#include <vecLib/thread_api.h>
#define HYPHY3_HAS_VECLIB_THREAD_API 1
#endif
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::core {

class LikelihoodEngine {
public:
    static inline void ensure_single_threaded_blas() {
#if defined(HYPHY3_HAS_VECLIB_THREAD_API) && defined(ACCELERATE_NEW_LAPACK)
        // BLASSetThreading is per-thread (stored in TLS), so track once per calling thread.
        thread_local bool initialized = false;
        if (!initialized) {
            if (__builtin_available(macOS 15.0, *)) {
                BLASSetThreading(BLAS_THREADING_SINGLE_THREADED);
            }
            initialized = true;
        }
#endif
    }

    static inline std::atomic<int>& user_requested_threads_storage() {
        static std::atomic<int> val{0};
        return val;
    }

    static void set_user_requested_threads(int n) {
        ensure_single_threaded_blas();
        user_requested_threads_storage().store(n, std::memory_order_relaxed);
    }

    static int get_user_requested_threads() {
        ensure_single_threaded_blas();
        return user_requested_threads_storage().load(std::memory_order_relaxed);
    }

    static inline Scalar pattern_weight(const SitePattern& pattern) {
        return pattern.has_custom_weight ? pattern.effective_weight : static_cast<Scalar>(pattern.weight);
    }

    static inline Scalar effective_site_weight(const Alignment& aln, size_t site_idx, bool weight_enabled) {
        if (!weight_enabled || site_idx >= aln.site_homology_posteriors.size()) {
            return 1.0;
        }
        Scalar pp = aln.site_homology_posteriors[site_idx];
        return std::isfinite(pp) ? std::clamp<Scalar>(pp, 0.0, 1.0) : 1.0;
    }

    // Neumaier compensated summation for deterministic, high-precision reduction across site patterns
    static inline void neumaier_acc(Scalar& sum, Scalar& c, Scalar x) {
        Scalar t = sum + x;
        if (std::abs(sum) >= std::abs(x)) {
            c += (sum - t) + x;
        } else {
            c += (x - t) + sum;
        }
        sum = t;
    }

    static Scalar neumaier_sum(const std::vector<Scalar>& terms) {
        Scalar sum = 0.0;
        Scalar c = 0.0;
        for (Scalar x : terms) {
            neumaier_acc(sum, c, x);
        }
        return sum + c;
    }

    static Scalar neumaier_frobenius_dot(const Matrix& A, const Matrix& B) {
        Scalar sum = 0.0;
        Scalar c = 0.0;
        const Eigen::Index cols = A.cols();
        const Eigen::Index rows = A.rows();
        for (Eigen::Index col = 0; col < cols; ++col) {
            for (Eigen::Index row = 0; row < rows; ++row) {
                neumaier_acc(sum, c, A(row, col) * B(row, col));
            }
        }
        return sum + c;
    }

    static inline void compute_symmetric_loewner(const Vector& evals, Scalar tb, Matrix& E) {
        const int S = static_cast<int>(evals.size());
        Vector exp_lam = (evals * tb).array().exp().matrix();
        E.resize(S, S);
        for (int i = 0; i < S; ++i) {
            const Scalar li = evals(i);
            const Scalar ei = exp_lam(i);
            E(i, i) = tb * ei;
            for (int j = i + 1; j < S; ++j) {
                const Scalar diff = li - evals(j);
                const Scalar val = (std::abs(diff) < 1e-9) ? (tb * ei) : ((ei - exp_lam(j)) / diff);
                E(i, j) = val;
                E(j, i) = val;
            }
        }
    }

    template <typename VecType>
    static inline void compute_leaf_P_D_single(
        const Matrix& P_cid,
        const SitePattern& pattern,
        size_t t_idx,
        int S,
        VecType& out_col
    ) {
        if (out_col.size() != S) {
            out_col.resize(S);
        }
        if (t_idx == static_cast<size_t>(-1) || t_idx >= pattern.states.size()) {
            out_col.noalias() = P_cid.rowwise().sum();
            return;
        }
        const int8_t st = pattern.states[t_idx];
        if (st >= 0 && st < S) {
            out_col = P_cid.col(st);
            return;
        }
        if (t_idx < pattern.ambiguous_masks.size() && pattern.ambiguous_masks[t_idx] != 0) {
            const uint64_t all_sense = (S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1);
            uint64_t mask = pattern.ambiguous_masks[t_idx] & all_sense;
            if (mask == 0) {
                out_col.setZero();
                return;
            }
            if (mask == all_sense) {
                out_col.noalias() = P_cid.rowwise().sum();
                return;
            }
            const int first_s = std::countr_zero(mask);
            out_col = P_cid.col(first_s);
            mask &= (mask - 1);
            while (mask) {
                const int s = std::countr_zero(mask);
                out_col += P_cid.col(s);
                mask &= (mask - 1);
            }
            return;
        }
        out_col.noalias() = P_cid.rowwise().sum();
    }

    static inline void compute_leaf_P_D_batch(
        const Matrix& P_cid,
        const Alignment& aln,
        size_t p_start,
        Eigen::Index B,
        size_t t_idx,
        int S,
        Eigen::Ref<Matrix> out_P_D,
        Vector& row_sum_scratch
    ) {
        if (t_idx == static_cast<size_t>(-1)) {
            row_sum_scratch.noalias() = P_cid.rowwise().sum();
            out_P_D.colwise() = row_sum_scratch;
            return;
        }
        bool has_row_sum = false;
        const uint64_t all_sense = (S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1);
        for (Eigen::Index b = 0; b < B; ++b) {
            const SitePattern& pat = aln.patterns[p_start + static_cast<size_t>(b)];
            auto col = out_P_D.col(b);
            if (t_idx >= pat.states.size()) {
                if (!has_row_sum) {
                    row_sum_scratch.noalias() = P_cid.rowwise().sum();
                    has_row_sum = true;
                }
                col = row_sum_scratch;
                continue;
            }
            const int8_t st = pat.states[t_idx];
            if (st >= 0 && st < S) {
                col = P_cid.col(st);
            } else if (t_idx < pat.ambiguous_masks.size() && pat.ambiguous_masks[t_idx] != 0) {
                uint64_t mask = pat.ambiguous_masks[t_idx] & all_sense;
                if (mask == 0) {
                    col.setZero();
                } else if (mask == all_sense) {
                    if (!has_row_sum) {
                        row_sum_scratch.noalias() = P_cid.rowwise().sum();
                        has_row_sum = true;
                    }
                    col = row_sum_scratch;
                } else {
                    const int first_s = std::countr_zero(mask);
                    col = P_cid.col(first_s);
                    mask &= (mask - 1);
                    while (mask) {
                        const int s = std::countr_zero(mask);
                        col += P_cid.col(s);
                        mask &= (mask - 1);
                    }
                }
            } else {
                if (!has_row_sum) {
                    row_sum_scratch.noalias() = P_cid.rowwise().sum();
                    has_row_sum = true;
                }
                col = row_sum_scratch;
            }
        }
    }

    template <typename VecType>
    static inline void init_leaf_likelihood(
        const SitePattern& pattern,
        size_t t_idx,
        int S,
        VecType& out_L,
        const std::vector<Scalar>* taxon_leaf_pp = nullptr,
        const Vector* stationary_pi = nullptr
    ) {
        if constexpr (requires { out_L.resize(S); }) {
            if (out_L.size() != S) {
                out_L.resize(S);
            }
        }
        if (t_idx == static_cast<size_t>(-1)) {
            out_L.setOnes();
            return;
        }
        Scalar p_hom = 1.0;
        if (taxon_leaf_pp != nullptr && stationary_pi != nullptr &&
            t_idx < taxon_leaf_pp->size() && stationary_pi->size() == S) {
            Scalar raw_p = (*taxon_leaf_pp)[t_idx];
            if (std::isfinite(raw_p)) {
                p_hom = std::clamp<Scalar>(raw_p, 0.0, 1.0);
            }
        }
        int8_t state = pattern.states[t_idx];
        if (state >= 0 && state < S) {
            if (p_hom < 0.999999) {
                out_L.setConstant((1.0 - p_hom) * (*stationary_pi)(state));
                out_L(state) += p_hom;
            } else {
                out_L.setZero();
                out_L(state) = 1.0;
            }
        } else if (t_idx < pattern.ambiguous_masks.size() && pattern.ambiguous_masks[t_idx] != 0) {
            uint64_t mask = pattern.ambiguous_masks[t_idx];
            uint64_t all_sense = (S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1);
            if ((mask & all_sense) == all_sense) {
                out_L.setOnes();
            } else if (p_hom < 0.999999) {
                Scalar pi_mask = 0.0;
                for (int s = 0; s < S; ++s) {
                    if (mask & (uint64_t(1) << s)) {
                        pi_mask += (*stationary_pi)(s);
                    }
                }
                out_L.setConstant((1.0 - p_hom) * pi_mask);
                for (int s = 0; s < S; ++s) {
                    if (mask & (uint64_t(1) << s)) {
                        out_L(s) += p_hom;
                    }
                }
            } else {
                out_L.setZero();
                for (int s = 0; s < S; ++s) {
                    if (mask & (uint64_t(1) << s)) {
                        out_L(s) = 1.0;
                    }
                }
            }
        } else {
            out_L.setOnes();
        }
    }

    // Workload-aware OpenMP thread cap to prevent thread oversubscription and allocator/barrier contention
    // on small alignments (e.g. 135 patterns on 48- or 64-core servers).
    static int optimal_omp_threads(size_t num_items, size_t min_items_per_thread = 16, int default_cap = 8) {
        ensure_single_threaded_blas();
#ifdef _OPENMP
        int max_t = omp_get_max_threads();
        int user_t = get_user_requested_threads();
        int cap = (user_t > 0) ? std::min(max_t, user_t) : std::min(max_t, std::max(default_cap, 1));
        int work_cap = static_cast<int>(std::max<size_t>(1, (num_items + min_items_per_thread - 1) / min_items_per_thread));
        return std::max(1, std::min({max_t, cap, work_cap}));
#else
        (void)num_items;
        (void)min_items_per_thread;
        (void)default_cap;
        return 1;
#endif
    }

    static size_t find_taxon_index(const Alignment& aln, const std::string& name, bool has_model_tag = false) {
        std::string clean_name = name;
        if (clean_name.size() >= 2 && ((clean_name.front() == '\'' && clean_name.back() == '\'') || (clean_name.front() == '"' && clean_name.back() == '"'))) {
            clean_name = clean_name.substr(1, clean_name.size() - 2);
        }
        auto it = aln.taxon_to_index.find(clean_name);
        if (it != aln.taxon_to_index.end()) return it->second;

        // Fast O(1) case-insensitive lookup
        std::string lower = clean_name;
        std::transform(lower.begin(), lower.end(), lower.begin(), [](unsigned char c) { return std::tolower(c); });
        auto it_lower = aln.lower_taxon_to_index.find(lower);
        if (it_lower != aln.lower_taxon_to_index.end()) return it_lower->second;

        // Support Newick "Taxon_{FG}" paired against normalized FASTA "Taxon"
        if (has_model_tag && clean_name.size() >= 2 && clean_name.back() == '_') {
            std::string trimmed = clean_name.substr(0, clean_name.size() - 1);
            auto it_t = aln.taxon_to_index.find(trimmed);
            if (it_t != aln.taxon_to_index.end()) return it_t->second;
            std::string trimmed_low = trimmed;
            std::transform(trimmed_low.begin(), trimmed_low.end(), trimmed_low.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            auto it_tl = aln.lower_taxon_to_index.find(trimmed_low);
            if (it_tl != aln.lower_taxon_to_index.end()) return it_tl->second;
        }

        // Unique prefix fallback (e.g. species tree leaf "HUMAN" matching "HUMAN015495" in 20333182,
        // or genus leaf "Homo" matching "Homo_sapiens" in 25716091) when length >= 3
        if (lower.size() >= 3) {
            size_t matched_idx = static_cast<size_t>(-1);
            size_t match_count = 0;
            for (const auto& [seq_lower, idx] : aln.lower_taxon_to_index) {
                if ((seq_lower.size() > lower.size() && seq_lower.compare(0, lower.size(), lower) == 0) ||
                    (seq_lower.size() >= 3 && lower.size() > seq_lower.size() && lower.compare(0, seq_lower.size(), seq_lower) == 0)) {
                    matched_idx = idx;
                    match_count++;
                }
            }
            if (match_count == 1) {
                return matched_idx;
            }
        }

        return static_cast<size_t>(-1);
    }

    static void reconcile_tree_leaf_names(Tree& tree, const Alignment& aln) {
        std::vector<bool> claimed(aln.sequences.size(), false);
        // Reserve exact (case-sensitive) matches first so shorter prefix leaves
        // cannot steal an alignment taxon that another leaf matches exactly.
        for (const auto& node : tree.nodes) {
            if (!node.is_leaf) continue;
            auto it = aln.taxon_to_index.find(node.name);
            if (it != aln.taxon_to_index.end() && it->second < claimed.size()) {
                claimed[it->second] = true;
            }
        }
        bool any_renamed = false;
        for (auto& node : tree.nodes) {
            if (node.is_leaf) {
                size_t idx = find_taxon_index(aln, node.name, !node.model_tag.empty());
                if (idx != static_cast<size_t>(-1) && idx < aln.sequences.size()) {
                    const bool is_exact = (node.name == aln.sequences[idx].name);
                    if (!is_exact && claimed[idx]) {
                        // Another tree leaf already claimed this alignment taxon.
                        continue;
                    }
                    claimed[idx] = true;
                    if (!is_exact) {
                        node.name = aln.sequences[idx].name;
                        any_renamed = true;
                    }
                    if (node.model_tag.empty() && !aln.header_branch_tags.empty()) {
                        auto it_tag = aln.header_branch_tags.find(aln.sequences[idx].name);
                        if (it_tag == aln.header_branch_tags.end()) {
                            std::string low = aln.sequences[idx].name;
                            std::transform(low.begin(), low.end(), low.begin(),
                                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                            it_tag = aln.header_branch_tags.find(low);
                        }
                        if (it_tag != aln.header_branch_tags.end() && !it_tag->second.empty()) {
                            node.model_tag = it_tag->second;
                        }
                    }
                }
            }
        }
        if (any_renamed) {
            tree.leaf_name_to_id.clear();
            for (const auto& nd : tree.nodes) {
                if (nd.is_leaf) {
                    tree.leaf_name_to_id[nd.name] = nd.id;
                }
            }
        }
    }

    static std::vector<size_t> build_leaf_to_taxon_map(const Tree& tree, const Alignment& aln) {
        size_t num_nodes = tree.num_nodes();
        std::vector<size_t> leaf_to_taxon(num_nodes, static_cast<size_t>(-1));
        size_t leaves = 0, matched = 0;
        const bool empty_maps = aln.taxon_to_index.empty() && !aln.taxon_names.empty();
        std::unordered_map<std::string, size_t> fallback_map;
        if (empty_maps) {
            fallback_map.reserve(aln.taxon_names.size() * 2);
            for (size_t i = 0; i < aln.taxon_names.size(); ++i) {
                fallback_map.emplace(aln.taxon_names[i], i);
            }
        }
        for (const auto& node : tree.nodes) {
            if (node.is_leaf) {
                leaves++;
                size_t idx = static_cast<size_t>(-1);
                if (node.id >= 0 && static_cast<size_t>(node.id) < aln.taxon_names.size() &&
                    aln.taxon_names[static_cast<size_t>(node.id)] == node.name) {
                    idx = static_cast<size_t>(node.id);
                } else if (empty_maps) {
                    auto it = fallback_map.find(node.name);
                    if (it != fallback_map.end()) idx = it->second;
                } else {
                    idx = find_taxon_index(aln, node.name, !node.model_tag.empty());
                }
                leaf_to_taxon[node.id] = idx;
                if (idx != static_cast<size_t>(-1)) matched++;
            }
        }
        if (leaves > 0 && matched == 0) {
            throw std::runtime_error("Phylogenetic tree leaves do not match any sequences in alignment! (0/" + std::to_string(leaves) + " matched)");
        }
        return leaf_to_taxon;
    }

    // Nucleotide GTR Tree Likelihood
    static Scalar compute_gtr_log_likelihood(
        const Tree& tree,
        const Alignment& aln,
        const GTRMatrix& gtr_model,
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr,
        Scalar branch_scale = 1.0
    ) {
        size_t num_nodes = tree.num_nodes();
        size_t num_patterns = aln.patterns.size();

        // Precompute transition matrices for all branches
        std::vector<Matrix4> P_branches(num_nodes, Matrix4::Identity());
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                P_branches[node.id] = gtr_model.transition_matrix(node.branch_length * branch_scale);
            }
        }

        std::vector<std::array<Matrix4, 3>> P_bridges;
        const std::vector<std::array<Matrix4, 3>>* p_bridges_ptr = nullptr;
        if (!tree.bridges.empty()) {
            P_bridges.resize(tree.bridges.size());
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                for (int r = 0; r < 3; ++r) {
                    if (tree.bridges[k].weights[r] > 0.0 || r == 0) {
                        P_bridges[k][r] = gtr_model.transition_matrix(tree.bridges[k].branch_lengths[r] * branch_scale);
                    } else {
                        P_bridges[k][r] = Matrix4::Identity();
                    }
                }
            }
            p_bridges_ptr = &P_bridges;
        }

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = build_leaf_to_taxon_map(tree, aln));

        std::vector<Scalar> pattern_ll(num_patterns, 0.0);
        int n_threads = optimal_omp_threads(num_patterns, 32);
        (void)n_threads;

        auto eval_gtr_pat = [&](size_t p, std::vector<Vector4>& node_L, std::vector<double>& node_log_scale) -> Scalar {
            const auto& pattern = aln.patterns[p];

            for (int32_t node_id : tree.post_order) {
                const auto& node = tree.nodes[node_id];

                if (node.is_leaf) {
                    size_t t_idx = leaf_to_taxon[node_id];
                    init_leaf_likelihood(pattern, t_idx, 4, node_L[node_id]);
                    node_log_scale[node_id] = 0.0;
                } else {
                    double child_scale_sum = 0.0;
                    tree.eval_internal_node(node_id, P_branches, node_L, node_log_scale, node_L[node_id], child_scale_sum, p_bridges_ptr);
                    node_log_scale[node_id] = child_scale_sum;
                }
            }

            Scalar pattern_likelihood = gtr_model.pi.dot(node_L[tree.root_id]);
            const Scalar pw = pattern_weight(pattern);
            if (pattern_likelihood > 0.0) {
                return pw * (std::log(pattern_likelihood) + node_log_scale[tree.root_id]);
            }
            return pw * (-1e20);
        };

#ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
#else
        const bool already_in_parallel = true;
#endif
        if (already_in_parallel || n_threads <= 1) {
            std::vector<Vector4> node_L(num_nodes);
            std::vector<double> node_log_scale(num_nodes, 0.0);
            for (size_t p = 0; p < num_patterns; ++p) {
                pattern_ll[p] = eval_gtr_pat(p, node_L, node_log_scale);
            }
        } else {
            #pragma omp parallel num_threads(n_threads)
            {
                std::vector<Vector4> node_L(num_nodes);
                std::vector<double> node_log_scale(num_nodes, 0.0);
                #pragma omp for schedule(static)
                for (size_t p = 0; p < num_patterns; ++p) {
                    pattern_ll[p] = eval_gtr_pat(p, node_L, node_log_scale);
                }
            }
        }

        return neumaier_sum(pattern_ll);
    }

    // Codon MG94 Tree Likelihood
    static Scalar compute_mg94_log_likelihood(
        const Tree& tree,
        const Alignment& aln,
        const MG94Matrix& mg94_model,
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr,
        Scalar branch_scale = 1.0
    ) {
        size_t num_nodes = tree.num_nodes();
        int S = mg94_model.pi.size();

        // Precompute transition matrices for all branches
        std::vector<Matrix> P_branches(num_nodes, Matrix::Identity(S, S));
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                P_branches[node.id] = mg94_model.transition_matrix(node.branch_length * branch_scale);
            }
        }

        std::vector<std::array<Matrix, 3>> P_bridges;
        const std::vector<std::array<Matrix, 3>>* p_bridges_ptr = nullptr;
        if (!tree.bridges.empty()) {
            P_bridges.resize(tree.bridges.size());
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                for (int r = 0; r < 3; ++r) {
                    if (tree.bridges[k].weights[r] > 0.0 || r == 0) {
                        P_bridges[k][r] = mg94_model.transition_matrix(tree.bridges[k].branch_lengths[r] * branch_scale);
                    } else {
                        P_bridges[k][r] = Matrix::Identity(S, S);
                    }
                }
            }
            p_bridges_ptr = &P_bridges;
        }

        return compute_tree_log_likelihood_from_P(tree, aln, P_branches, mg94_model.pi, S, custom_leaf_to_taxon, p_bridges_ptr);
    }

    // Single-pattern log-likelihood when tree has no Wheatstone bridges:
    // extracts single columns in O(S^2) on unambiguous leaves (instead of SxS GEMM) and avoids per-branch heap allocations.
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
        constexpr double SCALER_THRESH = hyphy::core::kLikelihoodScalerThresh;
        constexpr double SCALER_UP = hyphy::core::kLikelihoodScalerUp;
        constexpr double LOG_SCALER = hyphy::core::kLikelihoodLogScaler;
        const int S = static_cast<int>(root_pi.size());

        for (int32_t node_id : tree.post_order) {
            const auto& node = tree.nodes[node_id];
            if (node.is_leaf) {
                const size_t t_idx = leaf_to_taxon[node_id];
                node_log_scale[node_id] = 0.0;
                if (t_idx < pattern.states.size()) {
                    const int8_t st = pattern.states[t_idx];
                    if (st >= 0 && st < S) {
                        node_exact_state[node_id] = st;
                        continue;
                    }
                }
                node_exact_state[node_id] = -1;
                init_leaf_likelihood(pattern, t_idx, S, node_L[node_id], taxon_leaf_pp, &root_pi);
            } else {
                node_exact_state[node_id] = -1;
                double scale_sum = 0.0;
                int boost_count = 0;
                bool first_child = true;

                for (int32_t cid : node.children) {
                    scale_sum += node_log_scale[cid];
                    apply_branch(cid, node_L[cid], node_exact_state[cid], child_msg_buf);
                    if (node_exact_state[cid] >= 0 && taxon_leaf_pp != nullptr) {
                        const size_t t_idx = leaf_to_taxon[cid];
                        if (t_idx < taxon_leaf_pp->size()) {
                            Scalar raw_p = (*taxon_leaf_pp)[t_idx];
                            if (std::isfinite(raw_p)) {
                                Scalar p_hom = std::clamp<Scalar>(raw_p, 0.0, 1.0);
                                if (p_hom < 0.999999) {
                                    child_msg_buf = (p_hom * child_msg_buf.array() +
                                                     (1.0 - p_hom) * root_pi(node_exact_state[cid])).matrix();
                                }
                            }
                        }
                    }
                    if (first_child) {
                        node_L[node_id] = child_msg_buf;
                        first_child = false;
                    } else {
                        node_L[node_id].array() *= child_msg_buf.array();
                    }
                    double cur_max = node_L[node_id].maxCoeff();
                    while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                        node_L[node_id] *= SCALER_UP;
                        cur_max *= SCALER_UP;
                        boost_count++;
                    }
                }

                if (first_child) {
                    node_L[node_id].setOnes(S);
                    node_log_scale[node_id] = scale_sum;
                } else {
                    double max_val = node_L[node_id].maxCoeff();
                    while (max_val < SCALER_THRESH && max_val > 0.0) {
                        node_L[node_id] *= SCALER_UP;
                        max_val *= SCALER_UP;
                        boost_count++;
                    }
                    node_log_scale[node_id] = scale_sum - boost_count * LOG_SCALER;
                }
            }
        }

        const int8_t root_st = node_exact_state[tree.root_id];
        if (root_st >= 0 && root_st < S) {
            const Scalar pat_l = root_pi(root_st);
            return (pat_l > 0.0) ? (std::log(pat_l) + node_log_scale[tree.root_id]) : Scalar(-1e20);
        }
        const Scalar pat_l = root_pi.dot(node_L[tree.root_id]);
        return (pat_l > 0.0) ? (std::log(pat_l) + node_log_scale[tree.root_id]) : Scalar(-1e20);
    }

    // Reusable thread-local workspace for batched 61 x B_tile Inside-only (Felsenstein pruning) GEMM traversals
    struct BatchedInsideWorkspace {
        std::vector<Matrix> D;              // [num_nodes] each S x B_cap
        Matrix M_tmp;                       // S x B_cap scratch for P_branches[cid] * D[cid]
        Matrix M_A;                         // S x B_cap Wheatstone bridge child message
        Matrix M_B;                         // S x B_cap Wheatstone bridge child message
        Matrix M_C;                         // S x B_cap Wheatstone bridge child message
        Matrix Y_tmp;                       // S x B_cap Wheatstone bridge product
        Matrix PB_Y;                        // S x B_cap Wheatstone bridge transition product
        Vector row_sum_scratch;             // S scratch for gap/N leaf transitions
        Eigen::MatrixXd node_log_scale;     // num_nodes x B_cap
        Vector root_L;                      // B_cap
        Vector root_log_L;                  // B_cap

        void init(size_t num_nodes, int S, size_t B_cap) {
            if (D.size() != num_nodes || (num_nodes > 0 && (D[0].rows() != S || static_cast<size_t>(D[0].cols()) < B_cap))
                || M_A.rows() != S || static_cast<size_t>(M_A.cols()) < B_cap) {
                D.assign(num_nodes, Matrix::Zero(S, B_cap));
                M_tmp.resize(S, B_cap);
                M_A.resize(S, B_cap);
                M_B.resize(S, B_cap);
                M_C.resize(S, B_cap);
                Y_tmp.resize(S, B_cap);
                PB_Y.resize(S, B_cap);
                row_sum_scratch.resize(S);
                node_log_scale.resize(num_nodes, B_cap);
                root_L.resize(B_cap);
                root_log_L.resize(B_cap);
            }
        }
    };

    // Reusable thread-local workspace for batched 61 x B_tile Inside-Outside GEMM traversals
    struct BatchedInsideOutsideWorkspace {
        std::vector<Matrix> D;              // [num_nodes] each S x B_cap
        std::vector<Matrix> V;              // [num_nodes] each S x B_cap
        std::vector<Matrix> P_D;            // [num_nodes] each S x B_cap
        std::vector<Matrix> U;              // [num_nodes] each S x B_cap
        Matrix Y_tmp;                       // S x B_cap Wheatstone bridge product
        Matrix PB_Y;                        // S x B_cap Wheatstone bridge transition product
        Matrix QT_Y;                        // S x B_cap Wheatstone bridge adjoint product
        Vector row_sum_scratch;             // S scratch for gap/N leaf transitions
        Eigen::MatrixXi boost_counts;       // num_nodes x B_cap
        Eigen::MatrixXd node_log_scale;     // num_nodes x B_cap
        std::vector<Matrix> pref;           // [max_children] each S x B_cap
        std::vector<Matrix> suff;           // [max_children] each S x B_cap
        Eigen::MatrixXi pref_boost;         // max_children x B_cap
        Eigen::MatrixXi suff_boost;         // max_children x B_cap
        Vector likelihood;                  // B_cap
        Vector log_likelihood;              // B_cap

        void init(size_t num_nodes, int S, size_t B_cap) {
            if (D.size() != num_nodes || (num_nodes > 0 && (D[0].rows() != S || static_cast<size_t>(D[0].cols()) < B_cap))
                || Y_tmp.rows() != S || static_cast<size_t>(Y_tmp.cols()) < B_cap) {
                D.assign(num_nodes, Matrix::Zero(S, B_cap));
                V.assign(num_nodes, Matrix::Zero(S, B_cap));
                P_D.assign(num_nodes, Matrix::Zero(S, B_cap));
                U.assign(num_nodes, Matrix::Zero(S, B_cap));
                Y_tmp.resize(S, B_cap);
                PB_Y.resize(S, B_cap);
                QT_Y.resize(S, B_cap);
                row_sum_scratch.resize(S);
                boost_counts.resize(num_nodes, B_cap);
                node_log_scale.resize(num_nodes, B_cap);
                likelihood.resize(B_cap);
                log_likelihood.resize(B_cap);
            }
        }
    };

    // Batched Inside-only (Felsenstein pruning) pass over pattern range [p_start, p_end) using S x B GEMM
    static void compute_inside_batch_in_place(
        const Tree& tree,
        const Alignment& aln,
        size_t p_start,
        size_t p_end,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<Matrix>& P_branches,
        const Vector& pi,
        int S,
        BatchedInsideWorkspace& ws,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) {
        const double SCALER_THRESH = hyphy::core::kLikelihoodScalerThresh;
        const double SCALER_UP = hyphy::core::kLikelihoodScalerUp;
        const double LOG_SCALER = hyphy::core::kLikelihoodLogScaler;

        const Eigen::Index B = static_cast<Eigen::Index>(p_end - p_start);
        if (B <= 0) return;
        ensure_single_threaded_blas();
        size_t num_nodes = tree.num_nodes();
        ws.init(num_nodes, S, static_cast<size_t>(B));

        auto eval_child_P_D = [&](int32_t cid, Eigen::Ref<Matrix> out_block, bool& is_leaf_out) {
            if (tree.nodes[cid].is_leaf) {
                is_leaf_out = true;
                compute_leaf_P_D_batch(P_branches[cid], aln, p_start, B, leaf_to_taxon[cid], S, out_block, ws.row_sum_scratch);
            } else {
                is_leaf_out = false;
                out_block.noalias() = P_branches[cid] * ws.D[cid].leftCols(B);
            }
        };

        for (int32_t nid : tree.post_order) {
            const auto& node = tree.nodes[nid];
            auto D_nid = ws.D[nid].leftCols(B);

            if (node.is_leaf) {
                if (nid == tree.root_id) {
                    size_t t_idx = leaf_to_taxon[nid];
                    for (Eigen::Index b = 0; b < B; ++b) {
                        auto col = D_nid.col(b);
                        init_leaf_likelihood(aln.patterns[p_start + b], t_idx, S, col);
                        ws.node_log_scale(nid, b) = 0.0;
                    }
                }
            } else {
                int32_t b_idx = tree.bridge_index(nid);
                if (b_idx >= 0) {
                    const auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
                    int32_t id_A = wb.children[0];
                    int32_t id_B = wb.children[1];
                    int32_t id_C = wb.children[2];

                    auto M_A = ws.M_A.leftCols(B);
                    auto M_B = ws.M_B.leftCols(B);
                    auto M_C = ws.M_C.leftCols(B);
                    bool leaf_A = false, leaf_B = false, leaf_C = false;
                    eval_child_P_D(id_A, M_A, leaf_A);
                    eval_child_P_D(id_B, M_B, leaf_B);
                    eval_child_P_D(id_C, M_C, leaf_C);

                    auto scale_row = ws.node_log_scale.row(nid).head(B);
                    scale_row.setZero();
                    if (!leaf_A) scale_row += ws.node_log_scale.row(id_A).head(B);
                    if (!leaf_B) scale_row += ws.node_log_scale.row(id_B).head(B);
                    if (!leaf_C) scale_row += ws.node_log_scale.row(id_C).head(B);

                    auto get_P_br = [&](int r) -> const Matrix& {
                        if (P_bridges == nullptr || static_cast<size_t>(b_idx) >= P_bridges->size()) {
                            throw std::logic_error("Wheatstone bridge transition matrices P_bridges required when tree has bridges");
                        }
                        return (*P_bridges)[static_cast<size_t>(b_idx)][r];
                    };

                    D_nid.setZero();
                    auto Y_tmp = ws.Y_tmp.leftCols(B);
                    auto PB_Y = ws.PB_Y.leftCols(B);
                    if (wb.weights[0] > 0.0) {
                        Y_tmp.array() = M_A.array() * M_B.array();
                        PB_Y.noalias() = get_P_br(0) * Y_tmp;
                        D_nid.array() += wb.weights[0] * (PB_Y.array() * M_C.array());
                    }
                    if (wb.weights[1] > 0.0) {
                        Y_tmp.array() = M_A.array() * M_C.array();
                        PB_Y.noalias() = get_P_br(1) * Y_tmp;
                        D_nid.array() += wb.weights[1] * (PB_Y.array() * M_B.array());
                    }
                    if (wb.weights[2] > 0.0) {
                        Y_tmp.array() = M_B.array() * M_C.array();
                        PB_Y.noalias() = get_P_br(2) * Y_tmp;
                        D_nid.array() += wb.weights[2] * (PB_Y.array() * M_A.array());
                    }
                    for (Eigen::Index b = 0; b < B; ++b) {
                        double max_val = D_nid.col(b).maxCoeff();
                        int boost_count = 0;
                        while (max_val < SCALER_THRESH && max_val > 0.0) {
                            D_nid.col(b) *= SCALER_UP;
                            max_val *= SCALER_UP;
                            boost_count++;
                        }
                        if (boost_count > 0) {
                            ws.node_log_scale(nid, b) -= boost_count * LOG_SCALER;
                        }
                    }
                } else {
                    D_nid.setOnes();
                    ws.node_log_scale.row(nid).head(B).setZero();
                    auto M_sub = ws.M_tmp.leftCols(B);

                    for (int32_t cid : node.children) {
                        bool is_leaf_c = false;
                        eval_child_P_D(cid, M_sub, is_leaf_c);
                        D_nid.array() *= M_sub.array();
                        if (!is_leaf_c) {
                            ws.node_log_scale.row(nid).head(B) += ws.node_log_scale.row(cid).head(B);
                        }

                        for (Eigen::Index b = 0; b < B; ++b) {
                            double cur_max = D_nid.col(b).maxCoeff();
                            int boost_count = 0;
                            while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                                D_nid.col(b) *= SCALER_UP;
                                cur_max *= SCALER_UP;
                                boost_count++;
                            }
                            if (boost_count > 0) {
                                ws.node_log_scale(nid, b) -= boost_count * LOG_SCALER;
                            }
                        }
                    }

                    for (Eigen::Index b = 0; b < B; ++b) {
                        double max_val = D_nid.col(b).maxCoeff();
                        int boost_count = 0;
                        while (max_val < SCALER_THRESH && max_val > 0.0) {
                            D_nid.col(b) *= SCALER_UP;
                            max_val *= SCALER_UP;
                            boost_count++;
                        }
                        if (boost_count > 0) {
                            ws.node_log_scale(nid, b) -= boost_count * LOG_SCALER;
                        }
                    }
                }
            }
        }

        ws.root_L.head(B).noalias() = ws.D[tree.root_id].leftCols(B).transpose() * pi;
        for (Eigen::Index b = 0; b < B; ++b) {
            Scalar L_b = ws.root_L(b);
            if (L_b > 0.0) {
                ws.root_log_L(b) = std::log(L_b) + ws.node_log_scale(tree.root_id, b);
            } else {
                ws.root_log_L(b) = -1e20;
            }
        }
    }

    // Batched Inside-Outside two-pass traversal over pattern range [p_start, p_end) using S x B GEMM
    static void compute_inside_outside_batch_in_place(
        const Tree& tree,
        const Alignment& aln,
        size_t p_start,
        size_t p_end,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<Matrix>& P_branches,
        const Vector& pi,
        int S,
        BatchedInsideOutsideWorkspace& ws,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) {
        const double SCALER_THRESH = hyphy::core::kLikelihoodScalerThresh;
        const double SCALER_UP = hyphy::core::kLikelihoodScalerUp;
        const double SCALER_DOWN = hyphy::core::kLikelihoodScalerDown;
        const double LOG_SCALER = hyphy::core::kLikelihoodLogScaler;

        const Eigen::Index B = static_cast<Eigen::Index>(p_end - p_start);
        if (B <= 0) return;
        ensure_single_threaded_blas();
        size_t num_nodes = tree.num_nodes();
        ws.init(num_nodes, S, static_cast<size_t>(B));

        // 1. Post-order (bottom-up) pass: compute D[nid] (S x B) and cache P_D[cid]
        for (int32_t nid : tree.post_order) {
            const auto& node = tree.nodes[nid];
            auto D_nid = ws.D[nid].leftCols(B);

            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[nid];
                for (Eigen::Index b = 0; b < B; ++b) {
                    auto col = D_nid.col(b);
                    init_leaf_likelihood(aln.patterns[p_start + b], t_idx, S, col);
                    ws.node_log_scale(nid, b) = 0.0;
                    ws.boost_counts(nid, b) = 0;
                }
            } else {
                for (int32_t cid : node.children) {
                    if (tree.nodes[cid].is_leaf) {
                        compute_leaf_P_D_batch(
                            P_branches[cid], aln, p_start, B, leaf_to_taxon[cid], S,
                            ws.P_D[cid].leftCols(B), ws.row_sum_scratch
                        );
                    } else {
                        // Single BLAS GEMM: (S x S) * (S x B) -> (S x B)
                        ws.P_D[cid].leftCols(B).noalias() = P_branches[cid] * ws.D[cid].leftCols(B);
                    }
                }

                int32_t b_idx = tree.bridge_index(nid);
                if (b_idx >= 0) {
                    const auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
                    int32_t id_A = wb.children[0];
                    int32_t id_B = wb.children[1];
                    int32_t id_C = wb.children[2];

                    auto M_A = ws.P_D[id_A].leftCols(B);
                    auto M_B = ws.P_D[id_B].leftCols(B);
                    auto M_C = ws.P_D[id_C].leftCols(B);
                    ws.node_log_scale.row(nid).head(B) =
                        ws.node_log_scale.row(id_A).head(B) +
                        ws.node_log_scale.row(id_B).head(B) +
                        ws.node_log_scale.row(id_C).head(B);

                    auto get_P_br = [&](int r) -> const Matrix& {
                        if (P_bridges == nullptr || static_cast<size_t>(b_idx) >= P_bridges->size()) {
                            throw std::logic_error("Wheatstone bridge transition matrices P_bridges required when tree has bridges");
                        }
                        return (*P_bridges)[static_cast<size_t>(b_idx)][r];
                    };

                    D_nid.setZero();
                    auto Y_tmp = ws.Y_tmp.leftCols(B);
                    auto PB_Y = ws.PB_Y.leftCols(B);
                    if (wb.weights[0] > 0.0) {
                        Y_tmp.array() = M_A.array() * M_B.array();
                        PB_Y.noalias() = get_P_br(0) * Y_tmp;
                        D_nid.array() += wb.weights[0] * (PB_Y.array() * M_C.array());
                    }
                    if (wb.weights[1] > 0.0) {
                        Y_tmp.array() = M_A.array() * M_C.array();
                        PB_Y.noalias() = get_P_br(1) * Y_tmp;
                        D_nid.array() += wb.weights[1] * (PB_Y.array() * M_B.array());
                    }
                    if (wb.weights[2] > 0.0) {
                        Y_tmp.array() = M_B.array() * M_C.array();
                        PB_Y.noalias() = get_P_br(2) * Y_tmp;
                        D_nid.array() += wb.weights[2] * (PB_Y.array() * M_A.array());
                    }
                    for (Eigen::Index b = 0; b < B; ++b) {
                        double max_val = D_nid.col(b).maxCoeff();
                        int boost_count = 0;
                        while (max_val < SCALER_THRESH && max_val > 0.0) {
                            D_nid.col(b) *= SCALER_UP;
                            max_val *= SCALER_UP;
                            boost_count++;
                        }
                        ws.boost_counts(nid, b) = boost_count;
                        ws.node_log_scale(nid, b) -= boost_count * LOG_SCALER;
                    }
                } else {
                    D_nid.setOnes();
                    ws.node_log_scale.row(nid).head(B).setZero();
                    ws.boost_counts.row(nid).head(B).setZero();

                    for (int32_t cid : node.children) {
                        D_nid.array() *= ws.P_D[cid].leftCols(B).array();
                        ws.node_log_scale.row(nid).head(B) += ws.node_log_scale.row(cid).head(B);

                        for (Eigen::Index b = 0; b < B; ++b) {
                            double cur_max = D_nid.col(b).maxCoeff();
                            while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                                D_nid.col(b) *= SCALER_UP;
                                cur_max *= SCALER_UP;
                                ws.boost_counts(nid, b) += 1;
                            }
                        }
                    }

                    for (Eigen::Index b = 0; b < B; ++b) {
                        double max_val = D_nid.col(b).maxCoeff();
                        while (max_val < SCALER_THRESH && max_val > 0.0) {
                            D_nid.col(b) *= SCALER_UP;
                            max_val *= SCALER_UP;
                            ws.boost_counts(nid, b) += 1;
                        }
                        ws.node_log_scale(nid, b) -= ws.boost_counts(nid, b) * LOG_SCALER;
                    }
                }
            }
        }

        ws.likelihood.head(B).noalias() = ws.D[tree.root_id].leftCols(B).transpose() * pi;
        for (Eigen::Index b = 0; b < B; ++b) {
            Scalar L_b = ws.likelihood(b);
            if (L_b > 0.0) {
                ws.log_likelihood(b) = std::log(L_b) + ws.node_log_scale(tree.root_id, b);
            } else {
                ws.log_likelihood(b) = -1e20;
            }
        }

        // 2. Pre-order (top-down) pass: compute V[vid] and (for non-leaf vid) U[vid] = P_branches[vid]^T * V[vid]
        ws.U[tree.root_id].leftCols(B).colwise() = pi;

        for (auto it = tree.post_order.rbegin(); it != tree.post_order.rend(); ++it) {
            int32_t uid = *it;
            const auto& node = tree.nodes[uid];
            if (node.is_leaf) continue;

            size_t num_children = node.children.size();
            if (num_children == 0) continue;

            int32_t b_idx = tree.bridge_index(uid);
            if (b_idx >= 0) {
                const auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
                int32_t id_A = wb.children[0];
                int32_t id_B = wb.children[1];
                int32_t id_C = wb.children[2];

                auto M_A = ws.P_D[id_A].leftCols(B);
                auto M_B = ws.P_D[id_B].leftCols(B);
                auto M_C = ws.P_D[id_C].leftCols(B);
                auto U_uid = ws.U[uid].leftCols(B);

                auto get_P_br = [&](int r) -> const Matrix& {
                    if (P_bridges == nullptr) {
                        throw std::logic_error(
                            "LikelihoodEngine::compute_inside_outside_batch_in_place requires non-null P_bridges when tree.bridges is non-empty");
                    }
                    return (*P_bridges)[static_cast<size_t>(b_idx)][r];
                };

                auto V_A = ws.V[id_A].leftCols(B);
                auto V_B = ws.V[id_B].leftCols(B);
                auto V_C = ws.V[id_C].leftCols(B);
                V_A.setZero();
                V_B.setZero();
                V_C.setZero();

                auto Y_tmp = ws.Y_tmp.leftCols(B);
                auto PB_Y = ws.PB_Y.leftCols(B);
                auto QT_Y = ws.QT_Y.leftCols(B);
                if (wb.weights[0] > 0.0) {
                    const Matrix& P0 = get_P_br(0);
                    Y_tmp.array() = M_A.array() * M_B.array();
                    PB_Y.noalias() = P0 * Y_tmp;
                    Y_tmp.array() = U_uid.array() * M_C.array();
                    QT_Y.noalias() = P0.transpose() * Y_tmp;
                    V_A.array() += wb.weights[0] * (QT_Y.array() * M_B.array());
                    V_B.array() += wb.weights[0] * (QT_Y.array() * M_A.array());
                    V_C.array() += wb.weights[0] * (U_uid.array() * PB_Y.array());
                }
                if (wb.weights[1] > 0.0) {
                    const Matrix& P1 = get_P_br(1);
                    Y_tmp.array() = M_A.array() * M_C.array();
                    PB_Y.noalias() = P1 * Y_tmp;
                    Y_tmp.array() = U_uid.array() * M_B.array();
                    QT_Y.noalias() = P1.transpose() * Y_tmp;
                    V_A.array() += wb.weights[1] * (QT_Y.array() * M_C.array());
                    V_B.array() += wb.weights[1] * (U_uid.array() * PB_Y.array());
                    V_C.array() += wb.weights[1] * (QT_Y.array() * M_A.array());
                }
                if (wb.weights[2] > 0.0) {
                    const Matrix& P2 = get_P_br(2);
                    Y_tmp.array() = M_B.array() * M_C.array();
                    PB_Y.noalias() = P2 * Y_tmp;
                    Y_tmp.array() = U_uid.array() * M_A.array();
                    QT_Y.noalias() = P2.transpose() * Y_tmp;
                    V_A.array() += wb.weights[2] * (U_uid.array() * PB_Y.array());
                    V_B.array() += wb.weights[2] * (QT_Y.array() * M_C.array());
                    V_C.array() += wb.weights[2] * (QT_Y.array() * M_B.array());
                }

                for (int32_t vid : wb.children) {
                    auto V_vid = ws.V[vid].leftCols(B);
                    for (Eigen::Index b = 0; b < B; ++b) {
                        int net_boost = ws.boost_counts(uid, b);
                        while (net_boost > 0) {
                            V_vid.col(b) *= SCALER_UP;
                            net_boost--;
                        }
                        while (net_boost < 0) {
                            V_vid.col(b) *= SCALER_DOWN;
                            net_boost++;
                        }
                    }
                    if (!tree.nodes[vid].is_leaf) {
                        ws.U[vid].leftCols(B).noalias() = P_branches[vid].transpose() * V_vid;
                    }
                }
                continue;
            }

            if (ws.pref.size() < num_children ||
                (num_children > 0 && (ws.pref[0].rows() != S || static_cast<size_t>(ws.pref[0].cols()) < static_cast<size_t>(B)))) {
                ws.pref.assign(num_children, Matrix::Ones(S, ws.D[0].cols()));
                ws.suff.assign(num_children, Matrix::Ones(S, ws.D[0].cols()));
                ws.pref_boost.resize(num_children, ws.D[0].cols());
                ws.suff_boost.resize(num_children, ws.D[0].cols());
            }

            // Prefix products across children (with per-column dynamic rescaling)
            ws.pref[0].leftCols(B).setOnes();
            ws.pref_boost.row(0).head(B).setZero();
            for (size_t i = 1; i < num_children; ++i) {
                int32_t prev_cid = node.children[i - 1];
                ws.pref[i].leftCols(B).array() = ws.pref[i - 1].leftCols(B).array() * ws.P_D[prev_cid].leftCols(B).array();
                for (Eigen::Index b = 0; b < B; ++b) {
                    int b_cnt = ws.pref_boost(i - 1, b);
                    double cur_max = ws.pref[i].col(b).maxCoeff();
                    while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                        ws.pref[i].col(b) *= SCALER_UP;
                        cur_max *= SCALER_UP;
                        b_cnt++;
                    }
                    ws.pref_boost(i, b) = b_cnt;
                }
            }

            // Suffix products across children (with per-column dynamic rescaling)
            ws.suff[num_children - 1].leftCols(B).setOnes();
            ws.suff_boost.row(num_children - 1).head(B).setZero();
            for (size_t i = num_children - 1; i > 0; --i) {
                int32_t next_cid = node.children[i];
                ws.suff[i - 1].leftCols(B).array() = ws.suff[i].leftCols(B).array() * ws.P_D[next_cid].leftCols(B).array();
                for (Eigen::Index b = 0; b < B; ++b) {
                    int b_cnt = ws.suff_boost(i, b);
                    double cur_max = ws.suff[i - 1].col(b).maxCoeff();
                    while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                        ws.suff[i - 1].col(b) *= SCALER_UP;
                        cur_max *= SCALER_UP;
                        b_cnt++;
                    }
                    ws.suff_boost(i - 1, b) = b_cnt;
                }
            }

            for (size_t i = 0; i < num_children; ++i) {
                int32_t vid = node.children[i];
                auto V_vid = ws.V[vid].leftCols(B);
                V_vid.array() = ws.U[uid].leftCols(B).array() * ws.pref[i].leftCols(B).array() * ws.suff[i].leftCols(B).array();
                for (Eigen::Index b = 0; b < B; ++b) {
                    int net_boost = ws.boost_counts(uid, b) - ws.pref_boost(i, b) - ws.suff_boost(i, b);
                    while (net_boost > 0) {
                        V_vid.col(b) *= SCALER_UP;
                        net_boost--;
                    }
                    while (net_boost < 0) {
                        V_vid.col(b) *= SCALER_DOWN;
                        net_boost++;
                    }
                }
                // Single BLAS GEMM: (S x S)^T * (S x B) -> (S x B) (skipped for leaves whose U is never read)
                if (!tree.nodes[vid].is_leaf) {
                    ws.U[vid].leftCols(B).noalias() = P_branches[vid].transpose() * V_vid;
                }
            }
        }
    }

    // Fast single-pass codon tree likelihood from precomputed transition matrices P_branches
    // Uses batched 61 x B_tile GEMM across site patterns while preserving exact deterministic Neumaier summation
    static Scalar compute_tree_log_likelihood_from_P(
        const Tree& tree,
        const Alignment& aln,
        const std::vector<Matrix>& P_branches,
        const Vector& pi,
        int S,
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) {
        size_t num_nodes = tree.num_nodes();
        size_t num_patterns = aln.patterns.size();
        if (num_patterns == 0) return 0.0;

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = build_leaf_to_taxon_map(tree, aln));

        std::vector<Scalar> pattern_ll(num_patterns, 0.0);
        int n_threads = optimal_omp_threads(num_patterns, 32);
        (void)n_threads;
        const size_t tile_size = std::min<size_t>(64, std::max<size_t>(1, num_patterns));
        const size_t num_tiles = (num_patterns + tile_size - 1) / tile_size;

        #ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
        #else
        const bool already_in_parallel = true;
        #endif

        if (already_in_parallel || n_threads <= 1 || num_tiles <= 1) {
            thread_local BatchedInsideWorkspace tl_ws;
            tl_ws.init(num_nodes, S, tile_size);
            for (size_t t = 0; t < num_tiles; ++t) {
                size_t p_start = t * tile_size;
                size_t p_end = std::min(num_patterns, p_start + tile_size);
                compute_inside_batch_in_place(tree, aln, p_start, p_end, leaf_to_taxon, P_branches, pi, S, tl_ws, P_bridges);
                for (size_t p = p_start; p < p_end; ++p) {
                    pattern_ll[p] = pattern_weight(aln.patterns[p]) * tl_ws.root_log_L(static_cast<Eigen::Index>(p - p_start));
                }
            }
            return neumaier_sum(pattern_ll);
        }

        #pragma omp parallel num_threads(n_threads)
        {
            thread_local BatchedInsideWorkspace ws;
            ws.init(num_nodes, S, tile_size);

            #pragma omp for schedule(static)
            for (size_t t = 0; t < num_tiles; ++t) {
                size_t p_start = t * tile_size;
                size_t p_end = std::min(num_patterns, p_start + tile_size);
                compute_inside_batch_in_place(tree, aln, p_start, p_end, leaf_to_taxon, P_branches, pi, S, ws, P_bridges);
                for (size_t p = p_start; p < p_end; ++p) {
                    pattern_ll[p] = pattern_weight(aln.patterns[p]) * ws.root_log_L(static_cast<Eigen::Index>(p - p_start));
                }
            }
        }

        return neumaier_sum(pattern_ll);
    }

    // Inside-Outside two-pass traversal for a single site pattern
    // Returns downward vectors D, parent-sibling context vectors V, and total likelihood L
    struct InsideOutsideResult {
        std::vector<Vector> D; // Downward subtree likelihoods D[node]
        std::vector<Vector> V; // Upward parent-sibling messages V[node]
        Scalar likelihood = 0.0;
        Scalar log_likelihood = 0.0;
    };

    // Reusable thread-local workspace for zero-allocation Inside-Outside traversals
    struct InsideOutsideWorkspace {
        std::vector<Vector> D;
        std::vector<Vector> V;
        std::vector<Vector> P_D;
        std::vector<Vector> U;
        std::vector<int> boost_counts;
        std::vector<double> node_log_scale;
        std::vector<Vector> pref;
        std::vector<Vector> suff;
        std::vector<int> pref_boost;
        std::vector<int> suff_boost;
        Vector v_msg;
        Vector PB_tmp;
        Vector QT_tmp;
        Scalar likelihood = 0.0;
        Scalar log_likelihood = 0.0;

        void init(size_t num_nodes, int S) {
            if (D.size() != num_nodes || (num_nodes > 0 && D[0].size() != S)) {
                D.assign(num_nodes, Vector::Zero(S));
                V.assign(num_nodes, Vector::Zero(S));
                P_D.assign(num_nodes, Vector::Zero(S));
                U.assign(num_nodes, Vector::Zero(S));
                boost_counts.assign(num_nodes, 0);
                node_log_scale.assign(num_nodes, 0.0);
                v_msg.resize(S);
                PB_tmp.resize(S);
                QT_tmp.resize(S);
            }
        }
    };

    static void compute_inside_outside_in_place(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<Matrix>& P_branches,
        const Vector& pi,
        int S,
        InsideOutsideWorkspace& ws,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) {
        const double SCALER_THRESH = hyphy::core::kLikelihoodScalerThresh;
        const double SCALER_UP = hyphy::core::kLikelihoodScalerUp;
        const double SCALER_DOWN = hyphy::core::kLikelihoodScalerDown;
        const double LOG_SCALER = hyphy::core::kLikelihoodLogScaler;

        size_t num_nodes = tree.num_nodes();
        ws.init(num_nodes, S);

        // 1. Post-order (bottom-up) pass to compute D and cache P_D (no duplicate P*D in internal node eval)
        for (int32_t nid : tree.post_order) {
            const auto& node = tree.nodes[nid];
            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[nid];
                init_leaf_likelihood(pattern, t_idx, S, ws.D[nid]);
                ws.node_log_scale[nid] = 0.0;
                ws.boost_counts[nid] = 0;
            } else {
                for (int32_t cid : node.children) {
                    if (tree.nodes[cid].is_leaf) {
                        compute_leaf_P_D_single(P_branches[cid], pattern, leaf_to_taxon[cid], S, ws.P_D[cid]);
                    } else {
                        ws.P_D[cid].noalias() = P_branches[cid] * ws.D[cid];
                    }
                }

                int boost_cnt = 0;
                double child_scale_sum = 0.0;
                int32_t b_idx = tree.bridge_index(nid);
                if (b_idx >= 0) {
                    const auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
                    int32_t id_A = wb.children[0];
                    int32_t id_B = wb.children[1];
                    int32_t id_C = wb.children[2];
                    const Vector& M_A = ws.P_D[id_A];
                    const Vector& M_B = ws.P_D[id_B];
                    const Vector& M_C = ws.P_D[id_C];
                    child_scale_sum = ws.node_log_scale[id_A] + ws.node_log_scale[id_B] + ws.node_log_scale[id_C];

                    auto get_P_br = [&](int r) -> const Matrix& {
                        if (P_bridges == nullptr || static_cast<size_t>(b_idx) >= P_bridges->size()) {
                            throw std::logic_error("Wheatstone bridge transition matrices P_bridges required when tree has bridges");
                        }
                        return (*P_bridges)[static_cast<size_t>(b_idx)][r];
                    };

                    ws.D[nid].setZero();
                    if (wb.weights[0] > 0.0) {
                        ws.QT_tmp.noalias() = M_A.cwiseProduct(M_B);
                        ws.PB_tmp.noalias() = get_P_br(0) * ws.QT_tmp;
                        ws.D[nid].array() += wb.weights[0] * ws.PB_tmp.array() * M_C.array();
                    }
                    if (wb.weights[1] > 0.0) {
                        ws.QT_tmp.noalias() = M_A.cwiseProduct(M_C);
                        ws.PB_tmp.noalias() = get_P_br(1) * ws.QT_tmp;
                        ws.D[nid].array() += wb.weights[1] * ws.PB_tmp.array() * M_B.array();
                    }
                    if (wb.weights[2] > 0.0) {
                        ws.QT_tmp.noalias() = M_B.cwiseProduct(M_C);
                        ws.PB_tmp.noalias() = get_P_br(2) * ws.QT_tmp;
                        ws.D[nid].array() += wb.weights[2] * ws.PB_tmp.array() * M_A.array();
                    }
                } else {
                    ws.D[nid].setOnes(S);
                    for (int32_t cid : node.children) {
                        ws.D[nid].array() *= ws.P_D[cid].array();
                        child_scale_sum += ws.node_log_scale[cid];
                        double cur_max = ws.D[nid].maxCoeff();
                        while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                            ws.D[nid] *= SCALER_UP;
                            cur_max *= SCALER_UP;
                            boost_cnt++;
                        }
                    }
                }

                double max_val = ws.D[nid].maxCoeff();
                while (max_val < SCALER_THRESH && max_val > 0.0) {
                    ws.D[nid] *= SCALER_UP;
                    max_val *= SCALER_UP;
                    boost_cnt++;
                }
                ws.boost_counts[nid] = boost_cnt;
                ws.node_log_scale[nid] = child_scale_sum - boost_cnt * LOG_SCALER;
            }
        }

        ws.likelihood = ws.D[tree.root_id].dot(pi);
        if (ws.likelihood > 0.0) {
            ws.log_likelihood = std::log(ws.likelihood) + ws.node_log_scale[tree.root_id];
        } else {
            ws.log_likelihood = -1e20;
        }

        // 2. Pre-order (top-down) pass to compute V and (for internal vid) U reusing cached P_D
        // Uses scaled prefix/suffix sibling products + integer boost counts to prevent
        // both sibling underflow and B[uid] = (2^128)^k overflow on high-degree polytomies.
        ws.U[tree.root_id] = pi;

        for (auto it = tree.post_order.rbegin(); it != tree.post_order.rend(); ++it) {
            int32_t uid = *it;
            const auto& node = tree.nodes[uid];
            if (node.is_leaf) continue;

            size_t num_children = node.children.size();
            if (num_children == 0) continue;

            int32_t b_idx = tree.bridge_index(uid);
            if (b_idx >= 0) {
                const auto& wb = tree.bridges[static_cast<size_t>(b_idx)];
                int32_t id_A = wb.children[0];
                int32_t id_B = wb.children[1];
                int32_t id_C = wb.children[2];

                const Vector& M_A = ws.P_D[id_A];
                const Vector& M_B = ws.P_D[id_B];
                const Vector& M_C = ws.P_D[id_C];
                const Vector& U_uid = ws.U[uid];

                auto get_P_br = [&](int r) -> const Matrix& {
                    if (P_bridges == nullptr) {
                        throw std::logic_error(
                            "LikelihoodEngine::compute_inside_outside_in_place requires non-null P_bridges when tree.bridges is non-empty");
                    }
                    return (*P_bridges)[static_cast<size_t>(b_idx)][r];
                };

                ws.V[id_A].setZero();
                ws.V[id_B].setZero();
                ws.V[id_C].setZero();

                if (wb.weights[0] > 0.0) {
                    const Matrix& P0 = get_P_br(0);
                    ws.v_msg.noalias() = M_A.cwiseProduct(M_B);
                    ws.PB_tmp.noalias() = P0 * ws.v_msg;
                    ws.v_msg.noalias() = U_uid.cwiseProduct(M_C);
                    ws.QT_tmp.noalias() = P0.transpose() * ws.v_msg;
                    ws.V[id_A].array() += wb.weights[0] * ws.QT_tmp.array() * M_B.array();
                    ws.V[id_B].array() += wb.weights[0] * ws.QT_tmp.array() * M_A.array();
                    ws.V[id_C].array() += wb.weights[0] * U_uid.array() * ws.PB_tmp.array();
                }
                if (wb.weights[1] > 0.0) {
                    const Matrix& P1 = get_P_br(1);
                    ws.v_msg.noalias() = M_A.cwiseProduct(M_C);
                    ws.PB_tmp.noalias() = P1 * ws.v_msg;
                    ws.v_msg.noalias() = U_uid.cwiseProduct(M_B);
                    ws.QT_tmp.noalias() = P1.transpose() * ws.v_msg;
                    ws.V[id_A].array() += wb.weights[1] * ws.QT_tmp.array() * M_C.array();
                    ws.V[id_B].array() += wb.weights[1] * U_uid.array() * ws.PB_tmp.array();
                    ws.V[id_C].array() += wb.weights[1] * ws.QT_tmp.array() * M_A.array();
                }
                if (wb.weights[2] > 0.0) {
                    const Matrix& P2 = get_P_br(2);
                    ws.v_msg.noalias() = M_B.cwiseProduct(M_C);
                    ws.PB_tmp.noalias() = P2 * ws.v_msg;
                    ws.v_msg.noalias() = U_uid.cwiseProduct(M_A);
                    ws.QT_tmp.noalias() = P2.transpose() * ws.v_msg;
                    ws.V[id_A].array() += wb.weights[2] * U_uid.array() * ws.PB_tmp.array();
                    ws.V[id_B].array() += wb.weights[2] * ws.QT_tmp.array() * M_C.array();
                    ws.V[id_C].array() += wb.weights[2] * ws.QT_tmp.array() * M_B.array();
                }

                int total_boost = ws.boost_counts[uid];
                for (int32_t vid : wb.children) {
                    int net_boost = total_boost;
                    while (net_boost > 0) {
                        ws.V[vid] *= SCALER_UP;
                        net_boost--;
                    }
                    while (net_boost < 0) {
                        ws.V[vid] *= SCALER_DOWN;
                        net_boost++;
                    }
                    if (!tree.nodes[vid].is_leaf) {
                        ws.U[vid].noalias() = P_branches[vid].transpose() * ws.V[vid];
                    }
                }
                continue;
            }

            if (ws.pref.size() < num_children || (num_children > 0 && ws.pref[0].size() != S)) {
                ws.pref.assign(num_children, Vector::Ones(S));
                ws.suff.assign(num_children, Vector::Ones(S));
                ws.pref_boost.assign(num_children, 0);
                ws.suff_boost.assign(num_children, 0);
            }

            // Prefix products: pref[i] = prod_{j < i} P_D[children[j]] (with dynamic rescaling)
            ws.pref[0].setOnes(S);
            ws.pref_boost[0] = 0;
            for (size_t i = 1; i < num_children; ++i) {
                int32_t prev_cid = node.children[i - 1];
                ws.pref[i] = ws.pref[i - 1].cwiseProduct(ws.P_D[prev_cid]);
                int b_cnt = ws.pref_boost[i - 1];
                double cur_max = ws.pref[i].maxCoeff();
                while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                    ws.pref[i] *= SCALER_UP;
                    cur_max *= SCALER_UP;
                    b_cnt++;
                }
                ws.pref_boost[i] = b_cnt;
            }

            // Suffix products: suff[i] = prod_{j > i} P_D[children[j]] (with dynamic rescaling)
            ws.suff[num_children - 1].setOnes(S);
            ws.suff_boost[num_children - 1] = 0;
            for (size_t i = num_children - 1; i > 0; --i) {
                int32_t next_cid = node.children[i];
                ws.suff[i - 1] = ws.suff[i].cwiseProduct(ws.P_D[next_cid]);
                int b_cnt = ws.suff_boost[i];
                double cur_max = ws.suff[i - 1].maxCoeff();
                while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                    ws.suff[i - 1] *= SCALER_UP;
                    cur_max *= SCALER_UP;
                    b_cnt++;
                }
                ws.suff_boost[i - 1] = b_cnt;
            }

            int total_boost = ws.boost_counts[uid];
            for (size_t i = 0; i < num_children; ++i) {
                int32_t vid = node.children[i];
                ws.v_msg = ws.U[uid].cwiseProduct(ws.pref[i]).cwiseProduct(ws.suff[i]);
                int net_boost = total_boost - ws.pref_boost[i] - ws.suff_boost[i];
                while (net_boost > 0) {
                    ws.v_msg *= SCALER_UP;
                    net_boost--;
                }
                while (net_boost < 0) {
                    ws.v_msg *= SCALER_DOWN;
                    net_boost++;
                }
                ws.V[vid] = ws.v_msg;
                if (!tree.nodes[vid].is_leaf) {
                    ws.U[vid].noalias() = P_branches[vid].transpose() * ws.v_msg;
                }
            }
        }
    }

    static InsideOutsideResult compute_inside_outside(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<Matrix>& P_branches,
        const Vector& pi,
        int S,
        const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
    ) {
        InsideOutsideWorkspace ws;
        compute_inside_outside_in_place(tree, pattern, leaf_to_taxon, P_branches, pi, S, ws, P_bridges);
        InsideOutsideResult res;
        res.D = std::move(ws.D);
        res.V = std::move(ws.V);
        res.likelihood = ws.likelihood;
        res.log_likelihood = ws.log_likelihood;
        return res;
    }

    // Computes posterior branch responsibilities gamma_{b, k} for K mixture components
    // for a single pattern in a single inside-outside pass.
    // Returns: responsibilities (num_nodes x K) and pattern likelihood L.
    static std::pair<Matrix, Scalar> compute_pattern_mixture_responsibilities(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<std::vector<Matrix>>& P_components, // [K][num_nodes]
        const std::vector<Scalar>& weights,                    // [K]
        const Vector& pi,
        int S
    ) {
        size_t num_nodes = tree.num_nodes();
        size_t K = weights.size();

        // Build mixture transition matrices P_mix[b] = sum_k w_k P_k[b]
        std::vector<Matrix> P_mix(num_nodes);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                P_mix[node.id] = Matrix::Zero(S, S);
                for (size_t k = 0; k < K; ++k) {
                    P_mix[node.id] += weights[k] * P_components[k][node.id];
                }
            }
        }

        // Run Inside-Outside pass
        auto io_res = compute_inside_outside(tree, pattern, leaf_to_taxon, P_mix, pi, S);

        Matrix gamma = Matrix::Zero(num_nodes, K);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                int32_t nid = node.id;
                Vector comp_L(K);
                Scalar denom = 0.0;
                for (size_t k = 0; k < K; ++k) {
                    Scalar L_k = io_res.V[nid].dot(P_components[k][nid] * io_res.D[nid]);
                    comp_L(k) = weights[k] * L_k;
                    denom += comp_L(k);
                }
                if (denom > 1e-300) {
                    for (size_t k = 0; k < K; ++k) {
                        gamma(nid, k) = comp_L(k) / denom;
                    }
                } else {
                    for (size_t k = 0; k < K; ++k) {
                        gamma(nid, k) = weights[k];
                    }
                }
            }
        }

        return {gamma, io_res.likelihood};
    }

    // Evaluates log-likelihood and exact analytical branch gradients d ln L / d t_b
    // using the batched 2-pass Inside-Outside GEMM formulation
    static std::pair<Scalar, std::vector<Scalar>> compute_branch_length_gradients(
        const Tree& tree,
        const Alignment& aln,
        const MG94Parameters& params,
        const std::vector<Scalar>& branch_lengths = {},
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr
    ) {
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        int S = gcode.num_sense_codons;
        size_t num_nodes = tree.num_nodes();
        size_t num_patterns = aln.patterns.size();

        struct CachedMG94 {
            bool valid = false;
            int S = 0;
            std::array<int8_t, 64> code_table{};
            MG94Parameters params;
            Eigen::Matrix<Scalar, 3, 4> pos_nuc_freqs;
            Vector codon_freqs;
            MG94Matrix mg;
        };
        thread_local CachedMG94 tl_cache;
        const auto& code_tbl = gcode.translation_table();
        const bool can_reuse =
            (params.syn_pair_rates == nullptr) &&
            tl_cache.valid &&
            tl_cache.S == S &&
            tl_cache.code_table == code_tbl &&
            tl_cache.params.alpha == params.alpha &&
            tl_cache.params.beta == params.beta &&
            tl_cache.params.theta_AC == params.theta_AC &&
            tl_cache.params.theta_AT == params.theta_AT &&
            tl_cache.params.theta_CG == params.theta_CG &&
            tl_cache.params.theta_CT == params.theta_CT &&
            tl_cache.params.theta_GT == params.theta_GT &&
            tl_cache.params.delta == params.delta &&
            tl_cache.params.psi == params.psi &&
            tl_cache.params.active_aa_mask == params.active_aa_mask &&
            tl_cache.params.beta_in == params.beta_in &&
            tl_cache.params.multihit_in_only == params.multihit_in_only &&
            tl_cache.params.syn_pair_rates == nullptr &&
            tl_cache.pos_nuc_freqs.rows() == aln.pos_nuc_frequencies.rows() &&
            tl_cache.pos_nuc_freqs.cols() == aln.pos_nuc_frequencies.cols() &&
            (tl_cache.pos_nuc_freqs - aln.pos_nuc_frequencies).cwiseAbs().maxCoeff() == 0.0 &&
            tl_cache.codon_freqs.size() == aln.codon_frequencies_f3x4.size() &&
            (tl_cache.codon_freqs - aln.codon_frequencies_f3x4).cwiseAbs().maxCoeff() == 0.0;

        if (!can_reuse) {
            tl_cache.mg.update(params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            tl_cache.S = S;
            tl_cache.code_table = code_tbl;
            tl_cache.params = params;
            tl_cache.pos_nuc_freqs = aln.pos_nuc_frequencies;
            tl_cache.codon_freqs = aln.codon_frequencies_f3x4;
            tl_cache.valid = (params.syn_pair_rates == nullptr);
        }
        const MG94Matrix& mg = tl_cache.mg;

        bool use_custom_bl = !branch_lengths.empty();
        thread_local std::vector<Matrix> tl_P_branches;
        thread_local std::vector<Matrix> tl_dP_branches;
        std::vector<Matrix>& P_branches = tl_P_branches;
        std::vector<Matrix>& dP_branches = tl_dP_branches;
        if (P_branches.size() != num_nodes) {
            P_branches.assign(num_nodes, Matrix::Identity(S, S));
            dP_branches.assign(num_nodes, Matrix::Zero(S, S));
        }
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                if (P_branches[node.id].rows() != S || P_branches[node.id].cols() != S) {
                    P_branches[node.id].resize(S, S);
                    dP_branches[node.id].resize(S, S);
                }
                Scalar bl = (use_custom_bl && static_cast<size_t>(node.id) < branch_lengths.size())
                    ? branch_lengths[node.id] : node.branch_length;
                mg.transition_and_derivative(bl, 1.0, P_branches[node.id], dP_branches[node.id]);
            } else if (P_branches[node.id].rows() != S || P_branches[node.id].cols() != S) {
                P_branches[node.id] = Matrix::Identity(S, S);
                dP_branches[node.id] = Matrix::Zero(S, S);
            }
        }

        thread_local std::vector<std::array<Matrix, 3>> tl_P_bridges;
        std::vector<std::array<Matrix, 3>>& P_bridges = tl_P_bridges;
        const std::vector<std::array<Matrix, 3>>* p_bridges_ptr = nullptr;
        if (!tree.bridges.empty()) {
            P_bridges.resize(tree.bridges.size());
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                for (int r = 0; r < 3; ++r) {
                    if (tree.bridges[k].weights[r] > 0.0 || r == 0) {
                        mg.transition_matrix_into(tree.bridges[k].branch_lengths[r], P_bridges[k][r]);
                    } else {
                        P_bridges[k][r] = Matrix::Identity(S, S);
                    }
                }
            }
            p_bridges_ptr = &P_bridges;
        }

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = build_leaf_to_taxon_map(tree, aln));

        std::vector<Scalar> pattern_ll(num_patterns, 0.0);
        Matrix pattern_grad = Matrix::Zero(num_nodes, num_patterns);
        int n_threads = optimal_omp_threads(num_patterns, 32);
        (void)n_threads;
        const size_t tile_size = std::min<size_t>(64, std::max<size_t>(1, num_patterns));
        const size_t num_tiles = (num_patterns + tile_size - 1) / tile_size;

        #ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
        #else
        const bool already_in_parallel = true;
        #endif

        const std::vector<Matrix>* p_br_ptr = &P_branches;
        const std::vector<Matrix>* dp_br_ptr = &dP_branches;
        const Vector& pi_ref = aln.codon_frequencies_f3x4;

        auto process_tile = [&, p_br_ptr, dp_br_ptr, p_bridges_ptr](
            size_t t, BatchedInsideOutsideWorkspace& ws, Matrix& dP_D, Vector& inv_L_vec, Vector& row_sum_grad
        ) {
            size_t p_start = t * tile_size;
            size_t p_end = std::min(num_patterns, p_start + tile_size);
            Eigen::Index B = static_cast<Eigen::Index>(p_end - p_start);

            compute_inside_outside_batch_in_place(
                tree, aln, p_start, p_end, leaf_to_taxon, *p_br_ptr, pi_ref, S, ws, p_bridges_ptr
            );

            for (Eigen::Index b = 0; b < B; ++b) {
                size_t p = p_start + b;
                Scalar L = ws.likelihood(b);
                if (L > 0.0) {
                    const Scalar pw = pattern_weight(aln.patterns[p]);
                    pattern_ll[p] = pw * ws.log_likelihood(b);
                    inv_L_vec(b) = pw / L;
                } else {
                    inv_L_vec(b) = 0.0;
                }
            }

            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id) {
                    int32_t vid = node.id;
                    auto dP_D_sub = dP_D.leftCols(B);
                    if (node.is_leaf) {
                        compute_leaf_P_D_batch(
                            (*dp_br_ptr)[vid], aln, p_start, B, leaf_to_taxon[vid], S, dP_D_sub, row_sum_grad
                        );
                    } else {
                        // Batched GEMM: (S x S) * (S x B) -> (S x B)
                        dP_D_sub.noalias() = (*dp_br_ptr)[vid] * ws.D[vid].leftCols(B);
                    }
                    for (Eigen::Index b = 0; b < B; ++b) {
                        if (inv_L_vec(b) > 0.0) {
                            pattern_grad(vid, p_start + b) = inv_L_vec(b) * ws.V[vid].col(b).dot(dP_D_sub.col(b));
                        }
                    }
                }
            }
        };

        if (already_in_parallel || n_threads <= 1 || num_tiles <= 1) {
            thread_local BatchedInsideOutsideWorkspace ws;
            ws.init(num_nodes, S, tile_size);
            thread_local Matrix dP_D;
            if (dP_D.rows() != S || static_cast<size_t>(dP_D.cols()) < tile_size) {
                dP_D.resize(S, tile_size);
            }
            thread_local Vector inv_L_vec;
            if (static_cast<size_t>(inv_L_vec.size()) < tile_size) {
                inv_L_vec.resize(tile_size);
            }
            thread_local Vector row_sum_grad;
            if (row_sum_grad.size() != S) {
                row_sum_grad.resize(S);
            }
            for (size_t t = 0; t < num_tiles; ++t) {
                process_tile(t, ws, dP_D, inv_L_vec, row_sum_grad);
            }
        } else {
            #pragma omp parallel num_threads(n_threads)
            {
                thread_local BatchedInsideOutsideWorkspace ws;
                ws.init(num_nodes, S, tile_size);
                thread_local Matrix dP_D;
                if (dP_D.rows() != S || static_cast<size_t>(dP_D.cols()) < tile_size) {
                    dP_D.resize(S, tile_size);
                }
                thread_local Vector inv_L_vec;
                if (static_cast<size_t>(inv_L_vec.size()) < tile_size) {
                    inv_L_vec.resize(tile_size);
                }
                thread_local Vector row_sum_grad;
                if (row_sum_grad.size() != S) {
                    row_sum_grad.resize(S);
                }

                #pragma omp for schedule(static)
                for (size_t t = 0; t < num_tiles; ++t) {
                    process_tile(t, ws, dP_D, inv_L_vec, row_sum_grad);
                }
            }
        }

        Scalar total_log_l = neumaier_sum(pattern_ll);
        std::vector<Scalar> grad_b(num_nodes, 0.0);
        std::vector<Scalar> row_terms(num_patterns, 0.0);
        for (size_t i = 0; i < num_nodes; ++i) {
            for (size_t p = 0; p < num_patterns; ++p) {
                row_terms[p] = pattern_grad(i, p);
            }
            grad_b[i] = neumaier_sum(row_terms);
        }

        return {total_log_l, grad_b};
    }

    // Shared exact sparse dQ contraction matching MG94Matrix::update (1H, 2H delta, 3H psi,
    // syn_pair_rates MSS multipliers, and active_aa_mask/beta_in/multihit_in_only subspace terms).
    static void accum_mg94_frechet_dQ(
        const Matrix& W,
        const Vector& pi_vec,
        const MG94Parameters& p_cur,
        const Eigen::Matrix<Scalar, 3, 4>& pos_nuc_freqs,
        const GeneticCode& gcode,
        Scalar& part1_omega,
        Scalar& dmu_omega,
        std::array<Scalar, 5>& part1_theta,
        std::array<Scalar, 5>& dmu_theta
    ) {
        const int S = gcode.num_sense_codons;
        const Scalar r_nuc[4][4] = {
            {0.0, p_cur.theta_AC, 1.0, p_cur.theta_AT},
            {p_cur.theta_AC, 0.0, p_cur.theta_CG, p_cur.theta_CT},
            {1.0, p_cur.theta_CG, 0.0, p_cur.theta_GT},
            {p_cur.theta_AT, p_cur.theta_CT, p_cur.theta_GT, 0.0}
        };
        auto pair_to_theta_idx = [](int u, int v) -> int {
            const int lo = std::min(u, v);
            const int hi = std::max(u, v);
            if (lo == 0 && hi == 1) return 0; // AC
            if (lo == 0 && hi == 3) return 1; // AT
            if (lo == 1 && hi == 2) return 2; // CG
            if (lo == 1 && hi == 3) return 3; // CT
            if (lo == 2 && hi == 3) return 4; // GT
            return -1;                        // AG (reference = 1.0)
        };

        const bool has_mss = (p_cur.syn_pair_rates != nullptr &&
                              p_cur.syn_pair_rates->size() >= static_cast<size_t>(S * S));
        const bool has_subspace = (p_cur.active_aa_mask != 0);
        int aa_bit[64];
        if (has_subspace) {
            for (int i = 0; i < S && i < 64; ++i) {
                aa_bit[i] = (i < static_cast<int>(gcode.sense_codon_aa.size()))
                                ? canonical_aa_bit_index(gcode.sense_codon_aa[i])
                                : -1;
            }
        }

        for (int i = 0; i < S; ++i) {
            const bool i_in_sub = has_subspace && (i < 64) && (aa_bit[i] >= 0) &&
                                  ((p_cur.active_aa_mask >> static_cast<uint32_t>(aa_bit[i])) & 1u);
            const Scalar w_ii = W(i, i);
            const Scalar pi_i = pi_vec(i);
            for (int j = 0; j < S; ++j) {
                if (i == j) continue;
                const auto& diff = gcode.diff_matrix[i][j];
                const bool in_subspace_pair =
                    has_subspace && !diff.synonymous && i_in_sub && (j < 64) && (aa_bit[j] >= 0) &&
                    ((p_cur.active_aa_mask >> static_cast<uint32_t>(aa_bit[j])) & 1u);
                const Scalar rate_mod = diff.synonymous
                    ? p_cur.alpha
                    : (in_subspace_pair ? p_cur.beta_in : p_cur.beta);
                const Scalar dw = W(i, j) - w_ii;

                if (diff.num_diffs == 1) {
                    const Scalar mss_mult = (diff.synonymous && has_mss)
                        ? (*p_cur.syn_pair_rates)[i * S + j] : Scalar(1.0);
                    const int from = diff.diff_from[0];
                    const int to = diff.diff_to[0];
                    const Scalar f0 = pos_nuc_freqs(diff.diff_pos[0], to);
                    const Scalar r0 = r_nuc[from][to];
                    if (!diff.synonymous && !in_subspace_pair) {
                        const Scalar dq_om = r0 * f0;
                        part1_omega += dq_om * dw;
                        dmu_omega += pi_i * dq_om;
                    }
                    const int th_idx = pair_to_theta_idx(from, to);
                    if (th_idx >= 0) {
                        const Scalar dq_th = (rate_mod * mss_mult) * f0;
                        part1_theta[th_idx] += dq_th * dw;
                        dmu_theta[th_idx] += pi_i * dq_th;
                    }
                } else if (diff.num_diffs == 2 && (p_cur.delta > 0.0 || (p_cur.multihit_in_only && in_subspace_pair))) {
                    const int from0 = diff.diff_from[0], to0 = diff.diff_to[0];
                    const int from1 = diff.diff_from[1], to1 = diff.diff_to[1];
                    const Scalar r0 = r_nuc[from0][to0];
                    const Scalar r1 = r_nuc[from1][to1];
                    const Scalar f01 = pos_nuc_freqs(diff.diff_pos[0], to0) *
                                       pos_nuc_freqs(diff.diff_pos[1], to1);
                    Scalar coeff = 0.0, dcoeff_dbeta = 0.0;
                    if (p_cur.multihit_in_only && in_subspace_pair && p_cur.delta <= 0.0) {
                        coeff = std::max<Scalar>(0.0, p_cur.beta_in - p_cur.beta);
                        dcoeff_dbeta = (p_cur.beta_in > p_cur.beta) ? Scalar(-1.0) : Scalar(0.0);
                    } else {
                        coeff = rate_mod * p_cur.delta;
                        dcoeff_dbeta = (!diff.synonymous && !in_subspace_pair) ? p_cur.delta : Scalar(0.0);
                    }
                    if (dcoeff_dbeta != 0.0) {
                        const Scalar dq_om = dcoeff_dbeta * r0 * r1 * f01;
                        part1_omega += dq_om * dw;
                        dmu_omega += pi_i * dq_om;
                    }
                    const int th0 = pair_to_theta_idx(from0, to0);
                    if (th0 >= 0) {
                        const Scalar dq_th = coeff * r1 * f01;
                        part1_theta[th0] += dq_th * dw;
                        dmu_theta[th0] += pi_i * dq_th;
                    }
                    const int th1 = pair_to_theta_idx(from1, to1);
                    if (th1 >= 0) {
                        const Scalar dq_th = coeff * r0 * f01;
                        part1_theta[th1] += dq_th * dw;
                        dmu_theta[th1] += pi_i * dq_th;
                    }
                } else if (diff.num_diffs == 3 && (p_cur.psi > 0.0 || (p_cur.multihit_in_only && in_subspace_pair))) {
                    const int from0 = diff.diff_from[0], to0 = diff.diff_to[0];
                    const int from1 = diff.diff_from[1], to1 = diff.diff_to[1];
                    const int from2 = diff.diff_from[2], to2 = diff.diff_to[2];
                    const Scalar r0 = r_nuc[from0][to0];
                    const Scalar r1 = r_nuc[from1][to1];
                    const Scalar r2 = r_nuc[from2][to2];
                    const Scalar f012 = pos_nuc_freqs(diff.diff_pos[0], to0) *
                                        pos_nuc_freqs(diff.diff_pos[1], to1) *
                                        pos_nuc_freqs(diff.diff_pos[2], to2);
                    Scalar coeff = 0.0, dcoeff_dbeta = 0.0;
                    if (p_cur.multihit_in_only && in_subspace_pair && p_cur.psi <= 0.0) {
                        coeff = std::max<Scalar>(0.0, p_cur.beta_in - p_cur.beta);
                        dcoeff_dbeta = (p_cur.beta_in > p_cur.beta) ? Scalar(-1.0) : Scalar(0.0);
                    } else {
                        coeff = rate_mod * p_cur.psi;
                        dcoeff_dbeta = (!diff.synonymous && !in_subspace_pair) ? p_cur.psi : Scalar(0.0);
                    }
                    if (dcoeff_dbeta != 0.0) {
                        const Scalar dq_om = dcoeff_dbeta * r0 * r1 * r2 * f012;
                        part1_omega += dq_om * dw;
                        dmu_omega += pi_i * dq_om;
                    }
                    const int th0 = pair_to_theta_idx(from0, to0);
                    if (th0 >= 0) {
                        const Scalar dq_th = coeff * (r1 * r2) * f012;
                        part1_theta[th0] += dq_th * dw;
                        dmu_theta[th0] += pi_i * dq_th;
                    }
                    const int th1 = pair_to_theta_idx(from1, to1);
                    if (th1 >= 0) {
                        const Scalar dq_th = coeff * (r0 * r2) * f012;
                        part1_theta[th1] += dq_th * dw;
                        dmu_theta[th1] += pi_i * dq_th;
                    }
                    const int th2 = pair_to_theta_idx(from2, to2);
                    if (th2 >= 0) {
                        const Scalar dq_th = coeff * (r0 * r1) * f012;
                        part1_theta[th2] += dq_th * dw;
                        dmu_theta[th2] += pi_i * dq_th;
                    }
                }
            }
        }
    }

    struct JointMG94Gradients {
        Scalar log_likelihood = 0.0;
        std::vector<Scalar> grad_branches; // d ln L / d t_b (in substitutions/site)
        Scalar grad_omega = 0.0;           // d ln L / d omega (or omega_test when branch partition is active)
        Scalar grad_omega_bg = 0.0;        // d ln L / d omega_bg (when branch partition is active)
        Scalar grad_theta_AC = 0.0;        // d ln L / d theta_AC
        Scalar grad_theta_AT = 0.0;        // d ln L / d theta_AT
        Scalar grad_theta_CG = 0.0;        // d ln L / d theta_CG
        Scalar grad_theta_CT = 0.0;        // d ln L / d theta_CT
        Scalar grad_theta_GT = 0.0;        // d ln L / d theta_GT
    };

    // Evaluates log-likelihood and exact joint analytical gradients for all branch lengths
    static void accum_node_outer_product_tile(
        const Tree& tree,
        const Alignment& aln,
        const std::vector<size_t>& leaf_to_taxon,
        int32_t bid,
        size_t p_start,
        Eigen::Index B,
        int S,
        const Eigen::Ref<const Matrix>& V_sub,
        const Eigen::Ref<const Matrix>& D_sub,
        const Eigen::Ref<const Vector>& inv_L_vec,
        Matrix& V_scaled_scratch,
        Matrix& A_out
    ) {
        const size_t uid = static_cast<size_t>(bid);
        const bool is_mapped_leaf = (tree.nodes[uid].is_leaf &&
                                     uid < leaf_to_taxon.size() &&
                                     leaf_to_taxon[uid] < aln.num_taxa);
        if (is_mapped_leaf) {
            const size_t t_idx = leaf_to_taxon[uid];
            for (Eigen::Index b = 0; b < B; ++b) {
                const Scalar w_inv_L = inv_L_vec(b);
                if (w_inv_L <= 0.0) continue;
                const auto& pat = aln.patterns[p_start + static_cast<size_t>(b)];
                const int8_t st = pat.states[t_idx];
                if (st >= 0 && st < S) {
                    A_out.col(st).noalias() += w_inv_L * V_sub.col(b);
                } else {
                    A_out.noalias() += (w_inv_L * V_sub.col(b)) * D_sub.col(b).transpose();
                }
            }
            return;
        }
        auto V_sc_sub = V_scaled_scratch.leftCols(B);
        for (Eigen::Index b = 0; b < B; ++b) {
            const Scalar w_inv_L = inv_L_vec(b);
            if (w_inv_L > 0.0) {
                V_sc_sub.col(b).noalias() = w_inv_L * V_sub.col(b);
            } else {
                V_sc_sub.col(b).setZero();
            }
        }
        A_out.noalias() += V_sc_sub * D_sub.transpose();
    }

    // Jointly evaluates log-likelihood and exact analytical gradients wrt all branch lengths
    // and global parameters (omega [or omega_test + omega_bg], theta_AC, theta_AT, theta_CG, theta_CT, theta_GT)
    // using the batched 2-pass Inside-Outside GEMM and spectral Fréchet derivatives of the matrix exponential.
    static JointMG94Gradients compute_joint_frechet_gradients(
        const Tree& tree,
        const Alignment& aln,
        const MG94Parameters& params,
        const std::vector<Scalar>& branch_lengths = {},
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr,
        const std::vector<bool>* is_test_branch = nullptr,
        Scalar omega_bg = -1.0
    ) {
        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        int S = gcode.num_sense_codons;
        size_t num_nodes = tree.num_nodes();
        size_t num_patterns = aln.patterns.size();

        bool has_partition = (is_test_branch != nullptr && is_test_branch->size() == num_nodes && omega_bg >= 0.0);

        MG94Matrix mg_test;
        mg_test.update(params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        Scalar mu_test = std::max(mg_test.scale_factor, Scalar(1e-12));
        Scalar conv_test = 3.0 / mu_test;

        MG94Parameters params_bg = params;
        params_bg.beta = has_partition ? omega_bg : params.beta;
        MG94Matrix mg_bg;
        if (has_partition) {
            mg_bg.update(params_bg, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
        }
        Scalar mu_bg = has_partition ? std::max(mg_bg.scale_factor, Scalar(1e-12)) : mu_test;
        Scalar conv_bg = 3.0 / mu_bg;

        std::vector<Scalar> tau(num_nodes, 0.0);
        std::vector<Matrix> P_branches(num_nodes, Matrix::Identity(S, S));

        bool use_custom_bl = !branch_lengths.empty();
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                int32_t bid = node.id;
                bool is_test = (!has_partition || (*is_test_branch)[bid]);
                const MG94Matrix& mg_b = is_test ? mg_test : mg_bg;
                Scalar conv_b = is_test ? conv_test : conv_bg;
                Scalar bl = (use_custom_bl && static_cast<size_t>(bid) < branch_lengths.size())
                    ? branch_lengths[bid] : node.branch_length;
                tau[bid] = bl * conv_b;
                P_branches[bid] = mg_b.transition_matrix(tau[bid]);
            }
        }

        std::vector<std::array<Matrix, 3>> P_bridges;
        const std::vector<std::array<Matrix, 3>>* p_bridges_ptr = nullptr;
        if (!tree.bridges.empty()) {
            P_bridges.resize(tree.bridges.size());
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                const auto& wb = tree.bridges[k];
                int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
                bool is_test = (!has_partition || (bid >= 0 && static_cast<size_t>(bid) < is_test_branch->size() && (*is_test_branch)[bid]));
                const MG94Matrix& mg_b = is_test ? mg_test : mg_bg;
                Scalar conv_b = is_test ? conv_test : conv_bg;
                for (int r = 0; r < 3; ++r) {
                    if (wb.weights[r] > 0.0 || r == 0) {
                        P_bridges[k][r] = mg_b.transition_matrix(wb.branch_lengths[r] * conv_b);
                    } else {
                        P_bridges[k][r] = Matrix::Identity(S, S);
                    }
                }
            }
            p_bridges_ptr = &P_bridges;
        }

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = build_leaf_to_taxon_map(tree, aln));

        std::vector<Scalar> pattern_ll(num_patterns, 0.0);
        const size_t num_bridge_res = 3 * tree.bridges.size();
#ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
#else
        const bool already_in_parallel = true;
#endif
        const int n_threads = already_in_parallel ? 1 : optimal_omp_threads(num_patterns, 32);
        const size_t tile_size = std::min<size_t>(64, std::max<size_t>(1, num_patterns));
        const size_t num_tiles = (num_patterns + tile_size - 1) / tile_size;

        // Accumulate non-negative rank-B outer products A_b = sum_{tiles} V_scaled * D^T per thread
        // directly without storing O(B S P) pattern matrices or performing per-tile dP * D GEMMs.
        std::vector<std::vector<Matrix>> thr_A_branches(static_cast<size_t>(n_threads));
        std::vector<std::vector<Matrix>> thr_A_bridges(static_cast<size_t>(n_threads));

        auto init_thread_accum = [&](int tid) {
            auto& local_A_branches = thr_A_branches[static_cast<size_t>(tid)];
            local_A_branches.assign(num_nodes, Matrix());
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                    local_A_branches[node.id] = Matrix::Zero(S, S);
                }
            }
            auto& local_A_bridges = thr_A_bridges[static_cast<size_t>(tid)];
            local_A_bridges.assign(num_bridge_res, Matrix());
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                for (int r = 0; r < 3; ++r) {
                    if (tree.bridges[k].weights[r] > 0.0) {
                        local_A_bridges[3 * k + r] = Matrix::Zero(S, S);
                    }
                }
            }
        };

        auto process_tile = [&](size_t t, int tid, BatchedInsideOutsideWorkspace& ws,
                                Matrix& V_scaled, Matrix& D_br, Matrix& V_br, Vector& inv_L_vec) {
            const double SCALER_UP = hyphy::core::kLikelihoodScalerUp;
            const double SCALER_DOWN = hyphy::core::kLikelihoodScalerDown;
            auto& local_A_branches = thr_A_branches[static_cast<size_t>(tid)];
            auto& local_A_bridges = thr_A_bridges[static_cast<size_t>(tid)];

            size_t p_start = t * tile_size;
            size_t p_end = std::min(num_patterns, p_start + tile_size);
            Eigen::Index B = static_cast<Eigen::Index>(p_end - p_start);

            compute_inside_outside_batch_in_place(
                tree, aln, p_start, p_end, leaf_to_taxon, P_branches, aln.codon_frequencies_f3x4, S, ws, p_bridges_ptr
            );

            for (Eigen::Index b = 0; b < B; ++b) {
                size_t p = p_start + b;
                Scalar L = ws.likelihood(b);
                if (L > 0.0) {
                    const Scalar pw = pattern_weight(aln.patterns[p]);
                    pattern_ll[p] = pw * ws.log_likelihood(b);
                    inv_L_vec(b) = pw / L;
                } else {
                    inv_L_vec(b) = 0.0;
                }
            }

            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                    int32_t bid = node.id;
                    accum_node_outer_product_tile(
                        tree, aln, leaf_to_taxon, bid, p_start, B, S,
                        ws.V[bid].leftCols(B), ws.D[bid].leftCols(B), inv_L_vec,
                        V_scaled, local_A_branches[bid]
                    );
                }
            }

            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                const auto& wb = tree.bridges[k];
                int32_t uid = wb.hub_node_id;
                int32_t id_A = wb.children[0];
                int32_t id_B = wb.children[1];
                int32_t id_C = wb.children[2];
                auto M_A = ws.P_D[id_A].leftCols(B);
                auto M_B = ws.P_D[id_B].leftCols(B);
                auto M_C = ws.P_D[id_C].leftCols(B);
                auto U_uid = ws.U[uid].leftCols(B);
                auto D_br_sub = D_br.leftCols(B);
                auto V_br_sub = V_br.leftCols(B);

                for (int r = 0; r < 3; ++r) {
                    if (wb.weights[r] <= 0.0) continue;
                    size_t kr = 3 * k + r;
                    if (r == 0) {
                        D_br_sub.array() = M_A.array() * M_B.array();
                        V_br_sub.array() = wb.weights[0] * (U_uid.array() * M_C.array());
                    } else if (r == 1) {
                        D_br_sub.array() = M_A.array() * M_C.array();
                        V_br_sub.array() = wb.weights[1] * (U_uid.array() * M_B.array());
                    } else {
                        D_br_sub.array() = M_B.array() * M_C.array();
                        V_br_sub.array() = wb.weights[2] * (U_uid.array() * M_A.array());
                    }
                    for (Eigen::Index b = 0; b < B; ++b) {
                        const Scalar w_inv_L = inv_L_vec(b);
                        if (w_inv_L <= 0.0) {
                            V_br_sub.col(b).setZero();
                            continue;
                        }
                        Scalar col_scale = w_inv_L;
                        int net_boost = ws.boost_counts(uid, b);
                        while (net_boost > 0) {
                            V_br_sub.col(b) *= SCALER_UP;
                            net_boost--;
                        }
                        while (net_boost < 0) {
                            V_br_sub.col(b) *= SCALER_DOWN;
                            net_boost++;
                        }
                        V_br_sub.col(b) *= col_scale;
                    }
                    local_A_bridges[kr].noalias() += V_br_sub * D_br_sub.transpose();
                }
            }
        };

        if (num_patterns > 0) {
            if (already_in_parallel || n_threads <= 1) {
                init_thread_accum(0);
                thread_local BatchedInsideOutsideWorkspace ws;
                ws.init(num_nodes, S, tile_size);
                thread_local Matrix V_scaled, D_br, V_br;
                if (V_scaled.rows() != S || static_cast<size_t>(V_scaled.cols()) < tile_size) {
                    V_scaled.resize(S, tile_size);
                    D_br.resize(S, tile_size);
                    V_br.resize(S, tile_size);
                }
                thread_local Vector inv_L_vec;
                if (static_cast<size_t>(inv_L_vec.size()) < tile_size) {
                    inv_L_vec.resize(tile_size);
                }
                for (size_t t = 0; t < num_tiles; ++t) {
                    process_tile(t, 0, ws, V_scaled, D_br, V_br, inv_L_vec);
                }
            } else {
                #pragma omp parallel num_threads(n_threads)
                {
#ifdef _OPENMP
                    const int tid = omp_get_thread_num();
#else
                    const int tid = 0;
#endif
                    init_thread_accum(tid);
                    thread_local BatchedInsideOutsideWorkspace ws;
                    ws.init(num_nodes, S, tile_size);
                    thread_local Matrix V_scaled, D_br, V_br;
                    if (V_scaled.rows() != S || static_cast<size_t>(V_scaled.cols()) < tile_size) {
                        V_scaled.resize(S, tile_size);
                        D_br.resize(S, tile_size);
                        V_br.resize(S, tile_size);
                    }
                    thread_local Vector inv_L_vec;
                    if (static_cast<size_t>(inv_L_vec.size()) < tile_size) {
                        inv_L_vec.resize(tile_size);
                    }

                    #pragma omp for schedule(static)
                    for (size_t t = 0; t < num_tiles; ++t) {
                        process_tile(t, tid, ws, V_scaled, D_br, V_br, inv_L_vec);
                    }
                }
            }
        }

        Scalar total_log_l = neumaier_sum(pattern_ll);
        std::vector<Scalar> dL_dtau(num_nodes, 0.0);
        Matrix A_b(S, S);
        Matrix H_test = Matrix::Zero(S, S);
        Scalar sum_tau_dL_dtau_test = 0.0;
        Matrix H_bg = Matrix::Zero(S, S);
        Scalar sum_tau_dL_dtau_bg = 0.0;
        Matrix E_loewner(S, S);
        Matrix A_tilde(S, S);
        Vector d_lam(S);

        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                int32_t bid = node.id;
                A_b.setZero();
                for (int t = 0; t < n_threads; ++t) {
                    if (static_cast<size_t>(bid) < thr_A_branches[t].size() && thr_A_branches[t][bid].size() > 0) {
                        A_b.noalias() += thr_A_branches[t][bid];
                    }
                }
                bool is_test = (!has_partition || (*is_test_branch)[bid]);
                const MG94Matrix& mg_b = is_test ? mg_test : mg_bg;
                Matrix& H_target = is_test ? H_test : H_bg;
                Scalar& sum_target = is_test ? sum_tau_dL_dtau_test : sum_tau_dL_dtau_bg;

                Scalar tb = tau[bid];
                A_tilde.noalias() = mg_b.U_pi.transpose() * A_b * mg_b.V_pi.transpose();
                d_lam = (mg_b.eigenvalues.array() * (mg_b.eigenvalues * tb).array().exp()).matrix();
                dL_dtau[bid] = d_lam.dot(A_tilde.diagonal());
                sum_target += tb * dL_dtau[bid];

                compute_symmetric_loewner(mg_b.eigenvalues, tb, E_loewner);
                H_target.noalias() += A_tilde.cwiseProduct(E_loewner);
            }
        }

        Matrix A_kr(S, S);
        for (size_t k = 0; k < tree.bridges.size(); ++k) {
            const auto& wb = tree.bridges[k];
            int32_t bid = (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id) ? wb.bridge_node_id : wb.hub_node_id;
            bool is_test = (!has_partition || (bid >= 0 && static_cast<size_t>(bid) < is_test_branch->size() && (*is_test_branch)[bid]));
            const MG94Matrix& mg_b = is_test ? mg_test : mg_bg;
            Scalar conv_b = is_test ? conv_test : conv_bg;
            Matrix& H_target = is_test ? H_test : H_bg;
            Scalar& sum_target = is_test ? sum_tau_dL_dtau_test : sum_tau_dL_dtau_bg;

            for (int r = 0; r < 3; ++r) {
                if (wb.weights[r] <= 0.0) continue;
                size_t kr = 3 * k + r;
                A_kr.setZero();
                for (int t = 0; t < n_threads; ++t) {
                    if (kr < thr_A_bridges[t].size() && thr_A_bridges[t][kr].size() > 0) {
                        A_kr.noalias() += thr_A_bridges[t][kr];
                    }
                }
                Scalar tb = wb.branch_lengths[r] * conv_b;
                A_tilde.noalias() = mg_b.U_pi.transpose() * A_kr * mg_b.V_pi.transpose();
                d_lam = (mg_b.eigenvalues.array() * (mg_b.eigenvalues * tb).array().exp()).matrix();
                Scalar dL_dtau_kr = d_lam.dot(A_tilde.diagonal());
                sum_target += tb * dL_dtau_kr;

                compute_symmetric_loewner(mg_b.eigenvalues, tb, E_loewner);
                H_target.noalias() += A_tilde.cwiseProduct(E_loewner);
            }
        }

        // Single back-projection W_part = V_pi^T H_part U_pi^T per partition + single sparse O(|E_1|) pass
        // Exploit zero row sums of dQ_k: sum_{i,j} dQ_k(i,j) W(i,j) = sum_{i != j} dQ_k(i,j) * (W(i,j) - W(i,i))
        // and dmu_k = -sum_i pi(i) dQ_k(i,i) = sum_{i != j} pi(i) dQ_k(i,j).
        const Matrix W_test = mg_test.V_pi.transpose() * H_test * mg_test.U_pi.transpose();
        Matrix W_bg;
        if (has_partition) {
            W_bg.noalias() = mg_bg.V_pi.transpose() * H_bg * mg_bg.U_pi.transpose();
        }

        Scalar part1_omega_test = 0.0, dmu_omega_test = 0.0;
        Scalar part1_omega_bg = 0.0, dmu_omega_bg = 0.0;
        std::array<Scalar, 5> part1_theta_test{0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<Scalar, 5> dmu_theta_test{0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<Scalar, 5> part1_theta_bg{0.0, 0.0, 0.0, 0.0, 0.0};
        std::array<Scalar, 5> dmu_theta_bg{0.0, 0.0, 0.0, 0.0, 0.0};

        accum_mg94_frechet_dQ(
            W_test, mg_test.pi, params, aln.pos_nuc_frequencies, gcode,
            part1_omega_test, dmu_omega_test, part1_theta_test, dmu_theta_test
        );
        if (has_partition) {
            accum_mg94_frechet_dQ(
                W_bg, mg_bg.pi, params_bg, aln.pos_nuc_frequencies, gcode,
                part1_omega_bg, dmu_omega_bg, part1_theta_bg, dmu_theta_bg
            );
        }

        JointMG94Gradients res;
        res.log_likelihood = total_log_l;
        res.grad_branches.resize(num_nodes, 0.0);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                bool is_test = (!has_partition || (*is_test_branch)[node.id]);
                Scalar conv_b = is_test ? conv_test : conv_bg;
                res.grad_branches[node.id] = conv_b * dL_dtau[node.id];
            }
        }

        res.grad_omega = part1_omega_test - (dmu_omega_test / mu_test) * sum_tau_dL_dtau_test;
        if (has_partition) {
            res.grad_omega_bg = part1_omega_bg - (dmu_omega_bg / mu_bg) * sum_tau_dL_dtau_bg;
        }
        auto finalize_theta = [&](int idx) -> Scalar {
            Scalar g = part1_theta_test[idx] - (dmu_theta_test[idx] / mu_test) * sum_tau_dL_dtau_test;
            if (has_partition) {
                g += part1_theta_bg[idx] - (dmu_theta_bg[idx] / mu_bg) * sum_tau_dL_dtau_bg;
            }
            return g;
        };
        res.grad_theta_AC = finalize_theta(0);
        res.grad_theta_AT = finalize_theta(1);
        res.grad_theta_CG = finalize_theta(2);
        res.grad_theta_CT = finalize_theta(3);
        res.grad_theta_GT = finalize_theta(4);

        return res;
    }

    /**
     * Compute stationary distribution for ExpCM at a single site.
     *
     * p_{r,x} = (π_{r,A(x)})^β · φ_{x1} φ_{x2} φ_{x3} / Z_r
     */
    static Vector61Codon compute_expcm_stationary(
        const GeneticCode& gcode,
        const Preferences& prefs,
        size_t site,
        Scalar beta,
        const Vector4& phi
    ) {
        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        Vector61Codon p = Vector61Codon::Zero(N);
        Scalar pi_beta_aa[20];
        for (int a = 0; a < 20; ++a) {
            pi_beta_aa[a] = std::pow(prefs.at(site, static_cast<size_t>(a)), beta);
        }

        Scalar Z = 0.0;
        for (int x = 0; x < N; ++x) {
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            Scalar pref_beta = (ax >= 0) ? pi_beta_aa[ax] : std::pow(prefs.at(site, topo.sense_codon_aa[static_cast<size_t>(x)]), beta);
            const auto& nucs = topo.codon_nucs[static_cast<size_t>(x)];
            Scalar nuc_freq = phi(nucs[0]) * phi(nucs[1]) * phi(nucs[2]);
            p(x) = pref_beta * nuc_freq;
            Z += p(x);
        }

        if (Z > 0.0) {
            p /= Z;
        }
        return p;
    }

    /**
     * Compute analytical derivative of site stationary distribution p_r w.r.t. β:
     *
     * ∂p_{r,x} / ∂β = p_{r,x} · [ ln(π_{r,A(x)}) - Σ_z p_{r,z} ln(π_{r,A(z)}) ]
     */
    static Vector61Codon compute_dp_dbeta(
        const GeneticCode& gcode,
        const Preferences& prefs,
        size_t site,
        const Vector61Codon& pi_site
    ) {
        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        Scalar ln_pref_aa[20];
        for (int a = 0; a < 20; ++a) {
            ln_pref_aa[a] = std::log(prefs.at(site, static_cast<size_t>(a)));
        }
        Vector61Codon ln_pref = Vector61Codon::Zero(N);
        for (int x = 0; x < N; ++x) {
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            ln_pref(x) = (ax >= 0) ? ln_pref_aa[ax] : std::log(prefs.at(site, topo.sense_codon_aa[static_cast<size_t>(x)]));
        }
        Scalar mean_ln_pref = pi_site.dot(ln_pref);
        return (pi_site.array() * (ln_pref.array() - mean_ln_pref)).matrix();
    }

    static void build_expcm_site_eigen_from_Q(
        const ExpCMCodeStructure& topo,
        const Matrix61Codon& Q,
        const Preferences& prefs,
        size_t site,
        Scalar beta,
        Scalar omega,
        const Vector4& phi,
        const Scalar* phi_codons_opt,
        ExpCMSiteEigen& out_eigen,
        Scalar alpha_scale = 1.0,
        Scalar delta_2h = 0.0
    ) {
        const int N = topo.N;
        if (site >= prefs.num_sites()) {
            throw std::out_of_range("build_expcm_site_eigen_from_Q: site index out of range");
        }

        Scalar b_rel[20], dh_eff[20];
        compute_clamped_site_potentials(prefs, site, beta, b_rel, dh_eff);

        const bool beta_zero = (std::abs(beta) < Scalar(1e-15));
        Scalar F_aa[20][20], Psi_aa[20][20];
        for (int ax = 0; ax < 20; ++ax) {
            F_aa[ax][ax] = 1.0;
            Psi_aa[ax][ax] = 1.0;
            for (int ay = 0; ay < 20; ++ay) {
                if (ax == ay) continue;
                if (beta_zero) {
                    F_aa[ax][ay] = omega;
                    Psi_aa[ax][ay] = omega;
                } else {
                    const Scalar x = b_rel[ay] - b_rel[ax];
                    F_aa[ax][ay] = omega * std::exp(kimura_log_phi(x));
                    Psi_aa[ax][ay] = omega * std::exp(kimura_log_psi(x));
                }
            }
        }

        Vector61Codon pi0(N), pi_site(N);
        Scalar z0 = 0.0;
        Scalar max_log_pi = -std::numeric_limits<Scalar>::infinity();
        Scalar log_u_arr[64];
        for (int x = 0; x < N; ++x) {
            Scalar p0 = phi_codons_opt ? phi_codons_opt[x]
                                       : (phi(topo.codon_nucs[static_cast<size_t>(x)][0]) *
                                          phi(topo.codon_nucs[static_cast<size_t>(x)][1]) *
                                          phi(topo.codon_nucs[static_cast<size_t>(x)][2]));
            pi0(x) = std::max<Scalar>(p0, Scalar(1e-300));
            z0 += pi0(x);
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            Scalar bx = (ax >= 0) ? b_rel[ax] : Scalar(0.0);
            Scalar lu = std::log(pi0(x)) + bx;
            log_u_arr[x] = lu;
            if (lu > max_log_pi) max_log_pi = lu;
        }
        if (z0 > 0.0) pi0 /= z0;

        Scalar Z = 0.0;
        for (int x = 0; x < N; ++x) {
            // b_rel is already clamped >= -36; do NOT re-clamp after adding log(pi0)
            // so pi_site(x)/pi_site(y) preserves exact detailed balance ratios.
            Scalar val = std::exp(log_u_arr[x] - max_log_pi);
            pi_site(x) = val;
            Z += val;
        }
        if (Z > 0.0) pi_site /= Z;

        Vector61Codon sqrt_pi(N), inv_sqrt_pi(N);
        for (int i = 0; i < N; ++i) {
            Scalar p = std::max(pi_site(i), Scalar(1e-160));
            sqrt_pi(i) = std::sqrt(p);
            inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
        }

        // Verify detailed balance of neutral Q w.r.t. pi0 along edges (reversible => S_r exact symmetric)
        Scalar q0_asym = 0.0;
        Scalar q0_max = 1e-12;
        for (const auto& e : topo.edges) {
            Scalar f1 = pi0(e.x) * Q(e.x, e.y);
            Scalar f2 = pi0(e.y) * Q(e.y, e.x);
            q0_asym = std::max(q0_asym, std::abs(f1 - f2));
            q0_max = std::max(q0_max, std::max(f1, f2));
        }
        const bool q0_reversible = (q0_asym <= Scalar(1e-7) * q0_max);

        Matrix61Codon::Base S_mat = Matrix61Codon::Base::Zero(N, N);
        Vector61Codon diag = Vector61Codon::Zero(N);

        if (q0_reversible && delta_2h <= 0.0) {
            for (const auto& e : topo.edges) {
                Scalar f_xy = Scalar(1.0);
                Scalar psi_xy = Scalar(1.0);
                if (!e.is_syn) {
                    if (e.aa_x >= 0 && e.aa_y >= 0) {
                        f_xy = F_aa[e.aa_x][e.aa_y];
                        psi_xy = Psi_aa[e.aa_x][e.aa_y];
                    } else {
                        Scalar x_diff = beta * (prefs.log_potential(site, topo.sense_codon_aa[static_cast<size_t>(e.y)]) -
                                                prefs.log_potential(site, topo.sense_codon_aa[static_cast<size_t>(e.x)]));
                        f_xy = omega * std::exp(kimura_log_phi(x_diff));
                        psi_xy = omega * std::exp(kimura_log_psi(x_diff));
                    }
                }
                const Scalar q_xy = Q(e.x, e.y);
                const Scalar q_yx = Q(e.y, e.x);
                const Scalar p_xy = alpha_scale * f_xy * q_xy;
                const Scalar s_xy = alpha_scale * psi_xy * std::sqrt(std::max<Scalar>(0.0, q_xy * q_yx));
                S_mat(e.x, e.y) = s_xy;
                diag(e.x) -= p_xy;
            }
            S_mat.diagonal() = diag;
            S_mat = 0.5 * (S_mat + S_mat.transpose());
            out_eigen.decompose_symmetric(S_mat, pi_site, sqrt_pi, inv_sqrt_pi);
            return;
        }

        // General / 2-hit / non-reversible path
        Matrix61Codon P = Matrix61Codon::Zero(N, N);
        for (const auto& e : topo.edges) {
            Scalar f_xy = Scalar(1.0);
            Scalar psi_xy = Scalar(1.0);
            if (!e.is_syn) {
                if (e.aa_x >= 0 && e.aa_y >= 0) {
                    f_xy = F_aa[e.aa_x][e.aa_y];
                    psi_xy = Psi_aa[e.aa_x][e.aa_y];
                } else {
                    Scalar x_diff = beta * (prefs.log_potential(site, topo.sense_codon_aa[static_cast<size_t>(e.y)]) -
                                            prefs.log_potential(site, topo.sense_codon_aa[static_cast<size_t>(e.x)]));
                    f_xy = omega * std::exp(kimura_log_phi(x_diff));
                    psi_xy = omega * std::exp(kimura_log_psi(x_diff));
                }
            }
            Scalar p_xy = alpha_scale * f_xy * Q(e.x, e.y);
            P(e.x, e.y) = p_xy;
            if (q0_reversible) {
                S_mat(e.x, e.y) = alpha_scale * psi_xy * std::sqrt(std::max<Scalar>(0.0, Q(e.x, e.y) * Q(e.y, e.x)));
            } else {
                S_mat(e.x, e.y) = sqrt_pi(e.x) * p_xy * inv_sqrt_pi(e.y);
            }
            diag(e.x) -= p_xy;
        }

        if (delta_2h > 0.0) {
            for (const auto& e2 : topo.edges_2nt) {
                const Scalar q2_xy = Q(e2.x, e2.y);
                const Scalar q2_yx = Q(e2.y, e2.x);
                if (q2_xy <= 0.0 && q2_yx <= 0.0) continue;
                Scalar f_xy = Scalar(1.0);
                Scalar psi_xy = Scalar(1.0);
                if (!e2.is_syn && e2.aa_x >= 0 && e2.aa_y >= 0) {
                    f_xy = F_aa[e2.aa_x][e2.aa_y];
                    psi_xy = Psi_aa[e2.aa_x][e2.aa_y];
                }
                Scalar p2_xy = alpha_scale * f_xy * q2_xy;
                P(e2.x, e2.y) = p2_xy;
                if (q0_reversible) {
                    S_mat(e2.x, e2.y) = alpha_scale * psi_xy * std::sqrt(std::max<Scalar>(0.0, q2_xy * q2_yx));
                } else {
                    S_mat(e2.x, e2.y) = sqrt_pi(e2.x) * p2_xy * inv_sqrt_pi(e2.y);
                }
                diag(e2.x) -= p2_xy;
            }
        }

        S_mat.diagonal() = diag;
        P.diagonal() = diag;
        if (q0_reversible) {
            S_mat = 0.5 * (S_mat + S_mat.transpose());
            out_eigen.decompose_symmetric(S_mat, pi_site, sqrt_pi, inv_sqrt_pi);
        } else {
            const Scalar asym = (S_mat - S_mat.transpose()).cwiseAbs().maxCoeff();
            const Scalar scale = std::max<Scalar>(1.0, S_mat.cwiseAbs().maxCoeff());
            if (asym > Scalar(1e-7) * scale) {
                out_eigen.decompose(P, pi_site);
            } else {
                S_mat = 0.5 * (S_mat + S_mat.transpose());
                out_eigen.decompose_symmetric(S_mat, pi_site, sqrt_pi, inv_sqrt_pi);
            }
        }
    }

    struct ExpCMSiteEvalWorkspace {
        std::vector<Vector> node_L;
        std::vector<double> node_log_scale;
        std::vector<int8_t> exact_st;
        Vector pi_dyn;
        Vector spec_tmp;
        Vector spec_msg;
        std::vector<Matrix> P_branches;
        std::vector<std::array<Matrix, 3>> P_bridges;
        ExpCMSiteEigen site_eigen;

        void init(size_t num_nodes, size_t num_bridges, int N) {
            if (node_L.size() != num_nodes || (num_nodes > 0 && node_L[0].size() != N)) {
                node_L.assign(num_nodes, Vector::Zero(N));
                node_log_scale.assign(num_nodes, 0.0);
                exact_st.assign(num_nodes, -1);
                pi_dyn.resize(N);
                spec_tmp.resize(N);
                spec_msg.resize(N);
                P_branches.assign(num_nodes, Matrix::Zero(N, N));
            }
            if (P_bridges.size() != num_bridges) {
                P_bridges.resize(num_bridges);
            }
        }
    };

    static Scalar eval_expcm_pattern_from_eigen(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const ExpCMSiteEigen& site_eigen,
        int N,
        Scalar branch_scale,
        ExpCMSiteEvalWorkspace& ws
    ) {
        ws.pi_dyn = site_eigen.pi;
        if (tree.bridges.empty() && site_eigen.is_reversible) {
            auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                site_eigen.apply_transition_to_vec(
                    tree.nodes[static_cast<size_t>(cid)].branch_length * branch_scale,
                    v, leaf_st, ws.spec_tmp, out, 0.0
                );
            };
            return compute_pattern_log_likelihood_spectral(
                tree, pattern, leaf_to_taxon, ws.pi_dyn, apply_br,
                ws.node_L, ws.node_log_scale, ws.exact_st, ws.spec_msg
            );
        }

        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                site_eigen.transition_matrix_into(node.branch_length * branch_scale, ws.P_branches[node.id]);
            } else {
                ws.P_branches[node.id].setIdentity(N, N);
            }
        }

        const std::vector<std::array<Matrix, 3>>* p_bridges_ptr = nullptr;
        if (!tree.bridges.empty()) {
            for (size_t k = 0; k < tree.bridges.size(); ++k) {
                for (int r = 0; r < 3; ++r) {
                    if (tree.bridges[k].weights[r] > 0.0 || r == 0) {
                        site_eigen.transition_matrix_into(tree.bridges[k].branch_lengths[r] * branch_scale, ws.P_bridges[k][r]);
                    } else {
                        ws.P_bridges[k][r] = Matrix::Identity(N, N);
                    }
                }
            }
            p_bridges_ptr = &ws.P_bridges;
        }

        for (int32_t node_id : tree.post_order) {
            const auto& node = tree.nodes[node_id];
            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[node_id];
                init_leaf_likelihood(pattern, t_idx, N, ws.node_L[node_id]);
                ws.node_log_scale[node_id] = 0.0;
            } else {
                double child_scale_sum = 0.0;
                tree.eval_internal_node_with_model(
                    node_id, ws.P_branches, site_eigen, ws.node_L, ws.node_log_scale,
                    ws.node_L[node_id], child_scale_sum, branch_scale, nullptr, p_bridges_ptr
                );
                ws.node_log_scale[node_id] = child_scale_sum;
            }
        }

        Scalar site_likelihood = ws.pi_dyn.dot(ws.node_L[tree.root_id]);
        if (site_likelihood > 0.0) {
            return std::log(site_likelihood) + ws.node_log_scale[tree.root_id];
        }
        return -1e20;
    }

    static Scalar compute_expcm_log_likelihood_from_site_eigens(
        const Tree& tree,
        const Alignment& aln,
        const std::vector<ExpCMSiteEigen>& site_eigens,
        const std::vector<size_t>& leaf_to_taxon,
        Scalar branch_scale = 1.0,
        bool weight_homology = false
    ) {
        const size_t num_sites = site_eigens.size();
        if (num_sites == 0) return 0.0;
        const size_t num_nodes = tree.num_nodes();
        const int N = static_cast<int>(site_eigens[0].pi.size());
        std::vector<Scalar> site_lls(num_sites, 0.0);

        int n_threads = optimal_omp_threads(num_sites, 8);
        (void)n_threads;
        #ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
        #else
        const bool already_in_parallel = true;
        #endif

        if (already_in_parallel || n_threads <= 1) {
            thread_local ExpCMSiteEvalWorkspace tl_ws;
            tl_ws.init(num_nodes, tree.bridges.size(), N);
            for (size_t site = 0; site < num_sites; ++site) {
                Scalar w = effective_site_weight(aln, site, weight_homology);
                if (w <= 0.0) continue;
                const auto& pattern = aln.patterns[aln.site_to_pattern[site]];
                site_lls[site] = w * eval_expcm_pattern_from_eigen(
                    tree, pattern, leaf_to_taxon, site_eigens[site], N, branch_scale, tl_ws
                );
            }
            return neumaier_sum(site_lls);
        }

        #pragma omp parallel num_threads(n_threads)
        {
            thread_local ExpCMSiteEvalWorkspace ws;
            ws.init(num_nodes, tree.bridges.size(), N);
            #pragma omp for schedule(dynamic, 4)
            for (size_t site = 0; site < num_sites; ++site) {
                Scalar w = effective_site_weight(aln, site, weight_homology);
                if (w <= 0.0) continue;
                const auto& pattern = aln.patterns[aln.site_to_pattern[site]];
                site_lls[site] = w * eval_expcm_pattern_from_eigen(
                    tree, pattern, leaf_to_taxon, site_eigens[site], N, branch_scale, ws
                );
            }
        }
        return neumaier_sum(site_lls);
    }

    /**
     * Compute ExpCM / ESM log-likelihood at fixed parameters using per-site reversible
     * spectral decomposition.
     */
    static Scalar compute_expcm_log_likelihood(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0,
        bool weight_homology = false
    ) {
        params.validate();

        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        size_t num_nodes = tree.num_nodes();
        size_t num_sites = prefs.num_sites();
        std::vector<size_t> leaf_to_taxon = build_leaf_to_taxon_map(tree, aln);

        ExpCMQMatrix Q_matrix;
        Q_matrix.build(gcode, params);
        const Matrix61Codon& Q = Q_matrix.Q;
        const Scalar* pi0_ptr = Q_matrix.pi_0.data();

        std::vector<Scalar> site_lls(num_sites, 0.0);
        int n_threads = optimal_omp_threads(num_sites, 8);
        (void)n_threads;

        #ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
        #else
        const bool already_in_parallel = true;
        #endif

        if (already_in_parallel || n_threads <= 1) {
            thread_local ExpCMSiteEvalWorkspace tl_ws;
            tl_ws.init(num_nodes, tree.bridges.size(), N);
            for (size_t site = 0; site < num_sites; ++site) {
                Scalar w = effective_site_weight(aln, site, weight_homology);
                if (w <= 0.0) continue;
                build_expcm_site_eigen_from_Q(
                    topo, Q, prefs, site, params.beta, params.omega, params.phi, pi0_ptr, tl_ws.site_eigen,
                    1.0, params.delta_2h
                );
                const auto& pattern = aln.patterns[aln.site_to_pattern[site]];
                site_lls[site] = w * eval_expcm_pattern_from_eigen(
                    tree, pattern, leaf_to_taxon, tl_ws.site_eigen, N, branch_scale, tl_ws
                );
            }
            return neumaier_sum(site_lls);
        }

        #pragma omp parallel num_threads(n_threads)
        {
            thread_local ExpCMSiteEvalWorkspace ws;
            ws.init(num_nodes, tree.bridges.size(), N);

            #pragma omp for schedule(dynamic, 4)
            for (size_t site = 0; site < num_sites; ++site) {
                Scalar w = effective_site_weight(aln, site, weight_homology);
                if (w <= 0.0) continue;
                build_expcm_site_eigen_from_Q(
                    topo, Q, prefs, site, params.beta, params.omega, params.phi, pi0_ptr, ws.site_eigen,
                    1.0, params.delta_2h
                );
                const auto& pattern = aln.patterns[aln.site_to_pattern[site]];
                site_lls[site] = w * eval_expcm_pattern_from_eigen(
                    tree, pattern, leaf_to_taxon, ws.site_eigen, N, branch_scale, ws
                );
            }
        }

        return neumaier_sum(site_lls);
    }

    static Scalar compute_expcm_site_log_likelihood_with_Q(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const ExpCMCodeStructure& topo,
        const Matrix61Codon& Q,
        const Preferences& prefs,
        size_t site,
        const ExpCMParameters& params,
        Scalar branch_scale,
        const std::vector<size_t>& leaf_to_taxon,
        const Scalar* pi0_ptr = nullptr
    ) {
        (void)gcode;
        const int N = topo.N;
        thread_local ExpCMSiteEvalWorkspace ws;
        ws.init(tree.num_nodes(), tree.bridges.size(), N);
        build_expcm_site_eigen_from_Q(
            topo, Q, prefs, site, params.beta, params.omega, params.phi, pi0_ptr, ws.site_eigen,
            1.0, params.delta_2h
        );
        const auto& pattern = aln.patterns[aln.site_to_pattern[site]];
        return eval_expcm_pattern_from_eigen(
            tree, pattern, leaf_to_taxon, ws.site_eigen, N, branch_scale, ws
        );
    }

    /**
     * Compute log-likelihood for a single site using reversible spectral decomposition.
     */
    static Scalar compute_expcm_site_log_likelihood(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        size_t site,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0,
        const std::vector<size_t>* custom_leaf_to_taxon = nullptr
    ) {
        params.validate();
        if (site >= prefs.num_sites()) {
            throw std::out_of_range("Site index " + std::to_string(site) +
                                   " exceeds num_sites " + std::to_string(prefs.num_sites()));
        }

        std::vector<size_t> local_map;
        const std::vector<size_t>& leaf_to_taxon = custom_leaf_to_taxon
            ? *custom_leaf_to_taxon
            : (local_map = build_leaf_to_taxon_map(tree, aln));

        const auto& topo = ExpCMCodeStructure::get(gcode);
        ExpCMQMatrix Q_matrix;
        Q_matrix.build(gcode, params);
        return compute_expcm_site_log_likelihood_with_Q(
            tree, aln, gcode, topo, Q_matrix.Q, prefs, site, params, branch_scale, leaf_to_taxon,
            Q_matrix.pi_0.data()
        );
    }

    /**
     * Compute log-likelihood for all sites individually.
     */
    static std::vector<Scalar> compute_expcm_all_sites_log_likelihood(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0
    ) {
        params.validate();
        size_t num_sites = prefs.num_sites();
        std::vector<Scalar> site_likelihoods(num_sites);
        std::vector<size_t> leaf_to_taxon = build_leaf_to_taxon_map(tree, aln);

        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        ExpCMQMatrix Q_matrix;
        Q_matrix.build(gcode, params);
        const Matrix61Codon& Q = Q_matrix.Q;
        const Scalar* pi0_ptr = Q_matrix.pi_0.data();

        int n_threads = optimal_omp_threads(num_sites, 8);
        (void)n_threads;

        #ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
        #else
        const bool already_in_parallel = true;
        #endif

        if (already_in_parallel || n_threads <= 1) {
            thread_local ExpCMSiteEvalWorkspace tl_ws;
            tl_ws.init(tree.num_nodes(), tree.bridges.size(), N);
            for (size_t site = 0; site < num_sites; ++site) {
                build_expcm_site_eigen_from_Q(
                    topo, Q, prefs, site, params.beta, params.omega, params.phi, pi0_ptr, tl_ws.site_eigen,
                    1.0, params.delta_2h
                );
                const auto& pattern = aln.patterns[aln.site_to_pattern[site]];
                site_likelihoods[site] = eval_expcm_pattern_from_eigen(
                    tree, pattern, leaf_to_taxon, tl_ws.site_eigen, N, branch_scale, tl_ws
                );
            }
            return site_likelihoods;
        }

        #pragma omp parallel num_threads(n_threads)
        {
            thread_local ExpCMSiteEvalWorkspace ws;
            ws.init(tree.num_nodes(), tree.bridges.size(), N);

            #pragma omp for schedule(dynamic, 4)
            for (size_t site = 0; site < num_sites; ++site) {
                build_expcm_site_eigen_from_Q(
                    topo, Q, prefs, site, params.beta, params.omega, params.phi, pi0_ptr, ws.site_eigen,
                    1.0, params.delta_2h
                );
                const auto& pattern = aln.patterns[aln.site_to_pattern[site]];
                site_likelihoods[site] = eval_expcm_pattern_from_eigen(
                    tree, pattern, leaf_to_taxon, ws.site_eigen, N, branch_scale, ws
                );
            }
        }

        return site_likelihoods;
    }

    /**
     * Compute central finite-difference gradient of log-likelihood w.r.t. β.
     */
    static Scalar compute_expcm_beta_gradient_finite_diff(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0,
        Scalar epsilon = 1e-6
    ) {
        ExpCMParameters params_plus = params;
        params_plus.beta += epsilon;
        Scalar L_plus = compute_expcm_log_likelihood(tree, aln, gcode, prefs, params_plus, branch_scale);

        ExpCMParameters params_minus = params;
        params_minus.beta -= epsilon;
        Scalar L_minus = compute_expcm_log_likelihood(tree, aln, gcode, prefs, params_minus, branch_scale);

        return (L_plus - L_minus) / (2.0 * epsilon);
    }

    /**
     * Compute dF/dβ matrix (derivative of fixation bias w.r.t. β) for a single site.
     */
    static Matrix61Codon compute_dF_dbeta(
        const GeneticCode& gcode,
        const Preferences& prefs,
        size_t site,
        Scalar beta,
        Scalar omega
    ) {
        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        Matrix61Codon dF_dbeta = Matrix61Codon::Zero(N, N);

        Scalar b_rel[20], dh_eff[20];
        compute_clamped_site_potentials(prefs, site, beta, b_rel, dh_eff);

        Scalar dF_aa[20][20];
        for (int ax = 0; ax < 20; ++ax) {
            dF_aa[ax][ax] = 0.0;
            for (int ay = 0; ay < 20; ++ay) {
                if (ax == ay) continue;
                const Scalar x = b_rel[ay] - b_rel[ax];
                dF_aa[ax][ay] = omega * (dh_eff[ay] - dh_eff[ax]) * kimura_dphi_dx(x);
            }
        }

        for (int x = 0; x < N; ++x) {
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            for (int y = 0; y < N; ++y) {
                if (x == y) continue;
                int8_t ay = topo.codon_aa_idx[static_cast<size_t>(y)];
                if (ax >= 0 && ay >= 0) {
                    dF_dbeta(x, y) = (ax == ay) ? 0.0 : dF_aa[ax][ay];
                } else {
                    char aa_x = topo.sense_codon_aa[static_cast<size_t>(x)];
                    char aa_y = topo.sense_codon_aa[static_cast<size_t>(y)];
                    if (aa_x != aa_y) {
                        const Scalar dh = prefs.log_potential(site, aa_y) - prefs.log_potential(site, aa_x);
                        dF_dbeta(x, y) = omega * dh * kimura_dphi_dx(beta * dh);
                    }
                }
            }
        }

        dF_dbeta.diagonal().setZero();
        return dF_dbeta;
    }

    /**
     * Compute dF/dω matrix (derivative of fixation bias w.r.t. ω) for a single site.
     */
    static Matrix61Codon compute_dF_domega(
        const GeneticCode& gcode,
        const Preferences& prefs,
        size_t site,
        Scalar beta
    ) {
        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        Matrix61Codon dF_domega = Matrix61Codon::Zero(N, N);

        Scalar b_rel[20], dh_eff[20];
        compute_clamped_site_potentials(prefs, site, beta, b_rel, dh_eff);
        const bool beta_zero = (std::abs(beta) < Scalar(1e-15));

        Scalar dF_aa[20][20];
        for (int ax = 0; ax < 20; ++ax) {
            dF_aa[ax][ax] = 0.0;
            for (int ay = 0; ay < 20; ++ay) {
                if (ax == ay) continue;
                dF_aa[ax][ay] = beta_zero ? Scalar(1.0) : std::exp(kimura_log_phi(b_rel[ay] - b_rel[ax]));
            }
        }

        for (int x = 0; x < N; ++x) {
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            for (int y = 0; y < N; ++y) {
                if (x == y) continue;
                int8_t ay = topo.codon_aa_idx[static_cast<size_t>(y)];
                if (ax >= 0 && ay >= 0) {
                    dF_domega(x, y) = (ax == ay) ? 0.0 : dF_aa[ax][ay];
                } else {
                    char aa_x = topo.sense_codon_aa[static_cast<size_t>(x)];
                    char aa_y = topo.sense_codon_aa[static_cast<size_t>(y)];
                    if (aa_x != aa_y) {
                        const Scalar x_diff = beta * (prefs.log_potential(site, aa_y) - prefs.log_potential(site, aa_x));
                        dF_domega(x, y) = beta_zero ? Scalar(1.0) : std::exp(kimura_log_phi(x_diff));
                    }
                }
            }
        }

        dF_domega.diagonal().setZero();
        return dF_domega;
    }

    /**
     * Check if nucleotide substitution is a transition (A↔G or C↔T).
     */
    static bool is_transition(int8_t nuc_from, int8_t nuc_to) {
        return ExpCMCodeStructure::is_transition(nuc_from, nuc_to);
    }

    /**
     * Compute dQ/dκ matrix (derivative of mutation rates w.r.t. κ).
     */
    static Matrix61Codon compute_dQ_dkappa(
        const GeneticCode& gcode,
        const ExpCMParameters& params
    ) {
        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        Matrix61Codon dQ_dkappa = Matrix61Codon::Zero(N, N);
        const Scalar inv_ns = 1.0 / std::max<Scalar>(params.neutral_scale, Scalar(1e-12));

        for (const auto& e : topo.edges) {
            if (e.is_ts) {
                dQ_dkappa(e.x, e.y) = params.phi(e.nuc_to) * inv_ns;
            }
        }

        for (int x = 0; x < N; ++x) {
            dQ_dkappa(x, x) = -dQ_dkappa.row(x).sum();
        }

        return dQ_dkappa;
    }

    struct ExpCMGradients {
        Scalar log_likelihood = 0.0;
        Scalar grad_beta = 0.0;
        Scalar grad_omega = 0.0;
        Scalar grad_kappa = 0.0;
        Scalar grad_theta_AC = 0.0;
        Scalar grad_theta_AT = 0.0;
        Scalar grad_theta_CG = 0.0;
        Scalar grad_theta_CT = 0.0;
        Scalar grad_theta_GT = 0.0;
        std::vector<Scalar> grad_branch_lengths;
        std::vector<std::array<Scalar, 3>> grad_bridge_lengths;
    };

    static inline int gtr_theta_index(int8_t a, int8_t b) noexcept {
        if (a > b) std::swap(a, b);
        if (a == 0 && b == 1) return 0; // AC
        if (a == 0 && b == 3) return 1; // AT
        if (a == 1 && b == 2) return 2; // CG
        if (a == 1 && b == 3) return 3; // CT
        if (a == 2 && b == 3) return 4; // GT
        return -1;                      // AG = 1.0 reference or diagonal
    }

    static inline void apply_sparse_Qr_to_vec(
        const ExpCMCodeStructure& topo,
        const std::vector<Scalar>& q_edges_1nt,
        const std::vector<Scalar>* q_edges_2nt,
        const Vector& vec_in,
        Vector& vec_out
    ) {
        vec_out.setZero(topo.N);
        for (size_t idx = 0; idx < topo.edges.size(); ++idx) {
            const Scalar q = q_edges_1nt[idx];
            if (q == 0.0) continue;
            const auto& e = topo.edges[idx];
            vec_out(e.x) += q * (vec_in(e.y) - vec_in(e.x));
        }
        if (q_edges_2nt != nullptr && !q_edges_2nt->empty()) {
            for (size_t idx = 0; idx < topo.edges_2nt.size(); ++idx) {
                const Scalar q = (*q_edges_2nt)[idx];
                if (q == 0.0) continue;
                const auto& e2 = topo.edges_2nt[idx];
                vec_out(e2.x) += q * (vec_in(e2.y) - vec_in(e2.x));
            }
        }
    }

    // Fast single-site Inside-Outside for reversible ExpCM trees without bridges:
    // skips transition_matrix_into on unambiguous leaves via O(N^2) spectral vector apply
    // and skips U[vid] = P^T * v_msg on leaves.
    static void compute_inside_outside_expcm_site(
        const Tree& tree,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const ExpCMSiteEigen& site_eigen,
        Scalar branch_scale,
        std::vector<Matrix>& P_branches,
        int N,
        InsideOutsideWorkspace& ws,
        Vector& spec_tmp
    ) {
        const double SCALER_THRESH = hyphy::core::kLikelihoodScalerThresh;
        const double SCALER_UP = hyphy::core::kLikelihoodScalerUp;
        const double SCALER_DOWN = hyphy::core::kLikelihoodScalerDown;
        const double LOG_SCALER = hyphy::core::kLikelihoodLogScaler;

        const size_t num_nodes = tree.num_nodes();
        ws.init(num_nodes, N);
        if (spec_tmp.size() != N) spec_tmp.resize(N);

        const bool use_leaf_fast_path = (site_eigen.max_sym_scale <= Scalar(1e5));

        for (int32_t nid : tree.post_order) {
            const auto& node = tree.nodes[static_cast<size_t>(nid)];
            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[static_cast<size_t>(nid)];
                init_leaf_likelihood(pattern, t_idx, N, ws.D[static_cast<size_t>(nid)]);
                ws.node_log_scale[static_cast<size_t>(nid)] = 0.0;
                ws.boost_counts[static_cast<size_t>(nid)] = 0;
            } else {
                for (int32_t cid : node.children) {
                    const size_t c_uid = static_cast<size_t>(cid);
                    const Scalar tb = tree.nodes[c_uid].branch_length * branch_scale;
                    if (tree.nodes[c_uid].is_leaf) {
                        const size_t t_idx = leaf_to_taxon[c_uid];
                        const int8_t st = (t_idx != static_cast<size_t>(-1) && t_idx < pattern.states.size())
                            ? pattern.states[t_idx] : int8_t(-1);
                        if (use_leaf_fast_path && st >= 0 && st < N) {
                            site_eigen.apply_transition_to_vec(tb, ws.D[c_uid], st, spec_tmp, ws.P_D[c_uid], 0.0);
                        } else {
                            site_eigen.transition_matrix_into(tb, P_branches[c_uid]);
                            compute_leaf_P_D_single(P_branches[c_uid], pattern, t_idx, N, ws.P_D[c_uid]);
                        }
                    } else {
                        site_eigen.transition_matrix_into(tb, P_branches[c_uid]);
                        ws.P_D[c_uid].noalias() = P_branches[c_uid] * ws.D[c_uid];
                    }
                }

                int boost_cnt = 0;
                double child_scale_sum = 0.0;
                ws.D[static_cast<size_t>(nid)].setOnes(N);
                for (int32_t cid : node.children) {
                    ws.D[static_cast<size_t>(nid)].array() *= ws.P_D[static_cast<size_t>(cid)].array();
                    child_scale_sum += ws.node_log_scale[static_cast<size_t>(cid)];
                    double cur_max = ws.D[static_cast<size_t>(nid)].maxCoeff();
                    while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                        ws.D[static_cast<size_t>(nid)] *= SCALER_UP;
                        cur_max *= SCALER_UP;
                        boost_cnt++;
                    }
                }

                double max_val = ws.D[static_cast<size_t>(nid)].maxCoeff();
                while (max_val < SCALER_THRESH && max_val > 0.0) {
                    ws.D[static_cast<size_t>(nid)] *= SCALER_UP;
                    max_val *= SCALER_UP;
                    boost_cnt++;
                }
                ws.boost_counts[static_cast<size_t>(nid)] = boost_cnt;
                ws.node_log_scale[static_cast<size_t>(nid)] = child_scale_sum - boost_cnt * LOG_SCALER;
            }
        }

        ws.likelihood = ws.D[static_cast<size_t>(tree.root_id)].dot(site_eigen.pi);
        if (ws.likelihood > 0.0) {
            ws.log_likelihood = std::log(ws.likelihood) + ws.node_log_scale[static_cast<size_t>(tree.root_id)];
        } else {
            ws.log_likelihood = -1e20;
        }

        ws.U[static_cast<size_t>(tree.root_id)] = site_eigen.pi;

        for (auto it = tree.post_order.rbegin(); it != tree.post_order.rend(); ++it) {
            int32_t uid = *it;
            const auto& node = tree.nodes[static_cast<size_t>(uid)];
            if (node.is_leaf) continue;

            size_t num_children = node.children.size();
            if (num_children == 0) continue;

            if (ws.pref.size() < num_children || (num_children > 0 && ws.pref[0].size() != N)) {
                ws.pref.assign(num_children, Vector::Ones(N));
                ws.suff.assign(num_children, Vector::Ones(N));
                ws.pref_boost.assign(num_children, 0);
                ws.suff_boost.assign(num_children, 0);
            }

            ws.pref[0].setOnes(N);
            ws.pref_boost[0] = 0;
            for (size_t i = 1; i < num_children; ++i) {
                int32_t prev_cid = node.children[i - 1];
                ws.pref[i] = ws.pref[i - 1].cwiseProduct(ws.P_D[static_cast<size_t>(prev_cid)]);
                int b_cnt = ws.pref_boost[i - 1];
                double cur_max = ws.pref[i].maxCoeff();
                while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                    ws.pref[i] *= SCALER_UP;
                    cur_max *= SCALER_UP;
                    b_cnt++;
                }
                ws.pref_boost[i] = b_cnt;
            }

            ws.suff[num_children - 1].setOnes(N);
            ws.suff_boost[num_children - 1] = 0;
            for (size_t i = num_children - 1; i > 0; --i) {
                int32_t next_cid = node.children[i];
                ws.suff[i - 1] = ws.suff[i].cwiseProduct(ws.P_D[static_cast<size_t>(next_cid)]);
                int b_cnt = ws.suff_boost[i];
                double cur_max = ws.suff[i - 1].maxCoeff();
                while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                    ws.suff[i - 1] *= SCALER_UP;
                    cur_max *= SCALER_UP;
                    b_cnt++;
                }
                ws.suff_boost[i - 1] = b_cnt;
            }

            int total_boost = ws.boost_counts[static_cast<size_t>(uid)];
            for (size_t i = 0; i < num_children; ++i) {
                int32_t vid = node.children[i];
                const size_t v_uid = static_cast<size_t>(vid);
                ws.v_msg = ws.U[static_cast<size_t>(uid)].cwiseProduct(ws.pref[i]).cwiseProduct(ws.suff[i]);
                int net_boost = total_boost - ws.pref_boost[i] - ws.suff_boost[i];
                while (net_boost > 0) {
                    ws.v_msg *= SCALER_UP;
                    net_boost--;
                }
                while (net_boost < 0) {
                    ws.v_msg *= SCALER_DOWN;
                    net_boost++;
                }
                ws.V[v_uid] = ws.v_msg;
                if (!tree.nodes[v_uid].is_leaf && !tree.nodes[v_uid].children.empty()) {
                    ws.U[v_uid].noalias() = P_branches[v_uid].transpose() * ws.v_msg;
                }
            }
        }
    }

    /**
     * Evaluate log-likelihood and O(9N) sparse branch-length gradients from precomputed
     * site eigensystems (zero N x N eigendecompositions performed during branch polish).
     */
    static Scalar compute_expcm_value_and_branch_gradients(
        const Tree& tree,
        const Alignment& aln,
        const ExpCMCodeStructure& topo,
        const Matrix61Codon& Q0,
        const Preferences& prefs,
        const ExpCMParameters& params,
        const std::vector<ExpCMSiteEigen>& site_eigens,
        const std::vector<size_t>& leaf_to_taxon,
        Scalar branch_scale,
        bool weight_homology,
        std::vector<Scalar>& out_branch_grads,
        std::vector<std::array<Scalar, 3>>* out_bridge_grads = nullptr
    ) {
        const size_t num_sites = site_eigens.size();
        const size_t num_nodes = tree.num_nodes();
        const size_t num_bridges = tree.bridges.size();
        const int N = topo.N;

        out_branch_grads.assign(num_nodes, 0.0);
        if (out_bridge_grads) {
            out_bridge_grads->assign(num_bridges, std::array<Scalar, 3>{0.0, 0.0, 0.0});
        }
        if (num_sites == 0) return 0.0;

        const bool beta_zero = (std::abs(params.beta) < Scalar(1e-15));
        const size_t n_e1 = topo.edges.size();
        const size_t n_e2 = (params.delta_2h > 0.0) ? topo.edges_2nt.size() : 0;

        auto accumulate_site_branch_grads = [&](
            size_t site,
            InsideOutsideWorkspace& ws,
            std::vector<Matrix>& P_branches,
            std::vector<std::array<Matrix, 3>>& P_bridges,
            std::vector<Scalar>& q_e1,
            std::vector<Scalar>& q_e2,
            Vector& pi_dyn,
            Vector& D_br,
            Vector& V_br,
            Vector& PD_br,
            Vector& q_pd,
            std::vector<Scalar>& br_acc,
            std::vector<std::array<Scalar, 3>>& wb_acc,
            Scalar& site_ll_out
        ) {
            site_ll_out = 0.0;
            Scalar sw = effective_site_weight(aln, site, weight_homology);
            if (sw <= 0.0) return;

            const auto& site_eigen = site_eigens[site];
            const auto& pattern = aln.patterns[aln.site_to_pattern[site]];

            Scalar b_rel[20], dh_eff[20];
            compute_clamped_site_potentials(prefs, site, params.beta, b_rel, dh_eff);
            Scalar F_aa[20][20];
            for (int ax = 0; ax < 20; ++ax) {
                F_aa[ax][ax] = 1.0;
                for (int ay = 0; ay < 20; ++ay) {
                    if (ax == ay) continue;
                    F_aa[ax][ay] = beta_zero ? params.omega : (params.omega * std::exp(kimura_log_phi(b_rel[ay] - b_rel[ax])));
                }
            }
            for (size_t idx = 0; idx < n_e1; ++idx) {
                const auto& e = topo.edges[idx];
                Scalar f_xy = e.is_syn ? Scalar(1.0)
                                       : ((e.aa_x >= 0 && e.aa_y >= 0) ? F_aa[e.aa_x][e.aa_y] : params.omega);
                q_e1[idx] = f_xy * Q0(e.x, e.y);
            }
            if (n_e2 > 0) {
                for (size_t idx = 0; idx < n_e2; ++idx) {
                    const auto& e2 = topo.edges_2nt[idx];
                    Scalar f_xy = e2.is_syn ? Scalar(1.0)
                                            : ((e2.aa_x >= 0 && e2.aa_y >= 0) ? F_aa[e2.aa_x][e2.aa_y] : params.omega);
                    q_e2[idx] = f_xy * Q0(e2.x, e2.y);
                }
            }

            if (num_bridges == 0 && site_eigen.is_reversible) {
                compute_inside_outside_expcm_site(
                    tree, pattern, leaf_to_taxon, site_eigen, branch_scale, P_branches, N, ws, PD_br
                );
            } else {
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                        site_eigen.transition_matrix_into(node.branch_length * branch_scale, P_branches[node.id]);
                    } else {
                        P_branches[node.id].setIdentity(N, N);
                    }
                }
                for (size_t b = 0; b < num_bridges; ++b) {
                    for (int r = 0; r < 3; ++r) {
                        if (tree.bridges[b].weights[r] > 0.0 || r == 0) {
                            site_eigen.transition_matrix_into(tree.bridges[b].branch_lengths[r] * branch_scale, P_bridges[b][r]);
                        } else {
                            P_bridges[b][r].setIdentity(N, N);
                        }
                    }
                }

                pi_dyn = site_eigen.pi;
                compute_inside_outside_in_place(
                    tree, pattern, leaf_to_taxon, P_branches, pi_dyn, N, ws,
                    num_bridges == 0 ? nullptr : &P_bridges
                );
            }
            site_ll_out = sw * ws.log_likelihood;
            if (ws.likelihood <= 0.0) return;

            const Scalar coeff = sw * branch_scale / ws.likelihood;
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                    int32_t bid = node.id;
                    apply_sparse_Qr_to_vec(topo, q_e1, n_e2 > 0 ? &q_e2 : nullptr, ws.P_D[bid], q_pd);
                    br_acc[bid] += coeff * ws.V[bid].head(N).dot(q_pd);
                }
            }
            if (out_bridge_grads && num_bridges > 0) {
                for (size_t b = 0; b < num_bridges; ++b) {
                    const auto& wb = tree.bridges[b];
                    int32_t uid = wb.hub_node_id;
                    const Vector& M_A = ws.P_D[wb.children[0]];
                    const Vector& M_B = ws.P_D[wb.children[1]];
                    const Vector& M_C = ws.P_D[wb.children[2]];
                    const Vector& U_uid = ws.U[uid];
                    int total_boost = ws.boost_counts[uid];

                    for (int r = 0; r < 3; ++r) {
                        if (wb.weights[r] <= 0.0) continue;
                        if (r == 0) {
                            D_br.noalias() = M_A.cwiseProduct(M_B);
                            V_br.noalias() = wb.weights[0] * U_uid.cwiseProduct(M_C);
                        } else if (r == 1) {
                            D_br.noalias() = M_A.cwiseProduct(M_C);
                            V_br.noalias() = wb.weights[1] * U_uid.cwiseProduct(M_B);
                        } else {
                            D_br.noalias() = M_B.cwiseProduct(M_C);
                            V_br.noalias() = wb.weights[2] * U_uid.cwiseProduct(M_A);
                        }
                        int net_boost = total_boost;
                        while (net_boost > 0) { V_br *= hyphy::core::kLikelihoodScalerUp; --net_boost; }
                        while (net_boost < 0) { V_br *= hyphy::core::kLikelihoodScalerDown; ++net_boost; }
                        PD_br.noalias() = P_bridges[b][r] * D_br;
                        apply_sparse_Qr_to_vec(topo, q_e1, n_e2 > 0 ? &q_e2 : nullptr, PD_br, q_pd);
                        wb_acc[b][r] += coeff * V_br.head(N).dot(q_pd);
                    }
                }
            }
        };

        std::vector<Scalar> site_lls(num_sites, 0.0);
        int n_threads = optimal_omp_threads(num_sites, 8);
        #ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
        #else
        const bool already_in_parallel = true;
        #endif

        if (already_in_parallel || n_threads <= 1) {
            InsideOutsideWorkspace ws;
            ws.init(num_nodes, N);
            std::vector<Matrix> P_branches(num_nodes, Matrix::Zero(N, N));
            std::vector<std::array<Matrix, 3>> P_bridges(num_bridges);
            std::vector<Scalar> q_e1(n_e1, 0.0), q_e2(n_e2, 0.0);
            Vector pi_dyn(N), D_br(N), V_br(N), PD_br(N), q_pd(N);
            std::vector<std::array<Scalar, 3>> wb_acc(num_bridges, std::array<Scalar, 3>{0.0, 0.0, 0.0});
            for (size_t site = 0; site < num_sites; ++site) {
                accumulate_site_branch_grads(
                    site, ws, P_branches, P_bridges, q_e1, q_e2, pi_dyn, D_br, V_br, PD_br, q_pd,
                    out_branch_grads, wb_acc, site_lls[site]
                );
            }
            if (out_bridge_grads) *out_bridge_grads = std::move(wb_acc);
            return neumaier_sum(site_lls);
        }

        std::vector<std::vector<Scalar>> thr_br(static_cast<size_t>(n_threads), std::vector<Scalar>(num_nodes, 0.0));
        std::vector<std::vector<std::array<Scalar, 3>>> thr_wb(
            static_cast<size_t>(n_threads), std::vector<std::array<Scalar, 3>>(num_bridges, std::array<Scalar, 3>{0.0, 0.0, 0.0})
        );
        #pragma omp parallel num_threads(n_threads)
        {
            #ifdef _OPENMP
            int tid = omp_get_thread_num();
            #else
            int tid = 0;
            #endif
            InsideOutsideWorkspace ws;
            ws.init(num_nodes, N);
            std::vector<Matrix> P_branches(num_nodes, Matrix::Zero(N, N));
            std::vector<std::array<Matrix, 3>> P_bridges(num_bridges);
            std::vector<Scalar> q_e1(n_e1, 0.0), q_e2(n_e2, 0.0);
            Vector pi_dyn(N), D_br(N), V_br(N), PD_br(N), q_pd(N);
            #pragma omp for schedule(dynamic, 4)
            for (size_t site = 0; site < num_sites; ++site) {
                accumulate_site_branch_grads(
                    site, ws, P_branches, P_bridges, q_e1, q_e2, pi_dyn, D_br, V_br, PD_br, q_pd,
                    thr_br[static_cast<size_t>(tid)], thr_wb[static_cast<size_t>(tid)], site_lls[site]
                );
            }
        }
        for (int t = 0; t < n_threads; ++t) {
            for (size_t b = 0; b < num_nodes; ++b) {
                out_branch_grads[b] += thr_br[static_cast<size_t>(t)][b];
            }
            if (out_bridge_grads) {
                for (size_t b = 0; b < num_bridges; ++b) {
                    for (int r = 0; r < 3; ++r) {
                        (*out_bridge_grads)[b][r] += thr_wb[static_cast<size_t>(t)][b][r];
                    }
                }
            }
        }
        return neumaier_sum(site_lls);
    }

    /**
     * Jointly evaluate ExpCM / ESM log-likelihood and exact analytical gradients
     * (∂lnL/∂β, ∂lnL/∂ω, ∂lnL/∂κ or GTR θ, and optional O(9N) ∂lnL/∂t_b)
     * in a single pass over sites using log-space Kimura mechanics,
     * 2-pass Inside-Outside, and spectral Fréchet derivatives.
     */
    static ExpCMGradients compute_expcm_joint_frechet_gradients(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0,
        bool weight_homology = false,
        bool compute_branch_grads = false
    ) {
        params.validate();

        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        const size_t num_nodes = tree.num_nodes();
        const size_t num_bridges = tree.bridges.size();
        const size_t num_sites = prefs.num_sites();
        std::vector<size_t> leaf_to_taxon = build_leaf_to_taxon_map(tree, aln);

        ExpCMQMatrix Q_matrix;
        Q_matrix.build(gcode, params);
        const Matrix61Codon& Q = Q_matrix.Q;
        const Vector61Codon& pi0 = Q_matrix.pi_0;
        const Scalar inv_ns = 1.0 / std::max<Scalar>(params.neutral_scale, Scalar(1e-12));
        const bool beta_zero = (std::abs(params.beta) < Scalar(1e-15));
        const size_t n_e1 = topo.edges.size();
        const size_t n_e2 = (params.delta_2h > 0.0) ? topo.edges_2nt.size() : 0;

        Scalar q0_asym = 0.0, q0_max = 1e-12;
        for (const auto& e : topo.edges) {
            Scalar f1 = pi0(e.x) * Q(e.x, e.y);
            Scalar f2 = pi0(e.y) * Q(e.y, e.x);
            q0_asym = std::max(q0_asym, std::abs(f1 - f2));
            q0_max = std::max(q0_max, std::max(f1, f2));
        }
        const bool q0_reversible = (q0_asym <= Scalar(1e-7) * q0_max);

        Scalar r_nuc[4][4] = {{0}};
        if (params.use_gtr_f3x4) {
            r_nuc[0][1] = r_nuc[1][0] = params.gtr.theta_AC;
            r_nuc[0][2] = r_nuc[2][0] = 1.0;
            r_nuc[0][3] = r_nuc[3][0] = params.gtr.theta_AT;
            r_nuc[1][2] = r_nuc[2][1] = params.gtr.theta_CG;
            r_nuc[1][3] = r_nuc[3][1] = params.gtr.theta_CT;
            r_nuc[2][3] = r_nuc[3][2] = params.gtr.theta_GT;
        }

        std::vector<Scalar> site_ll(num_sites, 0.0);
        std::vector<Scalar> site_g_beta(num_sites, 0.0);
        std::vector<Scalar> site_g_omega(num_sites, 0.0);
        std::vector<Scalar> site_g_kappa(num_sites, 0.0);
        std::vector<std::array<Scalar, 5>> site_g_gtr(num_sites, std::array<Scalar, 5>{0, 0, 0, 0, 0});

        int n_threads = optimal_omp_threads(num_sites, 8);
        #ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
        #else
        const bool already_in_parallel = true;
        #endif

        auto eval_site_grad = [&](
            size_t site,
            InsideOutsideWorkspace& ws,
            std::vector<Matrix>& P_branches,
            std::vector<std::array<Matrix, 3>>& P_bridges,
            Matrix61Codon& H_r,
            Matrix61Codon& W_r,
            Matrix61Codon& A_tilde,
            Matrix& E,
            Vector61Codon& u_v,
            Vector61Codon& v_d,
            Vector61Codon& dh_vec,
            Vector& pi_dyn,
            Vector& D_br,
            Vector& V_br,
            Vector& PD_br,
            Vector& q_pd,
            std::vector<Scalar>& q_e1,
            std::vector<Scalar>& q_e2,
            ExpCMSiteEigen& site_eigen,
            std::vector<Scalar>* br_acc,
            std::vector<std::array<Scalar, 3>>* wb_acc
        ) {
            const Scalar sw = effective_site_weight(aln, site, weight_homology);
            if (sw <= 0.0) return;

            const size_t pattern_idx = aln.site_to_pattern[site];
            const auto& pattern = aln.patterns[pattern_idx];

            Scalar b_rel[20], dh_eff[20];
            compute_clamped_site_potentials(prefs, site, params.beta, b_rel, dh_eff);

            Scalar F_aa[20][20], Psi_aa[20][20], dF_dbeta_aa[20][20], dF_domega_aa[20][20];
            for (int ax = 0; ax < 20; ++ax) {
                F_aa[ax][ax] = 1.0;
                Psi_aa[ax][ax] = 1.0;
                dF_dbeta_aa[ax][ax] = 0.0;
                dF_domega_aa[ax][ax] = 0.0;
                for (int ay = 0; ay < 20; ++ay) {
                    if (ax == ay) continue;
                    const Scalar x = b_rel[ay] - b_rel[ax];
                    if (beta_zero) {
                        F_aa[ax][ay] = params.omega;
                        Psi_aa[ax][ay] = params.omega;
                        dF_domega_aa[ax][ay] = 1.0;
                    } else {
                        const Scalar phi_x = std::exp(kimura_log_phi(x));
                        F_aa[ax][ay] = params.omega * phi_x;
                        Psi_aa[ax][ay] = params.omega * std::exp(kimura_log_psi(x));
                        dF_domega_aa[ax][ay] = phi_x;
                    }
                    dF_dbeta_aa[ax][ay] = params.omega * (dh_eff[ay] - dh_eff[ax]) * kimura_dphi_dx(x);
                }
            }

            Vector61Codon pi_site = Vector61Codon::Zero(N);
            Scalar max_log_pi = -std::numeric_limits<Scalar>::infinity();
            Scalar log_u_arr[64];
            for (int x = 0; x < N; ++x) {
                int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
                Scalar bx = (ax >= 0) ? b_rel[ax] : Scalar(0.0);
                dh_vec(x) = (ax >= 0) ? dh_eff[ax] : Scalar(0.0);
                Scalar lu = std::log(std::max<Scalar>(pi0(x), Scalar(1e-300))) + bx;
                log_u_arr[x] = lu;
                if (lu > max_log_pi) max_log_pi = lu;
            }
            Scalar Z = 0.0;
            for (int x = 0; x < N; ++x) {
                Scalar v = std::exp(log_u_arr[x] - max_log_pi);
                pi_site(x) = v;
                Z += v;
            }
            if (Z > 0.0) pi_site /= Z;

            Vector61Codon sqrt_pi(N), inv_sqrt_pi(N);
            for (int i = 0; i < N; ++i) {
                Scalar p = std::max(pi_site(i), Scalar(1e-160));
                sqrt_pi(i) = std::sqrt(p);
                inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
            }

            Matrix61Codon::Base S_mat = Matrix61Codon::Base::Zero(N, N);
            Vector61Codon diag = Vector61Codon::Zero(N);
            for (size_t idx = 0; idx < n_e1; ++idx) {
                const auto& e = topo.edges[idx];
                Scalar f_xy = Scalar(1.0);
                Scalar psi_xy = Scalar(1.0);
                if (!e.is_syn && e.aa_x >= 0 && e.aa_y >= 0) {
                    f_xy = F_aa[e.aa_x][e.aa_y];
                    psi_xy = Psi_aa[e.aa_x][e.aa_y];
                }
                const Scalar q_xy = Q(e.x, e.y);
                const Scalar p_xy = f_xy * q_xy;
                if (compute_branch_grads) q_e1[idx] = p_xy;
                if (q0_reversible) {
                    S_mat(e.x, e.y) = psi_xy * std::sqrt(std::max<Scalar>(0.0, q_xy * Q(e.y, e.x)));
                } else {
                    S_mat(e.x, e.y) = sqrt_pi(e.x) * p_xy * inv_sqrt_pi(e.y);
                }
                diag(e.x) -= p_xy;
            }
            if (n_e2 > 0) {
                for (size_t idx = 0; idx < n_e2; ++idx) {
                    const auto& e2 = topo.edges_2nt[idx];
                    Scalar f_xy = Scalar(1.0);
                    Scalar psi_xy = Scalar(1.0);
                    if (!e2.is_syn && e2.aa_x >= 0 && e2.aa_y >= 0) {
                        f_xy = F_aa[e2.aa_x][e2.aa_y];
                        psi_xy = Psi_aa[e2.aa_x][e2.aa_y];
                    }
                    const Scalar q_xy = Q(e2.x, e2.y);
                    const Scalar p_xy = f_xy * q_xy;
                    if (compute_branch_grads) q_e2[idx] = p_xy;
                    if (q0_reversible) {
                        S_mat(e2.x, e2.y) = psi_xy * std::sqrt(std::max<Scalar>(0.0, q_xy * Q(e2.y, e2.x)));
                    } else {
                        S_mat(e2.x, e2.y) = sqrt_pi(e2.x) * p_xy * inv_sqrt_pi(e2.y);
                    }
                    diag(e2.x) -= p_xy;
                }
            }
            S_mat.diagonal() = diag;
            S_mat = 0.5 * (S_mat + S_mat.transpose());
            site_eigen.decompose_symmetric(S_mat, pi_site, sqrt_pi, inv_sqrt_pi);

            if (num_bridges == 0 && site_eigen.is_reversible) {
                compute_inside_outside_expcm_site(
                    tree, pattern, leaf_to_taxon, site_eigen, branch_scale, P_branches, N, ws, PD_br
                );
            } else {
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                        site_eigen.transition_matrix_into(node.branch_length * branch_scale, P_branches[node.id]);
                    } else {
                        P_branches[node.id].setIdentity(N, N);
                    }
                }
                for (size_t b = 0; b < num_bridges; ++b) {
                    for (int r = 0; r < 3; ++r) {
                        if (tree.bridges[b].weights[r] > 0.0 || r == 0) {
                            site_eigen.transition_matrix_into(tree.bridges[b].branch_lengths[r] * branch_scale, P_bridges[b][r]);
                        } else {
                            P_bridges[b][r].setIdentity(N, N);
                        }
                    }
                }

                pi_dyn = pi_site;
                compute_inside_outside_in_place(
                    tree, pattern, leaf_to_taxon, P_branches, pi_dyn, N, ws,
                    num_bridges == 0 ? nullptr : &P_bridges
                );
            }

            Scalar L_r = ws.likelihood;
            site_ll[site] = sw * ws.log_likelihood;
            if (L_r <= 0.0) return;

            const Scalar inv_L = 1.0 / L_r;
            const Scalar w_inv_L = sw * inv_L;

            // Optional O(9N) branch-length and Wheatstone-bridge derivatives
            if (compute_branch_grads && br_acc) {
                const Scalar br_coeff = w_inv_L * branch_scale;
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                        int32_t bid = node.id;
                        apply_sparse_Qr_to_vec(topo, q_e1, n_e2 > 0 ? &q_e2 : nullptr, ws.P_D[bid], q_pd);
                        (*br_acc)[bid] += br_coeff * ws.V[bid].head(N).dot(q_pd);
                    }
                }
                if (wb_acc && num_bridges > 0) {
                    for (size_t b = 0; b < num_bridges; ++b) {
                        const auto& wb = tree.bridges[b];
                        int32_t uid = wb.hub_node_id;
                        const Vector& M_A = ws.P_D[wb.children[0]];
                        const Vector& M_B = ws.P_D[wb.children[1]];
                        const Vector& M_C = ws.P_D[wb.children[2]];
                        const Vector& U_uid = ws.U[uid];
                        int total_boost = ws.boost_counts[uid];

                        for (int r = 0; r < 3; ++r) {
                            if (wb.weights[r] <= 0.0) continue;
                            if (r == 0) {
                                D_br.noalias() = M_A.cwiseProduct(M_B);
                                V_br.noalias() = wb.weights[0] * U_uid.cwiseProduct(M_C);
                            } else if (r == 1) {
                                D_br.noalias() = M_A.cwiseProduct(M_C);
                                V_br.noalias() = wb.weights[1] * U_uid.cwiseProduct(M_B);
                            } else {
                                D_br.noalias() = M_B.cwiseProduct(M_C);
                                V_br.noalias() = wb.weights[2] * U_uid.cwiseProduct(M_A);
                            }
                            int net_boost = total_boost;
                            while (net_boost > 0) { V_br *= hyphy::core::kLikelihoodScalerUp; --net_boost; }
                            while (net_boost < 0) { V_br *= hyphy::core::kLikelihoodScalerDown; ++net_boost; }
                            PD_br.noalias() = P_bridges[b][r] * D_br;
                            apply_sparse_Qr_to_vec(topo, q_e1, n_e2 > 0 ? &q_e2 : nullptr, PD_br, q_pd);
                            (*wb_acc)[b][r] += br_coeff * V_br.head(N).dot(q_pd);
                        }
                    }
                }
            }

            // Accumulate spectral Fréchet sensitivity matrix H_r across all branches and bridges
            H_r.setZero(N, N);
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                    int32_t bid = node.id;
                    Scalar tb = node.branch_length * branch_scale;

                    u_v.noalias() = site_eigen.U_pi.transpose() * ws.V[bid];
                    const size_t b_uid = static_cast<size_t>(bid);
                    if (tree.nodes[b_uid].is_leaf) {
                        const size_t t_idx = leaf_to_taxon[b_uid];
                        const int8_t st = (t_idx != static_cast<size_t>(-1) && t_idx < pattern.states.size())
                            ? pattern.states[t_idx] : int8_t(-1);
                        if (st >= 0 && st < N) {
                            v_d = site_eigen.V_pi.col(st);
                        } else {
                            v_d.noalias() = site_eigen.V_pi * ws.D[bid];
                        }
                    } else {
                        v_d.noalias() = site_eigen.V_pi * ws.D[bid];
                    }
                    A_tilde.noalias() = inv_L * (u_v * v_d.transpose());

                    compute_symmetric_loewner(site_eigen.eigenvalues, tb, E);
                    H_r.noalias() += A_tilde.cwiseProduct(E);
                }
            }
            for (size_t b = 0; b < num_bridges; ++b) {
                const auto& wb = tree.bridges[b];
                int32_t uid = wb.hub_node_id;
                const Vector& M_A = ws.P_D[wb.children[0]];
                const Vector& M_B = ws.P_D[wb.children[1]];
                const Vector& M_C = ws.P_D[wb.children[2]];
                const Vector& U_uid = ws.U[uid];
                int total_boost = ws.boost_counts[uid];

                for (int r = 0; r < 3; ++r) {
                    if (wb.weights[r] <= 0.0) continue;
                    Scalar tb = wb.branch_lengths[r] * branch_scale;

                    if (r == 0) {
                        D_br.noalias() = M_A.cwiseProduct(M_B);
                        V_br.noalias() = wb.weights[0] * U_uid.cwiseProduct(M_C);
                    } else if (r == 1) {
                        D_br.noalias() = M_A.cwiseProduct(M_C);
                        V_br.noalias() = wb.weights[1] * U_uid.cwiseProduct(M_B);
                    } else {
                        D_br.noalias() = M_B.cwiseProduct(M_C);
                        V_br.noalias() = wb.weights[2] * U_uid.cwiseProduct(M_A);
                    }
                    int net_boost = total_boost;
                    while (net_boost > 0) { V_br *= hyphy::core::kLikelihoodScalerUp; --net_boost; }
                    while (net_boost < 0) { V_br *= hyphy::core::kLikelihoodScalerDown; ++net_boost; }

                    u_v.noalias() = site_eigen.U_pi.transpose() * V_br;
                    v_d.noalias() = site_eigen.V_pi * D_br;
                    A_tilde.noalias() = inv_L * (u_v * v_d.transpose());

                    compute_symmetric_loewner(site_eigen.eigenvalues, tb, E);
                    H_r.noalias() += A_tilde.cwiseProduct(E);
                }
            }

            // Back-project H_r to codon space: W_r = V_pi^T H_r U_pi^T
            W_r.noalias() = site_eigen.V_pi.transpose() * H_r * site_eigen.U_pi.transpose();

            // Root stationary derivative wrt beta
            Scalar mean_dh = pi_site.dot(dh_vec);
            Scalar root_term_beta = 0.0;
            for (int x = 0; x < N; ++x) {
                root_term_beta += pi_site(x) * (dh_vec(x) - mean_dh) * ws.D[tree.root_id](x);
            }
            root_term_beta *= inv_L;

            Scalar g_beta_br = 0.0, g_omega_br = 0.0, g_kappa_br = 0.0;
            std::array<Scalar, 5> g_gtr_br{0.0, 0.0, 0.0, 0.0, 0.0};

            for (const auto& e : topo.edges) {
                const Scalar dw = W_r(e.x, e.y) - W_r(e.x, e.x);
                const Scalar q_xy = Q(e.x, e.y);
                Scalar f_xy = Scalar(1.0);
                if (!e.is_syn && e.aa_x >= 0 && e.aa_y >= 0) {
                    f_xy = F_aa[e.aa_x][e.aa_y];
                    g_beta_br += dF_dbeta_aa[e.aa_x][e.aa_y] * q_xy * dw;
                    g_omega_br += dF_domega_aa[e.aa_x][e.aa_y] * q_xy * dw;
                }
                if (params.use_gtr_f3x4) {
                    int g_idx = gtr_theta_index(e.nuc_from, e.nuc_to);
                    if (g_idx >= 0) {
                        g_gtr_br[static_cast<size_t>(g_idx)] +=
                            f_xy * params.pos_nuc_freqs(e.nuc_pos, e.nuc_to) * inv_ns * dw;
                    }
                } else if (e.is_ts) {
                    g_kappa_br += f_xy * params.phi(e.nuc_to) * inv_ns * dw;
                }
            }

            if (n_e2 > 0) {
                for (const auto& e2 : topo.edges_2nt) {
                    const Scalar dw = W_r(e2.x, e2.y) - W_r(e2.x, e2.x);
                    const Scalar q_xy = Q(e2.x, e2.y);
                    Scalar f_xy = Scalar(1.0);
                    if (!e2.is_syn && e2.aa_x >= 0 && e2.aa_y >= 0) {
                        f_xy = F_aa[e2.aa_x][e2.aa_y];
                        g_beta_br += dF_dbeta_aa[e2.aa_x][e2.aa_y] * q_xy * dw;
                        g_omega_br += dF_domega_aa[e2.aa_x][e2.aa_y] * q_xy * dw;
                    }
                    if (params.use_gtr_f3x4) {
                        int g0 = gtr_theta_index(e2.from[0], e2.to[0]);
                        int g1 = gtr_theta_index(e2.from[1], e2.to[1]);
                        Scalar pf = f_xy * params.delta_2h * inv_ns *
                                    params.pos_nuc_freqs(e2.pos[0], e2.to[0]) *
                                    params.pos_nuc_freqs(e2.pos[1], e2.to[1]) * dw;
                        if (g0 >= 0) {
                            g_gtr_br[static_cast<size_t>(g0)] += pf * r_nuc[e2.from[1]][e2.to[1]];
                        }
                        if (g1 >= 0) {
                            g_gtr_br[static_cast<size_t>(g1)] += pf * r_nuc[e2.from[0]][e2.to[0]];
                        }
                    }
                }
            }

            site_g_beta[site] = sw * (root_term_beta + g_beta_br);
            site_g_omega[site] = sw * g_omega_br;
            site_g_kappa[site] = sw * g_kappa_br;
            for (size_t gi = 0; gi < 5; ++gi) {
                site_g_gtr[site][gi] = sw * g_gtr_br[gi];
            }
        };

        std::vector<Scalar> branch_grads_total(compute_branch_grads ? num_nodes : 0, 0.0);
        std::vector<std::array<Scalar, 3>> bridge_grads_total(
            compute_branch_grads ? num_bridges : 0, std::array<Scalar, 3>{0.0, 0.0, 0.0}
        );

        if (already_in_parallel || n_threads <= 1) {
            InsideOutsideWorkspace ws;
            ws.init(num_nodes, N);
            std::vector<Matrix> P_branches(num_nodes, Matrix::Zero(N, N));
            std::vector<std::array<Matrix, 3>> P_bridges(num_bridges);
            Matrix61Codon H_r(N, N), W_r(N, N), A_tilde(N, N);
            Matrix E(N, N);
            Vector61Codon u_v(N), v_d(N), dh_vec(N);
            Vector pi_dyn(N), D_br(N), V_br(N), PD_br(N), q_pd(N);
            std::vector<Scalar> q_e1(compute_branch_grads ? n_e1 : 0, 0.0);
            std::vector<Scalar> q_e2(compute_branch_grads ? n_e2 : 0, 0.0);
            ExpCMSiteEigen site_eigen;

            for (size_t site = 0; site < num_sites; ++site) {
                eval_site_grad(
                    site, ws, P_branches, P_bridges, H_r, W_r, A_tilde, E, u_v, v_d, dh_vec,
                    pi_dyn, D_br, V_br, PD_br, q_pd, q_e1, q_e2, site_eigen,
                    compute_branch_grads ? &branch_grads_total : nullptr,
                    (compute_branch_grads && num_bridges > 0) ? &bridge_grads_total : nullptr
                );
            }
        } else {
            std::vector<std::vector<Scalar>> thr_br(
                compute_branch_grads ? static_cast<size_t>(n_threads) : 0,
                std::vector<Scalar>(num_nodes, 0.0)
            );
            std::vector<std::vector<std::array<Scalar, 3>>> thr_wb(
                compute_branch_grads ? static_cast<size_t>(n_threads) : 0,
                std::vector<std::array<Scalar, 3>>(num_bridges, std::array<Scalar, 3>{0.0, 0.0, 0.0})
            );
            #pragma omp parallel num_threads(n_threads)
            {
                #ifdef _OPENMP
                int tid = omp_get_thread_num();
                #else
                int tid = 0;
                #endif
                InsideOutsideWorkspace ws;
                ws.init(num_nodes, N);
                std::vector<Matrix> P_branches(num_nodes, Matrix::Zero(N, N));
                std::vector<std::array<Matrix, 3>> P_bridges(num_bridges);
                Matrix61Codon H_r(N, N), W_r(N, N), A_tilde(N, N);
                Matrix E(N, N);
                Vector61Codon u_v(N), v_d(N), dh_vec(N);
                Vector pi_dyn(N), D_br(N), V_br(N), PD_br(N), q_pd(N);
                std::vector<Scalar> q_e1(compute_branch_grads ? n_e1 : 0, 0.0);
                std::vector<Scalar> q_e2(compute_branch_grads ? n_e2 : 0, 0.0);
                ExpCMSiteEigen site_eigen;

                #pragma omp for schedule(dynamic, 4)
                for (size_t site = 0; site < num_sites; ++site) {
                    eval_site_grad(
                        site, ws, P_branches, P_bridges, H_r, W_r, A_tilde, E, u_v, v_d, dh_vec,
                        pi_dyn, D_br, V_br, PD_br, q_pd, q_e1, q_e2, site_eigen,
                        compute_branch_grads ? &thr_br[static_cast<size_t>(tid)] : nullptr,
                        (compute_branch_grads && num_bridges > 0) ? &thr_wb[static_cast<size_t>(tid)] : nullptr
                    );
                }
            }
            if (compute_branch_grads) {
                for (int t = 0; t < n_threads; ++t) {
                    for (size_t b = 0; b < num_nodes; ++b) {
                        branch_grads_total[b] += thr_br[static_cast<size_t>(t)][b];
                    }
                    for (size_t b = 0; b < num_bridges; ++b) {
                        for (int r = 0; r < 3; ++r) {
                            bridge_grads_total[b][r] += thr_wb[static_cast<size_t>(t)][b][r];
                        }
                    }
                }
            }
        }

        ExpCMGradients res;
        res.log_likelihood = neumaier_sum(site_ll);
        res.grad_beta = neumaier_sum(site_g_beta);
        res.grad_omega = neumaier_sum(site_g_omega);
        res.grad_kappa = neumaier_sum(site_g_kappa);
        std::vector<Scalar> tmp_g(num_sites, 0.0);
        for (size_t gi = 0; gi < 5; ++gi) {
            for (size_t s = 0; s < num_sites; ++s) tmp_g[s] = site_g_gtr[s][gi];
            Scalar sum_gi = neumaier_sum(tmp_g);
            if (gi == 0) res.grad_theta_AC = sum_gi;
            else if (gi == 1) res.grad_theta_AT = sum_gi;
            else if (gi == 2) res.grad_theta_CG = sum_gi;
            else if (gi == 3) res.grad_theta_CT = sum_gi;
            else if (gi == 4) res.grad_theta_GT = sum_gi;
        }
        if (compute_branch_grads) {
            res.grad_branch_lengths = std::move(branch_grads_total);
            res.grad_bridge_lengths = std::move(bridge_grads_total);
        }
        return res;
    }

    /**
     * Compute analytical beta gradient using Inside-Outside and spectral Fréchet derivatives.
     */
    static Scalar compute_expcm_beta_gradient_frechet(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0
    ) {
        return compute_expcm_joint_frechet_gradients(tree, aln, gcode, prefs, params, branch_scale).grad_beta;
    }

    /**
     * Compute analytical beta gradient (alias to exact spectral Fréchet derivative).
     */
    static Scalar compute_expcm_beta_gradient_analytical(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0
    ) {
        return compute_expcm_beta_gradient_frechet(tree, aln, gcode, prefs, params, branch_scale);
    }

    /**
     * Compute central finite-difference gradient of log-likelihood w.r.t. ω.
     */
    static Scalar compute_expcm_omega_gradient_finite_diff(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0,
        Scalar epsilon = 1e-6
    ) {
        ExpCMParameters params_plus = params;
        params_plus.omega += epsilon;
        Scalar L_plus = compute_expcm_log_likelihood(tree, aln, gcode, prefs, params_plus, branch_scale);

        ExpCMParameters params_minus = params;
        params_minus.omega -= epsilon;
        Scalar L_minus = compute_expcm_log_likelihood(tree, aln, gcode, prefs, params_minus, branch_scale);

        return (L_plus - L_minus) / (2.0 * epsilon);
    }

    /**
     * Compute analytical omega gradient using Inside-Outside and spectral Fréchet derivatives.
     */
    static Scalar compute_expcm_omega_gradient_frechet(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0
    ) {
        return compute_expcm_joint_frechet_gradients(tree, aln, gcode, prefs, params, branch_scale).grad_omega;
    }

    /**
     * Compute central finite-difference gradient of log-likelihood w.r.t. κ.
     */
    static Scalar compute_expcm_kappa_gradient_finite_diff(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0,
        Scalar epsilon = 1e-6
    ) {
        ExpCMParameters params_plus = params;
        params_plus.kappa += epsilon;
        Scalar L_plus = compute_expcm_log_likelihood(tree, aln, gcode, prefs, params_plus, branch_scale);

        ExpCMParameters params_minus = params;
        params_minus.kappa -= epsilon;
        Scalar L_minus = compute_expcm_log_likelihood(tree, aln, gcode, prefs, params_minus, branch_scale);

        return (L_plus - L_minus) / (2.0 * epsilon);
    }

    /**
     * Compute analytical kappa gradient using Inside-Outside and spectral Fréchet derivatives.
     */
    static Scalar compute_expcm_kappa_gradient_frechet(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const Preferences& prefs,
        const ExpCMParameters& params,
        Scalar branch_scale = 1.0
    ) {
        return compute_expcm_joint_frechet_gradients(tree, aln, gcode, prefs, params, branch_scale).grad_kappa;
    }

    /**
     * Compute matrix exponential using scaling and squaring method with Padé (5,5) approximant.
     * Retained for direct matrix-exponential validation tests.
     */
    static Matrix61Codon matrix_exp_scaling_squaring(const Matrix61Codon& M) {
        const int max_scale = 30;
        Scalar norm_inf = M.rowwise().lpNorm<1>().maxCoeff();

        if (norm_inf < 1e-10) {
            return Matrix61Codon::Identity(M.rows(), M.cols()) + M;
        }

        int s = 0;
        Scalar one_half_power = 1.0;
        while (norm_inf > 1.0 && s < max_scale) {
            norm_inf *= 0.5;
            one_half_power *= 0.5;
            s++;
        }

        Matrix61Codon M_scaled = M * one_half_power;
        Matrix61Codon result = pade_exp(M_scaled);

        for (int i = 0; i < s; ++i) {
            result = result * result;
        }

        return result;
    }

    /**
     * Padé (5,5) approximation for matrix exponential.
     */
    static Matrix61Codon pade_exp(const Matrix61Codon& X) {
        Matrix61Codon I = Matrix61Codon::Identity(X.rows(), X.cols());
        Matrix61Codon X2 = X * X;
        Matrix61Codon X3 = X2 * X;
        Matrix61Codon X4 = X3 * X;
        Matrix61Codon X5 = X4 * X;

        Matrix61Codon num = 30240.0 * I + 15120.0 * X + 3360.0 * X2 + 420.0 * X3 + 30.0 * X4 + X5;
        Matrix61Codon den = 30240.0 * I - 15120.0 * X + 3360.0 * X2 - 420.0 * X3 + 30.0 * X4 - X5;

        return den.inverse() * num;
    }
};

} // namespace hyphy::core
