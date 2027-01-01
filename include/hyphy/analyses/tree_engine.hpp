#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/neighbor_joining.hpp"
#include "hyphy/core/ohmic_network.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/console.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "LBFGSB.h"
#include <nlohmann/json.hpp>
#include <Eigen/Eigenvalues>
#include <array>
#include <cstdint>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <iostream>
#include <iomanip>
#include <chrono>

namespace hyphy::analyses {

using namespace hyphy::core;

enum class TreeSearchModel {
    GTR,   // Fast nucleotide GTR
    MG94   // Codon MG94 3x4
};

struct TreeEngineSettings {
    TreeSearchModel model = TreeSearchModel::GTR;
    bool allow_polytomies = true;
    Scalar polytomy_collapse_threshold = 1e-4; // Branch lengths <= threshold collapsed into polytomies
    Scalar spectral_star_threshold = 0.05;      // If lambda_2 <= threshold, consider cluster star-like
    Scalar spectral_gap_ratio = 0.15;           // If lambda_2 / lambda_3 <= ratio, don't force binary split
    Scalar topological_grad_threshold = 2.0;    // Minimum positive gradient to resolve a polytomy
    bool perform_topological_gradients = true;  // Test resolving polytomies via directional derivatives
    bool perform_spr = true;                   // Perform Ohmic resistance-bounded SPR
    size_t spr_max_rounds = 3;                 // Maximum SPR improvement rounds
    size_t spr_max_candidates = 8;             // Nearest electrical neighbors to evaluate per pruning
    bool perform_model_escalation = false;      // Escalate GTR -> MG94 on codon alignments (default: false, Option C)
    size_t lbfgs_max_iterations = 40;           // Max L-BFGS iterations per branch length sweep
    Scalar lbfgs_epsilon = 1e-4;                // L-BFGS gradient convergence tolerance

    // Ohmic Divide-and-Conquer settings (enabled by default)
    bool enable_dnc = true;                    // Enable Ohmic Divide-and-Conquer by default
    size_t dnc_min_taxa = 16;                  // Minimum taxa to trigger D&C partitioning (default: 16)
    size_t dnc_target_island_size = 14;        // Target maximum taxa per Ohmic island (default: 14)
    size_t dnc_min_island_size = 4;            // Minimum taxa per Ohmic island (default: 4)

    bool quiet = false;
};

struct TreeEngineResult {
    Tree initial_spectral_tree;
    Tree optimized_tree;
    Scalar initial_gtr_log_l = 0.0;
    Scalar optimized_gtr_log_l = 0.0;
    Scalar final_log_l = 0.0;
    std::string active_model = "GTR";
    size_t num_taxa = 0;
    size_t num_patterns = 0;
    size_t num_initial_nodes = 0;
    size_t num_final_nodes = 0;
    size_t num_polytomies_retained = 0;
    size_t num_branches_collapsed = 0;
    size_t num_polytomies_resolved = 0;
    size_t num_spr_moves_accepted = 0;
    double runtime_seconds = 0.0;

    // Ohmic Divide-and-Conquer statistics
    bool dnc_used = false;
    size_t num_islands = 0;
    std::vector<size_t> island_sizes;
    size_t dnc_spr_moves = 0;

    // GTR parameter estimates
    Vector4 gtr_frequencies = Vector4::Constant(0.25);
    std::array<Scalar, 5> gtr_rates = {1.0, 1.0, 1.0, 1.0, 1.0}; // AC, AT, CG, CT, GT (AG=1)

    // MG94 parameter estimates (if escalated)
    Scalar mg94_omega = 1.0;
};

class TreeEngine {
public:
    TreeEngineSettings settings;

    explicit TreeEngine(TreeEngineSettings s = TreeEngineSettings{}) : settings(s) {}

    // =========================================================================
    // 1. Spectral Tree Builder: Native Polytomous Scaffold from Ohmic Conductance
    // =========================================================================
    static Tree build_spectral_scaffold(
        const Alignment& aln,
        bool allow_polytomies = true,
        Scalar star_threshold = 0.05,
        Scalar gap_ratio = 0.15
    ) {
        size_t N = aln.num_taxa;
        if (N < 2) {
            throw std::runtime_error("Spectral tree scaffolding requires at least 2 taxa.");
        }
        Matrix D = NeighborJoining::compute_tn93_distances(aln);
        return build_spectral_scaffold_from_distances(D, aln.taxon_names, allow_polytomies, star_threshold, gap_ratio);
    }

    static Tree build_spectral_scaffold_from_distances(
        const Matrix& D,
        const std::vector<std::string>& taxon_names,
        bool allow_polytomies = true,
        Scalar star_threshold = 0.05,
        Scalar gap_ratio = 0.15
    ) {
        (void)gap_ratio;
        size_t N = taxon_names.size();
        if (N < 2) {
            throw std::runtime_error("Spectral tree scaffolding requires at least 2 taxa.");
        }

        Tree tree;
        int32_t node_counter = 0;

        auto create_leaf = [&](size_t taxon_idx) -> int32_t {
            int32_t id = static_cast<int32_t>(tree.nodes.size());
            TreeNode node;
            node.id = id;
            node.name = taxon_names[taxon_idx];
            node.is_leaf = true;
            node.branch_length = 0.01;
            tree.nodes.push_back(std::move(node));
            tree.leaf_name_to_id[taxon_names[taxon_idx]] = id;
            return id;
        };

        auto create_internal = [&]() -> int32_t {
            int32_t id = static_cast<int32_t>(tree.nodes.size());
            TreeNode node;
            node.id = id;
            node.name = "Node" + std::to_string(++node_counter);
            node.is_leaf = false;
            node.branch_length = 0.01;
            tree.nodes.push_back(std::move(node));
            return id;
        };

        // Iterative Grounded Dirichlet Green's Function (Transfer Impedance) Spectral Partitioning:
        // Grounds each sub-circuit U at its external boundary port A (or internal bulk reference potential r_i)
        // to form the transfer-impedance matrix G_{ij}^{(A)} = 0.5 * (r_i + r_j - D_{ij}), which cancels
        // terminal branch-length rate heterogeneity identically and isolates shared ancestral stem paths.
        //
        // Uses an explicit LIFO work-stack and scoped scratch buffers so zero m x m matrices remain
        // allocated across child splits (preventing O(N^3) stack-held memory blowup on deep/star-like clades).
        struct SplitDecision {
            bool make_polytomy = false;
            std::vector<Scalar> poly_bls;
            std::vector<size_t> grp1;
            std::vector<size_t> grp2;
            Scalar bl1 = 1e-4;
            Scalar bl2 = 1e-4;
        };

        constexpr size_t kExactEigenMaxTaxa = 64;
        std::vector<uint8_t> in_sub(N, 0);

        auto compute_split = [&](const std::vector<size_t>& indices) -> SplitDecision {
            SplitDecision dec;
            const size_t m = indices.size();
            const bool has_anchors = (m < N);

            // Internal bulk reference potential r_int(i) and proximal boundary-port potential r_anc(i)
            Vector r_int = Vector::Zero(m);
            {
                Vector d_row(m);
                const Scalar denom = static_cast<Scalar>(std::max<size_t>(1, m - 2));
                for (size_t i = 0; i < m; ++i) {
                    const Eigen::Index gi_idx = static_cast<Eigen::Index>(indices[i]);
                    for (size_t j = 0; j < m; ++j) {
                        d_row(static_cast<Eigen::Index>(j)) =
                            (i == j) ? 0.0 : D(gi_idx, static_cast<Eigen::Index>(indices[j]));
                    }
                    r_int(static_cast<Eigen::Index>(i)) = d_row.sum() / denom;
                }
            }

            Vector r_anc = r_int;
            if (has_anchors) {
                for (size_t idx : indices) in_sub[idx] = 1;
                std::array<std::pair<Scalar, size_t>, 4> top4{};
                size_t k_port = 0;
                for (size_t a = 0; a < N; ++a) {
                    if (in_sub[a]) continue;
                    const Eigen::Index ea = static_cast<Eigen::Index>(a);
                    Scalar min_d = 1e18;
                    for (size_t i = 0; i < m; ++i) {
                        min_d = std::min(min_d, D(static_cast<Eigen::Index>(indices[i]), ea));
                    }
                    const std::pair<Scalar, size_t> cand{min_d, a};
                    if (k_port < 4) {
                        size_t pos = k_port++;
                        while (pos > 0 && cand < top4[pos - 1]) {
                            top4[pos] = top4[pos - 1];
                            --pos;
                        }
                        top4[pos] = cand;
                    } else if (cand < top4[3]) {
                        size_t pos = 3;
                        while (pos > 0 && cand < top4[pos - 1]) {
                            top4[pos] = top4[pos - 1];
                            --pos;
                        }
                        top4[pos] = cand;
                    }
                }
                for (size_t idx : indices) in_sub[idx] = 0;

                if (k_port > 0) {
                    for (size_t i = 0; i < m; ++i) {
                        const Eigen::Index gi_idx = static_cast<Eigen::Index>(indices[i]);
                        Scalar s = 0.0;
                        for (size_t k = 0; k < k_port; ++k) {
                            s += D(gi_idx, static_cast<Eigen::Index>(top4[k].second));
                        }
                        r_anc(static_cast<Eigen::Index>(i)) = s / static_cast<Scalar>(k_port);
                    }
                }
            }

            // Grounded Dirichlet Green's Matrices (Transfer Impedance):
            // G_anc(i, j) = 0.5 * (r_anc(i) + r_anc(j) - D(indices[i], indices[j]))
            // G_int(i, j) = 0.5 * (r_int(i) + r_int(j) - D(indices[i], indices[j]))
            // Reuse G to stage raw G_int before shifting, avoiding D_loc and G_int allocations.
            Matrix G_anc = Matrix::Zero(m, m);
            Matrix G = Matrix::Zero(m, m);
            Scalar min_ga = 1e18, min_gi = 1e18;
            for (size_t i = 0; i < m; ++i) {
                const Eigen::Index ii = static_cast<Eigen::Index>(i);
                const Eigen::Index gi_idx = static_cast<Eigen::Index>(indices[i]);
                for (size_t j = i + 1; j < m; ++j) {
                    const Eigen::Index jj = static_cast<Eigen::Index>(j);
                    const Scalar d_ij = D(gi_idx, static_cast<Eigen::Index>(indices[j]));
                    const Scalar ga = 0.5 * (r_anc(ii) + r_anc(jj) - d_ij);
                    const Scalar gi = 0.5 * (r_int(ii) + r_int(jj) - d_ij);
                    G_anc(ii, jj) = G_anc(jj, ii) = ga;
                    G(ii, jj) = G(jj, ii) = gi;
                    min_ga = std::min(min_ga, ga);
                    min_gi = std::min(min_gi, gi);
                }
            }

            Scalar tau_g = 0.05;
            Scalar max_g = 0.0;
            {
                std::vector<Scalar> pos_g;
                pos_g.reserve(m * (m - 1) / 2);
                for (size_t i = 0; i < m; ++i) {
                    const Eigen::Index ii = static_cast<Eigen::Index>(i);
                    for (size_t j = i + 1; j < m; ++j) {
                        const Eigen::Index jj = static_cast<Eigen::Index>(j);
                        const Scalar ga_c = std::max<Scalar>(0.0, G_anc(ii, jj) - min_ga);
                        const Scalar gi_c = std::max<Scalar>(0.0, G(ii, jj) - min_gi);
                        G_anc(ii, jj) = G_anc(jj, ii) = ga_c;
                        const Scalar g_comb = has_anchors ? (0.60 * ga_c + 0.40 * gi_c) : gi_c;
                        G(ii, jj) = G(jj, ii) = g_comb;
                        if (g_comb > 1e-6) {
                            pos_g.push_back(g_comb);
                            if (g_comb > max_g) max_g = g_comb;
                        }
                    }
                }
                if (!pos_g.empty()) {
                    const size_t mid = pos_g.size() / 2;
                    std::nth_element(pos_g.begin(), pos_g.begin() + static_cast<ptrdiff_t>(mid), pos_g.end());
                    tau_g = std::max<Scalar>(1e-4, pos_g[mid]);
                }
            }

            auto set_star_polytomy = [&]() {
                dec.make_polytomy = true;
                dec.poly_bls.resize(m);
                for (size_t i = 0; i < m; ++i) {
                    Scalar avg_d = 0.0;
                    for (size_t j = 0; j < m; ++j) {
                        if (j != i) avg_d += D(static_cast<Eigen::Index>(indices[i]), static_cast<Eigen::Index>(indices[j]));
                    }
                    dec.poly_bls[i] = std::max<Scalar>(1e-4, 0.5 * avg_d / static_cast<Scalar>(m - 1));
                }
            };

            if (m == 3) {
                Scalar best_g = -1e18;
                size_t best_solo = 0;
                for (size_t solo = 0; solo < 3; ++solo) {
                    const Eigen::Index ii = static_cast<Eigen::Index>((solo + 1) % 3);
                    const Eigen::Index jj = static_cast<Eigen::Index>((solo + 2) % 3);
                    const Scalar g_val = has_anchors ? G_anc(ii, jj) : G(ii, jj);
                    if (g_val > best_g) {
                        best_g = g_val;
                        best_solo = solo;
                    }
                }
                if (allow_polytomies && best_g < star_threshold * 0.05) {
                    set_star_polytomy();
                    return dec;
                }
                const size_t p1 = (best_solo + 1) % 3;
                const size_t p2 = (best_solo + 2) % 3;
                dec.grp1 = {indices[best_solo]};
                dec.grp2 = {indices[p1], indices[p2]};
                const Scalar d_solo = 0.5 * (
                    D(static_cast<Eigen::Index>(indices[best_solo]), static_cast<Eigen::Index>(indices[p1])) +
                    D(static_cast<Eigen::Index>(indices[best_solo]), static_cast<Eigen::Index>(indices[p2]))
                );
                dec.bl1 = std::max<Scalar>(1e-4, d_solo * 0.5);
                dec.bl2 = std::max<Scalar>(1e-4, best_g);
                return dec;
            }

            if (allow_polytomies && (m <= 8) && (max_g < star_threshold * 0.05)) {
                set_star_polytomy();
                return dec;
            }

            std::vector<std::vector<size_t>> orders;
            auto add_vec_order = [&](const Vector& v) {
                std::vector<size_t> ord(m);
                std::iota(ord.begin(), ord.end(), 0);
                std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) {
                    return v(static_cast<Eigen::Index>(a)) < v(static_cast<Eigen::Index>(b));
                });
                orders.push_back(std::move(ord));
            };

            // Scope W and Laplacian eigensolvers so W is freed before bipartition scan allocates suff_max_G
            {
                Matrix W = Matrix::Zero(m, m);
                Vector deg = Vector::Zero(m);
                for (size_t i = 0; i < m; ++i) {
                    const Eigen::Index ii = static_cast<Eigen::Index>(i);
                    for (size_t j = i + 1; j < m; ++j) {
                        const Eigen::Index jj = static_cast<Eigen::Index>(j);
                        const Scalar w = G(ii, jj) * std::exp(std::min<Scalar>(5.0, G(ii, jj) / tau_g)) + 1e-6;
                        W(ii, jj) = W(jj, ii) = w;
                        deg(ii) += w;
                        deg(jj) += w;
                    }
                }

                Vector inv_sqrt_deg(m);
                for (size_t i = 0; i < m; ++i) {
                    inv_sqrt_deg(static_cast<Eigen::Index>(i)) =
                        (deg(static_cast<Eigen::Index>(i)) > 1e-12)
                            ? (1.0 / std::sqrt(deg(static_cast<Eigen::Index>(i))))
                            : 1.0;
                }

                add_vec_order(deg);
                Vector ga_row_sum = G_anc.rowwise().sum();
                add_vec_order(ga_row_sum);

                if (m <= kExactEigenMaxTaxa) {
                    Matrix L_norm = Matrix::Identity(m, m) - inv_sqrt_deg.asDiagonal() * W * inv_sqrt_deg.asDiagonal();
                    L_norm = 0.5 * (L_norm + L_norm.transpose());
                    Eigen::SelfAdjointEigenSolver<Matrix> es_nm(L_norm);
                    if (es_nm.info() != Eigen::Success) {
                        dec.make_polytomy = true;
                        dec.poly_bls.assign(m, 0.01);
                        return dec;
                    }

                    Matrix L_unnorm = Matrix(deg.asDiagonal()) - W;
                    L_unnorm = 0.5 * (L_unnorm + L_unnorm.transpose());
                    Eigen::SelfAdjointEigenSolver<Matrix> es_un(L_unnorm);
                    Eigen::SelfAdjointEigenSolver<Matrix> es_G(G);
                    if (es_G.info() == Eigen::Success) {
                        add_vec_order(es_G.eigenvectors().col(static_cast<Eigen::Index>(m - 1)));
                        add_vec_order(es_G.eigenvectors().col(static_cast<Eigen::Index>(m - 2)));
                    }
                    if (es_un.info() == Eigen::Success) {
                        add_vec_order(es_un.eigenvectors().col(1));
                        if (m >= 4) add_vec_order(es_un.eigenvectors().col(2));
                    }
                    add_vec_order(inv_sqrt_deg.asDiagonal() * es_nm.eigenvectors().col(1));
                    if (m >= 4) {
                        add_vec_order(inv_sqrt_deg.asDiagonal() * es_nm.eigenvectors().col(2));
                    }
                } else {
                    auto make_hash_seed = [&](uint64_t salt) -> Vector {
                        Vector h(m);
                        for (size_t i = 0; i < m; ++i) {
                            uint64_t z = (static_cast<uint64_t>(indices[i]) + 1ULL) * 0x9E3779B97F4A7C15ULL + salt;
                            z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
                            z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
                            z ^= (z >> 31);
                            h(static_cast<Eigen::Index>(i)) =
                                static_cast<Scalar>(static_cast<int64_t>(z)) * 5.421010862427522e-20;
                        }
                        return h;
                    };

                    auto run_power_mode = [&](const Vector& seed_a, uint64_t salt, const auto& apply_op,
                                              std::initializer_list<const Vector*> orth, int iters) -> Vector {
                        auto project_out = [&](Vector& x) {
                            for (const Vector* u : orth) x -= u->dot(x) * (*u);
                        };
                        auto iterate_from = [&](Vector v) -> std::pair<Scalar, Vector> {
                            project_out(v);
                            if (v.norm() <= 1e-12) return {-1e18, Vector::Zero(m)};
                            v.normalize();
                            for (int it = 0; it < iters; ++it) {
                                v = apply_op(v);
                                project_out(v);
                                const Scalar nrm = v.norm();
                                if (nrm <= 1e-12) return {-1e18, Vector::Zero(m)};
                                v /= nrm;
                            }
                            const Scalar rayleigh = v.dot(apply_op(v));
                            return {rayleigh, std::move(v)};
                        };
                        auto [rq_a, va] = iterate_from(seed_a);
                        auto [rq_b, vb] = iterate_from(make_hash_seed(salt));
                        return (rq_b > rq_a + 1e-12) ? std::move(vb) : std::move(va);
                    };

                    // Top-2 algebraic modes of G in O(m^2) via Gershgorin-shifted PSD operator
                    // G_psd = G + sigma_G * I (since hollow G >= 0 has negative eigenvalues,
                    // shifting by ||G||_inf = max_i sum_j G_{ij} guarantees all eigenvalues >= 0
                    // so v2 converges to lambda_{m-2}(G) rather than a negative mode).
                    const Vector g_row_sum = G.rowwise().sum();
                    const Scalar sigma_G = std::max<Scalar>(0.0, g_row_sum.maxCoeff());
                    auto op_G = [&](const Vector& x) -> Vector { return (G * x) + sigma_G * x; };
                    Vector v1 = run_power_mode(g_row_sum, 0x13579BDF2468ACE0ULL, op_G, {}, 16);
                    add_vec_order(v1);
                    Vector v2 = run_power_mode(ga_row_sum, 0x2468ACE013579BDFULL, op_G, {&v1}, 16);
                    add_vec_order(v2);

                    // Fiedler modes 1 & 2 of L_norm = I - D^{-1/2} W D^{-1/2} via PSD shifted operator
                    // M = 2I - L_norm = I + D^{-1/2} W D^{-1/2}, deflating stationary mode u0 = sqrt(deg) / ||sqrt(deg)||
                    Vector u0 = deg.cwiseMax(1e-12).cwiseSqrt();
                    if (u0.norm() > 1e-12) u0.normalize();
                    auto op_M = [&](const Vector& x) -> Vector {
                        return x + inv_sqrt_deg.cwiseProduct(W * inv_sqrt_deg.cwiseProduct(x));
                    };
                    Vector u1 = run_power_mode(inv_sqrt_deg.cwiseProduct(ga_row_sum), 0xA5A5F0F012345678ULL, op_M, {&u0}, 28);
                    add_vec_order(inv_sqrt_deg.cwiseProduct(u1));
                    Vector u2 = run_power_mode(v1, 0x5A5A0F0F87654321ULL, op_M, {&u0, &u1}, 28);
                    add_vec_order(inv_sqrt_deg.cwiseProduct(u2));
                }
            }

            // Evaluate candidate bipartitions (L_idx, R_idx) along spectral modes in O(m^2)
            // using one m x (m + 1) suffix-max table and O(m) incremental prefix vectors.
            Scalar best_score = -1e18;
            Scalar total_ga_sum = 0.0;
            for (size_t i = 0; i < m; ++i) {
                for (size_t j = i + 1; j < m; ++j) {
                    total_ga_sum += G_anc(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
                }
            }

            Matrix suff_max_G(m, m + 1);
            std::vector<Scalar> cur_pref_G(m, -1e18);
            std::vector<Scalar> cur_pref_GA(m, -1e18);
            std::vector<Scalar> sum_in_R(m + 1, 0.0);

            for (const auto& ord : orders) {
                for (size_t p = 0; p < m; ++p) {
                    const Eigen::Index up = static_cast<Eigen::Index>(ord[p]);
                    Scalar cur_sg = -1e18;
                    suff_max_G(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(m)) = -1e18;
                    for (size_t q = m; q > 0; --q) {
                        const size_t qq = q - 1;
                        if (qq != p) {
                            cur_sg = std::max(cur_sg, G(up, static_cast<Eigen::Index>(ord[qq])));
                        }
                        suff_max_G(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(qq)) = cur_sg;
                    }
                }

                sum_in_R[m] = 0.0;
                for (size_t k = m; k > 0; --k) {
                    const size_t kk = k - 1;
                    Scalar add_r = 0.0;
                    const Eigen::Index uk = static_cast<Eigen::Index>(ord[kk]);
                    for (size_t q = kk + 1; q < m; ++q) {
                        add_r += G_anc(uk, static_cast<Eigen::Index>(ord[q]));
                    }
                    sum_in_R[kk] = sum_in_R[k] + add_r;
                }

                std::fill(cur_pref_G.begin(), cur_pref_G.end(), -1e18);
                std::fill(cur_pref_GA.begin(), cur_pref_GA.end(), -1e18);
                Scalar cur_sum_L = 0.0;

                for (size_t k = 1; k < m; ++k) {
                    const size_t q_added = k - 1;
                    const Eigen::Index uq = static_cast<Eigen::Index>(ord[q_added]);
                    for (size_t q = 0; q < q_added; ++q) {
                        cur_sum_L += G_anc(uq, static_cast<Eigen::Index>(ord[q]));
                    }
                    for (size_t p = 0; p < m; ++p) {
                        if (p != q_added) {
                            cur_pref_G[p] = std::max(cur_pref_G[p], G(static_cast<Eigen::Index>(ord[p]), uq));
                        }
                    }
                    for (size_t q = k; q < m; ++q) {
                        cur_pref_GA[q] = std::max(cur_pref_GA[q], G_anc(static_cast<Eigen::Index>(ord[q]), uq));
                    }

                    if (!has_anchors && (k == 1 || k == m - 1) && m >= 4) {
                        continue;
                    }
                    const size_t nL = k;
                    const size_t nR = m - k;
                    const Eigen::Index ek = static_cast<Eigen::Index>(k);

                    const Scalar sum_in = cur_sum_L + sum_in_R[k];
                    const Scalar sum_cross = std::max<Scalar>(0.0, total_ga_sum - sum_in);
                    const Scalar mean_cross = sum_cross / static_cast<Scalar>(nL * nR);
                    const Scalar max_cross = *std::max_element(cur_pref_GA.begin() + static_cast<ptrdiff_t>(k), cur_pref_GA.end());

                    Scalar min_node_margin = 1e18;
                    Scalar sum_node_margin = 0.0;
                    if (nL >= 2) {
                        for (size_t p = 0; p < k; ++p) {
                            const Scalar marg = cur_pref_G[p] - suff_max_G(static_cast<Eigen::Index>(p), ek);
                            min_node_margin = std::min(min_node_margin, marg);
                            sum_node_margin += marg;
                        }
                    }
                    if (nR >= 2) {
                        for (size_t p = k; p < m; ++p) {
                            const Scalar marg = suff_max_G(static_cast<Eigen::Index>(p), ek) - cur_pref_G[p];
                            min_node_margin = std::min(min_node_margin, marg);
                            sum_node_margin += marg;
                        }
                    }
                    const Scalar mean_node_margin = sum_node_margin / static_cast<Scalar>(m);

                    const Scalar cnt_in = static_cast<Scalar>(nL * (nL - 1) / 2 + nR * (nR - 1) / 2);
                    const Scalar mean_in = (cnt_in > 0.0) ? (sum_in / cnt_in) : 0.0;
                    const Scalar stem_gap = mean_in - mean_cross;

                    const Scalar score = 0.50 * min_node_margin + 0.30 * mean_node_margin + 0.20 * (stem_gap - 0.5 * max_cross);
                    if (score > best_score) {
                        best_score = score;
                        dec.grp1.clear();
                        dec.grp2.clear();
                        dec.grp1.reserve(k);
                        dec.grp2.reserve(m - k);
                        for (size_t p = 0; p < k; ++p) dec.grp1.push_back(indices[ord[p]]);
                        for (size_t p = k; p < m; ++p) dec.grp2.push_back(indices[ord[p]]);
                    }
                }
            }

            if (dec.grp1.empty() || dec.grp2.empty()) {
                dec.grp1.clear();
                dec.grp2.clear();
                for (size_t i = 0; i < m; ++i) {
                    if (i < m / 2) dec.grp1.push_back(indices[i]);
                    else dec.grp2.push_back(indices[i]);
                }
            }

            Scalar cross_dist = 0.0;
            for (size_t i : dec.grp1) {
                const Eigen::Index ei = static_cast<Eigen::Index>(i);
                for (size_t j : dec.grp2) {
                    cross_dist += D(ei, static_cast<Eigen::Index>(j));
                }
            }
            cross_dist /= static_cast<Scalar>(dec.grp1.size() * dec.grp2.size());
            dec.bl1 = std::max<Scalar>(1e-4, cross_dist * 0.25);
            dec.bl2 = std::max<Scalar>(1e-4, cross_dist * 0.25);
            return dec;
        };

        struct WorkFrame {
            std::vector<size_t> indices;
            int32_t parent_id = INVALID_INDEX;
            size_t child_slot = 0;
            Scalar assigned_bl = 0.01;
        };

        std::vector<size_t> all_taxa(N);
        std::iota(all_taxa.begin(), all_taxa.end(), 0);

        std::vector<WorkFrame> work_stack;
        work_stack.push_back(WorkFrame{std::move(all_taxa), INVALID_INDEX, 0, 0.01});
        int32_t root = INVALID_INDEX;

        while (!work_stack.empty()) {
            WorkFrame frame = std::move(work_stack.back());
            work_stack.pop_back();

            const size_t m = frame.indices.size();
            int32_t my_id = INVALID_INDEX;

            if (m == 1) {
                my_id = create_leaf(frame.indices[0]);
            } else if (m == 2) {
                my_id = create_internal();
                const int32_t c1 = create_leaf(frame.indices[0]);
                const int32_t c2 = create_leaf(frame.indices[1]);
                tree.nodes[my_id].children = {c1, c2};
                tree.nodes[c1].parent_id = my_id;
                tree.nodes[c2].parent_id = my_id;
                const Scalar d = D(static_cast<Eigen::Index>(frame.indices[0]),
                                   static_cast<Eigen::Index>(frame.indices[1]));
                tree.nodes[c1].branch_length = std::max<Scalar>(1e-4, d * 0.5);
                tree.nodes[c2].branch_length = std::max<Scalar>(1e-4, d * 0.5);
            } else {
                SplitDecision dec = compute_split(frame.indices);
                if (dec.make_polytomy) {
                    my_id = create_internal();
                    tree.nodes[my_id].children.reserve(m);
                    for (size_t i = 0; i < m; ++i) {
                        const int32_t c = create_leaf(frame.indices[i]);
                        tree.nodes[my_id].children.push_back(c);
                        tree.nodes[c].parent_id = my_id;
                        tree.nodes[c].branch_length = dec.poly_bls[i];
                    }
                } else {
                    my_id = create_internal();
                    tree.nodes[my_id].children.assign(2, INVALID_INDEX);

                    // Release parent frame buffer before pushing children
                    std::vector<size_t>().swap(frame.indices);

                    // Push right child first, left child second so LIFO pops left child first (matching recursive DFS)
                    work_stack.push_back(WorkFrame{std::move(dec.grp2), my_id, 1, dec.bl2});
                    work_stack.push_back(WorkFrame{std::move(dec.grp1), my_id, 0, dec.bl1});
                }
            }

            if (frame.parent_id == INVALID_INDEX) {
                root = my_id;
            } else {
                tree.nodes[frame.parent_id].children[frame.child_slot] = my_id;
                tree.nodes[my_id].parent_id = frame.parent_id;
                tree.nodes[my_id].branch_length = frame.assigned_bl;
            }
        }

        tree.root_id = root;
        tree.compute_post_order();
        return tree;
    }

    // =========================================================================
    // 2. Simultaneous All-Branch Quasi-Newton (L-BFGS) Optimization under GTR
    // =========================================================================
    static Scalar optimize_branches_gtr(
        Tree& tree,
        const Alignment& aln,
        const GTRMatrix& gtr,
        size_t max_iterations = 40,
        Scalar epsilon = 1e-4,
        const std::vector<int32_t>* target_branches = nullptr
    ) {
        size_t num_nodes = tree.num_nodes();
        size_t num_patterns = aln.patterns.size();
        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);

        // Identify branch indices to optimize
        std::vector<int32_t> branches;
        if (target_branches != nullptr) {
            branches = *target_branches;
        } else {
            branches.reserve(num_nodes);
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                    branches.push_back(node.id);
                }
            }
        }
        size_t n_b = branches.size();
        if (n_b == 0) return 0.0;

        // Bounded L-BFGS Objective over log-branch lengths y_i = ln(t_i)
        if (tree.bridges.empty()) {
            using Mat4X = Eigen::Matrix<Scalar, 4, Eigen::Dynamic>;
            using RowVec = Eigen::Matrix<Scalar, 1, Eigen::Dynamic>;

            struct FastGTRBranchObjective {
                const Tree& tree_ref;
                const Alignment& aln_ref;
                const GTRMatrix& gtr_ref;
                const std::vector<int32_t>& brs;
                size_t n_nodes;
                size_t n_pat;
                const Eigen::Index P_idx;
                std::vector<Matrix4> P_b;
                std::vector<Matrix4> dP_b;
                std::vector<Scalar> bl;
                std::vector<Scalar> pat_weights;
                std::vector<uint8_t> is_active_branch;
                std::vector<uint8_t> has_active_below;
                std::vector<uint8_t> need_outside;
                std::vector<int32_t> active_ancestors_post;
                std::vector<Mat4X> D;
                std::vector<Mat4X> P_D;
                std::vector<Mat4X> U;
                std::vector<double> d_sc;
                Mat4X v_msg_buf;
                Mat4X v_scaled_buf;
                RowVec row_buf;

                FastGTRBranchObjective(
                    const Tree& t, const Alignment& a, const GTRMatrix& g,
                    const std::vector<int32_t>& b, const std::vector<size_t>& l2t,
                    size_t nn, size_t np
                ) : tree_ref(t), aln_ref(a), gtr_ref(g), brs(b), n_nodes(nn), n_pat(np),
                    P_idx(static_cast<Eigen::Index>(np)),
                    P_b(nn, Matrix4::Identity()), dP_b(nn, Matrix4::Zero()), bl(nn, 0.0),
                    pat_weights(np, 0.0),
                    is_active_branch(nn, 0), has_active_below(nn, 0), need_outside(nn, 0),
                    D(nn, Mat4X::Ones(4, P_idx)), P_D(nn, Mat4X::Ones(4, P_idx)), U(nn, Mat4X::Zero(4, P_idx)),
                    d_sc(nn * np, 0.0), v_msg_buf(4, P_idx), v_scaled_buf(4, P_idx), row_buf(P_idx)
                {
                    for (size_t p = 0; p < n_pat; ++p) {
                        pat_weights[p] = LikelihoodEngine::pattern_weight(aln_ref.patterns[p]);
                    }
                    for (const auto& node : tree_ref.nodes) {
                        if (node.id != tree_ref.root_id && node.parent_id != INVALID_INDEX) {
                            int32_t bid = node.id;
                            bl[bid] = std::max<Scalar>(1e-6, node.branch_length);
                            P_b[bid] = gtr_ref.transition_matrix(bl[bid]);
                        }
                    }

                    // Mark active branches and exact Steiner ancestors to the root
                    for (int32_t bid : brs) {
                        if (bid < 0 || static_cast<size_t>(bid) >= n_nodes) continue;
                        is_active_branch[static_cast<size_t>(bid)] = 1;
                        int32_t cur = tree_ref.nodes[bid].parent_id;
                        size_t steps = 0;
                        while (cur != INVALID_INDEX && steps < n_nodes) {
                            has_active_below[static_cast<size_t>(cur)] = 1;
                            if (cur == tree_ref.root_id) break;
                            cur = tree_ref.nodes[cur].parent_id;
                            ++steps;
                        }
                    }
                    for (size_t nid = 0; nid < n_nodes; ++nid) {
                        need_outside[nid] = (is_active_branch[nid] || has_active_below[nid]) ? 1 : 0;
                    }
                    for (int32_t nid : tree_ref.post_order) {
                        if (nid >= 0 && static_cast<size_t>(nid) < n_nodes && has_active_below[static_cast<size_t>(nid)]) {
                            active_ancestors_post.push_back(nid);
                        }
                    }

                    // Initialize full downward subtree partials once before optimization
                    for (int32_t nid : tree_ref.post_order) {
                        const auto& node = tree_ref.nodes[nid];
                        double* sc_nid = d_sc.data() + static_cast<size_t>(nid) * n_pat;
                        if (node.is_leaf) {
                            size_t t_idx = l2t[nid];
                            Mat4X& d_mat = D[nid];
                            for (size_t p = 0; p < n_pat; ++p) {
                                Eigen::Index ep = static_cast<Eigen::Index>(p);
                                auto col_view = d_mat.col(ep);
                                LikelihoodEngine::init_leaf_likelihood(aln_ref.patterns[p], t_idx, 4, col_view);
                            }
                            if (nid != tree_ref.root_id && node.parent_id != INVALID_INDEX) {
                                P_D[nid].noalias() = P_b[nid] * d_mat;
                            }
                        } else {
                            Mat4X& d_mat = D[nid];
                            d_mat.setOnes();
                            std::fill_n(sc_nid, n_pat, 0.0);
                            for (int32_t cid : node.children) {
                                d_mat.array() *= P_D[cid].array();
                                const double* c_sc = d_sc.data() + static_cast<size_t>(cid) * n_pat;
                                for (size_t p = 0; p < n_pat; ++p) sc_nid[p] += c_sc[p];
                                row_buf.noalias() = d_mat.colwise().maxCoeff();
                                for (size_t p = 0; p < n_pat; ++p) {
                                    Scalar mx = row_buf(static_cast<Eigen::Index>(p));
                                    if (mx > 0.0 && mx < 1e-100) {
                                        d_mat.col(static_cast<Eigen::Index>(p)) /= mx;
                                        sc_nid[p] += std::log(mx);
                                    }
                                }
                            }
                            if (nid != tree_ref.root_id && node.parent_id != INVALID_INDEX) {
                                P_D[nid].noalias() = P_b[nid] * d_mat;
                            }
                        }
                    }
                }

                void rescale_cols(Mat4X& m) {
                    row_buf.noalias() = m.colwise().maxCoeff();
                    for (size_t p = 0; p < n_pat; ++p) {
                        Scalar mx = row_buf(static_cast<Eigen::Index>(p));
                        if (mx > 0.0 && mx < 1e-100) {
                            m.col(static_cast<Eigen::Index>(p)) /= mx;
                        }
                    }
                }

                Scalar operator()(const Vector& y, Vector& grad) {
                    for (size_t i = 0; i < brs.size(); ++i) {
                        int32_t bid = brs[i];
                        Scalar t = std::exp(y(static_cast<Eigen::Index>(i)));
                        bl[bid] = t;
                        P_b[bid] = gtr_ref.transition_matrix(t);
                        dP_b[bid].noalias() = gtr_ref.Q * P_b[bid];
                        if (!has_active_below[static_cast<size_t>(bid)]) {
                            P_D[bid].noalias() = P_b[bid] * D[bid];
                        }
                    }

                    // Bottom-up pass strictly along Steiner active ancestors
                    for (int32_t nid : active_ancestors_post) {
                        const auto& node = tree_ref.nodes[nid];
                        Mat4X& d_mat = D[nid];
                        double* sc_nid = d_sc.data() + static_cast<size_t>(nid) * n_pat;
                        d_mat.setOnes();
                        std::fill_n(sc_nid, n_pat, 0.0);
                        for (int32_t cid : node.children) {
                            d_mat.array() *= P_D[cid].array();
                            const double* c_sc = d_sc.data() + static_cast<size_t>(cid) * n_pat;
                            for (size_t p = 0; p < n_pat; ++p) sc_nid[p] += c_sc[p];
                            row_buf.noalias() = d_mat.colwise().maxCoeff();
                            for (size_t p = 0; p < n_pat; ++p) {
                                Scalar mx = row_buf(static_cast<Eigen::Index>(p));
                                if (mx > 0.0 && mx < 1e-100) {
                                    d_mat.col(static_cast<Eigen::Index>(p)) /= mx;
                                    sc_nid[p] += std::log(mx);
                                }
                            }
                        }
                        if (nid != tree_ref.root_id && node.parent_id != INVALID_INDEX) {
                            P_D[nid].noalias() = P_b[nid] * d_mat;
                        }
                    }

                    row_buf.noalias() = gtr_ref.pi.transpose() * D[tree_ref.root_id];
                    const double* root_sc = d_sc.data() + static_cast<size_t>(tree_ref.root_id) * n_pat;
                    Scalar total_ll = 0.0;
                    Scalar ll_comp = 0.0;
                    for (size_t p = 0; p < n_pat; ++p) {
                        Scalar pat_l = row_buf(static_cast<Eigen::Index>(p));
                        Scalar pl = (pat_l > 0.0) ? (pat_weights[p] * (std::log(pat_l) + root_sc[p])) : (pat_weights[p] * (-1e20));
                        LikelihoodEngine::neumaier_acc(total_ll, ll_comp, pl);
                    }
                    total_ll += ll_comp;

                    std::vector<Scalar> dL_dt(n_nodes, 0.0);
                    U[tree_ref.root_id].colwise() = gtr_ref.pi;
                    for (auto it = active_ancestors_post.rbegin(); it != active_ancestors_post.rend(); ++it) {
                        int32_t uid = *it;
                        const auto& node = tree_ref.nodes[uid];
                        size_t num_children = node.children.size();
                        for (size_t i = 0; i < num_children; ++i) {
                            int32_t vid = node.children[i];
                            if (vid < 0 || !need_outside[static_cast<size_t>(vid)]) continue;
                            v_msg_buf = U[uid];
                            for (size_t j = 0; j < num_children; ++j) {
                                if (i != j) {
                                    v_msg_buf.array() *= P_D[node.children[j]].array();
                                    rescale_cols(v_msg_buf);
                                }
                            }
                            if (num_children == 1) rescale_cols(v_msg_buf);

                            if (is_active_branch[static_cast<size_t>(vid)]) {
                                // Scale-invariant identity: weights / (v_msg^T * P_D[vid]) * v_msg
                                row_buf.noalias() = (v_msg_buf.cwiseProduct(P_D[vid])).colwise().sum();
                                for (size_t p = 0; p < n_pat; ++p) {
                                    Eigen::Index ep = static_cast<Eigen::Index>(p);
                                    Scalar denom = row_buf(ep);
                                    if (denom > 0.0) {
                                        v_scaled_buf.col(ep).noalias() = (pat_weights[p] / denom) * v_msg_buf.col(ep);
                                    } else {
                                        v_scaled_buf.col(ep).setZero();
                                    }
                                }
                                Matrix4 A_vid = v_scaled_buf * D[vid].transpose();
                                dL_dt[static_cast<size_t>(vid)] = (dP_b[vid].cwiseProduct(A_vid)).sum();
                            }
                            if (has_active_below[static_cast<size_t>(vid)]) {
                                U[vid].noalias() = P_b[vid].transpose() * v_msg_buf;
                                rescale_cols(U[vid]);
                            }
                        }
                    }

                    grad.resize(static_cast<Eigen::Index>(brs.size()));
                    for (size_t i = 0; i < brs.size(); ++i) {
                        int32_t bid = brs[i];
                        Scalar t = bl[bid];
                        grad(static_cast<Eigen::Index>(i)) = -t * dL_dt[static_cast<size_t>(bid)];
                    }
                    return -total_ll;
                }
            };

            FastGTRBranchObjective obj{tree, aln, gtr, branches, leaf_to_taxon, num_nodes, num_patterns};

            Vector y(n_b), lb(n_b), ub(n_b);
            for (size_t i = 0; i < n_b; ++i) {
                Scalar t = std::clamp(tree.nodes[branches[i]].branch_length, 1e-6, 50.0);
                y(static_cast<Eigen::Index>(i)) = std::log(t);
                lb(static_cast<Eigen::Index>(i)) = -14.0;
                ub(static_cast<Eigen::Index>(i)) = 4.5;
            }

            LBFGSpp::LBFGSBParam<Scalar> opt_param;
            opt_param.m = std::max<int>(3, std::min<int>(6, static_cast<int>(n_b)));
            opt_param.epsilon = epsilon;
            opt_param.max_iterations = static_cast<int>(max_iterations);

            LBFGSpp::LBFGSBSolver<Scalar> solver(opt_param);
            Vector grad(n_b);
            Scalar best_fx = obj(y, grad);
            Vector best_y = y;
            auto tracked_obj = [&](const Vector& cur_y, Vector& cur_grad) -> Scalar {
                Scalar val = obj(cur_y, cur_grad);
                if (std::isfinite(val) && (!std::isfinite(best_fx) || val < best_fx)) {
                    best_fx = val;
                    best_y = cur_y;
                }
                return val;
            };
            Scalar fx = best_fx;
            try {
                solver.minimize(tracked_obj, y, fx, lb, ub);
                if (!std::isfinite(fx) || (std::isfinite(best_fx) && best_fx < fx)) {
                    y = best_y;
                    fx = best_fx;
                }
            } catch (...) {
                y = best_y;
                fx = best_fx;
            }

            for (size_t i = 0; i < n_b; ++i) {
                tree.nodes[branches[i]].branch_length = std::exp(y(static_cast<Eigen::Index>(i)));
            }
            return -fx;
        }

        struct GTRBranchObjective {
            const Tree& tree_ref;
            const Alignment& aln_ref;
            const GTRMatrix& gtr_ref;
            const std::vector<int32_t>& brs;
            const std::vector<size_t>& l2t;
            size_t n_nodes;
            size_t n_pat;
            std::vector<Matrix4> P_b_base;
            std::vector<Scalar> bl_base;

            GTRBranchObjective(
                const Tree& t, const Alignment& a, const GTRMatrix& g,
                const std::vector<int32_t>& b, const std::vector<size_t>& l,
                size_t nn, size_t np
            ) : tree_ref(t), aln_ref(a), gtr_ref(g), brs(b), l2t(l), n_nodes(nn), n_pat(np),
                P_b_base(nn), bl_base(nn, 0.0)
            {
                for (const auto& node : tree_ref.nodes) {
                    if (node.id != tree_ref.root_id && node.parent_id != INVALID_INDEX) {
                        int32_t bid = node.id;
                        bl_base[bid] = std::max<Scalar>(1e-6, node.branch_length);
                        P_b_base[bid] = gtr_ref.transition_matrix(bl_base[bid]);
                    }
                }
            }

            Scalar operator()(const Vector& y, Vector& grad) {
                std::vector<Matrix4> P_b = P_b_base;
                std::vector<Matrix4> dP_b(n_nodes);
                std::vector<Scalar> bl = bl_base;

                for (size_t i = 0; i < brs.size(); ++i) {
                    int32_t bid = brs[i];
                    Scalar t = std::exp(y(static_cast<Eigen::Index>(i)));
                    bl[bid] = t;
                    P_b[bid] = gtr_ref.transition_matrix(t);
                    dP_b[bid] = gtr_ref.Q * P_b[bid];
                }

                Scalar total_ll = 0.0;
                std::vector<Scalar> dL_dt(n_nodes, 0.0);
                std::vector<Scalar> pat_ll(n_pat, 0.0);
                std::vector<std::vector<Scalar>> pat_dL(n_nodes, std::vector<Scalar>(n_pat, 0.0));

                #ifdef _OPENMP
                #pragma omp parallel if(!omp_in_parallel())
                #endif
                {
                    std::vector<Vector4> node_L(n_nodes);
                    std::vector<double> node_log_scale(n_nodes, 0.0);
                    std::vector<Vector4> P_D(n_nodes);
                    std::vector<int> boost_counts(n_nodes, 0);
                    std::vector<Vector4> U(n_nodes, Vector4::Zero());
                    std::vector<Vector4> V(n_nodes, Vector4::Zero());

                    #pragma omp for schedule(static)
                    for (size_t p = 0; p < n_pat; ++p) {
                        const auto& pattern = aln_ref.patterns[p];

                        // 1. Post-order traversal (Inside pass)
                        for (int32_t nid : tree_ref.post_order) {
                            const auto& node = tree_ref.nodes[nid];
                            if (node.is_leaf) {
                                size_t t_idx = l2t[nid];
                                LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, 4, node_L[nid]);
                                node_log_scale[nid] = 0.0;
                                boost_counts[nid] = 0;
                            } else {
                                double child_scale_sum = 0.0;
                                for (int32_t cid : node.children) {
                                    P_D[cid] = P_b[cid] * node_L[cid];
                                }
                                int boost_cnt = 0;
                                const std::vector<std::array<Matrix4, 3>>* no_bridges = nullptr;
                                tree_ref.eval_internal_node_with_model(nid, P_b, gtr_ref, node_L, node_log_scale, node_L[nid], child_scale_sum, 1.0, nullptr, no_bridges, &boost_cnt);
                                boost_counts[nid] = boost_cnt;
                                node_log_scale[nid] = child_scale_sum;
                            }
                        }

                        Scalar pat_l = gtr_ref.pi.dot(node_L[tree_ref.root_id]);
                        if (pat_l > 0.0) {
                            const Scalar pw = LikelihoodEngine::pattern_weight(pattern);
                            pat_ll[p] = pw * (std::log(pat_l) + node_log_scale[tree_ref.root_id]);
                            Scalar inv_L = pw / pat_l;

                            // 2. Pre-order traversal (Outside pass)
                            U[tree_ref.root_id] = gtr_ref.pi;
                            for (auto it = tree_ref.post_order.rbegin(); it != tree_ref.post_order.rend(); ++it) {
                                int32_t uid = *it;
                                const auto& node = tree_ref.nodes[uid];
                                if (node.is_leaf) continue;

                                const double SCALER_THRESH = hyphy::core::kLikelihoodScalerThresh;
                                const double SCALER_UP = hyphy::core::kLikelihoodScalerUp;
                                const double SCALER_DOWN = hyphy::core::kLikelihoodScalerDown;
                                size_t num_children = node.children.size();
                                for (size_t i = 0; i < num_children; ++i) {
                                    int32_t vid = node.children[i];
                                    Vector4 v_msg = U[uid];
                                    int sib_boost = 0;
                                    for (size_t j = 0; j < num_children; ++j) {
                                        if (i != j) {
                                            v_msg.array() *= P_D[node.children[j]].array();
                                            double cur_max = v_msg.maxCoeff();
                                            while (cur_max < SCALER_THRESH && cur_max > 0.0) {
                                                v_msg *= SCALER_UP;
                                                cur_max *= SCALER_UP;
                                                sib_boost++;
                                            }
                                        }
                                    }
                                    int net_boost = boost_counts[uid] - sib_boost;
                                    while (net_boost > 0) {
                                        v_msg *= SCALER_UP;
                                        net_boost--;
                                    }
                                    while (net_boost < 0) {
                                        v_msg *= SCALER_DOWN;
                                        net_boost++;
                                    }
                                    V[vid] = v_msg;
                                    U[vid] = P_b[vid].transpose() * v_msg;

                                    Scalar dL = v_msg.dot(dP_b[vid] * node_L[vid]);
                                    pat_dL[vid][p] = inv_L * dL;
                                }
                            }
                        }
                    }
                }

                total_ll = LikelihoodEngine::neumaier_sum(pat_ll);
                for (int32_t bid : brs) {
                    dL_dt[bid] = LikelihoodEngine::neumaier_sum(pat_dL[bid]);
                }

                grad.resize(static_cast<Eigen::Index>(brs.size()));
                for (size_t i = 0; i < brs.size(); ++i) {
                    int32_t bid = brs[i];
                    Scalar t = bl[bid];
                    // Chain rule: d(-ln L) / dy = -t * (d ln L / dt)
                    grad(static_cast<Eigen::Index>(i)) = -t * dL_dt[bid];
                }

                return -total_ll;
            }
        };

        GTRBranchObjective obj{tree, aln, gtr, branches, leaf_to_taxon, num_nodes, num_patterns};

        Vector y(n_b), lb(n_b), ub(n_b);
        for (size_t i = 0; i < n_b; ++i) {
            Scalar t = std::clamp(tree.nodes[branches[i]].branch_length, 1e-6, 50.0);
            y(static_cast<Eigen::Index>(i)) = std::log(t);
            lb(static_cast<Eigen::Index>(i)) = -14.0; // t >= ~8e-7
            ub(static_cast<Eigen::Index>(i)) =   4.5; // t <= ~90
        }

        LBFGSpp::LBFGSBParam<Scalar> opt_param;
        opt_param.m = std::max<int>(3, std::min<int>(6, static_cast<int>(n_b)));
        opt_param.epsilon = epsilon;
        opt_param.max_iterations = static_cast<int>(max_iterations);

        LBFGSpp::LBFGSBSolver<Scalar> solver(opt_param);
        Vector grad(n_b);
        Scalar best_fx = obj(y, grad);
        Vector best_y = y;
        auto tracked_obj = [&](const Vector& cur_y, Vector& cur_grad) -> Scalar {
            Scalar val = obj(cur_y, cur_grad);
            if (std::isfinite(val) && (!std::isfinite(best_fx) || val < best_fx)) {
                best_fx = val;
                best_y = cur_y;
            }
            return val;
        };
        Scalar fx = best_fx;
        try {
            solver.minimize(tracked_obj, y, fx, lb, ub);
            if (!std::isfinite(fx) || (std::isfinite(best_fx) && best_fx < fx)) {
                y = best_y;
                fx = best_fx;
            }
        } catch (...) {
            y = best_y;
            fx = best_fx;
        }

        // Store back optimized branch lengths
        for (size_t i = 0; i < n_b; ++i) {
            tree.nodes[branches[i]].branch_length = std::exp(y(static_cast<Eigen::Index>(i)));
        }

        return -fx;
    }

    // =========================================================================
    // 2b. Optimize 5 GTR Exchangeability Rates (AC, AT, CG, CT, GT)
    // =========================================================================
    static Scalar optimize_gtr_rates(
        const Tree& tree,
        const Alignment& aln,
        GTRMatrix& gtr_model,
        GTRParameters& gtr_params
    ) {
        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
        Scalar init_ll = LikelihoodEngine::compute_gtr_log_likelihood(tree, aln, gtr_model, &leaf_to_taxon);

        auto run_brent_passes = [&](int n_passes) -> Scalar {
            auto opt_rate = [&](Scalar& r_ref) {
                auto rate_obj = [&](Scalar val) -> Scalar {
                    Scalar old_val = r_ref;
                    r_ref = val;
                    GTRMatrix temp_mat;
                    temp_mat.update(gtr_params, aln.nuc_frequencies);
                    Scalar lnl = LikelihoodEngine::compute_gtr_log_likelihood(tree, aln, temp_mat, &leaf_to_taxon);
                    r_ref = old_val;
                    return -lnl;
                };
                auto [best_r, _] = opt::Brent1D::minimize(rate_obj, 1e-4, r_ref, 30.0, 1e-3, 20);
                r_ref = best_r;
                gtr_model.update(gtr_params, aln.nuc_frequencies);
            };
            for (int pass = 0; pass < n_passes; ++pass) {
                opt_rate(gtr_params.theta_AC);
                opt_rate(gtr_params.theta_AT);
                opt_rate(gtr_params.theta_CG);
                opt_rate(gtr_params.theta_CT);
                opt_rate(gtr_params.theta_GT);
            }
            return LikelihoodEngine::compute_gtr_log_likelihood(tree, aln, gtr_model, &leaf_to_taxon);
        };

        if (!tree.bridges.empty() || aln.patterns.empty() || tree.num_nodes() == 0) {
            return run_brent_passes(2);
        }

        using Mat4X = Eigen::Matrix<Scalar, 4, Eigen::Dynamic>;
        using RowVec = Eigen::Matrix<Scalar, 1, Eigen::Dynamic>;

        const size_t n_nodes = tree.num_nodes();
        const size_t n_pat = aln.patterns.size();
        const Eigen::Index P_idx = static_cast<Eigen::Index>(n_pat);

        std::vector<Scalar> pat_weights(n_pat, 0.0);
        for (size_t p = 0; p < n_pat; ++p) {
            pat_weights[p] = LikelihoodEngine::pattern_weight(aln.patterns[p]);
        }
        std::vector<Mat4X> leaf_D(n_nodes);
        for (int32_t nid : tree.post_order) {
            if (tree.nodes[nid].is_leaf) {
                leaf_D[nid].resize(4, P_idx);
                size_t t_idx = leaf_to_taxon[nid];
                for (size_t p = 0; p < n_pat; ++p) {
                    Eigen::Index ep = static_cast<Eigen::Index>(p);
                    auto col_view = leaf_D[nid].col(ep);
                    LikelihoodEngine::init_leaf_likelihood(aln.patterns[p], t_idx, 4, col_view);
                }
            }
        }

        std::vector<Mat4X> D(n_nodes, Mat4X(4, P_idx));
        std::vector<Mat4X> P_D(n_nodes, Mat4X(4, P_idx));
        std::vector<Mat4X> U(n_nodes, Mat4X(4, P_idx));
        std::vector<double> d_sc(n_nodes * n_pat, 0.0);
        Mat4X v_msg_buf(4, P_idx);
        Mat4X v_scaled_buf(4, P_idx);
        RowVec row_buf(P_idx);

        Scalar best_ll = init_ll;
        GTRParameters best_params = gtr_params;

        auto rescale_cols = [&](Mat4X& m) {
            row_buf.noalias() = m.colwise().maxCoeff();
            for (size_t p = 0; p < n_pat; ++p) {
                Scalar mx = row_buf(static_cast<Eigen::Index>(p));
                if (mx > 0.0 && mx < 1e-100) {
                    m.col(static_cast<Eigen::Index>(p)) /= mx;
                }
            }
        };

        auto rate_lbfgs_obj = [&](const Vector& x, Vector& grad) -> Scalar {
            GTRParameters cand_p;
            cand_p.theta_AC = std::clamp<Scalar>(std::exp(x(0)), 1e-4, 30.0);
            cand_p.theta_AT = std::clamp<Scalar>(std::exp(x(1)), 1e-4, 30.0);
            cand_p.theta_CG = std::clamp<Scalar>(std::exp(x(2)), 1e-4, 30.0);
            cand_p.theta_CT = std::clamp<Scalar>(std::exp(x(3)), 1e-4, 30.0);
            cand_p.theta_GT = std::clamp<Scalar>(std::exp(x(4)), 1e-4, 30.0);

            GTRMatrix cand_gtr;
            cand_gtr.update(cand_p, aln.nuc_frequencies);

            std::vector<Matrix4> P_b(n_nodes, Matrix4::Identity());
            for (const auto& nd : tree.nodes) {
                if (nd.id != tree.root_id && nd.parent_id != INVALID_INDEX) {
                    P_b[nd.id] = cand_gtr.transition_matrix(nd.branch_length);
                }
            }

            // Inside pass
            for (int32_t nid : tree.post_order) {
                const auto& node = tree.nodes[nid];
                double* sc_nid = d_sc.data() + static_cast<size_t>(nid) * n_pat;
                if (node.is_leaf) {
                    D[nid] = leaf_D[nid];
                    if (nid != tree.root_id && node.parent_id != INVALID_INDEX) {
                        P_D[nid].noalias() = P_b[nid] * D[nid];
                    }
                } else {
                    Mat4X& d_mat = D[nid];
                    d_mat.setOnes();
                    std::fill_n(sc_nid, n_pat, 0.0);
                    for (int32_t cid : node.children) {
                        d_mat.array() *= P_D[cid].array();
                        const double* c_sc = d_sc.data() + static_cast<size_t>(cid) * n_pat;
                        for (size_t p = 0; p < n_pat; ++p) sc_nid[p] += c_sc[p];
                        row_buf.noalias() = d_mat.colwise().maxCoeff();
                        for (size_t p = 0; p < n_pat; ++p) {
                            Scalar mx = row_buf(static_cast<Eigen::Index>(p));
                            if (mx > 0.0 && mx < 1e-100) {
                                d_mat.col(static_cast<Eigen::Index>(p)) /= mx;
                                sc_nid[p] += std::log(mx);
                            }
                        }
                    }
                    if (nid != tree.root_id && node.parent_id != INVALID_INDEX) {
                        P_D[nid].noalias() = P_b[nid] * d_mat;
                    }
                }
            }

            row_buf.noalias() = cand_gtr.pi.transpose() * D[tree.root_id];
            const double* root_sc = d_sc.data() + static_cast<size_t>(tree.root_id) * n_pat;
            Scalar total_ll = 0.0;
            Scalar ll_comp = 0.0;
            for (size_t p = 0; p < n_pat; ++p) {
                Scalar pat_l = row_buf(static_cast<Eigen::Index>(p));
                Scalar pl = (pat_l > 0.0) ? (pat_weights[p] * (std::log(pat_l) + root_sc[p])) : (pat_weights[p] * (-1e20));
                LikelihoodEngine::neumaier_acc(total_ll, ll_comp, pl);
            }
            total_ll += ll_comp;

            if (total_ll > best_ll) {
                best_ll = total_ll;
                best_params = cand_p;
            }

            // Outside pass accumulating Loewner-Frechet spectral derivative M_tot = sum_b L(t_b) o (U_pi^T * A_b * V_pi^T)
            Matrix4 M_tot = Matrix4::Zero();
            const Matrix4 U_pi_T = cand_gtr.U_pi.transpose();
            const Matrix4 V_pi_T = cand_gtr.V_pi.transpose();

            U[tree.root_id].colwise() = cand_gtr.pi;
            for (auto it = tree.post_order.rbegin(); it != tree.post_order.rend(); ++it) {
                int32_t uid = *it;
                const auto& node = tree.nodes[uid];
                if (node.is_leaf) continue;
                size_t num_children = node.children.size();
                for (size_t i = 0; i < num_children; ++i) {
                    int32_t vid = node.children[i];
                    v_msg_buf = U[uid];
                    for (size_t j = 0; j < num_children; ++j) {
                        if (i != j) {
                            v_msg_buf.array() *= P_D[node.children[j]].array();
                            rescale_cols(v_msg_buf);
                        }
                    }
                    if (num_children == 1) rescale_cols(v_msg_buf);

                    row_buf.noalias() = (v_msg_buf.cwiseProduct(P_D[vid])).colwise().sum();
                    for (size_t p = 0; p < n_pat; ++p) {
                        Eigen::Index ep = static_cast<Eigen::Index>(p);
                        Scalar denom = row_buf(ep);
                        if (denom > 0.0) {
                            v_scaled_buf.col(ep).noalias() = (pat_weights[p] / denom) * v_msg_buf.col(ep);
                        } else {
                            v_scaled_buf.col(ep).setZero();
                        }
                    }
                    Matrix4 A_vid = v_scaled_buf * D[vid].transpose();
                    Matrix4 S_vid = U_pi_T * A_vid * V_pi_T;

                    Scalar tb = tree.nodes[vid].branch_length;
                    Matrix4 L_loewner;
                    for (int r = 0; r < 4; ++r) {
                        Scalar lr = cand_gtr.eigenvalues(r);
                        Scalar er = std::exp(tb * lr);
                        L_loewner(r, r) = tb * er;
                        for (int s = r + 1; s < 4; ++s) {
                            Scalar ls = cand_gtr.eigenvalues(s);
                            Scalar diff = lr - ls;
                            Scalar val;
                            if (std::abs(tb * diff) < 1e-6) {
                                Scalar l_mid = Scalar(0.5) * (lr + ls);
                                Scalar z = tb * diff;
                                val = tb * std::exp(tb * l_mid) * (Scalar(1.0) + (z * z) / Scalar(24.0));
                            } else {
                                Scalar es = std::exp(tb * ls);
                                val = (er - es) / diff;
                            }
                            L_loewner(r, s) = val;
                            L_loewner(s, r) = val;
                        }
                    }
                    M_tot.noalias() += L_loewner.cwiseProduct(S_vid);

                    if (!tree.nodes[vid].is_leaf) {
                        U[vid].noalias() = P_b[vid].transpose() * v_msg_buf;
                        rescale_cols(U[vid]);
                    }
                }
            }

            Matrix4 G_Q = V_pi_T * M_tot * U_pi_T;
            Scalar q_dot = (G_Q.cwiseProduct(cand_gtr.Q)).sum();
            const Vector4& pi = cand_gtr.pi;

            const std::array<std::pair<int, int>, 5> pairs = {{{0, 1}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
            const std::array<Scalar, 5> thetas = {
                cand_p.theta_AC, cand_p.theta_AT, cand_p.theta_CG, cand_p.theta_CT, cand_p.theta_GT
            };
            grad.resize(5);
            for (int k = 0; k < 5; ++k) {
                int a = pairs[static_cast<size_t>(k)].first;
                int b = pairs[static_cast<size_t>(k)].second;
                Scalar d_raw = pi(b) * (G_Q(a, b) - G_Q(a, a)) + pi(a) * (G_Q(b, a) - G_Q(b, b));
                Scalar dlnL_dtheta = (d_raw - Scalar(2.0) * pi(a) * pi(b) * q_dot) / cand_gtr.scale_factor;
                grad(k) = -thetas[static_cast<size_t>(k)] * dlnL_dtheta;
            }
            return -total_ll;
        };

        Vector x(5), lb(5), ub(5);
        x << std::log(std::clamp<Scalar>(gtr_params.theta_AC, 1e-4, 30.0)),
             std::log(std::clamp<Scalar>(gtr_params.theta_AT, 1e-4, 30.0)),
             std::log(std::clamp<Scalar>(gtr_params.theta_CG, 1e-4, 30.0)),
             std::log(std::clamp<Scalar>(gtr_params.theta_CT, 1e-4, 30.0)),
             std::log(std::clamp<Scalar>(gtr_params.theta_GT, 1e-4, 30.0));
        lb.setConstant(std::log(Scalar(1e-4)));
        ub.setConstant(std::log(Scalar(30.0)));

        LBFGSpp::LBFGSBParam<Scalar> param;
        param.m = 5;
        param.epsilon = 1e-4;
        param.max_iterations = 25;
        LBFGSpp::LBFGSBSolver<Scalar> solver(param);
        Scalar fx = -init_ll;
        try {
            solver.minimize(rate_lbfgs_obj, x, fx, lb, ub);
        } catch (...) {}

        if (best_ll > init_ll + 1e-6) {
            gtr_params = best_params;
            gtr_model.update(gtr_params, aln.nuc_frequencies);
            return best_ll;
        }

        // Monotonicity fallback: run 1 coordinate Brent pass if L-BFGS-B did not strictly improve
        GTRParameters pre_brent_params = gtr_params;
        Scalar brent_ll = run_brent_passes(1);
        if (brent_ll >= init_ll) {
            return brent_ll;
        }
        gtr_params = pre_brent_params;
        gtr_model.update(gtr_params, aln.nuc_frequencies);
        return init_ll;
    }

    // =========================================================================
    // 3. Dynamic Polytomy Collapse: Collapses Zero-Signal Internal Branches
    // =========================================================================
    static size_t collapse_short_branches(Tree& tree, Scalar threshold = 1e-4) {
        size_t collapsed_count = 0;
        bool changed = true;

        while (changed) {
            changed = false;
            for (auto& node : tree.nodes) {
                // Only collapse internal non-root nodes whose branch length falls below threshold
                if (!node.is_leaf && node.id != tree.root_id && node.branch_length <= threshold) {
                    int32_t u = node.id;
                    int32_t p = node.parent_id;
                    if (p == INVALID_INDEX) continue;

                    // Remove u from parent's children list
                    auto& p_children = tree.nodes[p].children;
                    p_children.erase(std::remove(p_children.begin(), p_children.end(), u), p_children.end());

                    // Adopt all of u's children under p
                    for (int32_t cid : node.children) {
                        tree.nodes[cid].parent_id = p;
                        p_children.push_back(cid);
                    }

                    // Invalidate u
                    node.children.clear();
                    node.parent_id = INVALID_INDEX;
                    node.branch_length = 0.0;

                    collapsed_count++;
                    changed = true;
                    break; // Restart loop after structural mutation
                }
            }
        }

        if (collapsed_count > 0) {
            tree.compute_post_order();
        }
        return collapsed_count;
    }

    // =========================================================================
    // 4. Directional Topological Gradient at Polytomies: "Pay Your Rent" Testing
    // =========================================================================
    static size_t resolve_polytomies_by_gradient(
        Tree& tree,
        const Alignment& aln,
        const GTRMatrix& gtr,
        Scalar gradient_threshold = 2.0
    ) {
        size_t resolved_count = 0;
        size_t num_nodes = tree.num_nodes();
        size_t num_patterns = aln.patterns.size();
        if (num_nodes == 0 || num_patterns == 0) return 0;
        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);

        // Precompute P for current branch lengths
        std::vector<Matrix4> P_b(num_nodes, Matrix4::Identity());
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                P_b[node.id] = gtr.transition_matrix(node.branch_length);
            }
        }

        // Find internal nodes with >= 3 children (polytomies)
        std::vector<int32_t> polytomies;
        for (const auto& node : tree.nodes) {
            if (!node.is_leaf && node.children.size() >= 3) {
                polytomies.push_back(node.id);
            }
        }

        if (polytomies.empty()) return 0;

        using Mat4X = Eigen::Matrix<Scalar, 4, Eigen::Dynamic>;
        using RowVec = Eigen::Matrix<Scalar, 1, Eigen::Dynamic>;
        const Eigen::Index P_idx = static_cast<Eigen::Index>(num_patterns);

        std::vector<Scalar> pat_weights(num_patterns, 0.0);
        for (size_t p = 0; p < num_patterns; ++p) {
            pat_weights[p] = LikelihoodEngine::pattern_weight(aln.patterns[p]);
        }

        std::vector<Mat4X> D_mat(num_nodes, Mat4X::Ones(4, P_idx));
        std::vector<Mat4X> P_D_mat(num_nodes, Mat4X::Ones(4, P_idx));
        std::vector<Mat4X> U_mat(num_nodes, Mat4X::Zero(4, P_idx));
        std::vector<Mat4X> V_mat(num_nodes, Mat4X::Zero(4, P_idx));
        RowVec row_buf(P_idx);

        auto rescale_cols = [&](Mat4X& m) {
            row_buf.noalias() = m.colwise().maxCoeff();
            for (size_t p = 0; p < num_patterns; ++p) {
                Scalar mx = row_buf(static_cast<Eigen::Index>(p));
                if (mx > 0.0 && mx < 1e-100) {
                    m.col(static_cast<Eigen::Index>(p)) /= mx;
                }
            }
        };

        auto recompute_io = [&]() {
            D_mat.resize(num_nodes, Mat4X::Ones(4, P_idx));
            P_D_mat.resize(num_nodes, Mat4X::Ones(4, P_idx));
            U_mat.resize(num_nodes, Mat4X::Zero(4, P_idx));
            V_mat.resize(num_nodes, Mat4X::Zero(4, P_idx));

            for (int32_t nid : tree.post_order) {
                const auto& node = tree.nodes[nid];
                if (node.is_leaf) {
                    size_t t_idx = leaf_to_taxon[nid];
                    Mat4X& dm = D_mat[nid];
                    for (size_t p = 0; p < num_patterns; ++p) {
                        Eigen::Index ep = static_cast<Eigen::Index>(p);
                        auto col_view = dm.col(ep);
                        LikelihoodEngine::init_leaf_likelihood(aln.patterns[p], t_idx, 4, col_view);
                    }
                    if (nid != tree.root_id && node.parent_id != INVALID_INDEX) {
                        P_D_mat[nid].noalias() = P_b[nid] * dm;
                    }
                } else {
                    Mat4X& dm = D_mat[nid];
                    dm.setOnes();
                    for (int32_t cid : node.children) {
                        dm.array() *= P_D_mat[cid].array();
                        rescale_cols(dm);
                    }
                    if (nid != tree.root_id && node.parent_id != INVALID_INDEX) {
                        P_D_mat[nid].noalias() = P_b[nid] * dm;
                    }
                }
            }

            U_mat[tree.root_id].colwise() = gtr.pi;
            Mat4X v_msg(4, P_idx);
            for (auto it = tree.post_order.rbegin(); it != tree.post_order.rend(); ++it) {
                int32_t uid = *it;
                const auto& node = tree.nodes[uid];
                if (node.is_leaf) continue;
                size_t num_children = node.children.size();
                for (size_t i = 0; i < num_children; ++i) {
                    int32_t vid = node.children[i];
                    v_msg = U_mat[uid];
                    for (size_t j = 0; j < num_children; ++j) {
                        if (i != j) {
                            v_msg.array() *= P_D_mat[node.children[j]].array();
                            rescale_cols(v_msg);
                        }
                    }
                    if (num_children == 1) rescale_cols(v_msg);
                    V_mat[vid] = v_msg;
                    U_mat[vid].noalias() = P_b[vid].transpose() * v_msg;
                    rescale_cols(U_mat[vid]);
                }
            }
        };

        bool io_dirty = true;
        Mat4X pref_i(4, P_idx), mid_ij(4, P_idx), D_pair(4, P_idx), V_pair(4, P_idx), QD_pair(4, P_idx);
        RowVec denom_row(P_idx), num_row(P_idx);

        for (size_t poly_idx = 0; poly_idx < polytomies.size(); ++poly_idx) {
            int32_t poly_id = polytomies[poly_idx];
            const std::vector<int32_t> p_children = tree.nodes[poly_id].children;
            size_t k = p_children.size();
            if (k < 3) continue;

            if (io_dirty) {
                recompute_io();
                io_dirty = false;
            }

            Mat4X V_poly(4, P_idx);
            if (poly_id == tree.root_id) {
                V_poly.colwise() = gtr.pi;
            } else {
                V_poly = V_mat[poly_id];
            }

            // Precompute O(k * P) suffix products across p_children for O(k^2 * P) pair scoring
            std::vector<Mat4X> suff(k + 1, Mat4X::Ones(4, P_idx));
            for (size_t m = k; m > 0; --m) {
                suff[m - 1] = suff[m].cwiseProduct(P_D_mat[p_children[m - 1]]);
                rescale_cols(suff[m - 1]);
            }

            Scalar best_grad = -1e9;
            size_t best_i = 0, best_j = 1;

            pref_i = V_poly;
            for (size_t i = 0; i < k; ++i) {
                int32_t ci = p_children[i];
                if (i > 0) {
                    pref_i.array() *= P_D_mat[p_children[i - 1]].array();
                    rescale_cols(pref_i);
                }
                mid_ij = pref_i;
                for (size_t j = i + 1; j < k; ++j) {
                    int32_t cj = p_children[j];
                    if (j > i + 1) {
                        mid_ij.array() *= P_D_mat[p_children[j - 1]].array();
                        rescale_cols(mid_ij);
                    }
                    V_pair.noalias() = mid_ij.cwiseProduct(suff[j + 1]);
                    D_pair.noalias() = P_D_mat[ci].cwiseProduct(P_D_mat[cj]);
                    QD_pair.noalias() = gtr.Q * D_pair;

                    denom_row.noalias() = V_pair.cwiseProduct(D_pair).colwise().sum();
                    num_row.noalias() = V_pair.cwiseProduct(QD_pair).colwise().sum();
                    Scalar sum_grad = 0.0, comp_grad = 0.0;
                    for (size_t p = 0; p < num_patterns; ++p) {
                        Eigen::Index ep = static_cast<Eigen::Index>(p);
                        if (denom_row(ep) <= 0.0) continue;
                        Scalar g_p = pat_weights[p] * (num_row(ep) / denom_row(ep));
                        LikelihoodEngine::neumaier_acc(sum_grad, comp_grad, g_p);
                    }
                    Scalar pair_grad = sum_grad + comp_grad;
                    if (pair_grad > best_grad) {
                        best_grad = pair_grad;
                        best_i = i;
                        best_j = j;
                    }
                }
            }

            // If the best directional gradient exceeds threshold, resolve the pair!
            if (best_grad > gradient_threshold) {
                int32_t ci = p_children[best_i];
                int32_t cj = p_children[best_j];

                // Create new internal node grouping (ci, cj)
                int32_t new_id = static_cast<int32_t>(tree.nodes.size());
                TreeNode new_node;
                new_node.id = new_id;
                new_node.name = "Resolved_" + std::to_string(new_id);
                new_node.parent_id = poly_id;
                new_node.children = {ci, cj};
                new_node.branch_length = 0.01;
                tree.nodes.push_back(std::move(new_node));

                tree.nodes[ci].parent_id = new_id;
                tree.nodes[cj].parent_id = new_id;

                // Replace ci and cj in poly_id's children with new_id
                auto& p_ch = tree.nodes[poly_id].children;
                p_ch.erase(std::remove(p_ch.begin(), p_ch.end(), ci), p_ch.end());
                p_ch.erase(std::remove(p_ch.begin(), p_ch.end(), cj), p_ch.end());
                p_ch.push_back(new_id);

                // Keep working buffers and post-order synchronized for subsequent polytomies in this pass
                num_nodes = tree.num_nodes();
                P_b.push_back(gtr.transition_matrix(0.01));
                leaf_to_taxon.resize(num_nodes, static_cast<size_t>(-1));
                tree.compute_post_order();
                io_dirty = true;

                resolved_count++;
            }
        }

        return resolved_count;
    }

    // =========================================================================
    // 4b. Topological Rearrangement via Ohmic Resistance-Bounded SPR & Port Grounding
    // =========================================================================
    struct TreeEulerTour {
        std::vector<uint32_t> tin;
        std::vector<uint32_t> tout;
        std::vector<uint32_t> leaf_start;
        std::vector<uint32_t> leaf_count;
        std::vector<size_t> euler_leaves;
        size_t num_nodes = 0;

        static TreeEulerTour build(const Tree& tree, const Alignment* aln = nullptr) {
            TreeEulerTour t;
            t.num_nodes = tree.nodes.size();
            t.tin.assign(t.num_nodes, 1);
            t.tout.assign(t.num_nodes, 0);
            t.leaf_start.assign(t.num_nodes, 0);
            t.leaf_count.assign(t.num_nodes, 0);
            if (t.num_nodes == 0 || tree.root_id == INVALID_INDEX ||
                static_cast<size_t>(tree.root_id) >= t.num_nodes) {
                return t;
            }
            if (aln != nullptr) {
                t.euler_leaves.reserve(aln->num_taxa);
            }

            uint32_t timer = 1;
            struct Frame {
                int32_t nid;
                size_t child_idx;
            };
            std::vector<Frame> stack;
            stack.reserve(t.num_nodes);
            stack.push_back({tree.root_id, 0});
            t.tin[tree.root_id] = timer++;
            t.leaf_start[tree.root_id] = 0;

            while (!stack.empty()) {
                Frame& fr = stack.back();
                int32_t u = fr.nid;
                const auto& node = tree.nodes[u];
                if (node.is_leaf) {
                    if (aln != nullptr) {
                        size_t tid = LikelihoodEngine::find_taxon_index(*aln, node.name);
                        if (tid < aln->num_taxa) {
                            t.euler_leaves.push_back(tid);
                        }
                    }
                    t.leaf_count[u] = static_cast<uint32_t>(t.euler_leaves.size()) - t.leaf_start[u];
                    t.tout[u] = timer - 1;
                    stack.pop_back();
                } else if (fr.child_idx < node.children.size()) {
                    int32_t c = node.children[fr.child_idx++];
                    if (c >= 0 && static_cast<size_t>(c) < t.num_nodes) {
                        t.tin[c] = timer++;
                        t.leaf_start[c] = static_cast<uint32_t>(t.euler_leaves.size());
                        stack.push_back({c, 0});
                    }
                } else {
                    t.leaf_count[u] = static_cast<uint32_t>(t.euler_leaves.size()) - t.leaf_start[u];
                    t.tout[u] = timer - 1;
                    stack.pop_back();
                }
            }
            return t;
        }

        bool is_reachable(int32_t u) const {
            return u >= 0 && static_cast<size_t>(u) < num_nodes &&
                   tin[static_cast<size_t>(u)] <= tout[static_cast<size_t>(u)];
        }

        bool is_in_subtree(int32_t query, int32_t root) const {
            if (query < 0 || root < 0 ||
                static_cast<size_t>(query) >= num_nodes ||
                static_cast<size_t>(root) >= num_nodes) {
                return false;
            }
            uint32_t qt = tin[static_cast<size_t>(query)];
            uint32_t rt_in = tin[static_cast<size_t>(root)];
            uint32_t rt_out = tout[static_cast<size_t>(root)];
            return qt >= rt_in && qt <= rt_out && rt_in <= rt_out;
        }

        const size_t* leaves_data(int32_t u) const {
            if (u < 0 || static_cast<size_t>(u) >= num_nodes) return nullptr;
            return euler_leaves.data() + leaf_start[static_cast<size_t>(u)];
        }

        size_t num_leaves(int32_t u) const {
            if (u < 0 || static_cast<size_t>(u) >= num_nodes) return 0;
            return leaf_count[static_cast<size_t>(u)];
        }
    };

    static bool is_in_subtree(const Tree& tree, int32_t query, int32_t root) {
        if (query == root) return true;
        int32_t curr = query;
        size_t depth = 0;
        size_t max_depth = tree.nodes.size();
        while (curr != INVALID_INDEX && depth < max_depth) {
            if (curr == root) return true;
            curr = tree.nodes[curr].parent_id;
            depth++;
        }
        return false;
    }

    struct PortRegroundResult {
        Tree tree;
        std::vector<int32_t> affected_branches;
    };

    // Native Ohmic Operator: Re-grounds a subtree C_u (currently attached to p_u = parent(u))
    // by sliding its external attachment port from u to an internal node x strictly inside C_u,
    // reversing the parent-child orientation along the internal path u <-> ... <-> x.
    static std::optional<PortRegroundResult> reground_subtree_at_internal_port(
        const Tree& orig,
        int32_t u,
        int32_t x
    ) {
        if (u == orig.root_id || u == INVALID_INDEX || x == INVALID_INDEX || u == x) return std::nullopt;
        if (orig.nodes[x].is_leaf) return std::nullopt;
        if (!is_in_subtree(orig, x, u)) return std::nullopt;

        int32_t p_u = orig.nodes[u].parent_id;
        if (p_u == INVALID_INDEX) return std::nullopt;

        // Collect path from u down to x: path[0] = u, path[1] = ..., path[k] = x
        std::vector<int32_t> path;
        int32_t curr = x;
        while (curr != INVALID_INDEX) {
            path.push_back(curr);
            if (curr == u) break;
            curr = orig.nodes[curr].parent_id;
        }
        if (path.empty() || path.back() != u || path.size() < 2) return std::nullopt;
        std::reverse(path.begin(), path.end()); // Now path[0] == u, path.back() == x

        Tree tree = orig;
        Scalar old_tu = std::max<Scalar>(1e-4, orig.nodes[u].branch_length);

        // Save original edge lengths along the path: edge_len[i] is branch length of path[i] (edge path[i-1] -> path[i])
        std::vector<Scalar> edge_len(path.size(), 0.0);
        for (size_t i = 1; i < path.size(); ++i) {
            edge_len[i] = std::max<Scalar>(1e-4, orig.nodes[path[i]].branch_length);
        }

        // Reverse edges along the path: for i = 0 .. k-1, path[i] becomes a child of path[i+1]
        for (size_t i = 0; i + 1 < path.size(); ++i) {
            int32_t parent_old = path[i];
            int32_t child_old = path[i + 1];

            // Remove child_old from parent_old.children
            auto& ch_list = tree.nodes[parent_old].children;
            ch_list.erase(std::remove(ch_list.begin(), ch_list.end(), child_old), ch_list.end());

            // Add parent_old to child_old.children
            tree.nodes[child_old].children.push_back(parent_old);
            tree.nodes[parent_old].parent_id = child_old;
            tree.nodes[parent_old].branch_length = edge_len[i + 1];
        }

        // Attach x directly to p_u in place of u
        auto& pu_ch = tree.nodes[p_u].children;
        for (size_t i = 0; i < pu_ch.size(); ++i) {
            if (pu_ch[i] == u) {
                pu_ch[i] = x;
                break;
            }
        }
        tree.nodes[x].parent_id = p_u;
        tree.nodes[x].branch_length = std::max<Scalar>(1e-4, 0.5 * old_tu);

        std::vector<int32_t> raw_affected;
        raw_affected.push_back(x);
        for (int32_t c : tree.nodes[x].children) raw_affected.push_back(c);

        if (tree.nodes[u].children.size() == 1) {
            int32_t s = tree.nodes[u].children[0];
            int32_t p_new = tree.nodes[u].parent_id; // which is path[1]
            auto& pnew_ch = tree.nodes[p_new].children;
            for (size_t i = 0; i < pnew_ch.size(); ++i) {
                if (pnew_ch[i] == u) {
                    pnew_ch[i] = s;
                    break;
                }
            }
            tree.nodes[s].parent_id = p_new;
            tree.nodes[s].branch_length += tree.nodes[u].branch_length;
            tree.nodes[u].children.clear();
            tree.nodes[u].parent_id = INVALID_INDEX;
            tree.nodes[u].branch_length = 0.0;
            raw_affected.push_back(s);
        }

        for (size_t i = 0; i < path.size(); ++i) {
            raw_affected.push_back(path[i]);
        }

        std::vector<int32_t> affected;
        for (int32_t nid : raw_affected) {
            if (nid >= 0 && static_cast<size_t>(nid) < tree.nodes.size() &&
                nid != tree.root_id && tree.nodes[nid].parent_id != INVALID_INDEX) {
                affected.push_back(nid);
            }
        }
        std::sort(affected.begin(), affected.end());
        affected.erase(std::unique(affected.begin(), affected.end()), affected.end());

        tree.compute_post_order();
        if (tree.post_order.empty()) return std::nullopt;
        for (int32_t nid : tree.post_order) {
            if (nid < 0 || static_cast<size_t>(nid) >= tree.nodes.size()) return std::nullopt;
        }
        return PortRegroundResult{std::move(tree), std::move(affected)};
    }

    // Native Ohmic Operator: Sweeps internal clades C_u and slides their entry port to the
    // internal node x in C_u that minimizes effective resistance / maximizes GTR log-likelihood.
    static size_t run_ohmic_port_regrounding(
        Tree& tree,
        const Alignment& aln,
        const GTRMatrix& gtr,
        const Matrix& Omega,
        size_t max_ports_per_clade = 6
    ) {
        size_t accepted_regroundings = 0;
        size_t N = aln.num_taxa;
        if (N < 5) return 0;

        Scalar current_best_ll = LikelihoodEngine::compute_gtr_log_likelihood(tree, aln, gtr);

        TreeEulerTour tour = TreeEulerTour::build(tree, &aln);

        std::vector<int32_t> internal_clades;
        for (const auto& node : tree.nodes) {
            if (!node.is_leaf && node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                if (tour.num_leaves(node.id) >= 4) {
                    internal_clades.push_back(node.id);
                }
            }
        }

        // Prioritize clades with higher Ohmic tension (longer subtending branch or larger clade)
        std::sort(internal_clades.begin(), internal_clades.end(), [&](int32_t a, int32_t b) {
            return tree.nodes[a].branch_length > tree.nodes[b].branch_length;
        });

        for (int32_t u : internal_clades) {
            if (u < 0 || static_cast<size_t>(u) >= tree.nodes.size()) continue;
            if (tree.nodes[u].is_leaf || tree.nodes[u].parent_id == INVALID_INDEX || u == tree.root_id) continue;
            // Verify u is still reachable from root_id
            if (!tour.is_reachable(u)) continue;
            size_t n_leaves_u = tour.num_leaves(u);
            if (n_leaves_u < 4) continue;
            const size_t* leaves_u_ptr = tour.leaves_data(u);

            // Identify external reference leaves (prefer sibling leaves of u, else all outside leaves)
            std::vector<uint8_t> in_u(N, 0);
            for (size_t idx = 0; idx < n_leaves_u; ++idx) {
                size_t lu = leaves_u_ptr[idx];
                if (lu < N) in_u[lu] = 1;
            }

            std::vector<size_t> ext_leaves;
            int32_t p_u = tree.nodes[u].parent_id;
            if (p_u != INVALID_INDEX && p_u >= 0 && static_cast<size_t>(p_u) < tree.nodes.size()) {
                const size_t* lp_ptr = tour.leaves_data(p_u);
                size_t lp_n = tour.num_leaves(p_u);
                for (size_t idx = 0; idx < lp_n; ++idx) {
                    size_t lp = lp_ptr[idx];
                    if (lp < N && !in_u[lp]) ext_leaves.push_back(lp);
                }
            }
            if (ext_leaves.empty()) {
                for (size_t i = 0; i < N; ++i) {
                    if (!in_u[i]) ext_leaves.push_back(i);
                }
            }
            if (ext_leaves.empty()) continue;

            // Collect all internal nodes strictly inside C_u and rank by minimum resistance to ext_leaves
            struct PortCandidate {
                int32_t x;
                Scalar score;
            };
            std::vector<PortCandidate> ports;
            auto collect_internal = [&](int32_t nid, auto& self) -> void {
                for (int32_t c : tree.nodes[nid].children) {
                    if (c == INVALID_INDEX || static_cast<size_t>(c) >= tree.nodes.size()) continue;
                    size_t nc = tour.num_leaves(c);
                    if (!tree.nodes[c].is_leaf && nc > 0) {
                        const size_t* lc_ptr = tour.leaves_data(c);
                        Scalar min_r = 1e9;
                        Scalar sum_r = 0.0;
                        size_t cnt = 0;
                        size_t step_c = std::max<size_t>(1, nc / 4);
                        size_t step_e = std::max<size_t>(1, ext_leaves.size() / 6);
                        for (size_t ic = 0; ic < nc; ic += step_c) {
                            size_t lc = lc_ptr[ic];
                            for (size_t ie = 0; ie < ext_leaves.size(); ie += step_e) {
                                size_t le = ext_leaves[ie];
                                Scalar r = Omega(static_cast<Eigen::Index>(lc), static_cast<Eigen::Index>(le));
                                if (r < min_r) min_r = r;
                                sum_r += r;
                                cnt++;
                            }
                        }
                        Scalar mean_r = (cnt > 0) ? (sum_r / static_cast<Scalar>(cnt)) : min_r;
                        ports.push_back({c, 0.8 * min_r + 0.2 * mean_r});
                        self(c, self);
                    }
                }
            };
            collect_internal(u, collect_internal);
            if (ports.empty()) continue;

            std::sort(ports.begin(), ports.end(), [](const auto& a, const auto& b) {
                return a.score < b.score;
            });

            size_t limit = std::min(ports.size(), max_ports_per_clade);
            for (size_t i = 0; i < limit; ++i) {
                int32_t x = ports[i].x;
                auto maybe_reg = reground_subtree_at_internal_port(tree, u, x);
                if (!maybe_reg.has_value()) continue;

                Tree cand_tree = std::move(maybe_reg->tree);
                auto& aff = maybe_reg->affected_branches;
                Scalar cand_ll = optimize_branches_gtr(cand_tree, aln, gtr, 4, 1e-2, &aff);

                if (cand_ll > current_best_ll + 0.05) {
                    current_best_ll = cand_ll;
                    tree = std::move(cand_tree);
                    tour = TreeEulerTour::build(tree, &aln);
                    accepted_regroundings++;
                    break;
                }
            }
        }

        return accepted_regroundings;
    }

    struct SPRMoveResult {
        Tree tree;
        int32_t u;
        int32_t v;
        int32_t w;
        int32_t s;
    };

    static std::optional<SPRMoveResult> apply_spr_move(
        const Tree& orig,
        int32_t u,
        int32_t v,
        bool reuse_collapsed_parent = true
    ) {
        if (u == orig.root_id || v == orig.root_id) return std::nullopt;
        if (is_in_subtree(orig, v, u)) return std::nullopt;

        int32_t p = orig.nodes[u].parent_id;
        if (p == INVALID_INDEX) return std::nullopt;
        if (v == p) return std::nullopt;

        for (int32_t sib : orig.nodes[p].children) {
            if (sib == v) return std::nullopt; // Sibling regraft is trivial / NNI
        }

        Tree tree = orig;
        int32_t s = INVALID_INDEX;

        // Step 1: Prune u from p
        auto& p_ch = tree.nodes[p].children;
        p_ch.erase(std::remove(p_ch.begin(), p_ch.end(), u), p_ch.end());

        // Handle parent collapse if p has only 1 child left
        if (p_ch.size() == 1) {
            s = p_ch[0];
            int32_t gp = tree.nodes[p].parent_id;
            if (p == tree.root_id) {
                tree.root_id = s;
                tree.nodes[s].parent_id = INVALID_INDEX;
            } else {
                auto& gp_ch = tree.nodes[gp].children;
                for (size_t i = 0; i < gp_ch.size(); ++i) {
                    if (gp_ch[i] == p) {
                        gp_ch[i] = s;
                        break;
                    }
                }
                tree.nodes[s].parent_id = gp;
                tree.nodes[s].branch_length += tree.nodes[p].branch_length;
            }
            tree.nodes[p].children.clear();
            tree.nodes[p].parent_id = INVALID_INDEX;
        }

        // Step 2: Regraft u onto branch leading to v (bisecting edge (pv, v))
        int32_t pv = tree.nodes[v].parent_id;
        if (pv == INVALID_INDEX) return std::nullopt;

        int32_t w = -1;
        if (reuse_collapsed_parent && tree.nodes[p].parent_id == INVALID_INDEX && tree.nodes[p].children.empty() && p != tree.root_id) {
            w = p; // Reuse detached node
        } else {
            w = static_cast<int32_t>(tree.nodes.size());
            TreeNode new_w;
            new_w.id = w;
            tree.nodes.push_back(std::move(new_w));
        }

        std::string cand_name = "SPR_Node_" + std::to_string(w);
        int suffix = 1;
        auto name_exists = [&](const std::string& nm) {
            for (const auto& nd : tree.nodes) {
                if (nd.id != w && nd.name == nm) return true;
            }
            return false;
        };
        while (name_exists(cand_name)) {
            cand_name = "SPR_Node_" + std::to_string(w) + "_" + std::to_string(++suffix);
        }
        tree.nodes[w].name = cand_name;
        tree.nodes[w].is_leaf = false;
        tree.nodes[w].parent_id = pv;
        tree.nodes[w].children = {v, u};

        auto& pv_ch = tree.nodes[pv].children;
        for (size_t i = 0; i < pv_ch.size(); ++i) {
            if (pv_ch[i] == v) {
                pv_ch[i] = w;
                break;
            }
        }

        Scalar old_tv = std::max<Scalar>(1e-4, tree.nodes[v].branch_length);
        tree.nodes[w].branch_length = 0.5 * old_tv;
        tree.nodes[v].branch_length = 0.5 * old_tv;
        tree.nodes[v].parent_id = w;
        tree.nodes[u].parent_id = w;

        tree.compute_post_order();
        return SPRMoveResult{std::move(tree), u, v, w, s};
    }

    static size_t run_resistance_bounded_spr(
        Tree& tree,
        const Alignment& aln,
        GTRMatrix& gtr,
        size_t max_rounds = 4,
        size_t max_candidates = 16,
        const Matrix* precomputed_tn93 = nullptr
    ) {
        size_t accepted_moves = 0;
        size_t N = aln.num_taxa;
        if (N < 4) return 0;

        // Compute N x N Foster effective resistance matrix Omega (reuse TN93 distances if provided)
        Matrix local_D;
        const Matrix& D = (precomputed_tn93 != nullptr &&
                           precomputed_tn93->rows() == static_cast<Eigen::Index>(N) &&
                           precomputed_tn93->cols() == static_cast<Eigen::Index>(N))
            ? *precomputed_tn93
            : (local_D = NeighborJoining::compute_tn93_distances(aln));
        Scalar sigma = 0.05;
        std::vector<Scalar> p_d;
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = i + 1; j < N; ++j) {
                if (D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) > 1e-5) {
                    p_d.push_back(D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)));
                }
            }
        }
        if (!p_d.empty()) {
            std::sort(p_d.begin(), p_d.end());
            sigma = std::clamp(p_d[p_d.size() / 2], 1e-4, 5.0);
        }

        Matrix W = Matrix::Zero(N, N);
        Vector deg = Vector::Zero(N);
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = i + 1; j < N; ++j) {
                Scalar w = std::exp(-D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) / sigma);
                W(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) = w;
                W(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(i)) = w;
                deg(static_cast<Eigen::Index>(i)) += w;
                deg(static_cast<Eigen::Index>(j)) += w;
            }
        }
        Vector inv_sqrt_deg(N);
        Vector sqrt_deg(N);
        for (size_t i = 0; i < N; ++i) {
            Scalar di = deg(static_cast<Eigen::Index>(i));
            inv_sqrt_deg(static_cast<Eigen::Index>(i)) = (di > 1e-12) ? (1.0 / std::sqrt(di)) : 1.0;
            sqrt_deg(static_cast<Eigen::Index>(i)) = (di > 1e-12) ? std::sqrt(di) : 1.0;
        }
        Vector u0 = sqrt_deg;
        Scalar u0_norm = u0.norm();
        if (u0_norm > 0.0) u0 /= u0_norm;

        Matrix L_norm = Matrix::Identity(N, N);
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < N; ++j) {
                if (i != j) {
                    L_norm(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) =
                        -W(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) *
                         inv_sqrt_deg(static_cast<Eigen::Index>(i)) * inv_sqrt_deg(static_cast<Eigen::Index>(j));
                }
            }
        }

        Matrix L_pinv = Matrix::Zero(N, N);
        OhmicNetwork::compute_connected_laplacian_pinv(L_norm, L_pinv, &u0);

        Matrix Omega = Matrix::Zero(N, N);
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = 0; j < N; ++j) {
                Omega(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) =
                    (i == j) ? 0.0 : std::max<Scalar>(0.0,
                        L_pinv(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(i)) +
                        L_pinv(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(j)) -
                        2.0 * L_pinv(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)));
            }
        }

        Scalar current_best_ll = LikelihoodEngine::compute_gtr_log_likelihood(tree, aln, gtr);

        for (size_t round = 0; round < max_rounds; ++round) {
            bool improved_in_round = false;

            // Phase A: Native Ohmic Port-Regrounding (relaxes inverted clades by sliding entry ports)
            size_t regrounded = run_ohmic_port_regrounding(tree, aln, gtr, Omega, 6);
            if (regrounded > 0) {
                accepted_moves += regrounded;
                improved_in_round = true;
                current_best_ll = optimize_branches_gtr(tree, aln, gtr, 10, 1e-3);
            }

            // Single linear Euler tour to provide O(1) subtree checks & contiguous leaf slices
            TreeEulerTour tour = TreeEulerTour::build(tree, &aln);

            // Snapshot candidate nodes to avoid iterator invalidation during structural SPR updates
            std::vector<int32_t> candidate_nodes;
            candidate_nodes.reserve(tree.nodes.size());
            for (const auto& node : tree.nodes) {
                if (node.id != tree.root_id && node.id != INVALID_INDEX) {
                    candidate_nodes.push_back(node.id);
                }
            }

            for (int32_t u : candidate_nodes) {
                if (u < 0 || static_cast<size_t>(u) >= tree.nodes.size()) continue;
                size_t nu = tour.num_leaves(u);
                if (tree.nodes[u].parent_id == INVALID_INDEX || nu == 0) continue;

                const size_t* lu_ptr = tour.leaves_data(u);

                struct TargetCandidate {
                    int32_t v;
                    Scalar score;
                    int32_t parent_id;
                };
                std::vector<TargetCandidate> all_candidates;

                for (const auto& v_node : tree.nodes) {
                    int32_t v = v_node.id;
                    if (v == tree.root_id || v == INVALID_INDEX || v == u) continue;
                    size_t nv = tour.num_leaves(v);
                    if (nv == 0) continue;
                    if (tour.is_in_subtree(v, u)) continue;

                    const size_t* lv_ptr = tour.leaves_data(v);
                    Scalar min_r = 1e9;
                    Scalar sum_r = 0.0;
                    size_t count_r = 0;
                    size_t step_u = std::max<size_t>(1, nu / 3);
                    size_t step_v = std::max<size_t>(1, nv / 3);
                    for (size_t iu = 0; iu < nu; iu += step_u) {
                        size_t lu = lu_ptr[iu];
                        for (size_t iv = 0; iv < nv; iv += step_v) {
                            size_t lv = lv_ptr[iv];
                            if (lu < N && lv < N) {
                                Scalar r = Omega(static_cast<Eigen::Index>(lu), static_cast<Eigen::Index>(lv));
                                if (r < min_r) min_r = r;
                                sum_r += r;
                                count_r++;
                            }
                        }
                    }
                    Scalar mean_r = (count_r > 0) ? (sum_r / static_cast<Scalar>(count_r)) : min_r;
                    Scalar composite_r = 0.7 * min_r + 0.3 * mean_r;
                    all_candidates.push_back({v, composite_r, v_node.parent_id});
                }

                std::sort(all_candidates.begin(), all_candidates.end(), [](const auto& a, const auto& b) {
                    return a.score < b.score;
                });

                // Multi-level Ohmic Radius Selection:
                // Tier 1: immediate low-resistance neighbors
                // Tier 2: diverse clade/parent bridges
                std::vector<int32_t> selected_targets;
                std::unordered_set<int32_t> seen_targets;
                std::unordered_map<int32_t, size_t> parent_counts;

                for (const auto& cand : all_candidates) {
                    if (selected_targets.size() >= max_candidates) break;
                    if (parent_counts[cand.parent_id] < 2 || selected_targets.size() < 6) {
                        selected_targets.push_back(cand.v);
                        seen_targets.insert(cand.v);
                        parent_counts[cand.parent_id]++;
                    }
                }

                for (const auto& cand : all_candidates) {
                    if (selected_targets.size() >= max_candidates) break;
                    if (seen_targets.find(cand.v) == seen_targets.end()) {
                        selected_targets.push_back(cand.v);
                        seen_targets.insert(cand.v);
                    }
                }

                for (int32_t v : selected_targets) {
                    auto maybe_res = apply_spr_move(tree, u, v);
                    if (!maybe_res.has_value()) continue;

                    Tree cand_tree = std::move(maybe_res->tree);
                    int32_t w = maybe_res->w;
                    int32_t s = maybe_res->s;

                    // Incident branches to optimize: {u, v, w} + optionally {s}
                    std::vector<int32_t> local_brs = {u, v, w};
                    if (s != INVALID_INDEX && s != cand_tree.root_id && cand_tree.nodes[s].parent_id != INVALID_INDEX) {
                        local_brs.push_back(s);
                    }

                    // Ultra-fast 3/4-branch polish (2 iterations of L-BFGS with exact analytic gradients)
                    Scalar cand_ll = optimize_branches_gtr(cand_tree, aln, gtr, 2, 1e-2, &local_brs);

                    if (cand_ll > current_best_ll + 0.05) {
                        current_best_ll = cand_ll;
                        tree = std::move(cand_tree);
                        tour = TreeEulerTour::build(tree, &aln);
                        accepted_moves++;
                        improved_in_round = true;
                        break; // Move accepted for node u; advance to next u
                    }
                }
            }

            if (improved_in_round) {
                // Synchronize all tree branches after an active SPR round
                current_best_ll = optimize_branches_gtr(tree, aln, gtr, 15, 1e-3);
            } else {
                break; // Converged
            }
        }

        return accepted_moves;
    }

    // =========================================================================
    // 4c. Ohmic Divide-and-Conquer: Subtree Extraction, Parallel Search & Stitch
    // =========================================================================
    static std::vector<std::string> get_subtree_leaf_names(const Tree& tree, int32_t nid) {
        std::vector<std::string> names;
        auto dfs = [&](int32_t u, auto& self) -> void {
            if (tree.nodes[u].is_leaf) {
                names.push_back(tree.nodes[u].name);
            } else {
                for (int32_t c : tree.nodes[u].children) {
                    self(c, self);
                }
            }
        };
        dfs(nid, dfs);
        return names;
    }

    static std::string subtree_to_newick(
        const Tree& tree,
        int32_t nid,
        bool include_branch_lengths = true
    ) {
        auto write_node = [&](auto& self, int32_t u) -> std::string {
            const auto& node = tree.nodes[u];
            std::string res;
            if (!node.children.empty()) {
                res += "(";
                for (size_t i = 0; i < node.children.size(); ++i) {
                    if (i > 0) res += ",";
                    res += self(self, node.children[i]);
                }
                res += ")";
            }
            res += Tree::quote_newick_label(node.name);
            if (include_branch_lengths && u != nid) {
                std::ostringstream ss;
                ss << ":" << std::setprecision(8) << node.branch_length;
                res += ss.str();
            }
            return res;
        };
        return write_node(write_node, nid) + ";";
    }

    static std::vector<int32_t> identify_ohmic_islands(
        const Tree& tree,
        size_t min_island_size = 4,
        size_t max_island_size = 14
    ) {
        std::vector<size_t> sub_leaves(tree.nodes.size(), 0);
        for (int32_t nid : tree.post_order) {
            if (nid < 0 || static_cast<size_t>(nid) >= tree.nodes.size()) continue;
            if (tree.nodes[nid].is_leaf) {
                sub_leaves[static_cast<size_t>(nid)] = 1;
            } else {
                size_t sum = 0;
                for (int32_t c : tree.nodes[nid].children) {
                    if (c >= 0 && static_cast<size_t>(c) < sub_leaves.size()) {
                        sum += sub_leaves[static_cast<size_t>(c)];
                    }
                }
                sub_leaves[static_cast<size_t>(nid)] = sum;
            }
        }

        std::vector<int32_t> island_roots;
        auto traverse = [&](int32_t u, auto& self) -> void {
            if (u < 0 || static_cast<size_t>(u) >= tree.nodes.size() || tree.nodes[u].is_leaf) return;

            size_t m = sub_leaves[static_cast<size_t>(u)];

            // If this subtree is within the target island size, and not the entire root tree
            if (m <= max_island_size && u != tree.root_id) {
                if (m >= min_island_size) {
                    island_roots.push_back(u);
                }
                return; // Do not recurse further into this island
            }

            // Otherwise, recurse on children
            for (int32_t c : tree.nodes[u].children) {
                self(c, self);
            }
        };

        traverse(tree.root_id, traverse);
        return island_roots;
    }

    static Alignment create_taxon_sub_alignment(
        const Alignment& full_aln,
        const std::vector<std::string>& taxon_names
    ) {
        Alignment sub;
        sub.code = full_aln.code;
        sub.num_codons = 0;
        sub.num_nucleotides = full_aln.num_nucleotides;
        sub.sequences.reserve(taxon_names.size());
        sub.taxon_names.reserve(taxon_names.size());

        for (const auto& name : taxon_names) {
            auto it = full_aln.taxon_to_index.find(name);
            if (it != full_aln.taxon_to_index.end()) {
                sub.sequences.push_back(full_aln.sequences[it->second]);
                sub.taxon_names.push_back(name);
                sub.taxon_to_index[name] = sub.sequences.size() - 1;
                std::string lower = name;
                std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
                sub.lower_taxon_to_index[lower] = sub.sequences.size() - 1;
            }
        }
        sub.num_taxa = sub.sequences.size();
        sub.finalize_nucleotide();
        return sub;
    }

    static std::string stitch_tree_newick(
        const Tree& orig_tree,
        const std::unordered_map<int32_t, std::string>& island_newicks
    ) {
        auto write_node = [&](auto& self, int32_t u) -> std::string {
            auto it = island_newicks.find(u);
            if (it != island_newicks.end()) {
                std::string s = it->second;
                while (!s.empty() && (s.back() == ';' || s.back() == ' ' || s.back() == '\n' || s.back() == '\r')) {
                    s.pop_back();
                }
                if (u != orig_tree.root_id) {
                    std::ostringstream ss;
                    ss << ":" << std::setprecision(8) << orig_tree.nodes[u].branch_length;
                    s += ss.str();
                }
                return s;
            }
            const auto& node = orig_tree.nodes[u];
            std::string res;
            if (!node.children.empty()) {
                res += "(";
                for (size_t i = 0; i < node.children.size(); ++i) {
                    if (i > 0) res += ",";
                    res += self(self, node.children[i]);
                }
                res += ")";
            }
            res += Tree::quote_newick_label(node.name);
            if (!node.model_tag.empty()) {
                res += "{" + node.model_tag + "}";
            }
            if (u != orig_tree.root_id) {
                std::ostringstream ss;
                ss << ":" << std::setprecision(8) << node.branch_length;
                res += ss.str();
            }
            return res;
        };
        return write_node(write_node, orig_tree.root_id) + ";";
    }

    static size_t run_ohmic_divide_and_conquer(
        Tree& tree,
        const Alignment& aln,
        const GTRMatrix& gtr,
        const TreeEngineSettings& s,
        std::vector<size_t>& out_island_sizes
    ) {
        auto island_roots = identify_ohmic_islands(tree, s.dnc_min_island_size, s.dnc_target_island_size);
        if (island_roots.size() < 2) {
            return 0; // Not enough islands to justify D&C
        }

        size_t num_islands = island_roots.size();
        out_island_sizes.resize(num_islands);
        std::vector<std::string> island_newicks_res(num_islands);
        std::vector<size_t> island_spr_res(num_islands, 0);

        Matrix D = NeighborJoining::compute_tn93_distances(aln);

        // Prepare Kron-Reduced / Boundary-Anchored island sub-alignments and initial trees
        // Each island k includes 1 external boundary anchor taxon a* (closest non-island leaf)
        // pinned at the root of the island tree so local SPR & port-regrounding preserve root polarity!
        std::vector<Alignment> sub_alns(num_islands);
        std::vector<Tree> island_trees(num_islands);
        std::vector<std::string> anchor_names(num_islands);

        for (size_t k = 0; k < num_islands; ++k) {
            int32_t r = island_roots[k];
            auto taxa = get_subtree_leaf_names(tree, r);
            out_island_sizes[k] = taxa.size();

            std::unordered_set<std::string> in_island(taxa.begin(), taxa.end());
            std::string best_anchor;
            Scalar best_d = 1e9;

            for (size_t i = 0; i < aln.num_taxa; ++i) {
                const std::string& cand_name = aln.sequences[i].name;
                if (in_island.count(cand_name)) continue;
                for (const auto& tname : taxa) {
                    auto it = aln.taxon_to_index.find(tname);
                    if (it != aln.taxon_to_index.end()) {
                        Scalar d = D(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(it->second));
                        if (d < best_d) {
                            best_d = d;
                            best_anchor = cand_name;
                        }
                    }
                }
            }

            anchor_names[k] = best_anchor;
            std::vector<std::string> taxa_with_anchor = taxa;
            std::string sub_nwk = subtree_to_newick(tree, r, true);
            if (!best_anchor.empty()) {
                taxa_with_anchor.push_back(best_anchor);
                while (!sub_nwk.empty() && sub_nwk.back() == ';') sub_nwk.pop_back();
                Scalar anchor_bl = std::max<Scalar>(1e-3, best_d * 0.5);
                std::ostringstream wrapped;
                wrapped << "(" << sub_nwk << ":" << std::setprecision(8)
                        << std::max<Scalar>(1e-4, tree.nodes[r].branch_length)
                        << "," << Tree::quote_newick_label(best_anchor) << ":" << anchor_bl << ");";
                sub_nwk = wrapped.str();
            }

            sub_alns[k] = create_taxon_sub_alignment(aln, taxa_with_anchor);
            island_trees[k] = Tree::from_newick(sub_nwk);
        }

        // Parallel optimization of disjoint Boundary-Anchored Ohmic islands
        #pragma omp parallel for schedule(dynamic)
        for (size_t k = 0; k < num_islands; ++k) {
            auto& i_tree = island_trees[k];
            const auto& i_aln = sub_alns[k];
            GTRMatrix local_gtr = gtr;

            // 1. Local branch length optimization under GTR
            optimize_branches_gtr(i_tree, i_aln, local_gtr, 20, 1e-3);

            // 2. Local Ohmic resistance-bounded SPR + Port Regrounding
            size_t moves = run_resistance_bounded_spr(
                i_tree, i_aln, local_gtr, 2, std::min<size_t>(6, i_aln.num_taxa)
            );
            island_spr_res[k] = moves;

            // 3. Local polytomy handling
            if (s.allow_polytomies) {
                collapse_short_branches(i_tree, s.polytomy_collapse_threshold);
                if (s.perform_topological_gradients) {
                    resolve_polytomies_by_gradient(i_tree, i_aln, local_gtr, s.topological_grad_threshold);
                }
            }

            // 4. Final local polish
            optimize_branches_gtr(i_tree, i_aln, local_gtr, 15, 1e-3);

            // 5. Extract rooted ingroup Newick by stripping the boundary anchor taxon
            const std::string& anc = anchor_names[k];
            if (!anc.empty()) {
                int32_t anc_id = INVALID_INDEX;
                for (const auto& nd : i_tree.nodes) {
                    if (nd.is_leaf && nd.name == anc) {
                        anc_id = nd.id;
                        break;
                    }
                }
                // Only extract if anchor remained a direct child of root and root has 1 ingroup child
                if (anc_id != INVALID_INDEX &&
                    i_tree.nodes[anc_id].parent_id == i_tree.root_id &&
                    i_tree.nodes[i_tree.root_id].children.size() == 2) {
                    int32_t ingroup_root = (i_tree.nodes[i_tree.root_id].children[0] == anc_id)
                        ? i_tree.nodes[i_tree.root_id].children[1]
                        : i_tree.nodes[i_tree.root_id].children[0];
                    island_newicks_res[k] = subtree_to_newick(i_tree, ingroup_root, true);
                } else {
                    // Fallback: re-extract original ingroup if anchor migrated inside
                    island_newicks_res[k] = subtree_to_newick(tree, island_roots[k], true);
                }
            } else {
                island_newicks_res[k] = i_tree.to_newick(true);
            }
        }

        size_t total_spr_moves = 0;
        std::unordered_map<int32_t, std::string> map_newicks;
        for (size_t k = 0; k < num_islands; ++k) {
            map_newicks[island_roots[k]] = island_newicks_res[k];
            total_spr_moves += island_spr_res[k];
        }

        // Stitch optimized subtrees back into global tree
        std::string stitched_nwk = stitch_tree_newick(tree, map_newicks);
        Tree stitched_tree = Tree::from_newick(stitched_nwk);

        // Global harmonization: all-branch L-BFGS on stitched tree
        Scalar pre_ll = LikelihoodEngine::compute_gtr_log_likelihood(tree, aln, gtr);
        Scalar post_ll = optimize_branches_gtr(stitched_tree, aln, gtr, s.lbfgs_max_iterations, s.lbfgs_epsilon);

        if (post_ll >= pre_ll - 1.0) { // Accept if better or within numerical noise
            tree = std::move(stitched_tree);
        }

        return total_spr_moves;
    }

    // =========================================================================
    // 5. Unified ML Tree Search Engine Execution Pipeline
    // =========================================================================
    TreeEngineResult run(const Alignment& aln) {
        auto t_start = std::chrono::high_resolution_clock::now();
        TreeEngineResult res;
        res.num_taxa = aln.num_taxa;
        res.num_patterns = aln.patterns.size();

        if (!settings.quiet) {
            Panel::print_banner(
                "HYPHY-3 ML/OHMIC TREE ENGINE",
                "Fast Spectral Scaffolding • Native Polytomy Detection • All-Branch Quasi-Newton",
                "Next-generation topology search and branch optimization",
                "Authors: Sergei L. Kosakovsky Pond & HyPhy Team • v3.0.0"
            );
            std::cout << Console::bold("Input Data:") << " " << res.num_taxa << " taxa, "
                      << res.num_patterns << " unique site patterns ("
                      << aln.num_nucleotides << " nucleotides)\n";
        }

        // Extract nucleotide alignment for GTR phases
        Alignment nuc_aln = aln.to_nucleotide_alignment();
        res.num_patterns = nuc_aln.patterns.size();

        // Initialize Empirical GTR Model
        GTRMatrix gtr_model;
        GTRParameters gtr_params;
        gtr_model.update(gtr_params, nuc_aln.nuc_frequencies);
        res.gtr_frequencies = nuc_aln.nuc_frequencies;

        // Stage 1: Spectral Scaffolding
        if (!settings.quiet) {
            std::cout << Console::brand("[1/4] Constructing Spectral Tree Scaffold from Ohmic Conductance...\n");
        }
        Matrix D_tn93 = NeighborJoining::compute_tn93_distances(nuc_aln);
        Tree tree = build_spectral_scaffold_from_distances(
            D_tn93,
            nuc_aln.taxon_names,
            settings.allow_polytomies,
            settings.spectral_star_threshold,
            settings.spectral_gap_ratio
        );
        res.initial_spectral_tree = tree;
        res.num_initial_nodes = tree.num_nodes();

        res.initial_gtr_log_l = LikelihoodEngine::compute_gtr_log_likelihood(tree, nuc_aln, gtr_model);

        if (!settings.quiet) {
            std::cout << "      Scaffold constructed (" << res.num_initial_nodes << " nodes). Initial GTR ln L: "
                      << std::fixed << std::setprecision(2) << res.initial_gtr_log_l << "\n";
        }

        // Stage 2: Simultaneous All-Branch L-BFGS & GTR Rate Optimization
        if (!settings.quiet) {
            std::cout << Console::brand("[2/4] Simultaneous All-Branch Quasi-Newton (L-BFGS) & GTR Rate Optimization...\n");
        }
        Scalar opt_ll = optimize_branches_gtr(
            tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations, settings.lbfgs_epsilon
        );
        opt_ll = optimize_gtr_rates(tree, nuc_aln, gtr_model, gtr_params);
        opt_ll = optimize_branches_gtr(
            tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations / 2, settings.lbfgs_epsilon
        );
        res.optimized_gtr_log_l = opt_ll;
        res.gtr_rates = {gtr_params.theta_AC, gtr_params.theta_AT, gtr_params.theta_CG, gtr_params.theta_CT, gtr_params.theta_GT};

        if (!settings.quiet) {
            std::cout << "      Optimized GTR ln L: " << std::fixed << std::setprecision(2) << opt_ll
                      << " (Δln L = +" << (opt_ll - res.initial_gtr_log_l) << ")\n"
                      << "      GTR Rates (AG=1): AC=" << std::setprecision(3) << gtr_params.theta_AC
                      << ", AT=" << gtr_params.theta_AT
                      << ", CG=" << gtr_params.theta_CG
                      << ", CT=" << gtr_params.theta_CT
                      << ", GT=" << gtr_params.theta_GT << "\n";
        }

        // Stage 2.5: Topological Rearrangement via Ohmic Divide-and-Conquer + Resistance-Bounded SPR
        if (settings.perform_spr) {
            size_t dnc_moves = 0;
            if (settings.enable_dnc && nuc_aln.num_taxa >= settings.dnc_min_taxa) {
                if (!settings.quiet) {
                    std::cout << Console::brand("[2.2/4] Ohmic Divide-and-Conquer Subtree Optimization (Parallel Islands)...\n");
                }
                dnc_moves = run_ohmic_divide_and_conquer(
                    tree, nuc_aln, gtr_model, settings, res.island_sizes
                );
                if (!res.island_sizes.empty()) {
                    res.dnc_used = true;
                    res.num_islands = res.island_sizes.size();
                    res.dnc_spr_moves = dnc_moves;
                    opt_ll = LikelihoodEngine::compute_gtr_log_likelihood(tree, nuc_aln, gtr_model);
                    res.optimized_gtr_log_l = opt_ll;
                    if (!settings.quiet) {
                        std::cout << "      Partitioned into " << res.num_islands << " Ohmic islands (taxa:";
                        for (size_t sz : res.island_sizes) std::cout << " " << sz;
                        std::cout << "). Accepted " << dnc_moves << " island SPR moves (GTR ln L = "
                                  << std::fixed << std::setprecision(2) << opt_ll << ")\n";
                    }
                }
            }

            if (!settings.quiet) {
                std::cout << Console::brand("[2.5/4] Global Backbone Polish via Ohmic Resistance-Bounded SPR...\n");
            }
            size_t spr_rounds = settings.spr_max_rounds;
            size_t spr_moves = run_resistance_bounded_spr(
                tree, nuc_aln, gtr_model, spr_rounds, settings.spr_max_candidates, &D_tn93
            );
            res.num_spr_moves_accepted = dnc_moves + spr_moves;
            if (spr_moves > 0) {
                opt_ll = optimize_branches_gtr(
                    tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations, settings.lbfgs_epsilon
                );
                opt_ll = optimize_gtr_rates(tree, nuc_aln, gtr_model, gtr_params);
                opt_ll = optimize_branches_gtr(
                    tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations / 2, settings.lbfgs_epsilon
                );
                res.optimized_gtr_log_l = opt_ll;
                res.gtr_rates = {gtr_params.theta_AC, gtr_params.theta_AT, gtr_params.theta_CG, gtr_params.theta_CT, gtr_params.theta_GT};
                if (!settings.quiet) {
                    std::cout << "      Accepted " << spr_moves << " global SPR moves (New GTR ln L = "
                              << std::fixed << std::setprecision(2) << opt_ll << ")\n";
                }
            } else {
                if (!settings.quiet) {
                    std::cout << "      Backbone topology is optimal; 0 global SPR moves needed.\n";
                }
            }
        }

        // Stage 3: Polytomy Collapse (Zero-Signal Branches)
        if (settings.allow_polytomies) {
            if (!settings.quiet) {
                std::cout << Console::brand("[3/4] Screening Zero-Signal Branches for Polytomy Collapse...\n");
            }
            size_t collapsed = collapse_short_branches(tree, settings.polytomy_collapse_threshold);
            res.num_branches_collapsed = collapsed;

            if (collapsed > 0) {
                // Re-optimize remaining branches after collapse
                Scalar post_col_ll = optimize_branches_gtr(
                    tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations / 2, settings.lbfgs_epsilon
                );
                res.optimized_gtr_log_l = post_col_ll;
                if (!settings.quiet) {
                    std::cout << "      Collapsed " << collapsed << " near-zero branches into native polytomies.\n";
                }
            } else {
                if (!settings.quiet) {
                    std::cout << "      No branches collapsed; all branches exceed threshold t > "
                              << settings.polytomy_collapse_threshold << ".\n";
                }
            }

            // Directional Topological Gradient testing
            if (settings.perform_topological_gradients) {
                size_t resolved = resolve_polytomies_by_gradient(
                    tree, nuc_aln, gtr_model, settings.topological_grad_threshold
                );
                res.num_polytomies_resolved = resolved;
                if (resolved > 0) {
                    Scalar post_res_ll = optimize_branches_gtr(
                        tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations / 2, settings.lbfgs_epsilon
                    );
                    res.optimized_gtr_log_l = post_res_ll;
                    if (!settings.quiet) {
                        std::cout << "      Resolved " << resolved
                                  << " polytomies with positive topological gradients.\n";
                    }
                }
            }
        }

        // Count final retained polytomies
        size_t final_polys = 0;
        for (const auto& node : tree.nodes) {
            if (!node.is_leaf && node.children.size() >= 3) {
                final_polys++;
            }
        }
        res.num_polytomies_retained = final_polys;

        // Stage 3.5: Final Global GTR Polish (All Branches & Rates)
        if (!settings.quiet) {
            std::cout << Console::brand("[3.5/4] Final Global GTR Polish (All Branches & Rates)...\n");
        }
        opt_ll = optimize_branches_gtr(
            tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations, settings.lbfgs_epsilon
        );
        opt_ll = optimize_gtr_rates(tree, nuc_aln, gtr_model, gtr_params);
        opt_ll = optimize_branches_gtr(
            tree, nuc_aln, gtr_model, settings.lbfgs_max_iterations / 2, settings.lbfgs_epsilon
        );
        res.optimized_gtr_log_l = opt_ll;
        res.gtr_rates = {gtr_params.theta_AC, gtr_params.theta_AT, gtr_params.theta_CG, gtr_params.theta_CT, gtr_params.theta_GT};

        if (!settings.quiet) {
            std::cout << "      Polished GTR ln L: " << std::fixed << std::setprecision(2) << opt_ll
                      << " (Rates: AC=" << std::setprecision(3) << gtr_params.theta_AC
                      << ", AT=" << gtr_params.theta_AT
                      << ", CG=" << gtr_params.theta_CG
                      << ", CT=" << gtr_params.theta_CT
                      << ", GT=" << gtr_params.theta_GT << ")\n";
        }

        // Stage 4: Model Escalation (GTR -> MG94 Codon Polish if explicitly requested)
        res.final_log_l = res.optimized_gtr_log_l;
        res.active_model = "GTR";

        if (settings.model == TreeSearchModel::MG94 || settings.perform_model_escalation) {
            if (aln.num_codons == 0) {
                if (!settings.quiet) {
                    std::cout << Console::warning("Warning: Codon MG94 model requested, but alignment is not an in-frame coding sequence. Retaining GTR model.\n");
                }
            } else {
                if (!settings.quiet) {
                    std::cout << Console::brand("[4/4] Escalating to Codon MG94 3x4 Full Model Optimization...\n");
                }
                try {
                    MG94Parameters base_params;
                    base_params.alpha = 1.0;
                    base_params.beta = 0.5;
                    base_params.theta_AC = gtr_params.theta_AC;
                    base_params.theta_AT = gtr_params.theta_AT;
                    base_params.theta_CG = gtr_params.theta_CG;
                    base_params.theta_CT = gtr_params.theta_CT;
                    base_params.theta_GT = gtr_params.theta_GT;

                    opt::MG94Fitter fitter(tree, aln);
                    auto fit_res = fitter.fit_full_model(
                        0.5,
                        base_params,
                        nullptr,
                        settings.lbfgs_max_iterations,
                        settings.lbfgs_epsilon
                    );

                    tree = fit_res.tree;
                    res.final_log_l = fit_res.log_likelihood;
                    res.active_model = "MG94";
                    res.mg94_omega = fit_res.x_opt(0);

                    if (!settings.quiet) {
                        std::cout << "      Codon MG94 ln L: " << std::fixed << std::setprecision(2) << res.final_log_l
                                  << ", Global omega: " << std::setprecision(4) << res.mg94_omega
                                  << " (iterations: " << fit_res.iterations << ")\n";
                    }
                } catch (const std::exception& e) {
                    if (!settings.quiet) {
                        std::cout << "      Codon escalation failed: " << e.what() << "\n";
                    }
                }
            }
        } else {
            if (!settings.quiet) {
                std::cout << Console::brand("[4/4] Finalizing ML Topology...\n");
            }
        }

        auto t_end = std::chrono::high_resolution_clock::now();
        res.runtime_seconds = std::chrono::duration<double>(t_end - t_start).count();
        res.optimized_tree = tree;
        res.num_final_nodes = tree.num_nodes();

        if (!settings.quiet) {
            std::cout << "\n" << Console::bold("=== ML Tree Search Summary ===") << "\n"
                      << "  Final Log-Likelihood   : " << std::fixed << std::setprecision(2) << res.final_log_l << "\n"
                      << "  Active Model           : " << res.active_model << "\n"
                      << "  Total Nodes            : " << res.num_final_nodes << " (Leaves: " << res.num_taxa << ")\n"
                      << "  Polytomies Retained    : " << res.num_polytomies_retained << "\n"
                      << "  Collapsed Zero-Branches: " << res.num_branches_collapsed << "\n"
                      << "  Runtime                : " << std::setprecision(2) << res.runtime_seconds << " seconds\n"
                      << "  Newick Topology        : " << tree.to_newick(true) << "\n\n";
        }

        return res;
    }

    nlohmann::json to_json(const TreeEngineResult& res, const Provenance& prov = {}) const;

    // -------------------------------------------------------------
    // Unified CLI Tree Resolution Helper
    // -------------------------------------------------------------
    static inline bool is_auto_tree_spec(const std::string& path) {
        if (path.empty()) return false;
        std::string lower = path;
        std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
        return lower == "auto";
    }

    static inline bool is_ohmic_tree_spec(const std::string& path) {
        if (path.empty()) return false;
        std::string lower = path;
        std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
        return lower == "ohmic";
    }

    static Tree resolve_tree(
        const Alignment& aln,
        const std::string& tree_file,
        bool force_ohmic = false,
        bool use_hyphaeon = false,
        const std::string& embeddings_file = "",
        hyphy::core::OhmicNetwork* out_net = nullptr,
        std::string* out_source_desc = nullptr,
        bool quiet = false
    ) {
        bool is_auto = is_auto_tree_spec(tree_file);
        bool is_ohmic = is_ohmic_tree_spec(tree_file);

        // 1. Explicit Ohmic network requested (--ohmic, --tree ohmic, or embeddings provided)
        if (force_ohmic || is_ohmic || !embeddings_file.empty()) {
            if (!quiet && !tree_file.empty() && !is_auto && !is_ohmic) {
                std::cout << Console::muted(
                    "[Phylogeny] --ohmic specified alongside --tree '" + tree_file +
                    "'; inferring an Ohmic Wheatstone phylogenetic network from the alignment.\n");
            }
            return hyphy::core::OhmicNetwork::resolve_tree(
                aln, "", true, use_hyphaeon, embeddings_file, out_net, out_source_desc
            );
        }

        // 2. Explicit "auto" requested (--tree auto)
        if (is_auto) {
            if (!quiet) {
                std::cout << Console::brand("[Phylogeny] Inferring ML tree via TreeEngine (Spectral + GTR + Foster SPR)...\n");
            }
            TreeEngineSettings settings;
            settings.quiet = true;
            TreeEngine engine(settings);
            auto res = engine.run(aln);
            if (out_source_desc) {
                *out_source_desc = "TreeEngine (auto, lnL=" +
                                   std::to_string(static_cast<int>(res.final_log_l)) +
                                   ", nodes=" + std::to_string(res.num_final_nodes) +
                                   ", poly=" + std::to_string(res.num_polytomies_retained) + ")";
            }
            if (!quiet) {
                std::cout << Console::brand("[Phylogeny] Tree inferred: ")
                          << res.num_taxa << " taxa, lnL = "
                          << std::fixed << std::setprecision(2) << res.final_log_l
                          << ", " << res.num_final_nodes << " nodes ("
                          << res.num_polytomies_retained << " polytomies retained)\n";
            }
            return res.optimized_tree;
        }

        // 3. Explicit tree file specified (and not "auto" / "ohmic")
        if (!tree_file.empty()) {
            if (out_source_desc) *out_source_desc = tree_file;
            return Tree::from_newick_file(tree_file);
        }

        // 4. Embedded Newick tree in alignment
        if (!aln.embedded_tree_newick.empty()) {
            if (out_source_desc) *out_source_desc = "Embedded in alignment";
            return Tree::from_newick(aln.embedded_tree_newick);
        }

        // 5. Default fallback when no tree, no embedded tree, and no --ohmic:
        // Automatically infer with TreeEngine!
        if (!quiet) {
            std::cout << Console::brand("[Phylogeny] No tree provided; auto-inferring ML tree via TreeEngine...\n");
        }
        TreeEngineSettings settings;
        settings.quiet = true;
        TreeEngine engine(settings);
        auto res = engine.run(aln);
        if (out_source_desc) {
            *out_source_desc = "TreeEngine (auto, lnL=" +
                               std::to_string(static_cast<int>(res.final_log_l)) +
                               ", nodes=" + std::to_string(res.num_final_nodes) +
                               ", poly=" + std::to_string(res.num_polytomies_retained) + ")";
        }
        if (!quiet) {
            std::cout << Console::brand("[Phylogeny] Tree inferred: ")
                      << res.num_taxa << " taxa, lnL = "
                      << std::fixed << std::setprecision(2) << res.final_log_l
                      << ", " << res.num_final_nodes << " nodes ("
                      << res.num_polytomies_retained << " polytomies retained)\n";
        }
        return res.optimized_tree;
    }

    // Overload without out_net pointer
    static Tree resolve_tree(
        const Alignment& aln,
        const std::string& tree_file,
        bool force_ohmic,
        bool use_hyphaeon,
        const std::string& embeddings_file,
        std::string* out_source_desc,
        bool quiet = false
    ) {
        return resolve_tree(aln, tree_file, force_ohmic, use_hyphaeon, embeddings_file, nullptr, out_source_desc, quiet);
    }
};

} // namespace hyphy::analyses
