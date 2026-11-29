#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include <vector>
#include <array>
#include <string>
#include <bit>
#include <cmath>
#include <algorithm>
#include <stdexcept>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::core {

struct BitpackedNucAlignment {
    size_t num_taxa = 0;
    size_t num_sites = 0;
    size_t n_words = 0;
    std::vector<uint64_t> valid_bits;
    std::vector<uint64_t> b0_bits;
    std::vector<uint64_t> b1_bits;
    std::vector<std::array<uint32_t, 4>> prefix_base_counts; // [num_sites + 1][4]
    Vector4 global_freqs = Vector4::Constant(0.25);

    static BitpackedNucAlignment from_alignment(const Alignment& aln) {
        BitpackedNucAlignment bp;
        size_t N = aln.num_taxa;
        size_t L = aln.num_nucleotides;
        if (L == 0 && N > 0) L = aln.sequences[0].raw_seq.size();
        bp.num_taxa = N;
        bp.num_sites = L;
        bp.global_freqs = aln.nuc_frequencies;
        if (bp.global_freqs.sum() > 0.0) {
            bp.global_freqs /= bp.global_freqs.sum();
        } else {
            bp.global_freqs.setConstant(0.25);
        }
        bp.prefix_base_counts.assign(L + 1, {0u, 0u, 0u, 0u});
        if (N == 0 || L == 0) return bp;

        bp.n_words = (L + 63) / 64;
        bp.valid_bits.assign(N * bp.n_words, 0ULL);
        bp.b0_bits.assign(N * bp.n_words, 0ULL);
        bp.b1_bits.assign(N * bp.n_words, 0ULL);

#ifdef _OPENMP
        const bool in_par = (omp_in_parallel() != 0);
        const int max_thr = std::max(1, omp_get_max_threads());
        const int n_threads = in_par ? 1 : std::max(1, std::min<int>(max_thr, static_cast<int>(N)));
#else
        const int n_threads = 1;
#endif
        (void)n_threads;

        #ifdef _OPENMP
        #pragma omp parallel for num_threads(n_threads) schedule(static) if(!in_par && N >= 4 && L >= 128)
        #endif
        for (size_t s = 0; s < N; ++s) {
            const std::string& seq = aln.sequences[s].raw_seq;
            const size_t len = std::min(L, seq.size());
            uint64_t* v_row = &bp.valid_bits[s * bp.n_words];
            uint64_t* b0_row = &bp.b0_bits[s * bp.n_words];
            uint64_t* b1_row = &bp.b1_bits[s * bp.n_words];
            for (size_t k = 0; k < len; ++k) {
                int8_t n = char_to_nuc(seq[k]);
                if (n >= 0 && n < 4) {
                    const size_t w = k >> 6;
                    const uint64_t bit = 1ULL << (k & 63);
                    v_row[w] |= bit;
                    if (n & 1) b0_row[w] |= bit;
                    if (n & 2) b1_row[w] |= bit;
                }
            }
        }

        if (aln.site_to_pattern.size() == L && !aln.patterns.empty() && aln.num_codons == 0) {
            std::vector<std::array<uint32_t, 4>> pat_cnt(aln.patterns.size(), {0u, 0u, 0u, 0u});
            for (size_t p = 0; p < aln.patterns.size(); ++p) {
                const auto& st = aln.patterns[p].states;
                const size_t lim = std::min(N, st.size());
                for (size_t s = 0; s < lim; ++s) {
                    int8_t b = st[s];
                    if (b >= 0 && b < 4) pat_cnt[p][static_cast<size_t>(b)]++;
                }
            }
            for (size_t k = 0; k < L; ++k) {
                const auto& pc = pat_cnt[aln.site_to_pattern[k]];
                for (int b = 0; b < 4; ++b) {
                    bp.prefix_base_counts[k + 1][b] = bp.prefix_base_counts[k][b] + pc[b];
                }
            }
        } else {
            for (size_t s = 0; s < N; ++s) {
                const std::string& seq = aln.sequences[s].raw_seq;
                const size_t len = std::min(L, seq.size());
                for (size_t k = 0; k < len; ++k) {
                    int8_t n = char_to_nuc(seq[k]);
                    if (n >= 0 && n < 4) bp.prefix_base_counts[k + 1][static_cast<size_t>(n)]++;
                }
            }
            for (size_t k = 0; k < L; ++k) {
                for (int b = 0; b < 4; ++b) {
                    bp.prefix_base_counts[k + 1][b] += bp.prefix_base_counts[k][b];
                }
            }
        }

        return bp;
    }

    inline void pair_counts_range(
        size_t s1,
        size_t s2,
        size_t start_site,
        size_t end_site,
        size_t& sites_compared,
        size_t& n_AG,
        size_t& n_CT,
        size_t& n_tv
    ) const {
        sites_compared = 0;
        n_AG = 0;
        n_CT = 0;
        n_tv = 0;
        end_site = std::min(end_site, num_sites);
        if (start_site >= end_site || n_words == 0) return;

        const uint64_t* v1 = &valid_bits[s1 * n_words];
        const uint64_t* p0_1 = &b0_bits[s1 * n_words];
        const uint64_t* p1_1 = &b1_bits[s1 * n_words];

        const uint64_t* v2 = &valid_bits[s2 * n_words];
        const uint64_t* p0_2 = &b0_bits[s2 * n_words];
        const uint64_t* p1_2 = &b1_bits[s2 * n_words];

        if (start_site == 0 && end_site == num_sites) {
            for (size_t w = 0; w < n_words; ++w) {
                const uint64_t valid = v1[w] & v2[w];
                if (!valid) continue;
                const uint64_t diff0 = (p0_1[w] ^ p0_2[w]) & valid;
                const uint64_t ti = (~diff0) & (p1_1[w] ^ p1_2[w]) & valid;
                sites_compared += static_cast<size_t>(std::popcount(valid));
                n_tv += static_cast<size_t>(std::popcount(diff0));
                n_AG += static_cast<size_t>(std::popcount(ti & (~p0_1[w])));
                n_CT += static_cast<size_t>(std::popcount(ti & p0_1[w]));
            }
            return;
        }

        const size_t w_first = start_site >> 6;
        const size_t w_last = (end_site - 1) >> 6;
        const uint64_t first_mask = (~0ULL) << (start_site & 63);
        const uint64_t last_mask = ((end_site & 63) == 0) ? (~0ULL) : ((1ULL << (end_site & 63)) - 1ULL);

        for (size_t w = w_first; w <= w_last; ++w) {
            uint64_t mask = ~0ULL;
            if (w == w_first) mask &= first_mask;
            if (w == w_last) mask &= last_mask;
            const uint64_t valid = v1[w] & v2[w] & mask;
            if (!valid) continue;
            const uint64_t diff0 = (p0_1[w] ^ p0_2[w]) & valid;
            const uint64_t ti = (~diff0) & (p1_1[w] ^ p1_2[w]) & valid;
            sites_compared += static_cast<size_t>(std::popcount(valid));
            n_tv += static_cast<size_t>(std::popcount(diff0));
            n_AG += static_cast<size_t>(std::popcount(ti & (~p0_1[w])));
            n_CT += static_cast<size_t>(std::popcount(ti & p0_1[w]));
        }
    }

    Vector4 freqs_in_range(size_t start_site, size_t end_site) const {
        end_site = std::min(end_site, num_sites);
        if (start_site >= end_site) return Vector4::Constant(0.25);
        Vector4 f = Vector4::Zero();
        const auto& c0 = prefix_base_counts[start_site];
        const auto& c1 = prefix_base_counts[end_site];
        Scalar tot = 0.0;
        for (int b = 0; b < 4; ++b) {
            Scalar v = static_cast<Scalar>(c1[b] - c0[b]);
            f(b) = v;
            tot += v;
        }
        if (tot > 0.0) f /= tot;
        else f.setConstant(0.25);
        return f;
    }

    Matrix compute_tn93_distances_range(
        size_t start_site,
        size_t end_site,
        const Vector4* override_freqs = nullptr
    ) const {
        size_t N = num_taxa;
        Matrix D = Matrix::Zero(static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(N));
        if (N <= 1) return D;

        end_site = std::min(end_site, num_sites);
        if (start_site >= end_site || num_sites == 0) {
            D.setOnes();
            D.diagonal().setZero();
            return D;
        }

        Vector4 freqs;
        if (override_freqs != nullptr) {
            freqs = *override_freqs;
        } else if (start_site == 0 && end_site == num_sites) {
            freqs = global_freqs;
        } else {
            freqs = freqs_in_range(start_site, end_site);
        }
        Scalar f_sum = freqs.sum();
        if (f_sum <= 0.0) freqs.setConstant(0.25);
        else freqs /= f_sum;

        Scalar fA = freqs(0);
        Scalar fC = freqs(1);
        Scalar fG = freqs(2);
        Scalar fT = freqs(3);
        Scalar fY = fC + fT;
        Scalar fR = fA + fG;

        bool use_k2p = (freqs.minCoeff() <= 1e-6 || fY <= 1e-6 || fR <= 1e-6);
        Scalar K1 = 0.0, K2 = 0.0, K3 = 0.0;
        if (!use_k2p) {
            K1 = 2.0 * fA * fG / fR;
            K2 = 2.0 * fC * fT / fY;
            K3 = 2.0 * (fR * fY - (fA * fG * fY / fR) - (fC * fT * fR / fY));
        }

#ifdef _OPENMP
        const bool in_par = (omp_in_parallel() != 0);
        const int max_thr = std::max(1, omp_get_max_threads());
        const size_t n_pairs = (N * (N - 1)) / 2;
        const int n_threads = in_par ? 1 : std::max(1, std::min<int>(max_thr, static_cast<int>(n_pairs / 64 + 1)));
#else
        const int n_threads = 1;
#endif
        (void)n_threads;

        #ifdef _OPENMP
        #pragma omp parallel for num_threads(n_threads) schedule(dynamic, 16) if(!in_par && N >= 16)
        #endif
        for (size_t s1 = 0; s1 < N; ++s1) {
            for (size_t s2 = s1 + 1; s2 < N; ++s2) {
                size_t sites_compared = 0;
                size_t n_AG = 0;
                size_t n_CT = 0;
                size_t n_tv = 0;
                pair_counts_range(s1, s2, start_site, end_site, sites_compared, n_AG, n_CT, n_tv);

                Scalar d = 1.0;
                if (sites_compared > 0) {
                    Scalar AG = static_cast<Scalar>(n_AG) / sites_compared;
                    Scalar CT = static_cast<Scalar>(n_CT) / sites_compared;
                    Scalar TV = static_cast<Scalar>(n_tv) / sites_compared;

                    bool valid_tn93 = false;
                    if (!use_k2p) {
                        Scalar d1 = std::max<Scalar>(0.02, 1.0 - (K1 > 1e-12 ? (AG / K1) : 0.0) - (0.5 * TV / fR));
                        Scalar d2 = std::max<Scalar>(0.02, 1.0 - (K2 > 1e-12 ? (CT / K2) : 0.0) - (0.5 * TV / fY));
                        Scalar d3 = std::max<Scalar>(0.02, 1.0 - (0.5 * TV / (fR * fY)));

                        d = -K1 * std::log(d1) - K2 * std::log(d2) - K3 * std::log(d3);
                        if (d >= 0.0 && !std::isnan(d) && !std::isinf(d)) {
                            valid_tn93 = true;
                        }
                    }

                    if (!valid_tn93) {
                        Scalar p = AG + CT + TV;
                        Scalar jc_arg = std::max<Scalar>(0.02, 1.0 - 4.0 / 3.0 * p);
                        d = -0.75 * std::log(jc_arg);
                    }
                }

                d = std::max(d, static_cast<Scalar>(1e-6));
                D(static_cast<Eigen::Index>(s1), static_cast<Eigen::Index>(s2)) = d;
                D(static_cast<Eigen::Index>(s2), static_cast<Eigen::Index>(s1)) = d;
            }
        }
        return D;
    }
};

class NeighborJoining {
public:
    // Computes pairwise Tamura-Nei 93 (TN93) distances between sequences in an alignment
    // Falls back to Jukes-Cantor if logarithms are undefined.
    static Matrix compute_tn93_distances(const Alignment& aln) {
        size_t N = aln.num_taxa;
        Matrix D = Matrix::Zero(static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(N));
        if (N <= 1) return D;
        BitpackedNucAlignment bp = BitpackedNucAlignment::from_alignment(aln);
        return bp.compute_tn93_distances_range(0, bp.num_sites, &aln.nuc_frequencies);
    }

    // Infers a Neighbor-Joining tree from an alignment using Saitou-Nei algorithm
    static Tree infer(const Alignment& aln) {
        Matrix D = compute_tn93_distances(aln);
        return infer_from_distances(D, aln.taxon_names);
    }

    // Infers a Neighbor-Joining tree from a precomputed distance matrix and taxon names
    static Tree infer_from_distances(const Matrix& D, const std::vector<std::string>& taxon_names) {
        size_t N = taxon_names.size();
        if (N == 0) {
            throw std::runtime_error("Cannot build tree with 0 taxa");
        }

        Tree tree;

        if (N == 1) {
            TreeNode leaf;
            leaf.id = 0;
            leaf.name = taxon_names[0];
            leaf.is_leaf = true;
            leaf.branch_length = 0.0;
            tree.nodes.push_back(std::move(leaf));
            tree.root_id = 0;
            tree.leaf_name_to_id[taxon_names[0]] = 0;
            tree.compute_post_order();
            return tree;
        }

        if (N == 2) {
            TreeNode l0;
            l0.id = 0;
            l0.name = taxon_names[0];
            l0.is_leaf = true;
            l0.parent_id = 2;
            l0.branch_length = std::max(D(0, 1) * 0.5, static_cast<Scalar>(1e-6));

            TreeNode l1;
            l1.id = 1;
            l1.name = taxon_names[1];
            l1.is_leaf = true;
            l1.parent_id = 2;
            l1.branch_length = std::max(D(0, 1) * 0.5, static_cast<Scalar>(1e-6));

            TreeNode root;
            root.id = 2;
            root.name = "Node1";
            root.is_leaf = false;
            root.children = {0, 1};

            tree.nodes.push_back(std::move(l0));
            tree.nodes.push_back(std::move(l1));
            tree.nodes.push_back(std::move(root));
            tree.root_id = 2;
            tree.leaf_name_to_id[taxon_names[0]] = 0;
            tree.leaf_name_to_id[taxon_names[1]] = 1;
            tree.compute_post_order();
            return tree;
        }

        // Initialize leaf nodes
        tree.nodes.reserve(2 * N);
        for (size_t i = 0; i < N; ++i) {
            TreeNode leaf;
            leaf.id = static_cast<int32_t>(i);
            leaf.name = taxon_names[i];
            leaf.is_leaf = true;
            tree.nodes.push_back(std::move(leaf));
            tree.leaf_name_to_id[taxon_names[i]] = static_cast<int32_t>(i);
        }

        std::vector<int32_t> active(N);
        for (size_t i = 0; i < N; ++i) active[i] = static_cast<int32_t>(i);
        Matrix D_curr = D;
        Matrix V_curr = D;
        D_curr.diagonal().setZero();
        V_curr.diagonal().setZero();
        Vector R(static_cast<Eigen::Index>(N));

        int node_counter = 1;

        // Reduce active clusters down to 3 using BioNJ variance-weighted updates (Gascuel 1997)
        // Zero-allocation in-place compaction using swap-with-last.
        while (active.size() > 3) {
            size_t m = active.size();
            const Eigen::Index em = static_cast<Eigen::Index>(m);
            R.head(em).noalias() = D_curr.topLeftCorner(em, em).rowwise().sum();

            Scalar min_q = std::numeric_limits<Scalar>::infinity();
            size_t best_i = 0;
            size_t best_j = 1;

            Scalar scale = static_cast<Scalar>(m - 2);
            for (size_t i = 0; i < m; ++i) {
                const Eigen::Index ei = static_cast<Eigen::Index>(i);
                const Scalar ri = R(ei);
                for (size_t j = i + 1; j < m; ++j) {
                    const Eigen::Index ej = static_cast<Eigen::Index>(j);
                    Scalar q = scale * D_curr(ei, ej) - ri - R(ej);
                    if (q < min_q) {
                        min_q = q;
                        best_i = i;
                        best_j = j;
                    }
                }
            }
            if (best_i > best_j) std::swap(best_i, best_j);

            int32_t id_i = active[best_i];
            int32_t id_j = active[best_j];
            int32_t new_id = static_cast<int32_t>(tree.nodes.size());

            TreeNode internal_node;
            internal_node.id = new_id;
            internal_node.name = "Node" + std::to_string(node_counter++);
            internal_node.is_leaf = false;
            internal_node.children = {id_i, id_j};

            const Eigen::Index ebi = static_cast<Eigen::Index>(best_i);
            const Eigen::Index ebj = static_cast<Eigen::Index>(best_j);
            Scalar dist_ij = D_curr(ebi, ebj);
            Scalar v_i = 0.5 * dist_ij + (R(ebi) - R(ebj)) / (2.0 * scale);
            Scalar v_j = dist_ij - v_i;

            tree.nodes[id_i].parent_id = new_id;
            tree.nodes[id_i].branch_length = std::max(v_i, static_cast<Scalar>(1e-6));

            tree.nodes[id_j].parent_id = new_id;
            tree.nodes[id_j].branch_length = std::max(v_j, static_cast<Scalar>(1e-6));

            tree.nodes.push_back(std::move(internal_node));

            Scalar var_ij = V_curr(ebi, ebj);
            Scalar lam = 0.5;
            if (var_ij > 1e-12 && scale > 0.0) {
                Scalar sum_v_diff = 0.0;
                for (size_t k = 0; k < m; ++k) {
                    if (k == best_i || k == best_j) continue;
                    const Eigen::Index ek = static_cast<Eigen::Index>(k);
                    sum_v_diff += (V_curr(ebj, ek) - V_curr(ebi, ek));
                }
                lam = std::clamp<Scalar>(0.5 + sum_v_diff / (2.0 * scale * var_ij), 0.0, 1.0);
            }

            // Write merged distances/variances into slot best_i
            for (size_t k = 0; k < m; ++k) {
                if (k == best_i || k == best_j) continue;
                const Eigen::Index ek = static_cast<Eigen::Index>(k);
                Scalar d_uk = lam * (D_curr(ebi, ek) - v_i) + (1.0 - lam) * (D_curr(ebj, ek) - v_j);
                d_uk = std::max(d_uk, static_cast<Scalar>(1e-6));
                Scalar v_uk = std::max<Scalar>(
                    1e-12,
                    lam * V_curr(ebi, ek) + (1.0 - lam) * V_curr(ebj, ek) - lam * (1.0 - lam) * var_ij
                );
                D_curr(ebi, ek) = d_uk;
                D_curr(ek, ebi) = d_uk;
                V_curr(ebi, ek) = v_uk;
                V_curr(ek, ebi) = v_uk;
            }
            D_curr(ebi, ebi) = 0.0;
            V_curr(ebi, ebi) = 0.0;

            // Swap-with-last to remove best_j in O(m) without reallocating matrices
            active[best_i] = new_id;
            const size_t last = m - 1;
            if (best_j != last) {
                const Eigen::Index elast = static_cast<Eigen::Index>(last);
                active[best_j] = active[last];
                for (size_t k = 0; k < last; ++k) {
                    if (k == best_j) continue;
                    const Eigen::Index ek = static_cast<Eigen::Index>(k);
                    D_curr(ebj, ek) = D_curr(elast, ek);
                    D_curr(ek, ebj) = D_curr(ek, elast);
                    V_curr(ebj, ek) = V_curr(elast, ek);
                    V_curr(ek, ebj) = V_curr(ek, elast);
                }
                D_curr(ebj, ebj) = 0.0;
                V_curr(ebj, ebj) = 0.0;
            }
            active.pop_back();
        }

        // Final 3 nodes connect to root (trifurcating unrooted tree)
        int32_t root_id = static_cast<int32_t>(tree.nodes.size());
        TreeNode root_node;
        root_node.id = root_id;
        root_node.name = "Node" + std::to_string(node_counter++);
        root_node.is_leaf = false;
        root_node.children = {active[0], active[1], active[2]};

        Scalar d01 = D_curr(0, 1);
        Scalar d02 = D_curr(0, 2);
        Scalar d12 = D_curr(1, 2);

        Scalar v0 = 0.5 * (d01 + d02 - d12);
        Scalar v1 = 0.5 * (d01 + d12 - d02);
        Scalar v2 = 0.5 * (d02 + d12 - d01);

        tree.nodes[active[0]].parent_id = root_id;
        tree.nodes[active[0]].branch_length = std::max(v0, static_cast<Scalar>(1e-6));

        tree.nodes[active[1]].parent_id = root_id;
        tree.nodes[active[1]].branch_length = std::max(v1, static_cast<Scalar>(1e-6));

        tree.nodes[active[2]].parent_id = root_id;
        tree.nodes[active[2]].branch_length = std::max(v2, static_cast<Scalar>(1e-6));

        tree.nodes.push_back(std::move(root_node));
        tree.root_id = root_id;

        tree.compute_post_order();
        return tree;
    }
};

} // namespace hyphy::core
