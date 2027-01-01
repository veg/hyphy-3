#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/hierarchical_alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/ancestral.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/console.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#if !defined(_WIN32) && !defined(__EMSCRIPTEN__)
#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>
extern char** environ;
#endif

namespace hyphy::core {

struct ESMModelInfo {
    std::string name;
    std::string hf_id;
    size_t approx_mb = 2500;
};

inline const std::vector<ESMModelInfo>& supported_esm_models() {
    static const std::vector<ESMModelInfo> models = {
        {"esm2_t33_650M_UR50D", "facebook/esm2_t33_650M_UR50D", 2500},
        {"esm2_t30_150M_UR50D", "facebook/esm2_t30_150M_UR50D", 600},
        {"esm2_t36_3B_UR50D",   "facebook/esm2_t36_3B_UR50D",   11000},
        {"esm2_t12_35M_UR50D",  "facebook/esm2_t12_35M_UR50D",  135},
        {"esm2_t6_8M_UR50D",    "facebook/esm2_t6_8M_UR50D",    30},
    };
    return models;
}

inline const ESMModelInfo* find_esm_model_info(const std::string& model_name) {
    for (const auto& m : supported_esm_models()) {
        if (m.name == model_name) return &m;
    }
    return nullptr;
}

/**
 * Slice a full-component Preferences / site_priors object to an alignment,
 * automatically resolving SQUINT orig_col_map subsets when present.
 */
inline Preferences slice_priors_for_alignment(const Preferences& priors, const Alignment& aln) {
    if (priors.num_sites() == aln.num_codons) {
        return priors;
    }
    if (aln.hierarchical_meta != nullptr) {
        const auto& hm = *aln.hierarchical_meta;
        if (hm.orig_col_map.size() == aln.num_codons &&
            hm.num_columns > 0 &&
            priors.num_sites() >= hm.num_columns) {
            return priors.slice_by_col_map(hm.orig_col_map, hm.num_columns);
        }
    }
    throw std::invalid_argument(
        "Site priors length (" + std::to_string(priors.num_sites()) +
        ") does not match alignment codon count (" + std::to_string(aln.num_codons) + ")"
    );
}

struct ESMBridgeOptions {
    std::string model_name = "esm2_t33_650M_UR50D";
    std::string site_priors_path;
    std::string ref_mode = "map_root"; // "map_root", "consensus", "k4_dispersed", or "taxon:<name>"
    std::string device = "auto";       // "auto", "cuda", "mps", "cpu"
    bool allow_download = false;
    bool forbid_download = false;
    bool quiet = false;
    bool use_medoid_coupled_field = false;
    std::string alignment_filepath;
};

namespace hyphaeon_sel {

/**
 * Pure-C++20 RFC 7693 BLAKE2b with 8-byte digest, returned as unsigned little-endian 64-bit integer.
 * Matches Python `int.from_bytes(hashlib.blake2b(data, digest_size=8).digest(), "little", signed=False)`.
 */
inline uint64_t blake2b_64_le(const uint8_t* data, size_t len) {
    static constexpr uint64_t IV[8] = {
        0x6a09e667f3bcc908ULL, 0xbb67ae8584caa73bULL,
        0x3c6ef372fe94f82bULL, 0xa54ff53a5f1d36f1ULL,
        0x510e527fade682d1ULL, 0x9b05688c2b3e6c1fULL,
        0x1f83d9abfb41bd6bULL, 0x5be0cd19137e2179ULL
    };
    static constexpr uint8_t SIGMA[12][16] = {
        { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15},
        {14,10, 4, 8, 9,15,13, 6, 1,12, 0, 2,11, 7, 5, 3},
        {11, 8,12, 0, 5, 2,15,13,10,14, 3, 6, 7, 1, 9, 4},
        { 7, 9, 3, 1,13,12,11,14, 2, 6, 5,10, 4, 0,15, 8},
        { 9, 0, 5, 7, 2, 4,10,15,14, 1,11,12, 6, 8, 3,13},
        { 2,12, 6,10, 0,11, 8, 3, 4,13, 7, 5,15,14, 1, 9},
        {12, 5, 1,15,14,13, 4,10, 0, 7, 6, 3, 9, 2, 8,11},
        {13,11, 7,14,12, 1, 3, 9, 5, 0,15, 4, 8, 6, 2,10},
        { 6,15,14, 9,11, 3, 0, 8,12, 2,13, 7, 1, 4,10, 5},
        {10, 2, 8, 4, 7, 6, 1, 5,15,11, 9,14, 3,12,13, 0},
        { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15},
        {14,10, 4, 8, 9,15,13, 6, 1,12, 0, 2,11, 7, 5, 3}
    };
    auto rotr64 = [](uint64_t x, unsigned n) -> uint64_t {
        return (x >> n) | (x << (64U - n));
    };
    auto load64_le = [](const uint8_t* p) -> uint64_t {
        return static_cast<uint64_t>(p[0])
             | (static_cast<uint64_t>(p[1]) << 8)
             | (static_cast<uint64_t>(p[2]) << 16)
             | (static_cast<uint64_t>(p[3]) << 24)
             | (static_cast<uint64_t>(p[4]) << 32)
             | (static_cast<uint64_t>(p[5]) << 40)
             | (static_cast<uint64_t>(p[6]) << 48)
             | (static_cast<uint64_t>(p[7]) << 56);
    };

    uint64_t h[8];
    for (int i = 0; i < 8; ++i) h[i] = IV[i];
    h[0] ^= 0x01010008ULL; // fanout=1, depth=1, keylen=0, outlen=8

    auto compress = [&](const uint8_t block[128], uint64_t t_lo, bool is_last) {
        uint64_t m[16];
        for (int i = 0; i < 16; ++i) m[i] = load64_le(block + 8 * i);
        uint64_t v[16];
        for (int i = 0; i < 8; ++i) {
            v[i] = h[i];
            v[i + 8] = IV[i];
        }
        v[12] ^= t_lo;
        if (is_last) v[14] = ~v[14];

        auto G = [&](int a, int b, int c, int d, uint64_t x, uint64_t y) {
            v[a] = v[a] + v[b] + x;
            v[d] = rotr64(v[d] ^ v[a], 32);
            v[c] = v[c] + v[d];
            v[b] = rotr64(v[b] ^ v[c], 24);
            v[a] = v[a] + v[b] + y;
            v[d] = rotr64(v[d] ^ v[a], 16);
            v[c] = v[c] + v[d];
            v[b] = rotr64(v[b] ^ v[c], 63);
        };
        for (int r = 0; r < 12; ++r) {
            const uint8_t* s = SIGMA[r];
            G(0, 4,  8, 12, m[s[ 0]], m[s[ 1]]);
            G(1, 5,  9, 13, m[s[ 2]], m[s[ 3]]);
            G(2, 6, 10, 14, m[s[ 4]], m[s[ 5]]);
            G(3, 7, 11, 15, m[s[ 6]], m[s[ 7]]);
            G(0, 5, 10, 15, m[s[ 8]], m[s[ 9]]);
            G(1, 6, 11, 12, m[s[10]], m[s[11]]);
            G(2, 7,  8, 13, m[s[12]], m[s[13]]);
            G(3, 4,  9, 14, m[s[14]], m[s[15]]);
        }
        for (int i = 0; i < 8; ++i) h[i] ^= v[i] ^ v[i + 8];
    };

    size_t offset = 0;
    uint64_t total = 0;
    while (len - offset > 128) {
        total += 128;
        compress(data + offset, total, false);
        offset += 128;
    }
    uint8_t last[128] = {};
    const size_t rem = len - offset;
    if (rem > 0) std::memcpy(last, data + offset, rem);
    total += static_cast<uint64_t>(rem);
    compress(last, total, true);
    return h[0];
}

inline uint64_t det_seq_hash(const std::vector<std::vector<int64_t>>& enc_codons_LxN_tcag, size_t taxon_col) {
    const size_t L = enc_codons_LxN_tcag.size();
    std::vector<uint8_t> bytes(L * 8, 0);
    for (size_t i = 0; i < L; ++i) {
        uint64_t v = static_cast<uint64_t>(enc_codons_LxN_tcag[i][taxon_col]);
        for (size_t b = 0; b < 8; ++b) {
            bytes[8 * i + b] = static_cast<uint8_t>((v >> (8 * b)) & 0xFFULL);
        }
    }
    return blake2b_64_le(bytes.data(), bytes.size());
}

inline constexpr int64_t TCAG_GAP_INDEX = 64;

inline const std::array<std::string, 64>& tcag_all_codons() {
    static const std::array<std::string, 64> cods = []() {
        static constexpr char TCAG[4] = {'T', 'C', 'A', 'G'};
        std::array<std::string, 64> out;
        size_t idx = 0;
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                for (int c = 0; c < 4; ++c) {
                    out[idx++] = std::string{TCAG[a], TCAG[b], TCAG[c]};
                }
            }
        }
        return out;
    }();
    return cods;
}

inline std::vector<int64_t> build_gcode_to_tcag61_map(const GeneticCode& gcode) {
    const auto& tcag = tcag_all_codons();
    std::unordered_map<std::string, int64_t> lut;
    lut.reserve(64);
    for (int64_t i = 0; i < 64; ++i) lut[tcag[static_cast<size_t>(i)]] = i;
    std::vector<int64_t> m(static_cast<size_t>(gcode.num_sense_codons), TCAG_GAP_INDEX);
    for (int s = 0; s < gcode.num_sense_codons; ++s) {
        auto it = lut.find(gcode.sense_codons[static_cast<size_t>(s)]);
        if (it != lut.end()) m[static_cast<size_t>(s)] = it->second;
    }
    return m;
}

/**
 * Encode Alignment codons as [L][N] matrix of int64_t TCAG triplet indices (0..63),
 * mapping gaps/ambiguous/non-sense codons to 64 (TCAG_GAP_INDEX).
 */
inline std::vector<std::vector<int64_t>> encode_alignment_tcag_codons(
    const Alignment& aln,
    const GeneticCode& gcode
) {
    const size_t L = aln.num_codons;
    const size_t N = aln.sequences.size();
    const auto g2t = build_gcode_to_tcag61_map(gcode);
    const int S = gcode.num_sense_codons;
    std::vector<std::vector<int64_t>> enc(L, std::vector<int64_t>(N, TCAG_GAP_INDEX));
    for (size_t t = 0; t < N; ++t) {
        const auto& cods = aln.sequences[t].codons;
        const size_t nc = std::min(L, cods.size());
        for (size_t i = 0; i < nc; ++i) {
            int8_t st = cods[i];
            if (st >= 0 && st < S) {
                enc[i][t] = g2t[static_cast<size_t>(st)];
            }
        }
    }
    return enc;
}

/**
 * Exact O(N^2) patristic distance matrix in `taxa_order` across leaf nodes of `tree`.
 */
inline Eigen::MatrixXd compute_tree_patristic_matrix(
    const Tree& tree,
    const std::vector<std::string>& taxa_order
) {
    const size_t N = taxa_order.size();
    Eigen::MatrixXd D = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(N));
    if (N <= 1 || tree.nodes.empty()) return D;

    std::vector<int> leaf_taxon(tree.nodes.size(), -1);
    for (size_t t = 0; t < N; ++t) {
        auto it = tree.leaf_name_to_id.find(taxa_order[t]);
        if (it == tree.leaf_name_to_id.end()) {
            throw std::runtime_error("compute_tree_patristic_matrix: taxon '" + taxa_order[t] + "' not found in tree");
        }
        leaf_taxon[static_cast<size_t>(it->second)] = static_cast<int>(t);
    }

    struct LeafDist { int taxon; double dist; };
    std::vector<std::vector<LeafDist>> sub(tree.nodes.size());
    for (int uid : tree.post_order) {
        const auto& node = tree.nodes[static_cast<size_t>(uid)];
        if (node.is_leaf || node.children.empty()) {
            if (leaf_taxon[static_cast<size_t>(uid)] >= 0) {
                sub[static_cast<size_t>(uid)].push_back({leaf_taxon[static_cast<size_t>(uid)], 0.0});
            }
            continue;
        }
        const size_t n_ch = node.children.size();
        for (size_t ca = 0; ca < n_ch; ++ca) {
            int cid_a = node.children[ca];
            double bl_a = std::max(0.0, tree.nodes[static_cast<size_t>(cid_a)].branch_length);
            for (size_t cb = ca + 1; cb < n_ch; ++cb) {
                int cid_b = node.children[cb];
                double bl_b = std::max(0.0, tree.nodes[static_cast<size_t>(cid_b)].branch_length);
                for (const auto& la : sub[static_cast<size_t>(cid_a)]) {
                    for (const auto& lb : sub[static_cast<size_t>(cid_b)]) {
                        double d = la.dist + bl_a + lb.dist + bl_b;
                        D(la.taxon, lb.taxon) = d;
                        D(lb.taxon, la.taxon) = d;
                    }
                }
            }
        }
        for (int cid : node.children) {
            double bl = std::max(0.0, tree.nodes[static_cast<size_t>(cid)].branch_length);
            for (const auto& ld : sub[static_cast<size_t>(cid)]) {
                sub[static_cast<size_t>(uid)].push_back({ld.taxon, ld.dist + bl});
            }
            std::vector<LeafDist>().swap(sub[static_cast<size_t>(cid)]);
        }
    }
    return D;
}

inline int64_t round_1e8(double v) {
    return static_cast<int64_t>(std::llround(v * 1e8));
}

/**
 * Deterministic taxon-order-invariant MaxMin phylogenetic medoid selection (zero Taxon-0 privilege).
 */
inline std::vector<size_t> select_k_dispersed_medoids(
    const Eigen::MatrixXd& dist_mat,
    const std::vector<std::vector<int64_t>>& enc_codons_LxN_tcag,
    size_t k = 4
) {
    const size_t N = static_cast<size_t>(dist_mat.rows());
    const size_t L = enc_codons_LxN_tcag.size();
    if (N == 0 || k == 0) return {};

    std::vector<size_t> eligible;
    eligible.reserve(N);
    for (size_t t = 0; t < N; ++t) {
        size_t gaps = 0;
        for (size_t i = 0; i < L; ++i) {
            if (enc_codons_LxN_tcag[i][t] >= TCAG_GAP_INDEX) ++gaps;
        }
        double gf = (L > 0) ? static_cast<double>(gaps) / static_cast<double>(L) : 0.0;
        if (gf <= 0.15) eligible.push_back(t);
    }
    if (eligible.size() < std::min(k, N)) {
        eligible.resize(N);
        for (size_t t = 0; t < N; ++t) eligible[t] = t;
    }

    const size_t E = eligible.size();
    std::vector<int64_t> tot_d_r(E);
    std::vector<uint64_t> hashes(E);
    for (size_t idx = 0; idx < E; ++idx) {
        size_t t = eligible[idx];
        tot_d_r[idx] = round_1e8(dist_mat.row(static_cast<Eigen::Index>(t)).sum());
        hashes[idx] = det_seq_hash(enc_codons_LxN_tcag, t);
    }

    size_t first_local = 0;
    for (size_t idx = 1; idx < E; ++idx) {
        if (tot_d_r[idx] < tot_d_r[first_local] ||
            (tot_d_r[idx] == tot_d_r[first_local] && hashes[idx] < hashes[first_local])) {
            first_local = idx;
        }
    }

    std::vector<size_t> chosen;
    const size_t target_k = std::min(k, E);
    chosen.reserve(target_k);
    chosen.push_back(eligible[first_local]);

    while (chosen.size() < target_k) {
        size_t best_local = 0;
        int64_t best_d = std::numeric_limits<int64_t>::min();
        uint64_t best_h = 0;
        bool has_best = false;
        for (size_t idx = 0; idx < E; ++idx) {
            size_t t = eligible[idx];
            double min_d = 0.0;
            if (std::find(chosen.begin(), chosen.end(), t) != chosen.end()) {
                min_d = -1.0;
            } else {
                min_d = dist_mat(static_cast<Eigen::Index>(t), static_cast<Eigen::Index>(chosen[0]));
                for (size_t c = 1; c < chosen.size(); ++c) {
                    double d = dist_mat(static_cast<Eigen::Index>(t), static_cast<Eigen::Index>(chosen[c]));
                    if (d < min_d) min_d = d;
                }
            }
            int64_t rd = round_1e8(min_d);
            if (!has_best || rd > best_d || (rd == best_d && hashes[idx] > best_h)) {
                best_local = idx;
                best_d = rd;
                best_h = hashes[idx];
                has_best = true;
            }
        }
        chosen.push_back(eligible[best_local]);
    }
    return chosen;
}

/**
 * Compute permutation-equivariant leaf-rooted Altschul-Carroll-Lipman tree weights [L][N].
 * Matches `hyphaeon_gen.primitives.compute_site_acl_tree_weights` bit-for-bit.
 */
inline std::vector<std::vector<double>> compute_site_acl_tree_weights(
    const Eigen::MatrixXd& dist_mat,
    const std::vector<std::vector<uint8_t>>& valid_mask_LxN,
    double eps_rel = 0.02,
    const std::vector<std::vector<int64_t>>* enc_codons_LxN_tcag = nullptr
) {
    const size_t L = valid_mask_LxN.size();
    const size_t N = (L > 0) ? valid_mask_LxN[0].size() : static_cast<size_t>(dist_mat.rows());
    std::vector<std::vector<double>> weights(L, std::vector<double>(N, 0.0));
    if (L == 0 || N == 0) return weights;
    if (N == 1) {
        for (size_t i = 0; i < L; ++i) weights[i][0] = valid_mask_LxN[i][0] ? 1.0 : 0.0;
        return weights;
    }

    std::vector<int64_t> tot_d_r(N);
    std::vector<uint64_t> seq_h(N, 0);
    std::vector<std::vector<int64_t>> sorted_d_r;
    if (enc_codons_LxN_tcag == nullptr) sorted_d_r.resize(N);

    for (size_t t = 0; t < N; ++t) {
        tot_d_r[t] = round_1e8(dist_mat.row(static_cast<Eigen::Index>(t)).sum());
        if (enc_codons_LxN_tcag != nullptr) {
            seq_h[t] = det_seq_hash(*enc_codons_LxN_tcag, t);
        } else {
            sorted_d_r[t].resize(N);
            for (size_t j = 0; j < N; ++j) {
                sorted_d_r[t][j] = static_cast<int64_t>(std::llround(
                    dist_mat(static_cast<Eigen::Index>(t), static_cast<Eigen::Index>(j)) * 1e7));
            }
            std::sort(sorted_d_r[t].begin(), sorted_d_r[t].end());
        }
    }

    size_t r_star = 0;
    for (size_t t = 1; t < N; ++t) {
        if (tot_d_r[t] < tot_d_r[r_star]) {
            r_star = t;
        } else if (tot_d_r[t] == tot_d_r[r_star]) {
            if (enc_codons_LxN_tcag != nullptr ? (seq_h[t] < seq_h[r_star]) : (sorted_d_r[t] < sorted_d_r[r_star])) {
                r_star = t;
            }
        }
    }

    const Eigen::Index eN = static_cast<Eigen::Index>(N);
    const Eigen::Index er = static_cast<Eigen::Index>(r_star);
    Eigen::MatrixXd V(eN, eN);
    for (Eigen::Index a = 0; a < eN; ++a) {
        for (Eigen::Index b = a; b < eN; ++b) {
            double v = 0.5 * (dist_mat(er, a) + dist_mat(er, b) - dist_mat(a, b));
            v = std::max(0.0, v);
            V(a, b) = v;
            V(b, a) = v;
        }
    }
    const double diag_mean = std::max(V.diagonal().mean(), 1e-4);
    const Eigen::MatrixXd V_reg = V + (eps_rel * diag_mean) * Eigen::MatrixXd::Identity(eN, eN);

    std::map<std::vector<uint8_t>, std::vector<double>> cache;
    for (size_t i = 0; i < L; ++i) {
        const auto& v = valid_mask_LxN[i];
        auto it = cache.find(v);
        if (it == cache.end()) {
            std::vector<Eigen::Index> idx;
            for (size_t t = 0; t < N; ++t) {
                if (v[t] != 0) idx.push_back(static_cast<Eigen::Index>(t));
            }
            std::vector<double> w_full(N, 0.0);
            if (idx.empty()) {
                std::fill(w_full.begin(), w_full.end(), 1.0 / static_cast<double>(N));
            } else if (idx.size() == 1) {
                w_full[static_cast<size_t>(idx[0])] = 1.0;
            } else {
                const Eigen::Index m = static_cast<Eigen::Index>(idx.size());
                Eigen::MatrixXd V_sub(m, m);
                for (Eigen::Index a = 0; a < m; ++a) {
                    for (Eigen::Index b = 0; b < m; ++b) {
                        V_sub(a, b) = V_reg(idx[static_cast<size_t>(a)], idx[static_cast<size_t>(b)]);
                    }
                }
                Eigen::VectorXd ones = Eigen::VectorXd::Ones(m);
                Eigen::VectorXd raw = V_sub.ldlt().solve(ones);
                if (!raw.allFinite()) {
                    raw = V_sub.colPivHouseholderQr().solve(ones);
                }
                double s = 0.0;
                for (Eigen::Index a = 0; a < m; ++a) {
                    raw(a) = std::max(0.0, raw(a));
                    s += raw(a);
                }
                if (s <= 1e-15) {
                    for (Eigen::Index a = 0; a < m; ++a) {
                        w_full[static_cast<size_t>(idx[static_cast<size_t>(a)])] = 1.0 / static_cast<double>(m);
                    }
                } else {
                    for (Eigen::Index a = 0; a < m; ++a) {
                        w_full[static_cast<size_t>(idx[static_cast<size_t>(a)])] = raw(a) / s;
                    }
                }
            }
            it = cache.emplace(v, std::move(w_full)).first;
        }
        weights[i] = it->second;
    }
    return weights;
}

inline std::vector<double> compute_global_acl_tree_weights(
    const Eigen::MatrixXd& sub_dist_mat,
    double eps_rel = 0.02,
    const std::vector<std::vector<int64_t>>* sub_enc_codons_tcag = nullptr
) {
    const size_t K = static_cast<size_t>(sub_dist_mat.rows());
    std::vector<std::vector<uint8_t>> mask(1, std::vector<uint8_t>(K, 1));
    auto res = compute_site_acl_tree_weights(sub_dist_mat, mask, eps_rel, sub_enc_codons_tcag);
    return res.empty() ? std::vector<double>{} : res[0];
}

} // namespace hyphaeon_sel

namespace esm_detail {

inline std::string env_or(const char* name, const std::string& fallback) {
    const char* v = std::getenv(name);
    return (v && *v) ? std::string(v) : fallback;
}

inline std::string compute_materialized_sha256(const Alignment& aln) {
    crypto::SHA256 hasher;
    for (size_t i = 0; i < aln.sequences.size(); ++i) {
        const std::string& nm = (i < aln.taxon_names.size()) ? aln.taxon_names[i] : aln.sequences[i].name;
        hasher.update(reinterpret_cast<const uint8_t*>(nm.data()), nm.size());
        const char tab = '\t';
        hasher.update(reinterpret_cast<const uint8_t*>(&tab), 1);
        hasher.update(reinterpret_cast<const uint8_t*>(aln.sequences[i].raw_seq.data()),
                      aln.sequences[i].raw_seq.size());
        const char nl = '\n';
        hasher.update(reinterpret_cast<const uint8_t*>(&nl), 1);
    }
    return hasher.finalize();
}

#if !defined(_WIN32) && !defined(__EMSCRIPTEN__)
struct TempDir {
    std::filesystem::path path;
    TempDir() {
        std::string tmpl = (std::filesystem::temp_directory_path() / "hyphy3_esm_XXXXXX").string();
        std::vector<char> buf(tmpl.begin(), tmpl.end());
        buf.push_back('\0');
        if (!mkdtemp(buf.data())) {
            throw std::runtime_error("ESMBridge: could not create temporary directory");
        }
        path = buf.data();
    }
    ~TempDir() {
        std::error_code ec;
        if (!path.empty()) std::filesystem::remove_all(path, ec);
    }
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;
};

inline std::string tail_of_file(const std::filesystem::path& p, size_t max_lines = 15) {
    std::ifstream in(p);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) lines.push_back(line);
    std::ostringstream os;
    size_t start = lines.size() > max_lines ? lines.size() - max_lines : 0;
    for (size_t i = start; i < lines.size(); ++i) os << "    " << lines[i] << "\n";
    return os.str();
}

inline int run_python(const std::string& python, const std::vector<std::string>& args,
                      const std::filesystem::path& log_path) {
    std::vector<std::string> owned;
    owned.push_back(python);
    owned.insert(owned.end(), args.begin(), args.end());
    std::vector<char*> argv;
    for (auto& s : owned) argv.push_back(s.data());
    argv.push_back(nullptr);

    posix_spawn_file_actions_t fa;
    posix_spawn_file_actions_init(&fa);
    posix_spawn_file_actions_addopen(&fa, STDIN_FILENO, "/dev/null", O_RDONLY, 0);
    posix_spawn_file_actions_addopen(&fa, STDOUT_FILENO, log_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
    posix_spawn_file_actions_adddup2(&fa, STDOUT_FILENO, STDERR_FILENO);

    pid_t pid = 0;
    int rc = posix_spawnp(&pid, python.c_str(), &fa, nullptr, argv.data(), environ);
    posix_spawn_file_actions_destroy(&fa);
    if (rc != 0) {
        throw std::runtime_error(
            "ESMBridge: could not start Python interpreter '" + python + "' (" + std::strerror(rc) +
            "). Set HYPHY3_PYTHON to a Python 3 environment with torch and fair-esm/transformers installed.");
    }
    int status = 0;
    while (waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) throw std::runtime_error("ESMBridge: waitpid failed");
    }
    if (WIFEXITED(status)) return WEXITSTATUS(status);
    return 5;
}

inline std::string find_generator_script() {
    std::vector<std::filesystem::path> candidates;
    std::string env_s = env_or("HYPHY_ESM_SCRIPT", "");
    if (env_s.empty()) env_s = env_or("HYPHY3_ESM_SCRIPT", "");
    if (!env_s.empty()) candidates.emplace_back(env_s);

    std::error_code ec;
    auto cwd = std::filesystem::current_path(ec);
    if (!ec) {
        candidates.push_back(cwd / "scripts" / "generate_site_priors.py");
        candidates.push_back(cwd / ".." / "scripts" / "generate_site_priors.py");
        candidates.push_back(cwd / ".." / ".." / "scripts" / "generate_site_priors.py");
    }
#ifdef HYPHY3_SOURCE_DIR
    candidates.push_back(std::filesystem::path(HYPHY3_SOURCE_DIR) / "scripts" / "generate_site_priors.py");
#endif
    // Fallback relative to standard install layout (<prefix>/bin -> <prefix>/share/hyphy3/scripts)
    if (const char* home = std::getenv("HOME")) {
        candidates.push_back(std::filesystem::path(home) / "Development" / "hyphy-3" / "scripts" / "generate_site_priors.py");
    }

    for (const auto& p : candidates) {
        if (std::filesystem::is_regular_file(p, ec)) {
            return p.string();
        }
    }
    throw std::runtime_error(
        "ESMBridge: could not locate scripts/generate_site_priors.py. Set HYPHY_ESM_SCRIPT to its path.");
}

inline bool is_interactive_tty() {
    return isatty(STDIN_FILENO) && isatty(STDERR_FILENO);
}
#endif

} // namespace esm_detail

/**
 * Reconstruct the length-L reference amino-acid sequence directly in C++ from
 * codon Alignment (+ optional Tree + GeneticCode):
 *   - "map_root"  : joint Viterbi MAP codon at tree root (fallback to consensus on gaps/missing tree)
 *   - "consensus" : per-column majority-rule observed sense amino acid ('-' if all gap)
 *   - "taxon:NAME": specified taxon's sense amino acids (with consensus backfill at gaps)
 */
inline std::string reconstruct_esm_reference_aa(
    const Alignment& aln,
    const Tree* tree,
    const GeneticCode& gcode,
    const std::string& ref_mode = "map_root"
) {
    const size_t C = aln.num_codons;
    const size_t N_taxa = aln.sequences.size();
    const int S = gcode.num_sense_codons;
    if (C == 0 || N_taxa == 0) return {};

    std::string raw_consensus(C, '-');
    std::vector<size_t> col_sense_count(C, 0);
    bool has_majority_cols = false;
    for (size_t c = 0; c < C; ++c) {
        std::array<int, 20> counts{};
        for (size_t t = 0; t < N_taxa; ++t) {
            if (c >= aln.sequences[t].codons.size()) continue;
            int8_t st = aln.sequences[t].codons[c];
            if (st >= 0 && st < S) {
                int8_t aa_idx = Preferences::aa_to_index(gcode.sense_codon_aa[static_cast<size_t>(st)]);
                if (aa_idx >= 0 && aa_idx < 20) {
                    counts[static_cast<size_t>(aa_idx)]++;
                    col_sense_count[c]++;
                }
            }
        }
        if (col_sense_count[c] * 2 >= N_taxa) {
            has_majority_cols = true;
        }
        int best_aa = -1;
        int best_cnt = 0;
        for (int a = 0; a < 20; ++a) {
            if (counts[static_cast<size_t>(a)] > best_cnt) {
                best_cnt = counts[static_cast<size_t>(a)];
                best_aa = a;
            }
        }
        if (best_aa >= 0) {
            raw_consensus[c] = Preferences::INDEX_TO_AA[static_cast<size_t>(best_aa)];
        }
    }

    auto col_occupied = [&](size_t c) -> bool {
        return has_majority_cols ? (col_sense_count[c] * 2 >= N_taxa) : (col_sense_count[c] > 0);
    };

    std::string majority_consensus(C, '-');
    for (size_t c = 0; c < C; ++c) {
        if (col_occupied(c)) {
            majority_consensus[c] = raw_consensus[c];
        }
    }

    if (ref_mode == "consensus") {
        return majority_consensus;
    }

    if (ref_mode.rfind("taxon:", 0) == 0) {
        std::string target = ref_mode.substr(6);
        std::string target_low = target;
        std::transform(target_low.begin(), target_low.end(), target_low.begin(),
                       [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
        size_t hit = N_taxa;
        for (size_t t = 0; t < N_taxa; ++t) {
            const std::string& nm = (t < aln.taxon_names.size()) ? aln.taxon_names[t] : aln.sequences[t].name;
            if (nm == target) { hit = t; break; }
            std::string nm_low = nm;
            std::transform(nm_low.begin(), nm_low.end(), nm_low.begin(),
                           [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
            if (hit == N_taxa && nm_low.find(target_low) != std::string::npos) {
                hit = t;
            }
        }
        if (hit >= N_taxa) {
            throw std::runtime_error("ESMBridge: reference taxon '" + target + "' not found in alignment");
        }
        std::string out(C, '-');
        const auto& seq = aln.sequences[hit];
        for (size_t c = 0; c < C; ++c) {
            if (c < seq.codons.size()) {
                int8_t st = seq.codons[c];
                if (st >= 0 && st < S) {
                    char aa = gcode.sense_codon_aa[static_cast<size_t>(st)];
                    if (Preferences::aa_to_index(aa) >= 0) {
                        out[c] = aa;
                        continue;
                    }
                }
            }
            if (3 * c + 3 <= seq.raw_seq.size()) {
                char c0 = seq.raw_seq[3 * c];
                char c1 = seq.raw_seq[3 * c + 1];
                char c2 = seq.raw_seq[3 * c + 2];
                auto is_gap_char = [](char ch) { return ch == '-' || ch == '.' || ch == '?'; };
                if (!is_gap_char(c0) && !is_gap_char(c1) && !is_gap_char(c2) &&
                    !gcode.is_stop_triplet(c0, c1, c2)) {
                    out[c] = raw_consensus[c];
                }
            }
        }
        return out;
    }

    // "map_root" (default): Viterbi MAP root state under neutral MG94 F3x4
    if (tree != nullptr && tree->num_nodes() > 0 && !aln.patterns.empty() &&
        aln.site_to_pattern.size() == C) {
        MG94Parameters mgp;
        mgp.alpha = 1.0;
        mgp.beta = 0.5;
        MG94Matrix mg;
        Vector cf = (aln.codon_frequencies_f3x4.size() == S)
            ? aln.codon_frequencies_f3x4
            : Vector::Constant(S, 1.0 / static_cast<Scalar>(S));
        Eigen::Matrix<Scalar, 3, 4> pos_f = aln.pos_nuc_frequencies;
        if (pos_f.minCoeff() <= 0.0) pos_f.setConstant(0.25);
        mg.update(mgp, pos_f, cf, gcode);
        Scalar bl_conv = (mg.scale_factor > 1e-12) ? (3.0 / mg.scale_factor) : 1.0;

        std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(*tree, aln);
        std::vector<Matrix> P_branches(tree->num_nodes(), Matrix::Identity(S, S));
        for (const auto& node : tree->nodes) {
            if (node.id != tree->root_id && node.parent_id != INVALID_INDEX) {
                Scalar tb = std::max<Scalar>(1e-4, node.branch_length) * bl_conv;
                P_branches[static_cast<size_t>(node.id)] = mg.transition_matrix(tb);
            }
        }

        const size_t P = aln.patterns.size();
        std::vector<int8_t> pat_root_codon(P, -1);
        for (size_t p = 0; p < P; ++p) {
            auto vr = ancestral::reconstruct_viterbi_states(
                *tree, aln.patterns[p], leaf_to_taxon, P_branches, mg.pi, S
            );
            pat_root_codon[p] = vr.root_state;
        }

        std::string out = majority_consensus;
        for (size_t c = 0; c < C; ++c) {
            if (!col_occupied(c)) continue;
            size_t pid = aln.site_to_pattern[c];
            int8_t rc = (pid < P) ? pat_root_codon[pid] : -1;
            if (rc >= 0 && rc < S) {
                char aa = gcode.sense_codon_aa[static_cast<size_t>(rc)];
                if (Preferences::aa_to_index(aa) >= 0) {
                    out[c] = aa;
                }
            }
        }
        return out;
    }

    return majority_consensus;
}

class ESMBridge {
public:
    static Preferences resolve_site_priors(
        const Alignment& aln,
        const Tree* tree,
        const GeneticCode& gcode,
        const ESMBridgeOptions& opts
    ) {
        // 1. Explicit precomputed file path (works identically natively & in WASM)
        if (!opts.site_priors_path.empty() && std::filesystem::exists(opts.site_priors_path)) {
            Preferences p = Preferences::load_auto(opts.site_priors_path, Preferences::MIN_PREF_DEFAULT, opts.use_medoid_coupled_field);
            return slice_priors_for_alignment(p, aln);
        }

        const std::string mat_sha = esm_detail::compute_materialized_sha256(aln);
        const std::string file_sha = (!opts.alignment_filepath.empty() && std::filesystem::exists(opts.alignment_filepath))
            ? crypto::SHA256::hash_file(opts.alignment_filepath)
            : std::string{};

        std::string cache_path = !opts.site_priors_path.empty()
            ? opts.site_priors_path
            : (opts.alignment_filepath.empty() ? std::string{} : (opts.alignment_filepath + ".esm_priors.json"));

        // 2. Cached sibling file check
        if (!cache_path.empty() && std::filesystem::exists(cache_path)) {
            try {
                Preferences cached = Preferences::from_site_priors_json(cache_path, opts.use_medoid_coupled_field);
                const auto& meta = cached.metadata();
                bool model_ok = meta.model_name.empty() || meta.model_name == opts.model_name;
                bool ref_ok = (meta.schema == "hyphy3_landscape_v1") ||
                              opts.ref_mode.empty() ||
                              meta.reference_mode.empty() ||
                              meta.reference_mode == opts.ref_mode;
                bool sha_ok = meta.alignment_sha256.empty() ||
                              meta.alignment_sha256 == mat_sha ||
                              (!file_sha.empty() && meta.alignment_sha256 == file_sha);
                if (model_ok && ref_ok && sha_ok) {
                    Preferences sliced = slice_priors_for_alignment(cached, aln);
                    if (!opts.quiet) {
                        std::cout << Console::info("ℹ") << " "
                                  << Console::bold("Loaded cached ESM-2 site priors: ")
                                  << Console::brand(cache_path)
                                  << " (" << meta.model_name << ", " << sliced.num_sites() << " sites)\n";
                    }
                    return sliced;
                }
            } catch (const std::exception&) {
                // Invalid or stale cache file; regenerate below natively
            }
        }

#if defined(__EMSCRIPTEN__) || defined(_WIN32)
        (void)tree;
        (void)gcode;
        throw std::runtime_error(
            "On-the-fly ESM-2 PyTorch inference is unavailable in WebAssembly / Windows builds; "
            "precompute priors via scripts/generate_site_priors.py and pass --site-priors <file.json>.");
#else
        const std::string script_path = esm_detail::find_generator_script();
        std::string python = esm_detail::env_or("HYPHY3_PYTHON", "");
        if (python.empty()) python = esm_detail::env_or("HYPHY_PYTHON", "python3");

        esm_detail::TempDir tmp;
        const auto log_path = tmp.path / "esm_priors.log";
        const auto ref_path = tmp.path / "ref_aa.txt";
        const auto out_tmp_json = tmp.path / "site_priors.json";
        std::string target_out = out_tmp_json.string();
        if (!cache_path.empty()) {
            std::filesystem::path cp(cache_path);
            std::filesystem::path parent = cp.has_parent_path() ? cp.parent_path() : std::filesystem::path(".");
            if (!opts.site_priors_path.empty() || ::access(parent.c_str(), W_OK) == 0) {
                target_out = cache_path;
            }
        }

        // Offline probe (--check --no-download)
        int rc = esm_detail::run_python(
            python,
            {script_path, "--check", "--no-download", "--model", opts.model_name},
            log_path
        );

        bool allow_dl = opts.allow_download;
        {
            std::string env_dl = esm_detail::env_or("HYPHY3_ESM_DOWNLOAD", "");
            if (env_dl == "1" || env_dl == "true" || env_dl == "yes") allow_dl = true;
        }

        if (rc == 3) {
            throw std::runtime_error(
                "ESM-2 site priors requested (--esm) but required Python packages (torch + fair-esm or transformers) "
                "could not be imported by '" + python + "'. Set HYPHY3_PYTHON or supply --site-priors <file.json>. Details:\n" +
                esm_detail::tail_of_file(log_path));
        } else if (rc == 4) {
            const auto* info = find_esm_model_info(opts.model_name);
            const size_t mb = info ? info->approx_mb : 2500;
            if (opts.forbid_download) {
                throw std::runtime_error(
                    "ESM-2 weights for '" + opts.model_name + "' are not cached locally and --no-esm-download is set.\n"
                    "Precompute via: python3 " + script_path + " --alignment <file> --model " + opts.model_name +
                    " --output <priors.json>, then pass --site-priors <priors.json>.");
            }
            if (!allow_dl) {
                if (esm_detail::is_interactive_tty()) {
                    std::cerr << "\nESM-2 weights ('" << opts.model_name << "', ~" << mb
                              << " MB) are not cached on this machine.\n"
                              << "Download now into local PyTorch/HuggingFace cache? [y/N] " << std::flush;
                    std::string ans;
                    if (std::getline(std::cin, ans) && !ans.empty() && (ans[0] == 'y' || ans[0] == 'Y')) {
                        allow_dl = true;
                    }
                }
                if (!allow_dl) {
                    throw std::runtime_error(
                        "ESM-2 weights for '" + opts.model_name + "' (~" + std::to_string(mb) +
                        " MB) are not cached locally and download was not authorized.\n"
                        "Pass --esm-download (or set HYPHY3_ESM_DOWNLOAD=1) to authorize downloading, or supply --site-priors <file.json>.");
                }
            }
        } else if (rc != 0) {
            throw std::runtime_error(
                "ESM-2 bridge availability check failed (exit " + std::to_string(rc) + "). Details:\n" +
                esm_detail::tail_of_file(log_path));
        }

        // Write reference AA sequence + optional K=4 medoids JSON + FASTA cleanly to temp files
        const std::string ref_aa = reconstruct_esm_reference_aa(aln, tree, gcode, opts.ref_mode);
        {
            std::ofstream rf(ref_path);
            if (!rf.is_open()) {
                throw std::runtime_error("ESMBridge: failed to write temp reference AA file");
            }
            rf << ref_aa << "\n";
        }

        std::string medoids_arg;
        if (opts.ref_mode == "k4_dispersed") {
            const size_t N = aln.sequences.size();
            const size_t L = aln.num_codons;
            auto enc_tcag = hyphaeon_sel::encode_alignment_tcag_codons(aln, gcode);
            Eigen::MatrixXd dmat;
            if (tree != nullptr && !tree->nodes.empty()) {
                std::vector<std::string> taxa_order(N);
                for (size_t t = 0; t < N; ++t) {
                    taxa_order[t] = (t < aln.taxon_names.size()) ? aln.taxon_names[t] : aln.sequences[t].name;
                }
                dmat = hyphaeon_sel::compute_tree_patristic_matrix(*tree, taxa_order);
            } else {
                dmat = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(N), static_cast<Eigen::Index>(N));
                for (size_t a = 0; a < N; ++a) {
                    for (size_t b = a + 1; b < N; ++b) {
                        size_t diff = 0, cnt = 0;
                        for (size_t i = 0; i < L; ++i) {
                            if (enc_tcag[i][a] < hyphaeon_sel::TCAG_GAP_INDEX && enc_tcag[i][b] < hyphaeon_sel::TCAG_GAP_INDEX) {
                                ++cnt;
                                if (enc_tcag[i][a] != enc_tcag[i][b]) ++diff;
                            }
                        }
                        double d = (cnt > 0) ? (static_cast<double>(diff) / static_cast<double>(cnt)) : 1.0;
                        dmat(static_cast<Eigen::Index>(a), static_cast<Eigen::Index>(b)) = d;
                        dmat(static_cast<Eigen::Index>(b), static_cast<Eigen::Index>(a)) = d;
                    }
                }
            }
            auto medoids = hyphaeon_sel::select_k_dispersed_medoids(dmat, enc_tcag, 4);
            const size_t K = medoids.size();
            Eigen::MatrixXd sub_d = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(K), static_cast<Eigen::Index>(K));
            std::vector<std::vector<int64_t>> sub_enc(L, std::vector<int64_t>(K, hyphaeon_sel::TCAG_GAP_INDEX));
            std::vector<std::vector<uint8_t>> sub_mask(L, std::vector<uint8_t>(K, 0));
            for (size_t a = 0; a < K; ++a) {
                for (size_t b = 0; b < K; ++b) {
                    sub_d(static_cast<Eigen::Index>(a), static_cast<Eigen::Index>(b)) =
                        dmat(static_cast<Eigen::Index>(medoids[a]), static_cast<Eigen::Index>(medoids[b]));
                }
                for (size_t i = 0; i < L; ++i) {
                    sub_enc[i][a] = enc_tcag[i][medoids[a]];
                    sub_mask[i][a] = (sub_enc[i][a] < hyphaeon_sel::TCAG_GAP_INDEX) ? 1 : 0;
                }
            }
            auto site_w = hyphaeon_sel::compute_site_acl_tree_weights(sub_d, sub_mask, 0.02, &sub_enc);

            nlohmann::json mj;
            mj["reference_sequence_aa"] = ref_aa;
            mj["medoids"] = nlohmann::json::array();
            for (size_t a = 0; a < K; ++a) {
                size_t tidx = medoids[a];
                std::string m_aa(L, '-');
                const auto& seq = aln.sequences[tidx];
                for (size_t c = 0; c < L && c < seq.codons.size(); ++c) {
                    int8_t st = seq.codons[c];
                    if (st >= 0 && st < gcode.num_sense_codons) {
                        char ch = gcode.sense_codon_aa[static_cast<size_t>(st)];
                        if (Preferences::aa_to_index(ch) >= 0) m_aa[c] = ch;
                    }
                }
                mj["medoids"].push_back({
                    {"taxon_index", tidx},
                    {"name", (tidx < aln.taxon_names.size()) ? aln.taxon_names[tidx] : seq.name},
                    {"aa_seq", m_aa}
                });
            }
            mj["site_weights"] = site_w;
            const auto medoids_path = tmp.path / "medoids.json";
            std::ofstream mf(medoids_path);
            if (!mf.is_open()) {
                throw std::runtime_error("ESMBridge: failed to write temp medoids JSON file");
            }
            mf << mj.dump() << "\n";
            medoids_arg = medoids_path.string();
        }

        std::string aln_arg = opts.alignment_filepath;
        if (aln_arg.empty() || !std::filesystem::exists(aln_arg)) {
            const auto tmp_fa = tmp.path / "aligned_codons.fna";
            std::ofstream fa(tmp_fa);
            for (size_t t = 0; t < aln.sequences.size(); ++t) {
                const std::string& nm = (t < aln.taxon_names.size()) ? aln.taxon_names[t] : aln.sequences[t].name;
                fa << ">" << nm << "\n" << aln.sequences[t].raw_seq << "\n";
            }
            aln_arg = tmp_fa.string();
        }

        if (!opts.quiet) {
            std::cout << Console::info("ℹ") << " "
                      << Console::bold("Extracting ESM-2 masked-marginal site priors: ")
                      << Console::brand(opts.model_name)
                      << " (ref=" << opts.ref_mode << ", " << aln.num_codons << " sites, device=" << opts.device << ")...\n"
                      << std::flush;
        }

        std::vector<std::string> run_args = {
            script_path,
            "--alignment", aln_arg,
            "--output", target_out,
            "--model", opts.model_name,
            "--ref-aa-file", ref_path.string(),
            "--ref-mode", opts.ref_mode,
            "--alignment-sha256", mat_sha,
            "--device", opts.device
        };
        if (!medoids_arg.empty()) {
            run_args.push_back("--medoids-json");
            run_args.push_back(medoids_arg);
        }
        if (!allow_dl) {
            run_args.push_back("--no-download");
        }

        rc = esm_detail::run_python(python, run_args, log_path);
        if (rc != 0 || !std::filesystem::exists(target_out)) {
            throw std::runtime_error(
                "ESM-2 prior extraction failed (exit " + std::to_string(rc) + "). Details:\n" +
                esm_detail::tail_of_file(log_path));
        }

        Preferences loaded = Preferences::from_site_priors_json(target_out, opts.use_medoid_coupled_field);
        if (!opts.quiet) {
            std::cout << Console::success("✔") << " "
                      << Console::bold("Cached ESM-2 site priors to: ")
                      << Console::brand(target_out)
                      << (loaded.metadata().windowed_inference ? " [sliding-window]" : "") << "\n";
        }
        return slice_priors_for_alignment(loaded, aln);
#endif
    }
};

} // namespace hyphy::core
