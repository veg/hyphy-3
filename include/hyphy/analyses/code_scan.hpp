#pragma once

#include "hyphy/core/alignment.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/neighbor_joining.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/types.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "nlohmann/json.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <limits>
#include <numeric>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

// Canonical NCBI BLOSUM62 indexed by ARNDCQEGHILKMFPSTWYV, mapped to any AA char.
inline int blosum62_score(char a, char b) {
    static constexpr const char* ORDER = "ARNDCQEGHILKMFPSTWYV";
    static constexpr int MAT[20][20] = {
        { 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
        {-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
        {-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
        {-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
        { 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
        {-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
        {-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
        { 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
        {-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
        {-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
        {-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
        {-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
        {-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
        {-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
        {-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
        { 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
        { 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
        {-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
        {-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
        { 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
    };
    auto idx_of = [](char ch) -> int {
        ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        for (int i = 0; i < 20; ++i) {
            if (ORDER[i] == ch) return i;
        }
        return -1;
    };
    int ia = idx_of(a);
    int ib = idx_of(b);
    if (ia < 0 || ib < 0) return -8;
    return MAT[ia][ib];
}

inline Scalar binomial_upper_tail(size_t k, size_t n, double p) {
    if (k == 0) return 1.0;
    if (n == 0 || k > n) return 0.0;
    p = std::clamp(p, 1e-12, 1.0 - 1e-12);
    double log_p = std::log(p);
    double log_q = std::log(1.0 - p);
    double lgn1 = std::lgamma(static_cast<double>(n) + 1.0);
    double sum = 0.0;
    for (size_t i = k; i <= n; ++i) {
        double log_pmf = lgn1 - std::lgamma(static_cast<double>(i) + 1.0)
                         - std::lgamma(static_cast<double>(n - i) + 1.0)
                         + static_cast<double>(i) * log_p
                         + static_cast<double>(n - i) * log_q;
        sum += std::exp(log_pmf);
    }
    return std::clamp(sum, 0.0, 1.0);
}

inline std::string codon64_to_str(int c64) {
    static constexpr char NUCS[4] = {'A', 'C', 'G', 'T'};
    if (c64 < 0 || c64 >= 64) return "---";
    return std::string{NUCS[(c64 >> 4) & 3], NUCS[(c64 >> 2) & 3], NUCS[c64 & 3]};
}

inline char aa_idx_to_char(int8_t idx) {
    static constexpr const char* HYPHY_AA = "FLIMVSPTAYXHQNKDECWRG";
    if (idx < 0 || idx >= 21 || idx == 10) return '*';
    return HYPHY_AA[idx];
}

inline int8_t aa_char_to_hyphy_idx(char aa) {
    static constexpr const char* HYPHY_AA = "FLIMVSPTAYXHQNKDECWRG";
    char u = static_cast<char>(std::toupper(static_cast<unsigned char>(aa)));
    if (u == '*' || u == 'X') return 10;
    for (int8_t i = 0; i < 21; ++i) {
        if (i != 10 && HYPHY_AA[i] == u) return i;
    }
    return -1;
}

// 64-state codon alignment preserving TAA=48, TAG=50, TGA=56 verbatim.
struct Codon64Pattern {
    std::vector<int8_t> states;      // 0..63 or -1 if ambiguous/gap
    std::vector<uint64_t> masks;     // 64-bit mask over 0..63
    size_t weight = 0;
    std::vector<size_t> sites;
};

struct Codon64Alignment {
    std::vector<std::string> taxon_names;
    std::unordered_map<std::string, std::string> header_branch_tags;
    std::vector<std::string> raw_seqs;
    std::vector<std::vector<int8_t>> codons;    // [taxon][site] in 0..63 or -1
    std::vector<std::vector<uint64_t>> masks;   // [taxon][site] 64-bit
    size_t num_taxa = 0;
    size_t num_codons = 0;
    std::string embedded_tree_newick;

    Eigen::Matrix<Scalar, 3, 4> pos_nuc_freqs = Eigen::Matrix<Scalar, 3, 4>::Zero();
    std::array<Scalar, 64> pi_f3x4{};
    std::vector<Codon64Pattern> patterns;
    std::vector<size_t> site_to_pattern;

    static Codon64Alignment from_raw_sequences(
        const std::vector<std::pair<std::string, std::string>>& seqs,
        const std::string& embedded_nwk = ""
    ) {
        if (seqs.size() < 2) {
            throw std::runtime_error("Codon64Alignment requires at least 2 taxa.");
        }
        Codon64Alignment out;
        out.embedded_tree_newick = embedded_nwk;
        out.num_taxa = seqs.size();
        std::vector<Sequence> tmp_seqs;
        tmp_seqs.reserve(seqs.size());
        size_t min_len = std::numeric_limits<size_t>::max();
        for (const auto& [nm, raw] : seqs) {
            Sequence sq;
            sq.name = nm;
            sq.raw_seq = raw;
            tmp_seqs.push_back(std::move(sq));
            min_len = std::min(min_len, raw.size());
        }
        Alignment::normalize_trailing_branch_tags(tmp_seqs, out.header_branch_tags);
        for (auto& sq : tmp_seqs) {
            out.taxon_names.push_back(std::move(sq.name));
            out.raw_seqs.push_back(std::move(sq.raw_seq));
        }
        if (min_len < 3) {
            throw std::runtime_error("Codon64Alignment sequences are too short (< 3 nucleotides).");
        }
        const size_t first_len = out.raw_seqs[0].size();
        for (size_t i = 0; i < out.raw_seqs.size(); ++i) {
            if (out.raw_seqs[i].size() != first_len) {
                throw std::runtime_error(
                    "Codon64Alignment requires equal-length aligned codon sequences ('" +
                    out.taxon_names[0] + "' has " + std::to_string(first_len) + " nt vs '" +
                    out.taxon_names[i] + "' with " + std::to_string(out.raw_seqs[i].size()) + " nt).");
            }
        }
        if (first_len % 3 != 0) {
            throw std::runtime_error(
                "Codon64Alignment sequence length (" + std::to_string(first_len) +
                " nt; remainder " + std::to_string(first_len % 3) +
                " mod 3) must be divisible by 3.");
        }
        out.num_codons = first_len / 3;
        out.finalize();
        return out;
    }

    static Codon64Alignment from_file(const std::string& filepath) {
        Alignment raw_aln = Alignment::load_unfinalized(filepath);
        std::vector<std::pair<std::string, std::string>> seqs;
        seqs.reserve(raw_aln.sequences.size());
        for (const auto& s : raw_aln.sequences) {
            seqs.emplace_back(s.name, s.raw_seq);
        }
        return from_raw_sequences(seqs, raw_aln.embedded_tree_newick);
    }

    Alignment to_nucleotide_alignment() const {
        Alignment nuc;
        for (size_t t = 0; t < num_taxa; ++t) {
            nuc.add_sequence(taxon_names[t], raw_seqs[t]);
        }
        nuc.header_branch_tags = header_branch_tags;
        nuc.embedded_tree_newick = embedded_tree_newick;
        nuc.finalize_nucleotide();
        return nuc;
    }

    void finalize() {
        codons.assign(num_taxa, std::vector<int8_t>(num_codons, -1));
        masks.assign(num_taxa, std::vector<uint64_t>(num_codons, ~uint64_t(0)));
        std::array<std::array<double, 4>, 3> counts{};
        for (int p = 0; p < 3; ++p) counts[p].fill(1.0); // Laplace smoothing avoids zero equilibrium

        for (size_t t = 0; t < num_taxa; ++t) {
            const std::string& seq = raw_seqs[t];
            for (size_t c = 0; c < num_codons; ++c) {
                char c0 = seq[3 * c];
                char c1 = seq[3 * c + 1];
                char c2 = seq[3 * c + 2];
                uint8_t m0 = char_to_iupac_mask(c0);
                uint8_t m1 = char_to_iupac_mask(c1);
                uint8_t m2 = char_to_iupac_mask(c2);
                int8_t n0 = char_to_nuc(c0);
                int8_t n1 = char_to_nuc(c1);
                int8_t n2 = char_to_nuc(c2);
                if (n0 >= 0) counts[0][n0] += 1.0;
                if (n1 >= 0) counts[1][n1] += 1.0;
                if (n2 >= 0) counts[2][n2] += 1.0;

                if (n0 >= 0 && n1 >= 0 && n2 >= 0) {
                    int8_t c64 = static_cast<int8_t>(16 * n0 + 4 * n1 + n2);
                    codons[t][c] = c64;
                    masks[t][c] = (uint64_t(1) << c64);
                } else {
                    uint64_t mask = 0;
                    if (m0 == 0xF && m1 == 0xF && m2 == 0xF) {
                        mask = ~uint64_t(0);
                    } else {
                        for (int i = 0; i < 4; ++i) {
                            if (!(m0 & (1 << i))) continue;
                            for (int j = 0; j < 4; ++j) {
                                if (!(m1 & (1 << j))) continue;
                                for (int k = 0; k < 4; ++k) {
                                    if (!(m2 & (1 << k))) continue;
                                    mask |= (uint64_t(1) << (16 * i + 4 * j + k));
                                }
                            }
                        }
                        if (mask == 0) mask = ~uint64_t(0);
                    }
                    codons[t][c] = -1;
                    masks[t][c] = mask;
                }
            }
        }

        for (int p = 0; p < 3; ++p) {
            double s = counts[p][0] + counts[p][1] + counts[p][2] + counts[p][3];
            for (int b = 0; b < 4; ++b) {
                pos_nuc_freqs(p, b) = std::max(1e-6, counts[p][b] / s);
            }
            Scalar ps = pos_nuc_freqs.row(p).sum();
            pos_nuc_freqs.row(p) /= ps;
        }
        double sum_pi = 0.0;
        for (int c64 = 0; c64 < 64; ++c64) {
            int i = (c64 >> 4) & 3;
            int j = (c64 >> 2) & 3;
            int k = c64 & 3;
            pi_f3x4[c64] = std::max(1e-10, pos_nuc_freqs(0, i) * pos_nuc_freqs(1, j) * pos_nuc_freqs(2, k));
            sum_pi += pi_f3x4[c64];
        }
        for (int c64 = 0; c64 < 64; ++c64) {
            pi_f3x4[c64] /= sum_pi;
        }

        // Pattern compression over 64-bit masks
        patterns.clear();
        site_to_pattern.assign(num_codons, 0);
        std::unordered_map<std::string, size_t> key_to_pat;
        key_to_pat.reserve(num_codons * 2);
        for (size_t c = 0; c < num_codons; ++c) {
            std::string key;
            key.resize(num_taxa * 8);
            for (size_t t = 0; t < num_taxa; ++t) {
                uint64_t mk = masks[t][c];
                std::memcpy(key.data() + t * 8, &mk, 8);
            }
            auto it = key_to_pat.find(key);
            if (it == key_to_pat.end()) {
                size_t pid = patterns.size();
                key_to_pat.emplace(std::move(key), pid);
                Codon64Pattern pat;
                pat.states.resize(num_taxa);
                pat.masks.resize(num_taxa);
                for (size_t t = 0; t < num_taxa; ++t) {
                    pat.states[t] = codons[t][c];
                    pat.masks[t] = masks[t][c];
                }
                pat.weight = 1;
                pat.sites.push_back(c);
                patterns.push_back(std::move(pat));
                site_to_pattern[c] = pid;
            } else {
                size_t pid = it->second;
                patterns[pid].weight++;
                patterns[pid].sites.push_back(c);
                site_to_pattern[c] = pid;
            }
        }
    }
};

struct Codon64RegimeParams {
    GTRParameters gtr;
    Scalar omega = 0.25;
    Scalar delta_2h = 0.0;
    Scalar psi_3h = 0.0;
    Scalar stop_penalty = 1e-3; // Halpern-Bruno equilibrium penalty for stop codons
};

// Exact reversible 64x64 1H+2H+3H codon CTMC with code-invariant neutral mutation scale mu_mut.
class Codon64RegimeEigen {
public:
    using Mat64 = Eigen::Matrix<double, 64, 64>;
    using Vec64 = Eigen::Matrix<double, 64, 1>;

    Vec64 pi = Vec64::Constant(1.0 / 64.0);
    Vec64 sqrt_pi = Vec64::Constant(1.0 / 8.0);
    Vec64 inv_sqrt_pi = Vec64::Constant(8.0);
    Vec64 eigenvalues = Vec64::Zero();
    Mat64 U_pi = Mat64::Zero(); // diag(1/sqrt(pi)) * V
    Mat64 V_pi = Mat64::Zero(); // V^T * diag(sqrt(pi))
    Mat64 Q = Mat64::Zero();
    double mu_mut = 1.0;
    double db_max_error = 0.0;
    double max_sym_scale = 1.0;
    std::array<int8_t, 64> translation{};

    static double compute_code_invariant_mu(
        const Eigen::Matrix<Scalar, 3, 4>& pos_freqs,
        const std::array<Scalar, 64>& pi_f3x4,
        const GTRParameters& gtr,
        double delta_2h,
        double psi_3h
    ) {
        const double r[4][4] = {
            {0.0, gtr.theta_AC, 1.0, gtr.theta_AT},
            {gtr.theta_AC, 0.0, gtr.theta_CG, gtr.theta_CT},
            {1.0, gtr.theta_CG, 0.0, gtr.theta_GT},
            {gtr.theta_AT, gtr.theta_CT, gtr.theta_GT, 0.0}
        };
        double total = 0.0;
        for (int u = 0; u < 64; ++u) {
            const int ui[3] = {(u >> 4) & 3, (u >> 2) & 3, u & 3};
            const double pu = pi_f3x4[u];
            double row = 0.0;
            for (int v = 0; v < 64; ++v) {
                if (u == v) continue;
                const int vi[3] = {(v >> 4) & 3, (v >> 2) & 3, v & 3};
                int d = 0;
                double prod = 1.0;
                for (int p = 0; p < 3; ++p) {
                    if (ui[p] != vi[p]) {
                        ++d;
                        prod *= r[ui[p]][vi[p]] * pos_freqs(p, vi[p]);
                    }
                }
                double wd = (d == 1) ? 1.0 : ((d == 2) ? delta_2h : psi_3h);
                row += prod * wd;
            }
            total += pu * row;
        }
        return std::max(1e-12, total / 3.0);
    }

    void update(
        const std::array<int8_t, 64>& tbl,
        const Eigen::Matrix<Scalar, 3, 4>& pos_freqs,
        const std::array<Scalar, 64>& pi_f3x4,
        const Codon64RegimeParams& params
    ) {
        translation = tbl;
        const double eps = std::clamp(static_cast<double>(params.stop_penalty), 1e-8, 1.0);
        const double omega = std::max(1e-6, static_cast<double>(params.omega));
        const double delta = std::max(0.0, static_cast<double>(params.delta_2h));
        const double psi = std::max(0.0, static_cast<double>(params.psi_3h));

        const double r[4][4] = {
            {0.0, params.gtr.theta_AC, 1.0, params.gtr.theta_AT},
            {params.gtr.theta_AC, 0.0, params.gtr.theta_CG, params.gtr.theta_CT},
            {1.0, params.gtr.theta_CG, 0.0, params.gtr.theta_GT},
            {params.gtr.theta_AT, params.gtr.theta_CT, params.gtr.theta_GT, 0.0}
        };

        // Equilibrium distribution pi_u proportional to h_u * pi_f3x4[u]
        double z = 0.0;
        for (int u = 0; u < 64; ++u) {
            double h = (tbl[u] == 10) ? eps : 1.0;
            pi(u) = h * pi_f3x4[u];
            z += pi(u);
        }
        pi /= z;
        for (int u = 0; u < 64; ++u) {
            double pu = std::max(1e-18, pi(u));
            sqrt_pi(u) = std::sqrt(pu);
            inv_sqrt_pi(u) = 1.0 / sqrt_pi(u);
        }

        mu_mut = compute_code_invariant_mu(pos_freqs, pi_f3x4, params.gtr, delta, psi);
        const double inv_mu = 1.0 / mu_mut;

        Q.setZero();
        for (int u = 0; u < 64; ++u) {
            const int ui[3] = {(u >> 4) & 3, (u >> 2) & 3, u & 3};
            const bool u_stop = (tbl[u] == 10);
            double row_sum = 0.0;
            for (int v = 0; v < 64; ++v) {
                if (u == v) continue;
                const int vi[3] = {(v >> 4) & 3, (v >> 2) & 3, v & 3};
                int d = 0;
                double m_uv = 1.0;
                for (int p = 0; p < 3; ++p) {
                    if (ui[p] != vi[p]) {
                        ++d;
                        m_uv *= r[ui[p]][vi[p]] * pos_freqs(p, vi[p]);
                    }
                }
                double wd = (d == 1) ? 1.0 : ((d == 2) ? delta : psi);
                if (wd <= 0.0) continue;
                const bool v_stop = (tbl[v] == 10);
                double sel = 1.0;
                if (!u_stop && v_stop) {
                    sel = eps;
                } else if (u_stop && !v_stop) {
                    sel = 1.0;
                } else if (!u_stop && !v_stop) {
                    sel = (tbl[u] == tbl[v]) ? 1.0 : omega;
                } else {
                    sel = 1.0;
                }
                double q_uv = inv_mu * m_uv * wd * sel;
                Q(u, v) = q_uv;
                row_sum += q_uv;
            }
            Q(u, u) = -row_sum;
        }

        // Exact detailed balance verification: |pi_u Q_uv - pi_v Q_vu|
        db_max_error = 0.0;
        Mat64 S;
        S.setZero();
        for (int u = 0; u < 64; ++u) {
            S(u, u) = Q(u, u);
            for (int v = u + 1; v < 64; ++v) {
                double f_uv = pi(u) * Q(u, v);
                double f_vu = pi(v) * Q(v, u);
                db_max_error = std::max(db_max_error, std::abs(f_uv - f_vu));
                double s_sym = 0.5 * (Q(u, v) * sqrt_pi(u) * inv_sqrt_pi(v)
                                    + Q(v, u) * sqrt_pi(v) * inv_sqrt_pi(u));
                S(u, v) = s_sym;
                S(v, u) = s_sym;
            }
        }

        Eigen::SelfAdjointEigenSolver<Mat64> es(S);
        if (es.info() != Eigen::Success) {
            throw std::runtime_error("64-codon CTMC SelfAdjointEigenSolver failed.");
        }
        eigenvalues = es.eigenvalues();
        for (int k = 0; k < 64; ++k) {
            if (eigenvalues(k) > 0.0) eigenvalues(k) = 0.0;
        }
        const Mat64& V = es.eigenvectors();
        U_pi = inv_sqrt_pi.asDiagonal() * V;
        V_pi = V.transpose() * sqrt_pi.asDiagonal();
        max_sym_scale = sqrt_pi.maxCoeff() * inv_sqrt_pi.maxCoeff();
    }

    Mat64 transition_matrix(double t) const {
        if (t <= 0.0) return Mat64::Identity();
        Vec64 exp_l = (eigenvalues * t).array().exp().matrix();
        Mat64 P = U_pi * exp_l.asDiagonal() * V_pi;
        for (int r = 0; r < 64; ++r) {
            double rs = 0.0;
            for (int c = 0; c < 64; ++c) {
                if (P(r, c) < 0.0) P(r, c) = 0.0;
                rs += P(r, c);
            }
            if (rs > 0.0 && std::abs(rs - 1.0) > 1e-12) {
                P.row(r) /= rs;
            }
        }
        return P;
    }

    void apply_transition_to_vec(double t, const Vec64& v, Vec64& tmp, Vec64& out) const {
        if (t <= 0.0) {
            out = v;
            return;
        }
        if (max_sym_scale <= 1e4) {
            double v_max = v.maxCoeff();
            if (v_max <= 0.0) {
                out.setZero();
                return;
            }
            tmp.noalias() = V_pi * v;
            tmp.array() *= (eigenvalues * t).array().exp();
            out.noalias() = U_pi * tmp;
            if (out.minCoeff() > 1e-11 * v_max) return;
        }
        out.noalias() = transition_matrix(t) * v;
    }
};

struct CodeScanRegimeSpec {
    std::string tag;           // e.g. "FG"
    std::string code_name;     // e.g. "Universal+TAG=E"
    std::string overrides;     // e.g. "TAG=E"
    std::array<int8_t, 64> translation{};
    size_t branch_count = 0;
};

struct CodeScanSettings {
    std::string base_code = "Universal";
    std::string branches_spec;             // Optional --branches tag/tip spec when --branch-code omitted
    std::string branch_code_spec;          // e.g. "FG:TAG=E" or "FG1:TAG=E;FG2:TGC=W"
    std::string scan_mode = "auto";        // auto | stops | wobble | all
    std::string focal_codons_csv;          // Optional explicit CSV of focal codons
    std::string terminal_boundary_spec;    // "", "auto", "<col_1based>", or "<start_1based>-<end_1based>"
    std::string internal_nodes_mode = "All";
    bool multi_hit = false;
    bool auto_promote_m3 = true;
    Scalar stop_penalty = 1e-3;
    int null_controls = 14;
    bool quiet = false;
};

struct CodeScanTerminalBoundaryAudit {
    bool enabled = false;
    std::string spec;
    size_t boundary_start_1based = 0;
    size_t boundary_end_1based = 0;
    size_t core_codons = 0;
    size_t boundary_codons = 0;
    size_t post_tail_codons = 0;
    Scalar fg_terminal_candidate_fraction = 0.0;
    Scalar bg_canonical_stop_fraction = 0.0;
    size_t plus1_atg_overlap_count = 0;
    size_t plus2_atg_overlap_count = 0;
    size_t fg_evaluated_termini = 0;
    Scalar atg_overlap_fraction = 0.0;
    bool atg_overlap_confounder_warning = false;
    Scalar post_tail_gap_or_stop_fraction_fg = 0.0;
    Scalar post_tail_gap_or_stop_fraction_bg = 0.0;
};

struct GeneticCodeStage0Audit {
    bool evaluated = false;
    bool conflict_detected = false;
    bool auto_switched = false;
    std::string requested_code = "Universal";
    std::string active_code = "Universal";
    std::string recommended_code = "Universal";
    size_t internal_base_stops = 0;
    size_t taxa_with_internal_base_stops = 0;
    Scalar base_m0_log_l = 0.0;
    Scalar best_m0_log_l = 0.0;
    Scalar delta_log_l = 0.0;
    Scalar delta_bic = 0.0;
    std::string warning = "";
};

struct CodeScanCandidateAA {
    char aa = '*';
    Scalar log_l = 0.0;
    Scalar delta_ll_vs_base = 0.0;
    Scalar akaike_weight = 0.0;
    Scalar delta_ll_multihit = 0.0;
};

struct CodeScanFocalCodonResult {
    std::string codon;
    char base_aa = '*';
    char best_aa = '*';
    Scalar best_delta_ll_vs_base = 0.0;
    Scalar best_delta_ll_multihit = 0.0;
    char best_aa_multihit = '*';
    Scalar best_akaike_weight = 0.0;
    char second_aa = '*';
    Scalar second_delta_ll_vs_base = 0.0;
    size_t foreground_count = 0;
    size_t background_count = 0;
    size_t foreground_sites = 0;
    int min_hamming_to_bg_consensus = 3;
    char consensus_bg_aa = '?';
    Scalar consensus_bg_frac = 0.0;
    Scalar mean_blosum62_vs_bg = 0.0;
    Scalar binomial_p_value = 1.0;
    bool two_step_or_contamination_warning = false;
    std::string warning_reason;
    std::vector<CodeScanCandidateAA> candidates;
};

struct CodeScanModelRow {
    std::string name;
    std::string description;
    Scalar log_l = 0.0;
    size_t parameters = 0;
    Scalar aicc = 0.0;
    Scalar delta_ll_vs_m1 = 0.0;
    Scalar delta_ll_vs_m0 = 0.0;
    Scalar db_max_error = 0.0;
};

struct CodeScanNullControlRow {
    std::string codon;
    char original_aa = '*';
    size_t foreground_count = 0;
    Scalar log_l_broken = 0.0;
    Scalar delta_ll_vs_base = 0.0;
};

struct CodeScanSiteAuditRow {
    size_t site_1based = 0;
    std::string codon;
    std::string node_name;
    bool is_foreground_mrca = false;
    std::string map_codon;
    char map_aa_base = '*';
    char map_aa_alt = '*';
    Scalar posterior = 0.0;
    std::vector<std::tuple<std::string, char, Scalar>> top_codons;
};

struct CodeScanResult {
    CodeScanSettings settings;
    std::string alignment_path;
    std::string tree_path;
    size_t num_taxa = 0;
    size_t num_codons = 0;
    size_t num_patterns = 0;
    size_t num_branches = 0;
    size_t foreground_branches = 0;
    size_t background_branches = 0;
    Scalar total_branch_length = 0.0;
    std::string foreground_newick;

    GTRParameters gtr;
    Scalar omega_bg = 0.2;
    Scalar omega_fg = 0.2;
    Scalar delta_2h = 0.0;
    Scalar psi_3h = 0.0;
    Scalar mu_mut_scale = 1.0;
    Scalar db_max_error = 0.0;

    std::vector<CodeScanRegimeSpec> regimes;
    std::vector<CodeScanModelRow> model_ladder;
    std::vector<CodeScanFocalCodonResult> focal_codons;
    std::vector<CodeScanNullControlRow> null_controls;
    std::vector<CodeScanSiteAuditRow> site_audits;

    Scalar dll_m3_minus_m1 = 0.0;
    Scalar dll_m3_minus_m2 = 0.0;
    Scalar dll_m3_minus_m0 = 0.0;
    Scalar m3_vs_m1_p_value = 1.0;
    Scalar best_null_control_delta_ll = -1e9;
    bool exceeds_all_null_controls = false;
    bool any_two_step_warning = false;
    bool auto_promoted_m3 = false;
    std::string promoted_branch_code;
    CodeScanTerminalBoundaryAudit terminal_boundary_audit;
    double runtime_seconds = 0.0;

    nlohmann::json to_v3_json(const Provenance& prov = {}) const {
        using json = nlohmann::json;
        auto fin = [](double v) -> json {
            return std::isfinite(v) ? json(v) : json(nullptr);
        };
        json j;
        j["$schema"] = "https://hyphy.org/schemas/v3/code_scan.v3.schema.json";
        j["schema_version"] = "3.0.0";

        json reg_arr = json::array();
        for (const auto& r : regimes) {
            reg_arr.push_back({
                {"tag", r.tag},
                {"code_name", r.code_name},
                {"overrides", r.overrides},
                {"branch_count", r.branch_count}
            });
        }
#ifndef HYPHY3_VERSION
#define HYPHY3_VERSION "3.0.0"
#endif

        j["analysis"] = {
            {"id", "code-scan"},
            {"version", HYPHY3_VERSION},
            {"description", "Full branch-heterogeneous 64-codon 1H+2H+3H CTMC genetic code reassignment scan"},
            {"base_code", settings.base_code},
            {"scan_mode", settings.scan_mode},
            {"multi_hit", settings.multi_hit},
            {"stop_penalty", settings.stop_penalty},
            {"regimes", reg_arr}
        };
        j["input"] = {
            {"alignment", alignment_path},
            {"tree", tree_path},
            {"num_taxa", num_taxa},
            {"num_codons", num_codons},
            {"num_patterns", num_patterns},
            {"num_branches", num_branches},
            {"foreground_branches", foreground_branches},
            {"background_branches", background_branches},
            {"total_branch_length", fin(total_branch_length)},
            {"foreground_newick", foreground_newick}
        };
        j["parameters"] = {
            {"kappa_or_gtr", {
                {"AC", fin(gtr.theta_AC)}, {"AT", fin(gtr.theta_AT)},
                {"CG", fin(gtr.theta_CG)}, {"CT", fin(gtr.theta_CT)},
                {"GT", fin(gtr.theta_GT)}, {"AG", 1.0}
            }},
            {"omega_bg", fin(omega_bg)},
            {"omega_fg", fin(omega_fg)},
            {"delta_2h", fin(delta_2h)},
            {"psi_3h", fin(psi_3h)},
            {"mu_mut_scale", fin(mu_mut_scale)},
            {"db_max_error", fin(db_max_error)}
        };

        json ladder = json::array();
        for (const auto& m : model_ladder) {
            ladder.push_back({
                {"name", m.name},
                {"description", m.description},
                {"log_l", fin(m.log_l)},
                {"parameters", m.parameters},
                {"aicc", fin(m.aicc)},
                {"delta_ll_vs_m1", fin(m.delta_ll_vs_m1)},
                {"delta_ll_vs_m0", fin(m.delta_ll_vs_m0)},
                {"db_max_error", fin(m.db_max_error)}
            });
        }
        j["model_ladder"] = ladder;

        json fc_arr = json::array();
        for (const auto& fc : focal_codons) {
            json cands = json::array();
            for (const auto& c : fc.candidates) {
                cands.push_back({
                    {"aa", std::string(1, c.aa)},
                    {"log_l", fin(c.log_l)},
                    {"delta_ll_vs_base", fin(c.delta_ll_vs_base)},
                    {"akaike_weight", fin(c.akaike_weight)},
                    {"delta_ll_multihit", fin(c.delta_ll_multihit)}
                });
            }
            fc_arr.push_back({
                {"codon", fc.codon},
                {"base_aa", std::string(1, fc.base_aa)},
                {"best_aa", std::string(1, fc.best_aa)},
                {"best_delta_ll_vs_base", fin(fc.best_delta_ll_vs_base)},
                {"best_delta_ll_multihit", fin(fc.best_delta_ll_multihit)},
                {"best_aa_multihit", std::string(1, fc.best_aa_multihit)},
                {"best_akaike_weight", fin(fc.best_akaike_weight)},
                {"second_aa", std::string(1, fc.second_aa)},
                {"second_delta_ll_vs_base", fin(fc.second_delta_ll_vs_base)},
                {"foreground_count", fc.foreground_count},
                {"background_count", fc.background_count},
                {"foreground_sites", fc.foreground_sites},
                {"min_hamming_to_bg_consensus", fc.min_hamming_to_bg_consensus},
                {"consensus_bg_aa", std::string(1, fc.consensus_bg_aa)},
                {"consensus_bg_frac", fin(fc.consensus_bg_frac)},
                {"mean_blosum62_vs_bg", fin(fc.mean_blosum62_vs_bg)},
                {"binomial_p_value", fin(fc.binomial_p_value)},
                {"two_step_or_contamination_warning", fc.two_step_or_contamination_warning},
                {"warning_reason", fc.warning_reason},
                {"candidates", cands}
            });
        }
        j["focal_codons"] = fc_arr;

        json nc_arr = json::array();
        for (const auto& nc : null_controls) {
            nc_arr.push_back({
                {"codon", nc.codon},
                {"original_aa", std::string(1, nc.original_aa)},
                {"foreground_count", nc.foreground_count},
                {"log_l_broken", fin(nc.log_l_broken)},
                {"delta_ll_vs_base", fin(nc.delta_ll_vs_base)}
            });
        }
        j["null_controls"] = nc_arr;

        json sa_arr = json::array();
        for (const auto& sa : site_audits) {
            json tc = json::array();
            for (const auto& [cd, aa, pp] : sa.top_codons) {
                tc.push_back({
                    {"codon", cd},
                    {"aa_alt", std::string(1, aa)},
                    {"posterior", fin(pp)}
                });
            }
            sa_arr.push_back({
                {"site_1based", sa.site_1based},
                {"codon", sa.codon},
                {"node_name", sa.node_name},
                {"is_foreground_mrca", sa.is_foreground_mrca},
                {"map_codon", sa.map_codon},
                {"map_aa_base", std::string(1, sa.map_aa_base)},
                {"map_aa_alt", std::string(1, sa.map_aa_alt)},
                {"posterior", fin(sa.posterior)},
                {"top_codons", tc}
            });
        }
        j["site_audits"] = sa_arr;

        j["summary"] = {
            {"dll_m3_minus_m1", fin(dll_m3_minus_m1)},
            {"dll_m3_minus_m2", fin(dll_m3_minus_m2)},
            {"dll_m3_minus_m0", fin(dll_m3_minus_m0)},
            {"m3_vs_m1_p_value", fin(m3_vs_m1_p_value)},
            {"best_null_control_delta_ll", fin(best_null_control_delta_ll)},
            {"exceeds_all_null_controls", exceeds_all_null_controls},
            {"any_two_step_warning", any_two_step_warning},
            {"auto_promoted_m3", auto_promoted_m3},
            {"promoted_branch_code", promoted_branch_code},
            {"runtime_seconds", fin(runtime_seconds)}
        };
        if (terminal_boundary_audit.enabled) {
            j["terminal_boundary_audit"] = {
                {"enabled", true},
                {"spec", terminal_boundary_audit.spec},
                {"boundary_start_1based", terminal_boundary_audit.boundary_start_1based},
                {"boundary_end_1based", terminal_boundary_audit.boundary_end_1based},
                {"core_codons", terminal_boundary_audit.core_codons},
                {"boundary_codons", terminal_boundary_audit.boundary_codons},
                {"post_tail_codons", terminal_boundary_audit.post_tail_codons},
                {"fg_terminal_candidate_fraction", fin(terminal_boundary_audit.fg_terminal_candidate_fraction)},
                {"bg_canonical_stop_fraction", fin(terminal_boundary_audit.bg_canonical_stop_fraction)},
                {"plus1_atg_overlap_count", terminal_boundary_audit.plus1_atg_overlap_count},
                {"plus2_atg_overlap_count", terminal_boundary_audit.plus2_atg_overlap_count},
                {"fg_evaluated_termini", terminal_boundary_audit.fg_evaluated_termini},
                {"atg_overlap_fraction", fin(terminal_boundary_audit.atg_overlap_fraction)},
                {"atg_overlap_confounder_warning", terminal_boundary_audit.atg_overlap_confounder_warning},
                {"post_tail_gap_or_stop_fraction_fg", fin(terminal_boundary_audit.post_tail_gap_or_stop_fraction_fg)},
                {"post_tail_gap_or_stop_fraction_bg", fin(terminal_boundary_audit.post_tail_gap_or_stop_fraction_bg)}
            };
        }
        j["provenance"] = prov.to_json();
        return j;
    }

    static std::string render_standalone_html_from_json_string(const std::string& json_str) {
        std::string safe_json;
        safe_json.reserve(json_str.size() + 32);
        for (char c : json_str) {
            if (c == '<') safe_json += "\\u003c";
            else safe_json += c;
        }
        std::ostringstream html;
        html << "<!DOCTYPE html><html lang=\"en\"><head><meta charset=\"utf-8\">"
             << "<title>HyPhy 3 Code-Scan Report</title>"
             << "<style>"
             << "body{font-family:system-ui,-apple-system,sans-serif;background:#0f172a;color:#e2e8f0;margin:0;padding:24px;}"
             << "h1,h2{margin:0 0 12px 0;color:#f8fafc;}"
             << ".card{background:#1e293b;border:1px solid #334155;border-radius:10px;padding:16px;margin-bottom:16px;}"
             << "table{width:100%;border-collapse:collapse;font-size:13px;}"
             << "th,td{padding:8px 10px;border-bottom:1px solid #334155;text-align:left;}"
             << "th{color:#94a3b8;font-weight:600;}"
             << ".num{text-align:right;font-variant-numeric:tabular-nums;}"
             << ".warn{color:#fbbf24;font-weight:600;}.ok{color:#34d399;font-weight:600;}"
             << ".muted{color:#94a3b8;font-size:12px;}"
             << "</style></head><body>"
             << "<h1>HyPhy 3 Code-Scan</h1>"
             << "<p class=\"muted\">Full branch-heterogeneous 64-codon 1H+2H+3H CTMC reassignment report</p>"
             << "<div id=\"root\"></div>"
             << "<script id=\"data\" type=\"application/json\">" << safe_json << "</script>"
             << "<script>"
             << "const D=JSON.parse(document.getElementById('data').textContent);"
             << "const root=document.getElementById('root');"
             << "const esc=s=>String(s==null?'':s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/\"/g,'&quot;').replace(/'/g,'&#39;');"
             << "const fmt=(v,d=3)=>v==null||!isFinite(v)?'NA':Number(v).toFixed(d);"
             << "const mhtml=(D.model_ladder||[]).map(m=>`<tr><td>${esc(m.name)}</td><td>${esc(m.description||'')}</td><td class='num'>${fmt(m.log_l,2)}</td><td class='num'>${esc(m.parameters)}</td><td class='num'>${fmt(m.aicc,2)}</td><td class='num'>${fmt(m.delta_ll_vs_m1,2)}</td></tr>`).join('');"
             << "const fhtml=(D.focal_codons||[]).map(f=>`<tr><td><b>${esc(f.codon)}</b></td><td>${esc(f.base_aa)}</td><td><b>${esc(f.best_aa)}</b></td><td class='num'>${fmt(f.best_delta_ll_vs_base,2)}</td><td class='num'>${fmt(f.best_akaike_weight,3)}</td><td class='num'>${esc(f.foreground_count)}</td><td class='num'>${esc(f.consensus_bg_aa)} (${fmt(f.consensus_bg_frac,2)}, d=${esc(f.min_hamming_to_bg_consensus)})</td><td class='num'>${fmt(f.mean_blosum62_vs_bg,2)}</td><td class='num'>${esc(f.best_aa_multihit)} (${fmt(f.best_delta_ll_multihit,2)})</td><td class='${f.two_step_or_contamination_warning?'warn':'ok'}'>${f.two_step_or_contamination_warning?('WARN: '+esc(f.warning_reason)):'OK'}</td></tr>`).join('');"
             << "const nhtml=(D.null_controls||[]).map(n=>`<tr><td>${esc(n.codon)}</td><td>${esc(n.original_aa)}</td><td class='num'>${esc(n.foreground_count)}</td><td class='num'>${fmt(n.delta_ll_vs_base,2)}</td></tr>`).join('');"
             << "const shtml=(D.site_audits||[]).map(s=>`<tr><td class='num'>${esc(s.site_1based)}</td><td>${esc(s.codon)}</td><td>${esc(s.node_name)}${s.is_foreground_mrca?' (FG MRCA)':''}</td><td>${esc(s.map_codon)}</td><td>${esc(s.map_aa_base)} &rarr; <b>${esc(s.map_aa_alt)}</b></td><td class='num'>${fmt(s.posterior,3)}</td></tr>`).join('');"
             << "root.innerHTML="
             << "`<div class='card'><h2>Summary</h2><p>Base code: <b>${esc(D.analysis?.base_code)}</b> &bull; Taxa: ${esc(D.input?.num_taxa)} &bull; Codons: ${esc(D.input?.num_codons)} &bull; FG/BG branches: ${esc(D.input?.foreground_branches)}/${esc(D.input?.background_branches)} &bull; dLL(M3-M1): <b>${fmt(D.summary?.dll_m3_minus_m1,2)}</b> &bull; dLL(M3-M2): <b>${fmt(D.summary?.dll_m3_minus_m2,2)}</b> &bull; Exceeds all null controls: <b>${esc(D.summary?.exceeds_all_null_controls)}</b></p></div>`"
             << "+`<div class='card'><h2>4-Model Ladder (M0/M1/M2/M3)</h2><table><thead><tr><th>Model</th><th>Description</th><th class='num'>ln L</th><th class='num'>k</th><th class='num'>AICc</th><th class='num'>dLL vs M1</th></tr></thead><tbody>${mhtml}</tbody></table></div>`"
             << "+`<div class='card'><h2>Focal Codon Screen</h2><table><thead><tr><th>Codon</th><th>Base</th><th>Best AA</th><th class='num'>dLL</th><th class='num'>w_AIC</th><th class='num'>FG cnt</th><th class='num'>BG cons</th><th class='num'>BLOSUM62</th><th class='num'>Multi-hit</th><th>Guardrail</th></tr></thead><tbody>${fhtml||'<tr><td colspan=10 class=muted>No focal codons</td></tr>'}</tbody></table></div>`"
             << "+`<div class='card'><h2>Deliberate Sense-Codon Breakage Null Controls</h2><table><thead><tr><th>Codon</th><th>Orig AA</th><th class='num'>FG cnt</th><th class='num'>dLL (broken - M1)</th></tr></thead><tbody>${nhtml||'<tr><td colspan=4 class=muted>None</td></tr>'}</tbody></table></div>`"
             << "+`<div class='card'><h2>Ancestral Site Audits (64-state Inside-Outside)</h2><table><thead><tr><th class='num'>Site</th><th>FG Codon</th><th>Node</th><th>MAP Codon</th><th>Base &rarr; Alt AA</th><th class='num'>Posterior</th></tr></thead><tbody>${shtml||'<tr><td colspan=6 class=muted>None</td></tr>'}</tbody></table></div>`;"
             << "</script></body></html>";
        return html.str();
    }
};

class CodeScanAnalyzer {
public:
    static std::vector<CodeScanRegimeSpec> parse_branch_code_spec(
        const std::string& base_code_name,
        const std::string& spec
    ) {
        auto base_gc = GeneticCode::from_name(base_code_name);
        std::vector<CodeScanRegimeSpec> out;
        if (GeneticCode::trim_copy(spec).empty()) return out;
        std::stringstream ss(spec);
        std::string entry;
        while (std::getline(ss, entry, ';')) {
            std::string trimmed = GeneticCode::trim_copy(entry);
            if (trimmed.empty()) continue;
            size_t colon = trimmed.find(':');
            if (colon == std::string::npos || colon == 0 || colon + 1 >= trimmed.size()) {
                throw std::runtime_error(
                    "Invalid --branch-code entry '" + trimmed + "' (expected TAG:CODON=AA[,CODON=AA], e.g. FG:TAG=E).");
            }
            CodeScanRegimeSpec r;
            r.tag = GeneticCode::trim_copy(trimmed.substr(0, colon));
            r.overrides = GeneticCode::trim_copy(trimmed.substr(colon + 1));
            if (r.tag.empty() || r.overrides.empty()) {
                throw std::runtime_error("Empty tag or override in --branch-code entry '" + trimmed + "'.");
            }
            auto ov_gc = base_gc->with_overrides(r.overrides);
            r.code_name = ov_gc->name;
            r.translation = ov_gc->translation_table();
            out.push_back(std::move(r));
        }
        return out;
    }

    static std::vector<int> resolve_focal_codons(
        const Codon64Alignment& aln,
        const GeneticCode& base_gc,
        const std::vector<int>& branch_regime,
        const Tree& tree,
        const std::vector<size_t>& l2t,
        const CodeScanSettings& settings
    ) {
        if (!GeneticCode::trim_copy(settings.focal_codons_csv).empty()) {
            std::vector<int> res;
            std::unordered_set<int> seen;
            std::stringstream ss(settings.focal_codons_csv);
            std::string tok;
            while (std::getline(ss, tok, ',')) {
                std::string t = GeneticCode::trim_copy(tok);
                if (t.empty()) continue;
                int c64 = GeneticCode::codon_token_to_c64(t);
                if (seen.insert(c64).second) res.push_back(c64);
            }
            return res;
        }

        // Count foreground codons
        std::array<size_t, 64> fg_counts{};
        for (int32_t nid = 0; nid < static_cast<int32_t>(tree.num_nodes()); ++nid) {
            if (!tree.nodes[nid].is_leaf) continue;
            if (branch_regime[nid] <= 0) continue;
            size_t tid = l2t[nid];
            if (tid >= aln.num_taxa) continue;
            for (size_t c = 0; c < aln.num_codons; ++c) {
                int8_t st = aln.codons[tid][c];
                if (st >= 0 && st < 64) fg_counts[st]++;
            }
        }

        std::string mode = settings.scan_mode;
        std::transform(mode.begin(), mode.end(), mode.begin(),
                       [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
        const auto& base_tbl = base_gc.translation_table();
        std::vector<int> res;
        if (mode == "stops") {
            for (int c64 = 0; c64 < 64; ++c64) {
                if (base_tbl[c64] == 10 && fg_counts[c64] > 0) res.push_back(c64);
            }
        } else if (mode == "auto") {
            // Stops present in FG plus any codons explicitly targeted in --branch-code
            for (int c64 = 0; c64 < 64; ++c64) {
                if (base_tbl[c64] == 10 && fg_counts[c64] > 0) res.push_back(c64);
            }
            if (!GeneticCode::trim_copy(settings.branch_code_spec).empty()) {
                auto regs = parse_branch_code_spec(settings.base_code, settings.branch_code_spec);
                std::unordered_set<int> seen(res.begin(), res.end());
                for (const auto& r : regs) {
                    for (int c64 = 0; c64 < 64; ++c64) {
                        if (r.translation[c64] != base_tbl[c64] && seen.insert(c64).second) {
                            res.push_back(c64);
                        }
                    }
                }
            }
            if (res.empty()) {
                // Fallback: include wobble-prone codons (TGA, TAG, TAA, TGC, TGT, AGA, AGG, ATA, CTG) present in FG
                static constexpr int WOBBLE[] = {48, 50, 56, 57, 59, 8, 10, 12, 30};
                for (int c64 : WOBBLE) {
                    if (fg_counts[c64] > 0) res.push_back(c64);
                }
            }
        } else if (mode == "wobble") {
            for (int c64 = 0; c64 < 64; ++c64) {
                int k = c64 & 3;
                if ((base_tbl[c64] == 10 || k == 0 || k == 2 || c64 == 57 || c64 == 59) && fg_counts[c64] > 0) {
                    res.push_back(c64);
                }
            }
        } else if (mode == "all") {
            for (int c64 = 0; c64 < 64; ++c64) {
                if (fg_counts[c64] > 0) res.push_back(c64);
            }
        } else {
            throw std::runtime_error("Invalid --scan mode '" + settings.scan_mode + "' (expected auto, stops, wobble, or all).");
        }
        return res;
    }

    // Batched branch-heterogeneous Felsenstein pruning over 64 states.
    static double compute_log_likelihood_64(
        const Tree& tree,
        const Codon64Alignment& aln,
        const std::vector<size_t>& l2t,
        const std::vector<int>& branch_regime, // 0 = BG, 1..R = FG regimes
        const std::vector<Codon64RegimeEigen>& regimes,
        const std::vector<Scalar>& branch_lengths,
        std::vector<double>* out_pattern_ll = nullptr,
        const std::vector<size_t>* custom_pattern_weights = nullptr
    ) {
        const size_t N_nodes = tree.num_nodes();
        const size_t P = aln.patterns.size();
        const size_t R = regimes.size();
        std::vector<Eigen::Matrix<double, 64, 64>> P_mats(N_nodes);
        for (int32_t nid : tree.post_order) {
            if (nid == tree.root_id) continue;
            int rid = std::clamp(branch_regime[nid], 0, static_cast<int>(R) - 1);
            double t = std::max(0.0, static_cast<double>(branch_lengths[nid]));
            P_mats[nid] = regimes[rid].transition_matrix(t);
        }
        int r_root = 0;
        {
            const auto& rchs = tree.nodes[tree.root_id].children;
            if (!rchs.empty()) {
                int r0 = std::clamp(branch_regime[rchs[0]], 0, static_cast<int>(R) - 1);
                bool all_same = true;
                for (size_t ci = 1; ci < rchs.size(); ++ci) {
                    if (std::clamp(branch_regime[rchs[ci]], 0, static_cast<int>(R) - 1) != r0) {
                        all_same = false;
                        break;
                    }
                }
                if (all_same) r_root = r0;
            }
        }
        const auto& root_pi = regimes[r_root].pi;
        if (out_pattern_ll) out_pattern_ll->assign(P, 0.0);

        static constexpr size_t TILE = 64;
        double total_ll = 0.0;
        std::vector<Eigen::Matrix<double, 64, Eigen::Dynamic>> buf(N_nodes);
        std::vector<Eigen::RowVectorXd> log_scale(N_nodes);

        for (size_t p0 = 0; p0 < P; p0 += TILE) {
            const size_t w = std::min(TILE, P - p0);
            if (custom_pattern_weights) {
                bool any_nz = false;
                for (size_t j = 0; j < w; ++j) {
                    if ((*custom_pattern_weights)[p0 + j] > 0) { any_nz = true; break; }
                }
                if (!any_nz) continue;
            }
            for (size_t nid = 0; nid < N_nodes; ++nid) {
                buf[nid].resize(64, static_cast<Eigen::Index>(w));
                log_scale[nid].setZero(static_cast<Eigen::Index>(w));
            }
            for (int32_t nid : tree.post_order) {
                if (tree.nodes[nid].is_leaf) {
                    size_t tid = l2t[nid];
                    auto& M = buf[nid];
                    for (size_t j = 0; j < w; ++j) {
                        uint64_t mk = aln.patterns[p0 + j].masks[tid];
                        for (int s = 0; s < 64; ++s) {
                            M(s, static_cast<Eigen::Index>(j)) = (mk & (uint64_t(1) << s)) ? 1.0 : 0.0;
                        }
                    }
                } else {
                    auto& M = buf[nid];
                    M.setOnes();
                    auto& ls = log_scale[nid];
                    ls.setZero();
                    Eigen::Matrix<double, 64, Eigen::Dynamic> child_msg(64, static_cast<Eigen::Index>(w));
                    for (int32_t ch : tree.nodes[nid].children) {
                        child_msg.noalias() = P_mats[ch] * buf[ch];
                        M.array() *= child_msg.array();
                        ls += log_scale[ch];
                    }
                    for (size_t j = 0; j < w; ++j) {
                        double mx = M.col(static_cast<Eigen::Index>(j)).maxCoeff();
                        if (mx > 0.0) {
                            M.col(static_cast<Eigen::Index>(j)) /= mx;
                            ls(static_cast<Eigen::Index>(j)) += std::log(mx);
                        } else {
                            ls(static_cast<Eigen::Index>(j)) += -1e12;
                        }
                    }
                }
            }
            const auto& root_M = buf[tree.root_id];
            const auto& root_ls = log_scale[tree.root_id];
            for (size_t j = 0; j < w; ++j) {
                double sum = root_pi.dot(root_M.col(static_cast<Eigen::Index>(j)));
                double pat_ll = (sum > 0.0) ? (std::log(sum) + root_ls(static_cast<Eigen::Index>(j))) : -1e12;
                if (out_pattern_ll) (*out_pattern_ll)[p0 + j] = pat_ll;
                size_t pw = custom_pattern_weights ? (*custom_pattern_weights)[p0 + j] : aln.patterns[p0 + j].weight;
                total_ll += pat_ll * static_cast<double>(pw);
            }
        }
        return total_ll;
    }

    // Exact 64-state Inside-Outside marginal posterior at every node for one site.
    static std::vector<Eigen::Matrix<double, 64, 1>> compute_site_posteriors_64(
        const Tree& tree,
        const Codon64Alignment& aln,
        const std::vector<size_t>& l2t,
        const std::vector<int>& branch_regime,
        const std::vector<Codon64RegimeEigen>& regimes,
        const std::vector<Scalar>& branch_lengths,
        size_t site_idx
    ) {
        using Vec64 = Eigen::Matrix<double, 64, 1>;
        using Mat64 = Eigen::Matrix<double, 64, 64>;
        const size_t N_nodes = tree.num_nodes();
        const size_t R = regimes.size();
        const size_t pid = aln.site_to_pattern[site_idx];

        std::vector<Mat64> P_mats(N_nodes);
        for (int32_t nid : tree.post_order) {
            if (nid == tree.root_id) continue;
            int rid = std::clamp(branch_regime[nid], 0, static_cast<int>(R) - 1);
            P_mats[nid] = regimes[rid].transition_matrix(std::max(0.0, static_cast<double>(branch_lengths[nid])));
        }

        // Inside (downward messages from leaves to root)
        std::vector<Vec64> down(N_nodes, Vec64::Ones());
        std::vector<Vec64> child_contrib(N_nodes, Vec64::Ones());
        for (int32_t nid : tree.post_order) {
            if (tree.nodes[nid].is_leaf) {
                uint64_t mk = aln.patterns[pid].masks[l2t[nid]];
                for (int s = 0; s < 64; ++s) {
                    down[nid](s) = (mk & (uint64_t(1) << s)) ? 1.0 : 0.0;
                }
            } else {
                down[nid].setOnes();
                for (int32_t ch : tree.nodes[nid].children) {
                    child_contrib[ch].noalias() = P_mats[ch] * down[ch];
                    double mx = child_contrib[ch].maxCoeff();
                    if (mx > 0.0) child_contrib[ch] /= mx;
                    down[nid].array() *= child_contrib[ch].array();
                    double dm = down[nid].maxCoeff();
                    if (dm > 0.0) down[nid] /= dm;
                }
            }
        }

        // Outside (upward messages from root to leaves)
        std::vector<Vec64> up(N_nodes, Vec64::Zero());
        {
            int r_root = 0;
            const auto& rchs = tree.nodes[tree.root_id].children;
            if (!rchs.empty()) {
                int r0 = std::clamp(branch_regime[rchs[0]], 0, static_cast<int>(R) - 1);
                bool all_same = true;
                for (size_t ci = 1; ci < rchs.size(); ++ci) {
                    if (std::clamp(branch_regime[rchs[ci]], 0, static_cast<int>(R) - 1) != r0) {
                        all_same = false;
                        break;
                    }
                }
                if (all_same) r_root = r0;
            }
            up[tree.root_id] = regimes[r_root].pi;
        }
        for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
            int32_t nid = tree.post_order[i];
            const auto& chs = tree.nodes[nid].children;
            if (chs.empty()) continue;
            for (size_t a = 0; a < chs.size(); ++a) {
                int32_t ch = chs[a];
                Vec64 cav = up[nid];
                for (size_t b = 0; b < chs.size(); ++b) {
                    if (a == b) continue;
                    cav.array() *= child_contrib[chs[b]].array();
                    double cm = cav.maxCoeff();
                    if (cm > 0.0) cav /= cm;
                }
                up[ch].noalias() = P_mats[ch].transpose() * cav;
                double um = up[ch].maxCoeff();
                if (um > 0.0) up[ch] /= um;
            }
        }

        std::vector<Vec64> post(N_nodes, Vec64::Zero());
        for (size_t nid = 0; nid < N_nodes; ++nid) {
            post[nid] = up[nid].array() * down[nid].array();
            double s = post[nid].sum();
            if (s > 0.0) post[nid] /= s;
        }
        return post;
    }

    // Hoisted, zero-alloc, OpenMP-parallel MAP ancestral state reconstruction across sites.
    // Returns anc_map[node_id][site_idx] (filled with -1 for inactive sites when active_codon_mask != nullptr).
    static std::vector<std::vector<int8_t>> compute_all_site_posteriors_64(
        const Tree& tree,
        const Codon64Alignment& aln,
        const std::vector<size_t>& l2t,
        const std::vector<int>& branch_regime,
        const std::vector<Codon64RegimeEigen>& regimes,
        const std::vector<Scalar>& branch_lengths,
        const std::vector<uint8_t>* active_codon_mask = nullptr
    ) {
        using Vec64 = Eigen::Matrix<double, 64, 1>;
        using Mat64 = Eigen::Matrix<double, 64, 64>;
        const size_t N_nodes = tree.num_nodes();
        const size_t C = aln.num_codons;
        const size_t R = regimes.size();

        std::vector<std::vector<int8_t>> anc_map(N_nodes, std::vector<int8_t>(C, -1));
        if (C == 0 || N_nodes == 0 || R == 0) return anc_map;

        std::vector<Mat64> P_mats(N_nodes);
        std::vector<Mat64> P_mats_T(N_nodes);
        for (int32_t nid : tree.post_order) {
            if (nid == tree.root_id) continue;
            int rid = std::clamp(branch_regime[nid], 0, static_cast<int>(R) - 1);
            P_mats[nid] = regimes[rid].transition_matrix(std::max(0.0, static_cast<double>(branch_lengths[nid])));
            P_mats_T[nid] = P_mats[nid].transpose();
        }

        std::vector<size_t> active_sites;
        active_sites.reserve(C);
        for (size_t s = 0; s < C; ++s) {
            if (!active_codon_mask || (s < active_codon_mask->size() && (*active_codon_mask)[s] != 0)) {
                active_sites.push_back(s);
            }
        }
        if (active_sites.empty()) return anc_map;

        const int n_threads = LikelihoodEngine::optimal_omp_threads(active_sites.size(), 4);
#ifdef _OPENMP
        const bool already_in_parallel = (omp_in_parallel() != 0);
#else
        const bool already_in_parallel = true;
#endif

        auto solve_site = [&](size_t s,
                              std::vector<Vec64>& down,
                              std::vector<Vec64>& child_contrib,
                              std::vector<Vec64>& up,
                              Vec64& cav,
                              Vec64& post) {
            const size_t pid = aln.site_to_pattern[s];
            for (int32_t nid : tree.post_order) {
                if (tree.nodes[nid].is_leaf) {
                    uint64_t mk = aln.patterns[pid].masks[l2t[nid]];
                    for (int k = 0; k < 64; ++k) {
                        down[nid](k) = (mk & (uint64_t(1) << k)) ? 1.0 : 0.0;
                    }
                } else {
                    down[nid].setOnes();
                    for (int32_t ch : tree.nodes[nid].children) {
                        child_contrib[ch].noalias() = P_mats[ch] * down[ch];
                        double mx = child_contrib[ch].maxCoeff();
                        if (mx > 0.0) child_contrib[ch] /= mx;
                        down[nid].array() *= child_contrib[ch].array();
                        double dm = down[nid].maxCoeff();
                        if (dm > 0.0) down[nid] /= dm;
                    }
                }
            }

            {
                int r_root = 0;
                const auto& rchs = tree.nodes[tree.root_id].children;
                if (!rchs.empty()) {
                    int r0 = std::clamp(branch_regime[rchs[0]], 0, static_cast<int>(R) - 1);
                    bool all_same = true;
                    for (size_t ci = 1; ci < rchs.size(); ++ci) {
                        if (std::clamp(branch_regime[rchs[ci]], 0, static_cast<int>(R) - 1) != r0) {
                            all_same = false;
                            break;
                        }
                    }
                    if (all_same) r_root = r0;
                }
                up[tree.root_id] = regimes[r_root].pi;
            }
            for (int i = static_cast<int>(tree.post_order.size()) - 1; i >= 0; --i) {
                int32_t nid = tree.post_order[i];
                const auto& chs = tree.nodes[nid].children;
                if (chs.empty()) continue;
                for (size_t a = 0; a < chs.size(); ++a) {
                    int32_t ch = chs[a];
                    cav = up[nid];
                    for (size_t b = 0; b < chs.size(); ++b) {
                        if (a == b) continue;
                        cav.array() *= child_contrib[chs[b]].array();
                        double cm = cav.maxCoeff();
                        if (cm > 0.0) cav /= cm;
                    }
                    up[ch].noalias() = P_mats_T[ch] * cav;
                    double um = up[ch].maxCoeff();
                    if (um > 0.0) up[ch] /= um;
                }
            }

            for (size_t nid = 0; nid < N_nodes; ++nid) {
                if (tree.nodes[nid].is_leaf && aln.codons[l2t[nid]][s] >= 0) {
                    anc_map[nid][s] = aln.codons[l2t[nid]][s];
                } else {
                    post = up[nid].array() * down[nid].array();
                    int best_k = 0;
                    post.maxCoeff(&best_k);
                    anc_map[nid][s] = static_cast<int8_t>(best_k);
                }
            }
        };

        if (already_in_parallel || n_threads <= 1 || active_sites.size() < 4) {
            std::vector<Vec64> down(N_nodes, Vec64::Ones());
            std::vector<Vec64> child_contrib(N_nodes, Vec64::Ones());
            std::vector<Vec64> up(N_nodes, Vec64::Zero());
            Vec64 cav, post;
            for (size_t s : active_sites) {
                solve_site(s, down, child_contrib, up, cav, post);
            }
        } else {
            #pragma omp parallel num_threads(n_threads)
            {
                std::vector<Vec64> down(N_nodes, Vec64::Ones());
                std::vector<Vec64> child_contrib(N_nodes, Vec64::Ones());
                std::vector<Vec64> up(N_nodes, Vec64::Zero());
                Vec64 cav, post;
                #pragma omp for schedule(static)
                for (size_t idx = 0; idx < active_sites.size(); ++idx) {
                    solve_site(active_sites[idx], down, child_contrib, up, cav, post);
                }
            }
        }
        return anc_map;
    }

    static GeneticCodeStage0Audit run_stage0_genetic_code_audit(
        const std::vector<std::pair<std::string, std::string>>& raw_seqs,
        const std::shared_ptr<const GeneticCode>& base_gc_in,
        const std::optional<Tree>& input_tree = std::nullopt,
        bool auto_switch = false
    ) {
        auto base_gc = base_gc_in ? base_gc_in : GeneticCode::universal();
        GeneticCodeStage0Audit audit;
        audit.requested_code = base_gc->name.empty() ? "Universal" : base_gc->name;
        audit.active_code = audit.requested_code;
        audit.recommended_code = audit.requested_code;

        if (raw_seqs.size() < 3) return audit;

        bool equal_aligned = true;
        const size_t first_len = raw_seqs[0].second.size();
        if (first_len < 15 || (first_len % 3) != 0) equal_aligned = false;
        for (size_t i = 1; equal_aligned && i < raw_seqs.size(); ++i) {
            if (raw_seqs[i].second.size() != first_len) equal_aligned = false;
        }

        std::vector<std::pair<std::string, std::string>> stage0_seqs;
        if (equal_aligned) {
            stage0_seqs = raw_seqs;
        } else {
            // Ungap sequences for codon-level genetic-code-agnostic Needleman-Wunsch projection
            std::vector<std::pair<std::string, std::string>> clean;
            clean.reserve(raw_seqs.size());
            for (const auto& [nm, sq] : raw_seqs) {
                std::string u;
                u.reserve(sq.size());
                for (char ch : sq) {
                    if (ch == '-' || ch == '.' || std::isspace(static_cast<unsigned char>(ch))) continue;
                    char up = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                    if (up == 'U') up = 'T';
                    u.push_back(up);
                }
                if (u.size() >= 15) clean.emplace_back(nm, std::move(u));
            }
            if (clean.size() < 3) return audit;

            std::vector<size_t> idxs(clean.size());
            std::iota(idxs.begin(), idxs.end(), 0);
            std::sort(idxs.begin(), idxs.end(), [&](size_t a, size_t b) {
                return clean[a].second.size() < clean[b].second.size();
            });
            const size_t ref_idx = idxs[idxs.size() / 2];

            auto cap_codons = [](const std::string& s, size_t max_c) -> std::string {
                size_t nc = std::min(max_c, s.size() / 3);
                return s.substr(0, nc * 3);
            };
            const std::string ref_seq = cap_codons(clean[ref_idx].second, 180);
            const size_t L = ref_seq.size() / 3;
            if (L < 5) return audit;

            // Select up to 24 evenly spaced taxa (always including ref_idx)
            std::vector<size_t> chosen;
            if (clean.size() <= 24) {
                chosen.resize(clean.size());
                std::iota(chosen.begin(), chosen.end(), 0);
            } else {
                chosen.push_back(ref_idx);
                for (size_t k = 0; k < 23; ++k) {
                    size_t pick = idxs[(k * (clean.size() - 1)) / 22];
                    if (std::find(chosen.begin(), chosen.end(), pick) == chosen.end()) {
                        chosen.push_back(pick);
                    }
                }
            }

            auto codon_score = [](const char* a, const char* b) -> int {
                int diff = (a[0] != b[0]) + (a[1] != b[1]) + (a[2] != b[2]);
                if (diff == 0) return 4;
                if (diff == 1) return 2;
                if (diff == 2) return 0;
                return -2;
            };
            stage0_seqs.reserve(chosen.size());
            for (size_t ci : chosen) {
                if (ci == ref_idx) {
                    stage0_seqs.emplace_back(clean[ci].first, ref_seq);
                    continue;
                }
                const std::string qry = cap_codons(clean[ci].second, 180);
                const size_t M = qry.size() / 3;
                if (M < 5) continue;

                const size_t W = M + 1;
                std::vector<int> dp((L + 1) * W, 0);
                std::vector<uint8_t> bt((L + 1) * W, 0); // 0=diag, 1=up(gap in qry), 2=left(gap in ref)
                const int gap_pen = -5;
                for (size_t i = 1; i <= L; ++i) { dp[i * W] = static_cast<int>(i) * gap_pen; bt[i * W] = 1; }
                for (size_t j = 1; j <= M; ++j) { dp[j] = static_cast<int>(j) * gap_pen; bt[j] = 2; }
                for (size_t i = 1; i <= L; ++i) {
                    const char* rc = ref_seq.data() + (i - 1) * 3;
                    for (size_t j = 1; j <= M; ++j) {
                        int sd = dp[(i - 1) * W + (j - 1)] + codon_score(rc, qry.data() + (j - 1) * 3);
                        int su = dp[(i - 1) * W + j] + gap_pen;
                        int sl = dp[i * W + (j - 1)] + gap_pen;
                        if (sd >= su && sd >= sl) {
                            dp[i * W + j] = sd; bt[i * W + j] = 0;
                        } else if (su >= sl) {
                            dp[i * W + j] = su; bt[i * W + j] = 1;
                        } else {
                            dp[i * W + j] = sl; bt[i * W + j] = 2;
                        }
                    }
                }
                std::string proj(L * 3, '-');
                size_t i = L, j = M;
                while (i > 0 || j > 0) {
                    uint8_t move = (i == 0) ? 2 : ((j == 0) ? 1 : bt[i * W + j]);
                    if (move == 0) {
                        proj[(i - 1) * 3] = qry[(j - 1) * 3];
                        proj[(i - 1) * 3 + 1] = qry[(j - 1) * 3 + 1];
                        proj[(i - 1) * 3 + 2] = qry[(j - 1) * 3 + 2];
                        --i; --j;
                    } else if (move == 1) {
                        --i;
                    } else {
                        --j;
                    }
                }
                stage0_seqs.emplace_back(clean[ci].first, std::move(proj));
            }
            if (stage0_seqs.size() < 3) return audit;
        }

        Codon64Alignment c64;
        try {
            c64 = Codon64Alignment::from_raw_sequences(stage0_seqs);
        } catch (...) {
            return audit;
        }
        if (c64.num_taxa < 3 || c64.num_codons < 5) return audit;
        const size_t C_int = (c64.num_codons > 2) ? (c64.num_codons - 2) : c64.num_codons;
        if (C_int < 5) return audit;

        const auto& base_tbl = base_gc->translation_table();
        const auto& univ_tbl = GeneticCode::universal()->translation_table();
        static constexpr std::array<int, 6> kPlasticCodons = {48, 50, 56, 30, 8, 10}; // TAA, TAG, TGA, CTG, AGA, AGG

        size_t internal_base_stops = 0;
        size_t taxa_with_stops = 0;
        size_t plastic_diff_obs = 0;
        size_t plastic_diff_taxa = 0;
        std::array<bool, 64> obs_internal{};
        obs_internal.fill(false);

        for (size_t t = 0; t < c64.num_taxa; ++t) {
            bool t_stop = false;
            bool t_plastic = false;
            for (size_t c = 0; c < C_int; ++c) {
                int8_t st = c64.codons[t][c];
                if (st < 0 || st >= 64) continue;
                obs_internal[st] = true;
                if (base_tbl[st] == 10) {
                    internal_base_stops++;
                    t_stop = true;
                }
                if (base_tbl[st] != univ_tbl[st]) {
                    for (int pc : kPlasticCodons) {
                        if (st == pc) {
                            plastic_diff_obs++;
                            t_plastic = true;
                            break;
                        }
                    }
                }
            }
            if (t_stop) taxa_with_stops++;
            if (t_plastic) plastic_diff_taxa++;
        }

        audit.internal_base_stops = internal_base_stops;
        audit.taxa_with_internal_base_stops = taxa_with_stops;

        const bool trigger_stops = (taxa_with_stops >= 2 && internal_base_stops >= 2);
        const bool trigger_plastic = (plastic_diff_taxa >= 2 && plastic_diff_obs >= 3);
        if (!trigger_stops && !trigger_plastic) {
            return audit;
        }

        audit.evaluated = true;

        // Slice to internal codons [0, C_int) so terminal stop codons cannot skew M0
        std::vector<std::pair<std::string, std::string>> int_seqs;
        int_seqs.reserve(c64.num_taxa);
        for (size_t t = 0; t < c64.num_taxa; ++t) {
            int_seqs.emplace_back(c64.taxon_names[t], c64.raw_seqs[t].substr(0, C_int * 3));
        }
        Codon64Alignment c64_int = Codon64Alignment::from_raw_sequences(int_seqs);
        Alignment nuc_int = c64_int.to_nucleotide_alignment();

        Tree work_tree;
        bool used_input_tree = false;
        if (input_tree.has_value() && input_tree->num_leaves() == c64_int.num_taxa && equal_aligned) {
            try {
                work_tree = *input_tree;
                work_tree.compute_post_order();
                LikelihoodEngine::reconcile_tree_leaf_names(work_tree, nuc_int);
                work_tree.compute_post_order();
                used_input_tree = true;
            } catch (...) {
                used_input_tree = false;
            }
        }
        if (!used_input_tree) {
            work_tree = NeighborJoining::infer(nuc_int);
            work_tree.compute_post_order();
        }
        auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(work_tree, nuc_int);
        std::vector<Scalar> bl(work_tree.num_nodes(), 0.0);
        for (size_t nid = 0; nid < work_tree.num_nodes(); ++nid) {
            if (static_cast<int32_t>(nid) != work_tree.root_id) {
                bl[nid] = std::clamp<Scalar>(work_tree.nodes[nid].branch_length, 1e-4, 5.0);
            }
        }
        std::vector<int> br_reg(work_tree.num_nodes(), 0);

        // Empirical transition/transversion ratio from 1-nt differences in c64_int
        size_t ts_cnt = 0, tv_cnt = 0;
        const size_t max_pair_t = std::min<size_t>(15, c64_int.num_taxa);
        for (size_t a = 0; a < max_pair_t; ++a) {
            for (size_t b = a + 1; b < max_pair_t; ++b) {
                for (size_t c = 0; c < C_int; ++c) {
                    int8_t ca = c64_int.codons[a][c];
                    int8_t cb = c64_int.codons[b][c];
                    if (ca < 0 || cb < 0 || ca == cb) continue;
                    int d = 0, p_diff = -1;
                    for (int p = 0; p < 3; ++p) {
                        int sh = (2 - p) * 2;
                        if (((ca >> sh) & 3) != ((cb >> sh) & 3)) { d++; p_diff = p; }
                    }
                    if (d == 1) {
                        int sh = (2 - p_diff) * 2;
                        int na = (ca >> sh) & 3;
                        int nb = (cb >> sh) & 3;
                        bool is_ts = (na == 0 && nb == 2) || (na == 2 && nb == 0) ||
                                     (na == 1 && nb == 3) || (na == 3 && nb == 1);
                        if (is_ts) ts_cnt++; else tv_cnt++;
                    }
                }
            }
        }
        const double kappa = std::clamp(2.0 * (static_cast<double>(ts_cnt) + 1.0) / (static_cast<double>(tv_cnt) + 1.0), 1.0, 8.0);
        GTRParameters gtr;
        gtr.theta_AC = 1.0 / kappa;
        gtr.theta_AT = 1.0 / kappa;
        gtr.theta_CG = 1.0 / kappa;
        gtr.theta_CT = 1.0;
        gtr.theta_GT = 1.0 / kappa;

        static const std::vector<std::string> kCandidateCodes = {
            "Universal",
            "Peritrich-Nuclear",
            "Ciliate-Nuclear",
            "Mesodinium-Nuclear",
            "Blepharisma-Nuclear",
            "Mold-Protozoan-mtDNA",
            "Vertebrate-mtDNA",
            "Invertebrate-mtDNA",
            "Euplotid-Nuclear",
            "SR1-and-Gracilibacteria",
            "Chlorophycean-mtDNA",
            "Alt-Yeast-Nuclear",
            "Pachysolen-Nuclear",
            "Yeast-mtDNA"
        };

        auto fit_m0 = [&](const std::array<int8_t, 64>& tbl) -> Scalar {
            auto eval_pt = [&](Scalar log_w, Scalar log_sc) -> Scalar {
                Codon64RegimeParams cp;
                cp.gtr = gtr;
                cp.omega = std::exp(log_w);
                cp.delta_2h = 0.0;
                cp.psi_3h = 0.0;
                cp.stop_penalty = 1e-3;
                std::vector<Codon64RegimeEigen> regs(1);
                regs[0].update(tbl, c64_int.pos_nuc_freqs, c64_int.pi_f3x4, cp);
                Scalar sc = std::exp(log_sc);
                std::vector<Scalar> sbl(bl.size(), 0.0);
                for (size_t nid = 0; nid < bl.size(); ++nid) {
                    sbl[nid] = (static_cast<int32_t>(nid) == work_tree.root_id) ? 0.0 : (bl[nid] * sc);
                }
                return static_cast<Scalar>(compute_log_likelihood_64(work_tree, c64_int, l2t, br_reg, regs, sbl));
            };
            Scalar best_lw = std::log(0.25), best_lsc = 0.0, best_ll = -1e18;
            for (Scalar w0 : {Scalar(0.08), Scalar(0.25), Scalar(0.65), Scalar(1.50)}) {
                Scalar lw = std::log(w0);
                Scalar ll = eval_pt(lw, 0.0);
                if (ll > best_ll) { best_ll = ll; best_lw = lw; best_lsc = 0.0; }
            }
            auto obj = [&](const std::array<Scalar, 2>& x) -> Scalar {
                return -eval_pt(x[0], x[1]);
            };
            auto opt = NelderMeadND<2>::minimize(
                obj, {best_lw, best_lsc},
                {std::log(0.005), std::log(0.1)},
                {std::log(5.0), std::log(10.0)},
                1e-2, 25);
            return std::max(best_ll, -opt.f);
        };

        const Scalar base_ll = fit_m0(base_tbl);
        audit.base_m0_log_l = base_ll;
        Scalar best_ll = base_ll;
        std::string best_name = audit.requested_code;

        for (const auto& cname : kCandidateCodes) {
            auto cand_gc = GeneticCode::from_name(cname);
            if (cand_gc->name == base_gc->name) continue;
            const auto& ct = cand_gc->translation_table();
            bool differs_on_obs = false;
            for (int c = 0; c < 64; ++c) {
                if (obs_internal[c] && ct[c] != base_tbl[c]) {
                    differs_on_obs = true;
                    break;
                }
            }
            if (!differs_on_obs) continue;
            Scalar ll = fit_m0(ct);
            if (ll > best_ll) {
                best_ll = ll;
                best_name = cand_gc->name;
            }
        }

        audit.best_m0_log_l = best_ll;
        audit.delta_log_l = std::max<Scalar>(0.0, best_ll - base_ll);
        audit.delta_bic = 2.0 * audit.delta_log_l - std::log(static_cast<Scalar>(std::max<size_t>(2, C_int)));

        if (best_name != audit.requested_code && audit.delta_bic >= 20.0) {
            audit.conflict_detected = true;
            audit.recommended_code = best_name;
            if (auto_switch) {
                audit.auto_switched = true;
                audit.active_code = best_name;
            } else {
                audit.active_code = audit.requested_code;
            }
            std::ostringstream ws;
            ws << "Stage-0 genetic-code audit detected " << internal_base_stops
               << " internal stop(s) across " << taxa_with_stops << " taxa under '" << audit.requested_code
               << "'; '" << best_name << "' improves 64-codon M0 by dLL = "
               << std::fixed << std::setprecision(1) << audit.delta_log_l
               << " (dBIC = " << audit.delta_bic << "). ";
            if (auto_switch) {
                ws << "Automatically switched active code to '" << best_name << "' (--auto-code).";
            } else {
                ws << "Consider rerunning with --code " << best_name << " or --auto-code.";
            }
            audit.warning = ws.str();
        }
        return audit;
    }

    static CodeScanResult run(
        const Codon64Alignment& aln,
        const Tree& input_tree,
        const CodeScanSettings& settings,
        const std::string& aln_path = "",
        const std::string& tree_path = ""
    ) {
        auto t0 = std::chrono::steady_clock::now();
        CodeScanResult res;
        res.settings = settings;
        res.alignment_path = aln_path;
        res.tree_path = tree_path;
        res.num_taxa = aln.num_taxa;
        res.num_codons = aln.num_codons;
        res.num_patterns = aln.patterns.size();

        auto base_gc = GeneticCode::from_name(settings.base_code);
        const auto& base_tbl = base_gc->translation_table();

        // Parse branch-code regime specs (e.g., "FG:TAG=E" or "FG1:TAG=E;FG2:TGC=W")
        res.regimes = parse_branch_code_spec(settings.base_code, settings.branch_code_spec);

        Tree work_tree = input_tree;
        work_tree.compute_post_order();
        Alignment nuc_aln = aln.to_nucleotide_alignment();
        LikelihoodEngine::reconcile_tree_leaf_names(work_tree, nuc_aln);
        work_tree.compute_post_order();
        auto l2t = LikelihoodEngine::build_leaf_to_taxon_map(work_tree, nuc_aln);

        // If user passed --branches without --branch-code, apply {Foreground} tag
        if (res.regimes.empty() && !GeneticCode::trim_copy(settings.branches_spec).empty()) {
            work_tree.apply_branch_labels("Foreground", settings.branches_spec, settings.internal_nodes_mode);
        }

        auto to_low = [](std::string s) {
            s = GeneticCode::trim_copy(s);
            if (s.size() >= 2 && s.front() == '{' && s.back() == '}') {
                s = s.substr(1, s.size() - 2);
            }
            std::transform(s.begin(), s.end(), s.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            return s;
        };
        auto is_fg_syn = [](const std::string& sl) {
            return sl == "fg" || sl == "test" || sl == "foreground" || sl == "t";
        };

        // Map tree branches to regime index: 0 = BG, 1..R = FG regimes
        std::vector<int> branch_regime(work_tree.num_nodes(), 0);
        bool has_any_tag = false;
        for (const auto& nd : work_tree.nodes) {
            if (nd.id != work_tree.root_id && !nd.model_tag.empty()) {
                has_any_tag = true;
                break;
            }
        }
        if (!res.regimes.empty()) {
            // If tags aren't yet on tree, try applying branch labels by regime tag
            for (size_t ri = 0; ri < res.regimes.size(); ++ri) {
                const std::string rlow = to_low(res.regimes[ri].tag);
                size_t matched = 0;
                for (const auto& nd : work_tree.nodes) {
                    if (nd.id == work_tree.root_id) continue;
                    std::string mlow = to_low(nd.model_tag);
                    if (!mlow.empty() && (mlow == rlow || (is_fg_syn(rlow) && is_fg_syn(mlow)))) {
                        branch_regime[nd.id] = static_cast<int>(ri + 1);
                        matched++;
                    }
                }
                if (matched == 0 && !has_any_tag) {
                    // Allow regime tag to be a comma-separated tip list or exact branch name
                    work_tree.apply_branch_labels(res.regimes[ri].tag, res.regimes[ri].tag, settings.internal_nodes_mode);
                    for (const auto& nd : work_tree.nodes) {
                        if (nd.id == work_tree.root_id) continue;
                        if (to_low(nd.model_tag) == rlow) {
                            branch_regime[nd.id] = static_cast<int>(ri + 1);
                            matched++;
                        }
                    }
                }
                res.regimes[ri].branch_count = matched;
                if (matched == 0) {
                    throw std::runtime_error(
                        "Branch-code regime tag '" + res.regimes[ri].tag + "' matched 0 branches on the tree.");
                }
            }
        } else {
            // Screen-only mode: treat any {FG}/{Foreground}/{TEST}/{T} or --branches tags as regime 1 (base code placeholder)
            size_t matched = 0;
            for (const auto& nd : work_tree.nodes) {
                if (nd.id == work_tree.root_id) continue;
                std::string mlow = to_low(nd.model_tag);
                if (is_fg_syn(mlow)) {
                    branch_regime[nd.id] = 1;
                    matched++;
                }
            }
            if (matched > 0) {
                CodeScanRegimeSpec r;
                r.tag = "FG";
                r.code_name = base_gc->name;
                r.overrides = "";
                r.translation = base_tbl;
                r.branch_count = matched;
                res.regimes.push_back(std::move(r));
            }
        }

        // Propagate clade-root tags down to unlabeled descendants when internal_nodes_mode == "All".
        if (to_low(settings.internal_nodes_mode) == "all") {
            for (int i = static_cast<int>(work_tree.post_order.size()) - 1; i >= 0; --i) {
                int32_t nid = work_tree.post_order[i];
                if (nid == work_tree.root_id || branch_regime[nid] == 0) continue;
                int reg_idx = branch_regime[nid];
                const std::string& ptag = work_tree.nodes[nid].model_tag;
                for (int32_t ch : work_tree.nodes[nid].children) {
                    if (branch_regime[ch] == 0 && work_tree.nodes[ch].model_tag.empty()) {
                        branch_regime[ch] = reg_idx;
                        if (!ptag.empty()) {
                            work_tree.nodes[ch].model_tag = ptag;
                        }
                    }
                }
            }
            for (size_t ri = 0; ri < res.regimes.size(); ++ri) {
                size_t cnt = 0;
                for (const auto& nd : work_tree.nodes) {
                    if (nd.id != work_tree.root_id && branch_regime[nd.id] == static_cast<int>(ri + 1)) {
                        cnt++;
                    }
                }
                res.regimes[ri].branch_count = cnt;
            }
        }

        res.num_branches = work_tree.num_nodes() - 1;
        res.foreground_branches = 0;
        res.background_branches = 0;
        for (const auto& nd : work_tree.nodes) {
            if (nd.id == work_tree.root_id) continue;
            if (branch_regime[nd.id] > 0) res.foreground_branches++;
            else res.background_branches++;
        }
        if (res.background_branches == 0) {
            throw std::runtime_error("code-scan requires at least 1 background branch.");
        }

        // Fit initial GTR nucleotide branch lengths on the tree
        GTRFitter gtr_fitter(work_tree, nuc_aln);
        auto gtr_fit = gtr_fitter.fit();
        work_tree = gtr_fit.tree;
        work_tree.compute_post_order();
        res.gtr = gtr_fit.params;
        std::vector<Scalar> base_bl(work_tree.num_nodes(), 0.01);
        for (const auto& nd : work_tree.nodes) {
            if (nd.id == work_tree.root_id) {
                base_bl[nd.id] = 0.0;
            } else {
                base_bl[nd.id] = std::max<Scalar>(1e-4, nd.branch_length);
            }
        }

        // Transfer tags onto res.foreground_newick
        res.foreground_newick = work_tree.to_newick(true);

        // Precompute leaf BG/FG membership (needed early for --terminal-boundary audit)
        std::vector<bool> taxon_is_fg(aln.num_taxa, false);
        for (int32_t nid = 0; nid < static_cast<int32_t>(work_tree.num_nodes()); ++nid) {
            if (work_tree.nodes[nid].is_leaf && branch_regime[nid] > 0) {
                taxon_is_fg[l2t[nid]] = true;
            }
        }

        // Wave 4B-1: Optional two-zone --terminal-boundary partitioning (core stop_penalty vs boundary stop_penalty=1.0)
        bool term_bnd_enabled = !GeneticCode::trim_copy(settings.terminal_boundary_spec).empty();
        size_t tb_start = aln.num_codons, tb_end = aln.num_codons;
        std::vector<size_t> core_pat_weights(aln.patterns.size(), 0);
        std::vector<size_t> bnd_pat_weights(aln.patterns.size(), 0);
        if (term_bnd_enabled && aln.num_codons >= 1) {
            std::string tspec = GeneticCode::trim_copy(settings.terminal_boundary_spec);
            std::string tlow = to_low(tspec);
            auto parse_col_uint = [](const std::string& tok, size_t& out) -> bool {
                std::string s = GeneticCode::trim_copy(tok);
                if (s.empty()) return false;
                for (char ch : s) if (!std::isdigit(static_cast<unsigned char>(ch))) return false;
                try { out = static_cast<size_t>(std::stoull(s)); return true; } catch (...) { return false; }
            };
            if (tlow == "auto") {
                size_t scan_lo = (aln.num_codons > 20) ? (aln.num_codons * 3) / 4 : 0;
                size_t chosen = aln.num_codons - 1;
                for (size_t c = scan_lo; c + 1 < aln.num_codons; ++c) {
                    size_t bg_stop = 0, bg_n = 0;
                    for (size_t t = 0; t < aln.num_taxa; ++t) {
                        if (taxon_is_fg[t]) continue;
                        int8_t st = aln.codons[t][c];
                        if (st >= 0 && st < 64) {
                            bg_n++;
                            if (base_tbl[st] == 10) bg_stop++;
                        }
                    }
                    if (bg_n > 0 && static_cast<double>(bg_stop) / static_cast<double>(bg_n) >= 0.35) {
                        size_t tail_gap_stop = 0, tail_tot = 0;
                        for (size_t tc = c + 1; tc < aln.num_codons; ++tc) {
                            for (size_t t = 0; t < aln.num_taxa; ++t) {
                                int8_t st = aln.codons[t][tc];
                                tail_tot++;
                                if (st < 0 || base_tbl[st] == 10) tail_gap_stop++;
                            }
                        }
                        if (tail_tot > 0 && static_cast<double>(tail_gap_stop) / static_cast<double>(tail_tot) >= 0.15) {
                            chosen = c;
                            break;
                        }
                    }
                }
                tb_start = chosen;
                tb_end = chosen;
            } else {
                size_t dash = tspec.find('-');
                size_t a1 = 0, b1 = 0;
                if (dash != std::string::npos) {
                    if (!parse_col_uint(tspec.substr(0, dash), a1) ||
                        !parse_col_uint(tspec.substr(dash + 1), b1) ||
                        a1 < 1 || b1 < a1 || b1 > aln.num_codons) {
                        throw std::runtime_error("Invalid --terminal-boundary range '" + tspec + "' for " +
                                                 std::to_string(aln.num_codons) + "-codon alignment.");
                    }
                } else {
                    if (!parse_col_uint(tspec, a1) || a1 < 1 || a1 > aln.num_codons) {
                        throw std::runtime_error("Invalid --terminal-boundary column '" + tspec + "' for " +
                                                 std::to_string(aln.num_codons) + "-codon alignment.");
                    }
                    b1 = a1;
                }
                tb_start = a1 - 1;
                tb_end = b1 - 1;
            }
            for (size_t c = 0; c < aln.num_codons; ++c) {
                size_t pid = aln.site_to_pattern[c];
                if (c < tb_start) core_pat_weights[pid]++;
                else if (c <= tb_end) bnd_pat_weights[pid]++;
            }
            auto& tb = res.terminal_boundary_audit;
            tb.enabled = true;
            tb.spec = tspec;
            tb.boundary_start_1based = tb_start + 1;
            tb.boundary_end_1based = tb_end + 1;
            tb.core_codons = tb_start;
            tb.boundary_codons = tb_end - tb_start + 1;
            tb.post_tail_codons = (tb_end + 1 < aln.num_codons) ? (aln.num_codons - tb_end - 1) : 0;

            size_t fg_stop_or_tta = 0, fg_n = 0, bg_can_stop = 0, bg_n = 0;
            for (size_t c = tb_start; c <= tb_end; ++c) {
                for (size_t t = 0; t < aln.num_taxa; ++t) {
                    int8_t st = aln.codons[t][c];
                    if (st < 0 || st >= 64) continue;
                    if (taxon_is_fg[t]) {
                        fg_n++;
                        if (base_tbl[st] == 10 || st == 60 /*TTA*/) fg_stop_or_tta++;
                        const std::string& rs = aln.raw_seqs[t];
                        size_t bpos = 3 * c;
                        if (bpos + 5 <= rs.size()) {
                            auto up = [](char ch) { return static_cast<char>(std::toupper(static_cast<unsigned char>(ch))); };
                            bool ov1 = (up(rs[bpos + 1]) == 'A' && up(rs[bpos + 2]) == 'T' && up(rs[bpos + 3]) == 'G');
                            bool ov2 = (up(rs[bpos + 2]) == 'A' && up(rs[bpos + 3]) == 'T' && up(rs[bpos + 4]) == 'G');
                            tb.fg_evaluated_termini++;
                            if (ov1) tb.plus1_atg_overlap_count++;
                            if (ov2) tb.plus2_atg_overlap_count++;
                        }
                    } else {
                        bg_n++;
                        if (base_tbl[st] == 10) bg_can_stop++;
                    }
                }
            }
            tb.fg_terminal_candidate_fraction = (fg_n > 0) ? (static_cast<Scalar>(fg_stop_or_tta) / static_cast<Scalar>(fg_n)) : 0.0;
            tb.bg_canonical_stop_fraction = (bg_n > 0) ? (static_cast<Scalar>(bg_can_stop) / static_cast<Scalar>(bg_n)) : 0.0;
            const size_t total_ov = tb.plus1_atg_overlap_count + tb.plus2_atg_overlap_count;
            tb.atg_overlap_fraction = (tb.fg_evaluated_termini > 0)
                ? (static_cast<Scalar>(total_ov) / static_cast<Scalar>(tb.fg_evaluated_termini)) : 0.0;
            tb.atg_overlap_confounder_warning = (tb.fg_evaluated_termini >= 2 && tb.atg_overlap_fraction >= 0.50);

            if (tb.post_tail_codons > 0) {
                size_t fg_gs = 0, fg_tot = 0, bg_gs = 0, bg_tot = 0;
                for (size_t c = tb_end + 1; c < aln.num_codons; ++c) {
                    for (size_t t = 0; t < aln.num_taxa; ++t) {
                        int8_t st = aln.codons[t][c];
                        if (taxon_is_fg[t]) { fg_tot++; if (st < 0 || base_tbl[st] == 10) fg_gs++; }
                        else { bg_tot++; if (st < 0 || base_tbl[st] == 10) bg_gs++; }
                    }
                }
                tb.post_tail_gap_or_stop_fraction_fg = (fg_tot > 0) ? (static_cast<Scalar>(fg_gs) / static_cast<Scalar>(fg_tot)) : 0.0;
                tb.post_tail_gap_or_stop_fraction_bg = (bg_tot > 0) ? (static_cast<Scalar>(bg_gs) / static_cast<Scalar>(bg_tot)) : 0.0;
            }
        }

        // Helper to build regime eigen array for given tables, omegas, delta/psi
        auto build_regimes = [&](
            const std::vector<std::array<int8_t, 64>>& tables,
            Scalar omega_bg,
            Scalar omega_fg,
            Scalar delta_2h,
            Scalar psi_3h,
            Scalar stop_pen_override = -1.0
        ) {
            std::vector<Codon64RegimeEigen> regs(tables.size());
            Scalar eff_stop_pen = (stop_pen_override > 0.0) ? stop_pen_override : settings.stop_penalty;
            for (size_t i = 0; i < tables.size(); ++i) {
                Codon64RegimeParams p;
                p.gtr = res.gtr;
                p.omega = (i == 0) ? omega_bg : omega_fg;
                p.delta_2h = delta_2h;
                p.psi_3h = psi_3h;
                p.stop_penalty = eff_stop_pen;
                regs[i].update(tables[i], aln.pos_nuc_freqs, aln.pi_f3x4, p);
            }
            return regs;
        };

        auto eval_ll_zones = [&](
            const std::vector<int>& br_map,
            const std::vector<std::array<int8_t, 64>>& tables,
            Scalar omega_bg,
            Scalar omega_fg,
            Scalar delta_2h,
            Scalar psi_3h,
            const std::vector<Scalar>& bl,
            double* out_db = nullptr
        ) -> double {
            auto core_regs = build_regimes(tables, omega_bg, omega_fg, delta_2h, psi_3h);
            if (out_db) {
                *out_db = 0.0;
                for (const auto& rg : core_regs) *out_db = std::max(*out_db, rg.db_max_error);
            }
            if (!term_bnd_enabled) {
                return compute_log_likelihood_64(work_tree, aln, l2t, br_map, core_regs, bl);
            }
            double ll = 0.0;
            if (tb_start > 0) {
                ll += compute_log_likelihood_64(work_tree, aln, l2t, br_map, core_regs, bl, nullptr, &core_pat_weights);
            }
            auto bnd_regs = build_regimes(tables, omega_bg, omega_fg, delta_2h, psi_3h, 1.0);
            ll += compute_log_likelihood_64(work_tree, aln, l2t, br_map, bnd_regs, bl, nullptr, &bnd_pat_weights);
            return ll;
        };

        auto scale_bl = [&](const std::vector<Scalar>& bl, Scalar s) {
            std::vector<Scalar> out = bl;
            for (size_t i = 0; i < out.size(); ++i) {
                if (static_cast<int32_t>(i) != work_tree.root_id) {
                    out[i] = std::clamp(out[i] * s, Scalar(1e-5), Scalar(25.0));
                }
            }
            return out;
        };

        // Combined global alternative table for M2
        std::array<int8_t, 64> global_alt_tbl = base_tbl;
        for (const auto& r : res.regimes) {
            for (int c64 = 0; c64 < 64; ++c64) {
                if (r.translation[c64] != base_tbl[c64]) {
                    global_alt_tbl[c64] = r.translation[c64];
                }
            }
        }

        // Fit M0: Homogeneous base code, single omega + global branch scale
        auto fit_m0 = [&](double& out_db) -> std::tuple<double, Scalar, Scalar> {
            std::vector<int> br0(work_tree.num_nodes(), 0);
            auto f = [&](const std::array<Scalar, 2>& lx) -> Scalar {
                Scalar om = std::exp(lx[0]);
                Scalar sc = std::exp(lx[1]);
                auto bl = scale_bl(base_bl, sc);
                return -eval_ll_zones(br0, {base_tbl}, om, om, 0.0, 0.0, bl);
            };
            auto o = NelderMeadND<2>::minimize(
                f, {std::log(0.25), 0.0},
                {std::log(1e-3), std::log(0.05)},
                {std::log(10.0), std::log(20.0)}, 1e-4, 120);
            Scalar om = std::exp(o.x[0]);
            Scalar sc = std::exp(o.x[1]);
            auto regs = build_regimes({base_tbl}, om, om, 0.0, 0.0);
            out_db = regs[0].db_max_error;
            return {-o.f, om, sc};
        };

        auto [m0_ll, m0_omega, m0_scale] = fit_m0(res.db_max_error);
        const std::vector<Scalar> m0_bl = scale_bl(base_bl, m0_scale);

        // Fit M1: Base code, branch-specific (omega_bg, omega_fg) + global scale (+ optional delta_2h, psi_3h)
        std::vector<std::array<int8_t, 64>> m1_tables(res.regimes.size() + 1, base_tbl);
        double m1_ll = m0_ll;
        Scalar m1_omega_bg = m0_omega, m1_omega_fg = m0_omega, m1_scale = 1.0;
        Scalar m1_delta = 0.0, m1_psi = 0.0;
        double m1_db = 0.0;
        {
            if (res.foreground_branches > 0) {
                if (settings.multi_hit) {
                    auto f = [&](const std::array<Scalar, 5>& lx) -> Scalar {
                        Scalar ob = std::exp(lx[0]);
                        Scalar of = std::exp(lx[1]);
                        Scalar sc = std::exp(lx[2]);
                        Scalar dl = lx[3];
                        Scalar ps = lx[4];
                        auto bl = scale_bl(m0_bl, sc);
                        return -eval_ll_zones(branch_regime, m1_tables, ob, of, dl, ps, bl);
                    };
                    auto o = NelderMeadND<5>::minimize(
                        f, {std::log(m0_omega), std::log(m0_omega), 0.0, 0.05, 0.01},
                        {std::log(1e-3), std::log(1e-3), std::log(0.1), 0.0, 0.0},
                        {std::log(10.0), std::log(10.0), std::log(10.0), 3.0, 1.0}, 1e-4, 180);
                    m1_omega_bg = std::exp(o.x[0]);
                    m1_omega_fg = std::exp(o.x[1]);
                    m1_scale = std::exp(o.x[2]);
                    m1_delta = o.x[3];
                    m1_psi = o.x[4];
                    m1_ll = -o.f;
                } else {
                    auto f = [&](const std::array<Scalar, 3>& lx) -> Scalar {
                        Scalar ob = std::exp(lx[0]);
                        Scalar of = std::exp(lx[1]);
                        Scalar sc = std::exp(lx[2]);
                        auto bl = scale_bl(m0_bl, sc);
                        return -eval_ll_zones(branch_regime, m1_tables, ob, of, 0.0, 0.0, bl);
                    };
                    auto o = NelderMeadND<3>::minimize(
                        f, {std::log(m0_omega), std::log(m0_omega), 0.0},
                        {std::log(1e-3), std::log(1e-3), std::log(0.1)},
                        {std::log(10.0), std::log(10.0), std::log(10.0)}, 1e-4, 140);
                    m1_omega_bg = std::exp(o.x[0]);
                    m1_omega_fg = std::exp(o.x[1]);
                    m1_scale = std::exp(o.x[2]);
                    m1_ll = -o.f;
                }
            }
            if (m1_ll < m0_ll) {
                m1_ll = m0_ll;
                m1_omega_bg = m0_omega;
                m1_omega_fg = m0_omega;
                m1_scale = 1.0;
                m1_delta = 0.0;
                m1_psi = 0.0;
            }
        }
        const std::vector<Scalar> m1_bl = scale_bl(m0_bl, m1_scale);
        auto m1_regs = build_regimes(m1_tables, m1_omega_bg, m1_omega_fg, m1_delta, m1_psi);
        for (const auto& rg : m1_regs) m1_db = std::max(m1_db, rg.db_max_error);
        res.omega_bg = m1_omega_bg;
        res.omega_fg = m1_omega_fg;
        res.delta_2h = m1_delta;
        res.psi_3h = m1_psi;
        res.mu_mut_scale = m1_regs[0].mu_mut;
        res.db_max_error = std::max(res.db_max_error, m1_db);
        res.total_branch_length = 0.0;
        for (int32_t nid = 0; nid < static_cast<int32_t>(work_tree.num_nodes()); ++nid) {
            if (nid != work_tree.root_id) res.total_branch_length += m1_bl[nid];
        }

        // Fit helper for M2 (global alt code) and M3 (branch-heterogeneous alt code)
        auto fit_tables_model = [&](const std::vector<std::array<int8_t, 64>>& tables,
                                    Scalar init_ob, Scalar init_of, double& out_db)
            -> std::tuple<double, Scalar, Scalar, Scalar> {
            double best_ll = -1e18;
            Scalar best_ob = init_ob, best_of = init_of, best_sc = 1.0;
            auto f = [&](const std::array<Scalar, 3>& lx) -> Scalar {
                auto bl = scale_bl(m1_bl, std::exp(lx[2]));
                return -eval_ll_zones(branch_regime, tables, std::exp(lx[0]), std::exp(lx[1]), m1_delta, m1_psi, bl);
            };
            auto o = NelderMeadND<3>::minimize(
                f, {std::log(std::clamp(init_ob, 1e-3, 10.0)), std::log(std::clamp(init_of, 1e-3, 10.0)), 0.0},
                {std::log(1e-3), std::log(1e-3), std::log(0.1)},
                {std::log(10.0), std::log(10.0), std::log(10.0)}, 1e-4, 120);
            best_ob = std::exp(o.x[0]);
            best_of = std::exp(o.x[1]);
            best_sc = std::exp(o.x[2]);
            best_ll = -o.f;
            auto regs = build_regimes(tables, best_ob, best_of, m1_delta, m1_psi);
            out_db = 0.0;
            for (const auto& rg : regs) out_db = std::max(out_db, rg.db_max_error);
            return {best_ll, best_ob, best_of, best_sc};
        };

        // Automated focal codon 21-AA likelihood screen + multi-hit + conserved-column BLOSUM62/binomial guardrail (#11)
        // Executed right after M1 so discovery-mode runs (without --branch-code) can auto-promote the top hit into M2/M3.
        const std::vector<int> focal_codons = resolve_focal_codons(aln, *base_gc, branch_regime, work_tree, l2t, settings);
        const Scalar mh_delta = std::max<Scalar>(m1_delta, Scalar(0.15));
        const Scalar mh_psi = std::max<Scalar>(m1_psi, Scalar(0.02));
        const auto m1_eval_ll = m1_ll;
        const double mh_base_ll = eval_ll_zones(branch_regime, m1_tables, m1_omega_bg, m1_omega_fg, mh_delta, mh_psi, m1_bl);

        // Precompute codons per amino acid under base code for Hamming distance calculation
        std::array<std::vector<int>, 21> aa_to_codons;
        for (int c64 = 0; c64 < 64; ++c64) {
            aa_to_codons[base_tbl[c64]].push_back(c64);
        }
        auto hamming_c64 = [](int a, int b) {
            int d = 0;
            if (((a >> 4) & 3) != ((b >> 4) & 3)) ++d;
            if (((a >> 2) & 3) != ((b >> 2) & 3)) ++d;
            if ((a & 3) != (b & 3)) ++d;
            return d;
        };

        res.any_two_step_warning = false;
        for (int f_c64 : focal_codons) {
            CodeScanFocalCodonResult fc;
            fc.codon = codon64_to_str(f_c64);
            fc.base_aa = aa_idx_to_char(base_tbl[f_c64]);

            // Tally FG/BG counts and conserved-column BG amino acids
            std::array<size_t, 21> bg_aa_counts{};
            size_t total_bg_at_fg_sites = 0;
            for (size_t c = 0; c < aln.num_codons; ++c) {
                bool fg_has = false;
                for (size_t t = 0; t < aln.num_taxa; ++t) {
                    int8_t st = aln.codons[t][c];
                    if (st == f_c64) {
                        if (taxon_is_fg[t]) { fc.foreground_count++; fg_has = true; }
                        else { fc.background_count++; }
                    }
                }
                if (fg_has) {
                    fc.foreground_sites++;
                    for (size_t t = 0; t < aln.num_taxa; ++t) {
                        if (taxon_is_fg[t]) continue;
                        int8_t st = aln.codons[t][c];
                        if (st >= 0 && st < 64) {
                            bg_aa_counts[base_tbl[st]]++;
                            total_bg_at_fg_sites++;
                        }
                    }
                }
            }

            // Evaluate all 21 AA assignments in parallel (single-hit + multi-hit)
            std::vector<CodeScanCandidateAA> cands(21);
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static) if(!omp_in_parallel())
            #endif
            for (int aa = 0; aa < 21; ++aa) {
                auto fg_tbl = base_tbl;
                fg_tbl[f_c64] = static_cast<int8_t>(aa);
                std::vector<std::array<int8_t, 64>> tables(res.regimes.size() + 1, base_tbl);
                for (size_t ri = 1; ri < tables.size(); ++ri) tables[ri] = fg_tbl;
                if (res.regimes.empty()) tables = {base_tbl, fg_tbl};

                double ll_1h = eval_ll_zones(branch_regime, tables, m1_omega_bg, m1_omega_fg, m1_delta, m1_psi, m1_bl);
                double ll_mh = eval_ll_zones(branch_regime, tables, m1_omega_bg, m1_omega_fg, mh_delta, mh_psi, m1_bl);

                cands[aa].aa = aa_idx_to_char(static_cast<int8_t>(aa));
                cands[aa].log_l = ll_1h;
                cands[aa].delta_ll_vs_base = ll_1h - m1_eval_ll;
                cands[aa].delta_ll_multihit = ll_mh - mh_base_ll;
            }

            double max_ll = -1e18;
            double max_mh = -1e18;
            int best_mh_idx = 0;
            for (int aa = 0; aa < 21; ++aa) {
                max_ll = std::max(max_ll, static_cast<double>(cands[aa].log_l));
                if (cands[aa].delta_ll_multihit > max_mh) {
                    max_mh = cands[aa].delta_ll_multihit;
                    best_mh_idx = aa;
                }
            }
            double wsum = 0.0;
            for (auto& cd : cands) {
                cd.akaike_weight = std::exp(std::max(-500.0, static_cast<double>(cd.log_l) - max_ll));
                wsum += cd.akaike_weight;
            }
            for (auto& cd : cands) cd.akaike_weight /= std::max(1e-300, wsum);

            std::sort(cands.begin(), cands.end(), [](const auto& a, const auto& b) {
                return a.log_l > b.log_l;
            });

            fc.best_aa = cands[0].aa;
            fc.best_delta_ll_vs_base = cands[0].delta_ll_vs_base;
            fc.best_akaike_weight = cands[0].akaike_weight;
            fc.second_aa = cands[1].aa;
            fc.second_delta_ll_vs_base = cands[1].delta_ll_vs_base;
            fc.best_aa_multihit = aa_idx_to_char(static_cast<int8_t>(best_mh_idx));
            fc.best_delta_ll_multihit = max_mh;
            fc.candidates = std::move(cands);

            // Conserved-column BG amino acid analysis + BLOSUM62 + binomial + Hamming d_min (#11)
            if (total_bg_at_fg_sites > 0) {
                int cons_idx = 0;
                size_t cons_cnt = 0;
                double bsum = 0.0;
                for (int aa = 0; aa < 21; ++aa) {
                    if (bg_aa_counts[aa] > cons_cnt) {
                        cons_cnt = bg_aa_counts[aa];
                        cons_idx = aa;
                    }
                    bsum += static_cast<double>(bg_aa_counts[aa]) * blosum62_score(fc.best_aa, aa_idx_to_char(static_cast<int8_t>(aa)));
                }
                fc.consensus_bg_aa = aa_idx_to_char(static_cast<int8_t>(cons_idx));
                fc.consensus_bg_frac = static_cast<Scalar>(cons_cnt) / static_cast<Scalar>(total_bg_at_fg_sites);
                fc.mean_blosum62_vs_bg = bsum / static_cast<double>(total_bg_at_fg_sites);

                int dmin = 3;
                for (int tgt_c64 : aa_to_codons[cons_idx]) {
                    dmin = std::min(dmin, hamming_c64(f_c64, tgt_c64));
                }
                fc.min_hamming_to_bg_consensus = dmin;

                size_t best_aa_matches = 0;
                for (int aa = 0; aa < 21; ++aa) {
                    if (aa_idx_to_char(static_cast<int8_t>(aa)) == fc.best_aa) {
                        best_aa_matches = bg_aa_counts[aa];
                        break;
                    }
                }
                fc.binomial_p_value = binomial_upper_tail(best_aa_matches, total_bg_at_fg_sites, 0.05);

                std::vector<std::string> reasons;
                if (fc.consensus_bg_frac >= 0.60 && dmin >= 2) {
                    reasons.push_back("d_min=" + std::to_string(dmin) + " to BG consensus " + std::string(1, fc.consensus_bg_aa));
                }
                if (fc.consensus_bg_frac >= 0.60 && fc.best_aa != fc.consensus_bg_aa && fc.mean_blosum62_vs_bg < 0.0) {
                    reasons.push_back("low BLOSUM62 (" + std::to_string(fc.mean_blosum62_vs_bg).substr(0, 5) + ") vs BG " + std::string(1, fc.consensus_bg_aa));
                }
                if (fc.best_aa_multihit != fc.best_aa) {
                    reasons.push_back("multi-hit shifts top call " + std::string(1, fc.best_aa) + "->" + std::string(1, fc.best_aa_multihit));
                }
                if (!reasons.empty()) {
                    fc.two_step_or_contamination_warning = true;
                    res.any_two_step_warning = true;
                    for (size_t ri = 0; ri < reasons.size(); ++ri) {
                        if (ri > 0) fc.warning_reason += "; ";
                        fc.warning_reason += reasons[ri];
                    }
                }
            }

            res.focal_codons.push_back(std::move(fc));
        }

        // Auto-promote the highest-dLL focal codon reassignment into M2/M3 when --branch-code was omitted
        bool has_alt_override = (global_alt_tbl != base_tbl) && (res.foreground_branches > 0);
        size_t num_scanned_tables = 0;
        if (!has_alt_override && settings.auto_promote_m3 && res.foreground_branches > 0) {
            const CodeScanFocalCodonResult* best_fc = nullptr;
            for (const auto& fc : res.focal_codons) {
                for (const auto& cd : fc.candidates) {
                    if (cd.aa != fc.base_aa) num_scanned_tables++;
                }
                if (fc.best_aa != fc.base_aa && fc.best_delta_ll_vs_base > 0.0) {
                    if (!best_fc || fc.best_delta_ll_vs_base > best_fc->best_delta_ll_vs_base) {
                        best_fc = &fc;
                    }
                }
            }
            if (best_fc != nullptr) {
                const int best_c64 = GeneticCode::codon_token_to_c64(best_fc->codon);
                const int8_t best_aa_idx = aa_char_to_hyphy_idx(best_fc->best_aa);
                if (best_c64 >= 0 && best_c64 < 64 && best_aa_idx >= 0 && best_aa_idx < 21) {
                    global_alt_tbl[best_c64] = best_aa_idx;
                    if (res.regimes.empty()) {
                        CodeScanRegimeSpec r;
                        r.tag = "FG";
                        r.code_name = base_gc->name;
                        r.translation = base_tbl;
                        r.branch_count = res.foreground_branches;
                        res.regimes.push_back(std::move(r));
                    }
                    const std::string ov = best_fc->codon + "=" + std::string(1, best_fc->best_aa);
                    for (auto& r : res.regimes) {
                        r.translation[best_c64] = best_aa_idx;
                        r.overrides = ov;
                        r.code_name = base_gc->name + "+" + ov;
                    }
                    has_alt_override = true;
                    res.auto_promoted_m3 = true;
                    res.promoted_branch_code = res.regimes[0].tag + ":" + ov;
                }
            }
        }

        std::vector<std::array<int8_t, 64>> m2_tables(res.regimes.size() + 1, global_alt_tbl);
        std::vector<std::array<int8_t, 64>> m3_tables;
        m3_tables.push_back(base_tbl);
        for (const auto& r : res.regimes) m3_tables.push_back(r.translation);

        double m2_db = 0.0, m3_db = 0.0;
        Scalar m2_ll = m1_ll, m2_ob = m1_omega_bg, m2_of = m1_omega_fg, m2_sc = 1.0;
        Scalar m3_ll = m1_ll, m3_ob = m1_omega_bg, m3_of = m1_omega_fg, m3_sc = 1.0;
        if (has_alt_override) {
            std::tie(m2_ll, m2_ob, m2_of, m2_sc) = fit_tables_model(m2_tables, m1_omega_bg, m1_omega_fg, m2_db);
            std::tie(m3_ll, m3_ob, m3_of, m3_sc) = fit_tables_model(m3_tables, m1_omega_bg, m1_omega_fg, m3_db);
        } else {
            m2_db = m1_db;
            m3_db = m1_db;
        }
        (void)m2_ob; (void)m2_of; (void)m2_sc;
        const std::vector<Scalar> m3_bl = scale_bl(m1_bl, m3_sc);
        res.db_max_error = std::max({res.db_max_error, m2_db, m3_db});

        const size_t B = res.num_branches;
        const size_t mh_extra = settings.multi_hit ? 2 : 0;
        const size_t k_m0 = 5 + B + 1 + 6;
        const size_t k_m1 = 5 + B + 2 + mh_extra + 6;
        size_t n_override_params = 0;
        for (const auto& r : res.regimes) {
            for (int c64 = 0; c64 < 64; ++c64) {
                if (r.translation[c64] != base_tbl[c64]) n_override_params++;
            }
        }
        const size_t k_m2 = k_m1 + n_override_params;
        const size_t k_m3 = k_m1 + n_override_params;
        const size_t n_obs = term_bnd_enabled ? (tb_end + 1) : aln.num_codons;
        const std::string promo_suffix = res.auto_promoted_m3
            ? (" [auto-promoted " + res.regimes[0].overrides + "]")
            : "";

        res.model_ladder = {
            {"M0_Homogeneous_BaseCode", "Base genetic code on all branches, shared omega", m0_ll, k_m0,
             stats::compute_aicc(m0_ll, k_m0, n_obs), m0_ll - m1_ll, 0.0, res.db_max_error},
            {"M1_BranchOmega_BaseCode", "Base genetic code on all branches, separate omega_bg/omega_fg", m1_ll, k_m1,
             stats::compute_aicc(m1_ll, k_m1, n_obs), 0.0, m1_ll - m0_ll, m1_db},
            {"M2_Global_AltCode", "Alternative genetic code applied globally across all branches" + promo_suffix, m2_ll, k_m2,
             stats::compute_aicc(m2_ll, k_m2, n_obs), m2_ll - m1_ll, m2_ll - m0_ll, m2_db},
            {"M3_BranchHeterogeneous_AltCode", "Base code on BG branches, alt code(s) on FG branches" + promo_suffix, m3_ll, k_m3,
             stats::compute_aicc(m3_ll, k_m3, n_obs), m3_ll - m1_ll, m3_ll - m0_ll, m3_db}
        };

        res.dll_m3_minus_m1 = m3_ll - m1_ll;
        res.dll_m3_minus_m2 = m3_ll - m2_ll;
        res.dll_m3_minus_m0 = m3_ll - m0_ll;
        const Scalar lrt_m3_m1 = std::max<Scalar>(0.0, 2.0 * res.dll_m3_minus_m1);
        if (n_override_params > 0) {
            const Scalar p_raw = stats::chi2_p_value(lrt_m3_m1, static_cast<Scalar>(n_override_params));
            if (res.auto_promoted_m3 && num_scanned_tables > 1) {
                const double m_tests = static_cast<double>(num_scanned_tables);
                res.m3_vs_m1_p_value = (p_raw <= 1e-12)
                    ? std::min<Scalar>(1.0, p_raw * static_cast<Scalar>(m_tests))
                    : std::clamp<Scalar>(-std::expm1(m_tests * std::log1p(-std::min<double>(p_raw, 1.0 - 1e-15))), 0.0, 1.0);
            } else {
                res.m3_vs_m1_p_value = p_raw;
            }
        } else {
            res.m3_vs_m1_p_value = 1.0;
        }

        // Deliberate sense-codon breakage null controls (break top-K non-focal sense codons to stop in FG)
        res.best_null_control_delta_ll = -std::numeric_limits<Scalar>::infinity();
        if (settings.null_controls > 0 && res.foreground_branches > 0) {
            std::unordered_set<int> focal_set(focal_codons.begin(), focal_codons.end());
            std::array<size_t, 64> fg_cnt{};
            for (size_t t = 0; t < aln.num_taxa; ++t) {
                if (!taxon_is_fg[t]) continue;
                for (size_t c = 0; c < aln.num_codons; ++c) {
                    int8_t st = aln.codons[t][c];
                    if (st >= 0 && st < 64) fg_cnt[st]++;
                }
            }
            std::vector<std::pair<size_t, int>> pool;
            for (int c64 = 0; c64 < 64; ++c64) {
                if (base_tbl[c64] == 10) continue;
                if (focal_set.count(c64)) continue;
                if (fg_cnt[c64] == 0) continue;
                pool.emplace_back(fg_cnt[c64], c64);
            }
            std::sort(pool.begin(), pool.end(), [](const auto& a, const auto& b) {
                if (a.first != b.first) return a.first > b.first;
                return a.second < b.second;
            });
            const size_t n_ctrl = std::min(pool.size(), static_cast<size_t>(settings.null_controls));
            res.null_controls.resize(n_ctrl);
            #ifdef _OPENMP
            #pragma omp parallel for schedule(static) if(!omp_in_parallel())
            #endif
            for (size_t i = 0; i < n_ctrl; ++i) {
                int c64 = pool[i].second;
                auto brk_tbl = base_tbl;
                brk_tbl[c64] = 10; // break sense codon to stop
                std::vector<std::array<int8_t, 64>> tables(res.regimes.size() + 1, base_tbl);
                for (size_t ri = 1; ri < tables.size(); ++ri) tables[ri] = brk_tbl;
                double ll_b = eval_ll_zones(branch_regime, tables, m1_omega_bg, m1_omega_fg, m1_delta, m1_psi, m1_bl);
                res.null_controls[i] = CodeScanNullControlRow{
                    codon64_to_str(c64),
                    aa_idx_to_char(base_tbl[c64]),
                    pool[i].first,
                    ll_b,
                    ll_b - m1_ll
                };
            }
            for (const auto& nc : res.null_controls) {
                res.best_null_control_delta_ll = std::max(res.best_null_control_delta_ll, nc.delta_ll_vs_base);
            }
            res.exceeds_all_null_controls = has_alt_override && (res.dll_m3_minus_m1 > res.best_null_control_delta_ll);
        } else {
            res.best_null_control_delta_ll = 0.0;
            res.exceeds_all_null_controls = false;
        }

        // Exact 64-state Inside-Outside ancestral site audits at FG MRCA / origin parents
        if (res.foreground_branches > 0 && !focal_codons.empty()) {
            // Find FG origin nodes (foreground nodes whose parent is background or root)
            std::vector<int32_t> origin_nodes;
            std::unordered_set<int32_t> fg_mrca_set;
            for (int32_t nid = 0; nid < static_cast<int32_t>(work_tree.num_nodes()); ++nid) {
                if (nid == work_tree.root_id || branch_regime[nid] == 0) continue;
                int32_t pid = work_tree.nodes[nid].parent_id;
                if (pid >= 0 && branch_regime[pid] == 0) {
                    if (!work_tree.nodes[nid].is_leaf) {
                        origin_nodes.push_back(nid);
                        fg_mrca_set.insert(nid);
                    } else if (pid != work_tree.root_id) {
                        origin_nodes.push_back(pid);
                    }
                }
            }
            if (origin_nodes.empty()) {
                for (int32_t nid = 0; nid < static_cast<int32_t>(work_tree.num_nodes()); ++nid) {
                    if (!work_tree.nodes[nid].is_leaf && nid != work_tree.root_id && branch_regime[nid] > 0) {
                        origin_nodes.push_back(nid);
                        fg_mrca_set.insert(nid);
                        break;
                    }
                }
            }
            // Deduplicate origin nodes
            std::sort(origin_nodes.begin(), origin_nodes.end());
            origin_nodes.erase(std::unique(origin_nodes.begin(), origin_nodes.end()), origin_nodes.end());

            const auto& audit_tables = has_alt_override ? m3_tables : m1_tables;
            auto audit_regs = build_regimes(audit_tables, has_alt_override ? m3_ob : m1_omega_bg,
                                            has_alt_override ? m3_of : m1_omega_fg, m1_delta, m1_psi);
            auto audit_bnd_regs = term_bnd_enabled
                ? build_regimes(audit_tables, has_alt_override ? m3_ob : m1_omega_bg,
                                has_alt_override ? m3_of : m1_omega_fg, m1_delta, m1_psi, 1.0)
                : audit_regs;
            const auto& audit_bl = has_alt_override ? m3_bl : m1_bl;
            std::unordered_set<int> focal_set(focal_codons.begin(), focal_codons.end());
            const size_t max_audit_c = term_bnd_enabled ? (tb_end + 1) : aln.num_codons;

            for (size_t c = 0; c < max_audit_c && res.site_audits.size() < 40; ++c) {
                int hit_codon = -1;
                for (size_t t = 0; t < aln.num_taxa; ++t) {
                    if (taxon_is_fg[t] && aln.codons[t][c] >= 0 && focal_set.count(aln.codons[t][c])) {
                        hit_codon = aln.codons[t][c];
                        break;
                    }
                }
                if (hit_codon < 0) continue;
                const auto& use_regs = (term_bnd_enabled && c >= tb_start && c <= tb_end) ? audit_bnd_regs : audit_regs;
                auto posts = compute_site_posteriors_64(work_tree, aln, l2t, branch_regime, use_regs, audit_bl, c);
                for (int32_t oid : origin_nodes) {
                    const auto& pv = posts[oid];
                    std::vector<int> ord(64);
                    std::iota(ord.begin(), ord.end(), 0);
                    std::partial_sort(ord.begin(), ord.begin() + 3, ord.end(), [&](int a, int b) {
                        return pv(a) > pv(b);
                    });
                    const auto& alt_tbl = (audit_tables.size() > 1) ? audit_tables[1] : base_tbl;
                    CodeScanSiteAuditRow row;
                    row.site_1based = c + 1;
                    row.codon = codon64_to_str(hit_codon);
                    row.node_name = work_tree.nodes[oid].name;
                    row.is_foreground_mrca = fg_mrca_set.count(oid) > 0;
                    row.map_codon = codon64_to_str(ord[0]);
                    row.map_aa_base = aa_idx_to_char(base_tbl[ord[0]]);
                    row.map_aa_alt = aa_idx_to_char(alt_tbl[ord[0]]);
                    row.posterior = pv(ord[0]);
                    for (int k = 0; k < 3; ++k) {
                        row.top_codons.emplace_back(codon64_to_str(ord[k]), aa_idx_to_char(alt_tbl[ord[k]]), pv(ord[k]));
                    }
                    res.site_audits.push_back(std::move(row));
                    if (res.site_audits.size() >= 40) break;
                }
            }
        }

        auto t1 = std::chrono::steady_clock::now();
        res.runtime_seconds = std::chrono::duration<double>(t1 - t0).count();
        return res;
    }
};

} // namespace hyphy::analyses
