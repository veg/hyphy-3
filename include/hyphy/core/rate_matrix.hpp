#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/preferences.hpp"
#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <cmath>
#include <list>
#include <stdexcept>

namespace hyphy::core {

struct GTRParameters {
    Scalar theta_AC = 1.0;
    Scalar theta_AT = 1.0;
    Scalar theta_CG = 1.0;
    Scalar theta_CT = 1.0;
    Scalar theta_GT = 1.0;
    // theta_AG is fixed to 1.0 as reference
};

class GTRMatrix {
public:
    Matrix4 Q = Matrix4::Zero();
    Vector4 pi = Vector4::Zero();
    Vector4 sqrt_pi = Vector4::Zero();
    Vector4 inv_sqrt_pi = Vector4::Zero();

    // Eigendecomposition of S = diag(sqrt(pi)) * Q * diag(1/sqrt(pi))
    Vector4 eigenvalues = Vector4::Zero();
    Matrix4 eigenvectors = Matrix4::Zero(); // V
    Matrix4 inv_eigenvectors = Matrix4::Zero(); // V^T
    Matrix4 U_pi = Matrix4::Zero();
    Matrix4 V_pi = Matrix4::Zero();

    Scalar scale_factor = 1.0;

    void update(const GTRParameters& params, const Vector4& frequencies) {
        pi = frequencies;
        for (int i = 0; i < 4; ++i) {
            Scalar p = std::max(pi(i), Scalar(1e-12));
            sqrt_pi(i) = std::sqrt(p);
            inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
        }

        // Fill Q off-diagonals
        Scalar r[4][4] = {
            {0.0, params.theta_AC, 1.0, params.theta_AT},
            {params.theta_AC, 0.0, params.theta_CG, params.theta_CT},
            {1.0, params.theta_CG, 0.0, params.theta_GT},
            {params.theta_AT, params.theta_CT, params.theta_GT, 0.0}
        };

        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                if (i != j) {
                    Q(i, j) = r[i][j] * pi(j);
                } else {
                    Q(i, j) = 0.0;
                }
            }
        }

        // Set row diagonals
        for (int i = 0; i < 4; ++i) {
            Q(i, i) = -Q.row(i).sum();
        }

        // Compute scaling factor so that average rate is 1.0
        Scalar avg_rate = 0.0;
        for (int i = 0; i < 4; ++i) {
            avg_rate -= pi(i) * Q(i, i);
        }
        if (avg_rate > 0.0) {
            scale_factor = avg_rate;
            Q /= scale_factor;
        }

        // Symmetrize for eigendecomposition: S = diag(sqrt(pi)) * Q * diag(1/sqrt(pi))
        Matrix4 S = sqrt_pi.asDiagonal() * Q * inv_sqrt_pi.asDiagonal();
        // Force exact symmetry
        S = 0.5 * (S + S.transpose());

        Eigen::SelfAdjointEigenSolver<Matrix4> solver(S);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("GTR eigendecomposition failed");
        }

        eigenvalues = solver.eigenvalues().cwiseMin(0.0);
        eigenvectors = solver.eigenvectors(); // V
        inv_eigenvectors = eigenvectors.transpose(); // V^T
        U_pi = inv_sqrt_pi.asDiagonal() * eigenvectors;
        V_pi = inv_eigenvectors * sqrt_pi.asDiagonal();
    }

    Matrix4 transition_matrix(Scalar branch_length) const {
        Vector4 exp_lambda = (eigenvalues * branch_length).array().exp();
        Matrix4 P = (U_pi * exp_lambda.asDiagonal()) * V_pi;
        // Eigendecomposition noise can yield small negative entries for
        // near-zero-probability transitions; probabilities cannot be negative.
        return P.cwiseMax(0.0);
    }
};

struct MG94Parameters {
    Scalar alpha = 1.0; // synonymous rate
    Scalar beta = 1.0;  // nonsynonymous rate (or omega = beta/alpha; acts as beta_out when active_aa_mask != 0)
    Scalar theta_AC = 1.0;
    Scalar theta_AT = 1.0;
    Scalar theta_CG = 1.0;
    Scalar theta_CT = 1.0;
    Scalar theta_GT = 1.0;
    // theta_AG = 1.0 reference
    Scalar delta = 0.0; // Double-hit rate parameter (default 0.0 = disabled)
    Scalar psi = 0.0;   // Triple-hit rate parameter (default 0.0 = disabled)
    const std::vector<Scalar>* syn_pair_rates = nullptr; // Optional S*S flat array of relative synonymous exchangeabilities

    // Closed-alphabet toggling subspace (active_aa_mask == 0 => standard MG94)
    uint32_t active_aa_mask = 0;   // Canonical A..Y (ACDEFGHIKLMNPQRSTVWY) 20-bit active repertoire S_i
    Scalar beta_in = 1.0;          // Nonsynonymous rate between distinct amino acids inside S_i
    bool multihit_in_only = false; // Allow reversible 2-nt/3-nt transitions strictly inside S_i
};

constexpr int canonical_aa_bit_index(char aa) {
    switch (aa) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'D': case 'd': return 2;
        case 'E': case 'e': return 3;
        case 'F': case 'f': return 4;
        case 'G': case 'g': return 5;
        case 'H': case 'h': return 6;
        case 'I': case 'i': return 7;
        case 'K': case 'k': return 8;
        case 'L': case 'l': return 9;
        case 'M': case 'm': return 10;
        case 'N': case 'n': return 11;
        case 'P': case 'p': return 12;
        case 'Q': case 'q': return 13;
        case 'R': case 'r': return 14;
        case 'S': case 's': return 15;
        case 'T': case 't': return 16;
        case 'V': case 'v': return 17;
        case 'W': case 'w': return 18;
        case 'Y': case 'y': return 19;
        default: return -1;
    }
}

class MG94Matrix {
public:
    Matrix Q;
    Vector pi;
    Vector sqrt_pi;
    Vector inv_sqrt_pi;

    Vector eigenvalues;
    Matrix eigenvectors;
    Matrix inv_eigenvectors;
    Matrix U_pi;
    Matrix V_pi;

    Scalar scale_factor = 1.0;
    Scalar max_sym_scale = 1.0;

    struct SubstitutionRates {
        Scalar rate_single = 0.0;
        Scalar rate_double = 0.0;
        Scalar rate_triple = 0.0;
        Scalar total_rate = 0.0;
        Scalar frac_double = 0.0;
        Scalar frac_triple = 0.0;
    };

    SubstitutionRates compute_substitution_rates(const GeneticCode& code) const {
        SubstitutionRates sr;
        int S = code.num_sense_codons;
        for (int i = 0; i < S; ++i) {
            for (int j = 0; j < S; ++j) {
                if (i == j) continue;
                Scalar flux = pi(i) * Q(i, j);
                int nd = code.diff_matrix[i][j].num_diffs;
                if (nd == 1) sr.rate_single += flux;
                else if (nd == 2) sr.rate_double += flux;
                else if (nd == 3) sr.rate_triple += flux;
            }
        }
        sr.total_rate = sr.rate_single + sr.rate_double + sr.rate_triple;
        if (sr.total_rate > 1e-12) {
            sr.frac_double = sr.rate_double / sr.total_rate;
            sr.frac_triple = sr.rate_triple / sr.total_rate;
        }
        return sr;
    }

    void update(
        const MG94Parameters& params,
        const Eigen::Matrix<Scalar, 3, 4>& pos_nuc_freqs,
        const Vector& codon_freqs,
        const GeneticCode& code = *GeneticCode::universal()
    ) {
        int S = code.num_sense_codons;
        pi = codon_freqs;
        sqrt_pi.resize(S);
        inv_sqrt_pi.resize(S);
        for (int i = 0; i < S; ++i) {
            sqrt_pi(i) = std::sqrt(std::max(pi(i), 1e-12));
            inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
        }

        Scalar r_nuc[4][4] = {
            {0.0, params.theta_AC, 1.0, params.theta_AT},
            {params.theta_AC, 0.0, params.theta_CG, params.theta_CT},
            {1.0, params.theta_CG, 0.0, params.theta_GT},
            {params.theta_AT, params.theta_CT, params.theta_GT, 0.0}
        };

        Q.resize(S, S);
        Q.setZero();

        const bool has_mss = (params.syn_pair_rates != nullptr &&
                              params.syn_pair_rates->size() >= static_cast<size_t>(S * S));
        const bool has_subspace = (params.active_aa_mask != 0);
        int aa_bit[64];
        if (has_subspace) {
            for (int i = 0; i < S && i < 64; ++i) {
                aa_bit[i] = (i < static_cast<int>(code.sense_codon_aa.size()))
                                ? canonical_aa_bit_index(code.sense_codon_aa[i])
                                : -1;
            }
        }

        for (int i = 0; i < S; ++i) {
            const bool i_in_sub = has_subspace && (i < 64) && (aa_bit[i] >= 0) &&
                                  ((params.active_aa_mask >> static_cast<uint32_t>(aa_bit[i])) & 1u);
            for (int j = 0; j < S; ++j) {
                if (i == j) continue;
                const auto& diff = code.diff_matrix[i][j];
                const bool in_subspace_pair =
                    has_subspace && !diff.synonymous && i_in_sub && (j < 64) && (aa_bit[j] >= 0) &&
                    ((params.active_aa_mask >> static_cast<uint32_t>(aa_bit[j])) & 1u);
                Scalar rate_modifier = diff.synonymous
                                           ? params.alpha
                                           : (in_subspace_pair ? params.beta_in : params.beta);
                if (diff.num_diffs == 1) {
                    if (diff.synonymous && has_mss) {
                        rate_modifier *= (*params.syn_pair_rates)[i * S + j];
                    }
                    Scalar nuc_rate = r_nuc[diff.diff_from[0]][diff.diff_to[0]];
                    Scalar target_nuc_freq = pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]);
                    Q(i, j) = rate_modifier * nuc_rate * target_nuc_freq;
                } else if (diff.num_diffs == 2 && (params.delta > 0.0 || (params.multihit_in_only && in_subspace_pair))) {
                    Scalar nuc_rate = r_nuc[diff.diff_from[0]][diff.diff_to[0]] *
                                      r_nuc[diff.diff_from[1]][diff.diff_to[1]];
                    Scalar target_nuc_freq = pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]) *
                                             pos_nuc_freqs(diff.diff_pos[1], diff.diff_to[1]);
                    if (params.multihit_in_only && in_subspace_pair && params.delta <= 0.0) {
                        Scalar excess_in = std::max<Scalar>(0.0, params.beta_in - params.beta);
                        Q(i, j) = excess_in * nuc_rate * target_nuc_freq;
                    } else {
                        Q(i, j) = rate_modifier * params.delta * nuc_rate * target_nuc_freq;
                    }
                } else if (diff.num_diffs == 3 && (params.psi > 0.0 || (params.multihit_in_only && in_subspace_pair))) {
                    Scalar nuc_rate = r_nuc[diff.diff_from[0]][diff.diff_to[0]] *
                                      r_nuc[diff.diff_from[1]][diff.diff_to[1]] *
                                      r_nuc[diff.diff_from[2]][diff.diff_to[2]];
                    Scalar target_nuc_freq = pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]) *
                                             pos_nuc_freqs(diff.diff_pos[1], diff.diff_to[1]) *
                                             pos_nuc_freqs(diff.diff_pos[2], diff.diff_to[2]);
                    if (params.multihit_in_only && in_subspace_pair && params.psi <= 0.0) {
                        Scalar excess_in = std::max<Scalar>(0.0, params.beta_in - params.beta);
                        Q(i, j) = excess_in * nuc_rate * target_nuc_freq;
                    } else {
                        Q(i, j) = rate_modifier * params.psi * nuc_rate * target_nuc_freq;
                    }
                }
            }
        }

        // Set row diagonals
        for (int i = 0; i < S; ++i) {
            Q(i, i) = -Q.row(i).sum();
        }

        // Average substitution rate
        Scalar avg_rate = 0.0;
        for (int i = 0; i < S; ++i) {
            avg_rate -= pi(i) * Q(i, i);
        }
        scale_factor = avg_rate;

        // Symmetrize for eigendecomposition: S = diag(sqrt(pi)) * Q * diag(1/sqrt(pi))
        Matrix S_mat = sqrt_pi.asDiagonal() * Q * inv_sqrt_pi.asDiagonal();
        S_mat = 0.5 * (S_mat + S_mat.transpose());

        Eigen::SelfAdjointEigenSolver<Matrix> solver(S_mat);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("MG94 eigendecomposition failed");
        }

        eigenvalues = solver.eigenvalues().cwiseMin(0.0);
        eigenvectors = solver.eigenvectors();
        inv_eigenvectors = eigenvectors.transpose();
        U_pi = inv_sqrt_pi.asDiagonal() * eigenvectors;
        V_pi = inv_eigenvectors * sqrt_pi.asDiagonal();
        max_sym_scale = (S > 0) ? (sqrt_pi.maxCoeff() * inv_sqrt_pi.maxCoeff()) : Scalar(1.0);
    }

    Matrix transition_matrix(Scalar branch_length) const {
        Vector exp_lambda = (eigenvalues * branch_length).array().exp();
        Matrix P = (U_pi * exp_lambda.asDiagonal()) * V_pi;
        // Eigendecomposition noise can yield small negative entries for
        // near-zero-probability transitions; probabilities cannot be negative.
        return P.cwiseMax(0.0);
    }

    void transition_matrix_into(Scalar branch_length, Matrix& P_out) const {
        thread_local Vector exp_lambda;
        thread_local Matrix U_scaled;
        exp_lambda = (eigenvalues * branch_length).array().exp().matrix();
        U_scaled.noalias() = U_pi * exp_lambda.asDiagonal();
        P_out.resize(U_pi.rows(), V_pi.cols());
        P_out.noalias() = U_scaled * V_pi;
        P_out = P_out.cwiseMax(0.0);
    }

    void transition_and_derivative(Scalar branch_length, Scalar dtau_dt, Matrix& P_out, Matrix& dP_out) const {
        thread_local Vector exp_lambda;
        thread_local Vector d_lambda;
        thread_local Matrix U_scaled;
        exp_lambda = (eigenvalues * branch_length).array().exp().matrix();
        U_scaled.noalias() = U_pi * exp_lambda.asDiagonal();
        P_out.resize(U_pi.rows(), V_pi.cols());
        P_out.noalias() = U_scaled * V_pi;
        P_out = P_out.cwiseMax(0.0);

        d_lambda = ((dtau_dt * eigenvalues.array()) * exp_lambda.array()).matrix();
        U_scaled.noalias() = U_pi * d_lambda.asDiagonal();
        dP_out.resize(U_pi.rows(), V_pi.cols());
        dP_out.noalias() = U_scaled * V_pi;
    }

    void add_weighted_transition(Scalar weight, Scalar branch_length, Matrix& P_accum, Matrix& scratch_P) const {
        transition_matrix_into(branch_length, scratch_P);
        P_accum.noalias() += weight * scratch_P;
    }

    void add_weighted_transition_and_derivative(
        Scalar weight, Scalar branch_length, Scalar dtau_dt,
        Matrix& P_accum, Matrix& dP_accum, Matrix& scratch_P, Matrix& scratch_dP
    ) const {
        transition_and_derivative(branch_length, dtau_dt, scratch_P, scratch_dP);
        P_accum.noalias() += weight * scratch_P;
        dP_accum.noalias() += weight * scratch_dP;
    }

    // Apply transition_matrix(t) * v with zero heap allocations:
    //   - On unambiguous leaves (leaf_state >= 0), extracts column leaf_state in O(S^2) (61x fewer FLOPs than SxS GEMM),
    //     which is bit-identical to transition_matrix(t).cwiseMax(min_floor).col(leaf_state).
    //   - On internal/ambiguous branches, uses a thread_local SxS buffer to preserve exact entrywise non-negativity
    //     flooring before multiplying v (avoiding cancellation at t = 0 or large rate norms).
    template <typename VecInT, typename VecTmpT, typename VecOutT>
    void apply_transition_to_vec(Scalar branch_length, const VecInT& v, int8_t leaf_state,
                                 VecTmpT& tmp, VecOutT& out, Scalar min_floor = 0.0) const {
        const Scalar eff_floor = std::max<Scalar>(0.0, min_floor);
        if (branch_length <= Scalar(0.0)) {
            if (leaf_state >= 0 && leaf_state < V_pi.cols()) {
                out.setZero(V_pi.rows());
                out(leaf_state) = std::max<Scalar>(Scalar(1.0), eff_floor);
            } else {
                out = v.cwiseMax(eff_floor);
            }
            return;
        }
        if (leaf_state >= 0 && leaf_state < V_pi.cols()) {
            tmp = V_pi.col(leaf_state);
            tmp.array() *= (eigenvalues * branch_length).array().exp();
            out.noalias() = U_pi * tmp;
            out = out.cwiseMax(eff_floor);
            return;
        }
        if (eff_floor == Scalar(0.0) && max_sym_scale <= Scalar(1e4)) {
            const Scalar v_max = v.maxCoeff();
            if (v_max <= Scalar(0.0)) {
                out.setZero(U_pi.rows());
                return;
            }
            tmp.noalias() = V_pi * v;
            tmp.array() *= (eigenvalues * branch_length).array().exp();
            out.noalias() = U_pi * tmp;
            if (out.minCoeff() > Scalar(1e-11) * v_max) {
                return;
            }
        }
        thread_local Matrix U_scaled;
        thread_local Matrix P_scratch;
        tmp = (eigenvalues * branch_length).array().exp();
        U_scaled.noalias() = U_pi * tmp.asDiagonal();
        P_scratch.noalias() = U_scaled * V_pi;
        P_scratch = P_scratch.cwiseMax(eff_floor);
        out.noalias() = P_scratch * v;
    }
};

/**
 * ExpCM (Experimentally informed Codon Model) / ESM MutSel Parameters
 *
 * Supports both legacy HKY1x4 mutation rates (DMS ExpCM parity) and
 * full 5-rate GTR + F3x4 positional nucleotide backbone (MG94xREV_F3x4 parity),
 * with optional 2-nucleotide instantaneous hit multiplier (delta_2h).
 */
struct ExpCMParameters {
    Scalar beta = 1.0;        // Stringency (preference/potential exponent, >= 0)
    Scalar omega = 0.5;       // Non-synonymous / synonymous rate ratio
    Scalar kappa = 2.0;       // Transition / transversion ratio (HKY1x4 mode)
    Vector4 phi = Vector4::Ones() / 4.0;  // Nucleotide frequencies (HKY1x4 mode)

    // Optional MG94xREV_F3x4 backbone
    bool use_gtr_f3x4 = false;
    GTRParameters gtr{};
    Eigen::Matrix<Scalar, 3, 4> pos_nuc_freqs = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    Scalar delta_2h = 0.0;
    Scalar neutral_scale = 1.0;

    ExpCMParameters() = default;

    ExpCMParameters(Scalar b, Scalar w, Scalar k, const Vector4& p)
        : beta(b), omega(w), kappa(k), phi(p) {}

    static ExpCMParameters from_mg94(
        const GTRParameters& gtr_in,
        const Eigen::Matrix<Scalar, 3, 4>& pos_freqs,
        Scalar beta_val,
        Scalar omega_val,
        Scalar delta_2h_val = 0.0,
        Scalar neutral_scale_val = 1.0
    ) {
        ExpCMParameters p;
        p.beta = beta_val;
        p.omega = omega_val;
        p.use_gtr_f3x4 = true;
        p.gtr = gtr_in;
        p.pos_nuc_freqs = pos_freqs;
        p.delta_2h = delta_2h_val;
        p.neutral_scale = neutral_scale_val;
        return p;
    }

    void validate() const {
        if (!std::isfinite(beta) || beta < 0.0 || beta > 25.0) {
            throw std::invalid_argument("beta must be in [0, 25]");
        }
        if (!std::isfinite(omega) || omega < 0.0 || omega > 1000.0) {
            throw std::invalid_argument("omega must be in [0, 1000]");
        }
        if (!std::isfinite(neutral_scale) || neutral_scale <= 0.0) {
            throw std::invalid_argument("neutral_scale must be positive");
        }
        if (use_gtr_f3x4) {
            if (gtr.theta_AC <= 0.0 || gtr.theta_AT <= 0.0 || gtr.theta_CG <= 0.0 ||
                gtr.theta_CT <= 0.0 || gtr.theta_GT <= 0.0) {
                throw std::invalid_argument("GTR exchangeability parameters must be positive");
            }
            for (int pos = 0; pos < 3; ++pos) {
                Scalar row_s = pos_nuc_freqs.row(pos).sum();
                if (std::fabs(row_s - 1.0) > 1e-4 || (pos_nuc_freqs.row(pos).array() <= 0.0).any()) {
                    throw std::invalid_argument("pos_nuc_freqs rows must be positive and sum to 1.0");
                }
            }
        } else {
            if (!std::isfinite(kappa) || kappa <= 0.0 || kappa > 100.0) {
                throw std::invalid_argument("kappa must be in (0, 100]");
            }
            Scalar phi_sum = phi.sum();
            if (std::fabs(phi_sum - 1.0) > 1e-6) {
                throw std::invalid_argument("phi must sum to 1.0");
            }
            if ((phi.array() <= 0.0).any()) {
                throw std::invalid_argument("phi values must be positive");
            }
        }
    }
};

// Overflow-proof log Kimura fixation factor: log(x / (1 - exp(-x))).
inline Scalar kimura_log_phi(Scalar x) noexcept {
    if (std::abs(x) < Scalar(1e-4)) {
        const Scalar x2 = x * x;
        const Scalar x4 = x2 * x2;
        return Scalar(0.5) * x - x2 / Scalar(24.0) + x4 / Scalar(2880.0) - (x4 * x2) / Scalar(181440.0);
    }
    if (x > Scalar(45.0)) {
        return std::log(x);
    }
    if (x < Scalar(-45.0)) {
        return x + std::log(-x);
    }
    if (x > Scalar(0.0)) {
        return std::log(x) - std::log(-std::expm1(-x));
    }
    return x + std::log(-x) - std::log(-std::expm1(x));
}

// Even, overflow-proof symmetric Kimura factor: log( (x/2) / sinh(x/2) ) <= 0.
inline Scalar kimura_log_psi(Scalar x) noexcept {
    const Scalar ax = std::abs(x);
    if (ax < Scalar(1e-4)) {
        const Scalar x2 = ax * ax;
        const Scalar x4 = x2 * x2;
        return -x2 / Scalar(24.0) + x4 / Scalar(2880.0) - (x4 * x2) / Scalar(181440.0);
    }
    if (ax > Scalar(45.0)) {
        return std::log(ax) - Scalar(0.5) * ax;
    }
    return std::log(ax) - std::log(-std::expm1(-ax)) - Scalar(0.5) * ax;
}

// Derivative d/dx [ x / (1 - exp(-x)) ] = (1 - (1 + x) * exp(-x)) / (1 - exp(-x))^2.
inline Scalar kimura_dphi_dx(Scalar x) noexcept {
    if (std::abs(x) < Scalar(1e-3)) {
        const Scalar x2 = x * x;
        return Scalar(0.5) + x / Scalar(6.0) - (x * x2) / Scalar(180.0) + (x * x2 * x2) / Scalar(5040.0);
    }
    if (x > Scalar(45.0)) {
        return Scalar(1.0);
    }
    if (x < Scalar(-45.0)) {
        return (x > Scalar(-700.0)) ? (std::exp(x) * (Scalar(1.0) - x)) : Scalar(0.0);
    }
    if (x > Scalar(0.0)) {
        const Scalar em = std::exp(-x);
        const Scalar d = -std::expm1(-x);
        return (Scalar(1.0) - (Scalar(1.0) + x) * em) / (d * d);
    }
    const Scalar ep = std::exp(x);
    const Scalar d = std::expm1(x);
    return ep * (d - x) / (d * d);
}

// Stack-allocated (up to 64 sense codons) dynamic codon matrix and vector
struct Matrix61Codon : public Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic, 0, 64, 64> {
    using Base = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic, 0, 64, 64>;
    Matrix61Codon() : Base(61, 61) { this->setZero(); }
    Matrix61Codon(Eigen::Index r, Eigen::Index c) : Base(r, c) {}
    template <typename OtherDerived>
    Matrix61Codon(const Eigen::MatrixBase<OtherDerived>& other) : Base(other) {}
    template <typename OtherDerived>
    Matrix61Codon(const Eigen::ArrayBase<OtherDerived>& other) : Base(other.matrix()) {}
    template <typename OtherDerived>
    Matrix61Codon(const Eigen::EigenBase<OtherDerived>& other) : Base(other) {}
    template <typename OtherDerived>
    Matrix61Codon(const Eigen::ReturnByValue<OtherDerived>& other) : Base(other) {}
    using Base::operator=;
    static Matrix61Codon Zero(Eigen::Index r = 61, Eigen::Index c = 61) { return Base::Zero(r, c); }
    static Matrix61Codon Ones(Eigen::Index r = 61, Eigen::Index c = 61) { return Base::Ones(r, c); }
    static Matrix61Codon Identity(Eigen::Index r = 61, Eigen::Index c = 61) { return Base::Identity(r, c); }
};

struct Vector61Codon : public Eigen::Matrix<Scalar, Eigen::Dynamic, 1, 0, 64, 1> {
    using Base = Eigen::Matrix<Scalar, Eigen::Dynamic, 1, 0, 64, 1>;
    Vector61Codon() : Base(61) { this->setZero(); }
    explicit Vector61Codon(Eigen::Index n) : Base(n) {}
    Vector61Codon(Eigen::Index r, Eigen::Index c) : Base(r, c) {}
    template <typename OtherDerived>
    Vector61Codon(const Eigen::MatrixBase<OtherDerived>& other) : Base(other) {}
    template <typename OtherDerived>
    Vector61Codon(const Eigen::ArrayBase<OtherDerived>& other) : Base(other.matrix()) {}
    template <typename OtherDerived>
    Vector61Codon(const Eigen::EigenBase<OtherDerived>& other) : Base(other) {}
    template <typename OtherDerived>
    Vector61Codon(const Eigen::ReturnByValue<OtherDerived>& other) : Base(other) {}
    using Base::operator=;
    static Vector61Codon Zero(Eigen::Index n = 61) { return Base::Zero(n); }
    static Vector61Codon Ones(Eigen::Index n = 61) { return Base::Ones(n); }
};

static constexpr Scalar EXPCM_ALMOST_ZERO = 1e-8;

inline constexpr int8_t expcm_aa_char_to_index(char aa) {
    switch (aa) {
        case 'A': return 0;  case 'C': return 1;  case 'D': return 2;  case 'E': return 3;
        case 'F': return 4;  case 'G': return 5;  case 'H': return 6;  case 'I': return 7;
        case 'K': return 8;  case 'L': return 9;  case 'M': return 10; case 'N': return 11;
        case 'P': return 12; case 'Q': return 13; case 'R': return 14; case 'S': return 15;
        case 'T': return 16; case 'V': return 17; case 'W': return 18; case 'Y': return 19;
        default:  return -1;
    }
}

/**
 * Precomputed sparse 1-step codon & amino-acid topology for a GeneticCode.
 * Eliminates dense S^2 scans, string nucleotide parsing, and redundant per-codon pow/log calls.
 */
struct ExpCMCodeStructure {
    struct Edge {
        int16_t x = 0;
        int16_t y = 0;
        int8_t nuc_from = 0;
        int8_t nuc_to = 0;
        int8_t nuc_pos = 0;
        bool is_syn = false;
        bool is_ts = false;
        int8_t aa_x = -1;
        int8_t aa_y = -1;
    };

    struct Edge2NT {
        int16_t x = 0;
        int16_t y = 0;
        std::array<int8_t, 2> from{};
        std::array<int8_t, 2> to{};
        std::array<int8_t, 2> pos{};
        bool is_syn = false;
        int8_t aa_x = -1;
        int8_t aa_y = -1;
    };

    struct Edge3NT {
        int16_t x = 0;
        int16_t y = 0;
        std::array<int8_t, 3> from{};
        std::array<int8_t, 3> to{};
        std::array<int8_t, 3> pos{};
        bool is_syn = false;
        int8_t aa_x = -1;
        int8_t aa_y = -1;
    };

    int code_id = -1;
    int N = 0;
    std::vector<std::string> sense_codons;
    std::vector<char> sense_codon_aa;
    std::vector<int8_t> codon_aa_idx;
    std::vector<std::array<int8_t, 3>> codon_nucs;
    std::vector<Edge> edges;
    std::vector<Edge2NT> edges_2nt;
    std::vector<Edge3NT> edges_3nt;

    static bool is_transition(int8_t nuc_from, int8_t nuc_to) {
        return (nuc_from == 0 && nuc_to == 2) ||
               (nuc_from == 2 && nuc_to == 0) ||
               (nuc_from == 1 && nuc_to == 3) ||
               (nuc_from == 3 && nuc_to == 1);
    }

    void build(const GeneticCode& gcode) {
        code_id = gcode.id;
        N = gcode.num_sense_codons;
        sense_codons = gcode.sense_codons;
        sense_codon_aa = gcode.sense_codon_aa;
        codon_aa_idx.resize(static_cast<size_t>(N));
        codon_nucs.resize(static_cast<size_t>(N));
        for (int x = 0; x < N; ++x) {
            codon_aa_idx[static_cast<size_t>(x)] = expcm_aa_char_to_index(gcode.sense_codon_aa[static_cast<size_t>(x)]);
            const std::string& cod = gcode.sense_codons[static_cast<size_t>(x)];
            codon_nucs[static_cast<size_t>(x)] = {
                char_to_nuc(cod[0]), char_to_nuc(cod[1]), char_to_nuc(cod[2])
            };
        }
        edges.clear();
        edges.reserve(static_cast<size_t>(N) * 9);
        edges_2nt.clear();
        edges_2nt.reserve(static_cast<size_t>(N) * 27);
        edges_3nt.clear();
        edges_3nt.reserve(static_cast<size_t>(N) * 27);
        for (int x = 0; x < N; ++x) {
            int8_t ax = codon_aa_idx[static_cast<size_t>(x)];
            for (int y = 0; y < N; ++y) {
                if (x == y) continue;
                const auto& diff = gcode.diff_matrix[static_cast<size_t>(x)][static_cast<size_t>(y)];
                int8_t ay = codon_aa_idx[static_cast<size_t>(y)];
                if (diff.num_diffs == 1) {
                    Edge e;
                    e.x = static_cast<int16_t>(x);
                    e.y = static_cast<int16_t>(y);
                    e.nuc_from = diff.nuc_from;
                    e.nuc_to = diff.nuc_to;
                    e.nuc_pos = diff.diff_pos[0];
                    e.is_syn = diff.synonymous;
                    e.is_ts = is_transition(diff.nuc_from, diff.nuc_to);
                    e.aa_x = ax;
                    e.aa_y = ay;
                    edges.push_back(e);
                } else if (diff.num_diffs == 2) {
                    Edge2NT e2;
                    e2.x = static_cast<int16_t>(x);
                    e2.y = static_cast<int16_t>(y);
                    e2.from = {diff.diff_from[0], diff.diff_from[1]};
                    e2.to = {diff.diff_to[0], diff.diff_to[1]};
                    e2.pos = {diff.diff_pos[0], diff.diff_pos[1]};
                    e2.is_syn = diff.synonymous;
                    e2.aa_x = ax;
                    e2.aa_y = ay;
                    edges_2nt.push_back(e2);
                } else if (diff.num_diffs == 3) {
                    Edge3NT e3;
                    e3.x = static_cast<int16_t>(x);
                    e3.y = static_cast<int16_t>(y);
                    e3.from = {diff.diff_from[0], diff.diff_from[1], diff.diff_from[2]};
                    e3.to = {diff.diff_to[0], diff.diff_to[1], diff.diff_to[2]};
                    e3.pos = {diff.diff_pos[0], diff.diff_pos[1], diff.diff_pos[2]};
                    e3.is_syn = diff.synonymous;
                    e3.aa_x = ax;
                    e3.aa_y = ay;
                    edges_3nt.push_back(e3);
                }
            }
        }
    }

    static const ExpCMCodeStructure& get(const GeneticCode& gcode) {
        thread_local std::list<ExpCMCodeStructure> cache;
        for (const auto& entry : cache) {
            if (entry.code_id == gcode.id && entry.N == gcode.num_sense_codons &&
                entry.sense_codons == gcode.sense_codons &&
                entry.sense_codon_aa == gcode.sense_codon_aa) {
                return entry;
            }
        }
        cache.emplace_back();
        cache.back().build(gcode);
        return cache.back();
    }
};

/**
 * Shared shift-invariant, overflow-safe site potential clamp:
 *   b_rel[a] = max(beta * (h[a] - max(h)), -36.0)
 * Inactive for all standard ESM/DMS ranges (span <= 36 nats) while preserving
 * >= 1e-16 equilibrium dynamic range and < 1e-9 spectral accuracy even at extreme beta = 25.
 */
inline void compute_clamped_site_potentials(
    const Preferences& prefs,
    size_t site,
    Scalar beta,
    Scalar b_rel[20],
    Scalar dh_eff[20]
) {
    const auto h_row = prefs.log_row(site);
    const Scalar h_max = h_row.maxCoeff();
    for (int a = 0; a < 20; ++a) {
        const Scalar dh = h_row(0, a) - h_max;
        const Scalar scaled = beta * dh;
        if (scaled < Scalar(-36.0)) {
            b_rel[a] = Scalar(-36.0);
            dh_eff[a] = Scalar(0.0);
        } else {
            b_rel[a] = scaled;
            dh_eff[a] = dh;
        }
    }
}

/**
 * ExpCM / ESM Neutral Q Matrix (Mutation Term)
 *
 * Supports both HKY1x4 and full 5-rate GTR + F3x4 mutation backbones
 * with optional global neutral flux scaling. Independent of site priors.
 */
class ExpCMQMatrix {
public:
    Matrix61Codon Q = Matrix61Codon::Zero();
    Vector61Codon pi_0 = Vector61Codon::Zero();
    Scalar neutral_scale_factor = 1.0;

    void build(const GeneticCode& gcode, const ExpCMParameters& params) {
        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        Q = Matrix61Codon::Zero(N, N);
        pi_0 = Vector61Codon::Zero(N);

        const Scalar inv_scale = 1.0 / std::max<Scalar>(params.neutral_scale, 1e-12);

        if (!params.use_gtr_f3x4) {
            Scalar z_pi = 0.0;
            for (int x = 0; x < N; ++x) {
                const auto& nucs = topo.codon_nucs[static_cast<size_t>(x)];
                Scalar p = params.phi(nucs[0]) * params.phi(nucs[1]) * params.phi(nucs[2]);
                pi_0(x) = p;
                z_pi += p;
            }
            if (z_pi > 0.0) pi_0 /= z_pi;

            for (const auto& e : topo.edges) {
                Scalar val = params.phi(e.nuc_to);
                if (e.is_ts) {
                    val *= params.kappa;
                }
                Q(e.x, e.y) = val * inv_scale;
            }
        } else {
            const Scalar r_nuc[4][4] = {
                {0.0, params.gtr.theta_AC, 1.0, params.gtr.theta_AT},
                {params.gtr.theta_AC, 0.0, params.gtr.theta_CG, params.gtr.theta_CT},
                {1.0, params.gtr.theta_CG, 0.0, params.gtr.theta_GT},
                {params.gtr.theta_AT, params.gtr.theta_CT, params.gtr.theta_GT, 0.0}
            };
            Scalar z_pi = 0.0;
            for (int x = 0; x < N; ++x) {
                const auto& nucs = topo.codon_nucs[static_cast<size_t>(x)];
                Scalar p = params.pos_nuc_freqs(0, nucs[0]) *
                           params.pos_nuc_freqs(1, nucs[1]) *
                           params.pos_nuc_freqs(2, nucs[2]);
                pi_0(x) = p;
                z_pi += p;
            }
            if (z_pi > 0.0) pi_0 /= z_pi;

            for (const auto& e : topo.edges) {
                Scalar nuc_rate = r_nuc[e.nuc_from][e.nuc_to];
                Scalar target_freq = params.pos_nuc_freqs(e.nuc_pos, e.nuc_to);
                Q(e.x, e.y) = (nuc_rate * target_freq) * inv_scale;
            }
            if (params.delta_2h > 0.0) {
                for (const auto& e2 : topo.edges_2nt) {
                    Scalar nuc_rate = r_nuc[e2.from[0]][e2.to[0]] * r_nuc[e2.from[1]][e2.to[1]];
                    Scalar target_freq = params.pos_nuc_freqs(e2.pos[0], e2.to[0]) *
                                         params.pos_nuc_freqs(e2.pos[1], e2.to[1]);
                    Q(e2.x, e2.y) = (params.delta_2h * nuc_rate * target_freq) * inv_scale;
                }
            }
        }

        Scalar flux = 0.0;
        for (int x = 0; x < N; ++x) {
            Scalar rsum = Q.row(x).sum();
            Q(x, x) = -rsum;
            flux += pi_0(x) * rsum;
        }
        neutral_scale_factor = flux * params.neutral_scale;
    }

private:
    static bool is_transition(int8_t nuc_from, int8_t nuc_to) {
        return ExpCMCodeStructure::is_transition(nuc_from, nuc_to);
    }
};

/**
 * ExpCM F Matrix (Fixation Term)
 *
 * Log-space Kimura fixation selection matrix F_{r}(beta, omega).
 */
class ExpCMFMatrix {
public:
    Matrix61Codon F = Matrix61Codon::Zero();

    static inline void compute_aa_table(
        const Preferences& prefs,
        size_t site,
        Scalar beta,
        Scalar omega,
        Scalar F_aa[20][20]
    ) {
        Scalar b_rel[20], dh_eff[20];
        compute_clamped_site_potentials(prefs, site, beta, b_rel, dh_eff);
        const bool beta_zero = (std::abs(beta) < Scalar(1e-15));
        for (int ax = 0; ax < 20; ++ax) {
            F_aa[ax][ax] = 1.0;
            for (int ay = 0; ay < 20; ++ay) {
                if (ax == ay) continue;
                if (beta_zero) {
                    F_aa[ax][ay] = omega;
                } else {
                    const Scalar x = b_rel[ay] - b_rel[ax];
                    F_aa[ax][ay] = omega * std::exp(kimura_log_phi(x));
                }
            }
        }
    }

    void build(const GeneticCode& gcode, const Preferences& prefs,
               size_t site, const ExpCMParameters& params) {
        if (site >= prefs.num_sites()) {
            throw std::out_of_range("Site index out of range");
        }

        const auto& topo = ExpCMCodeStructure::get(gcode);
        const int N = topo.N;
        F = Matrix61Codon::Ones(N, N);

        Scalar F_aa[20][20];
        compute_aa_table(prefs, site, params.beta, params.omega, F_aa);

        for (int x = 0; x < N; ++x) {
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            char aa_x = topo.sense_codon_aa[static_cast<size_t>(x)];
            for (int y = 0; y < N; ++y) {
                if (x == y) {
                    F(x, y) = 0.0;
                    continue;
                }
                int8_t ay = topo.codon_aa_idx[static_cast<size_t>(y)];
                if (ax >= 0 && ay >= 0) {
                    F(x, y) = (ax == ay) ? Scalar(1.0) : F_aa[ax][ay];
                } else {
                    char aa_y = topo.sense_codon_aa[static_cast<size_t>(y)];
                    if (aa_x == aa_y) {
                        F(x, y) = 1.0;
                    } else {
                        const Scalar x_diff = params.beta *
                            (prefs.log_potential(site, aa_y) - prefs.log_potential(site, aa_x));
                        F(x, y) = params.omega * std::exp(kimura_log_phi(x_diff));
                    }
                }
            }
        }
    }
};

/**
 * ExpCM P Matrix (Combined Rate Matrix)
 *
 * Final substitution rate matrix: P = F ⊙ Q (element-wise multiplication).
 * Diagonals set so that row sums = 0.
 */
class ExpCMPMatrix {
public:
    Matrix61Codon P = Matrix61Codon::Zero();

    void build(const Matrix61Codon& F, const Matrix61Codon& Q) {
        P = F.cwiseProduct(Q);
        const int N = static_cast<int>(P.rows());
        for (int x = 0; x < N; ++x) {
            P(x, x) = -P.row(x).sum();
        }
    }
};

/**
 * Reversible spectral decomposition of the site-specific ExpCM rate matrix P_r.
 *
 * Because P_r = F_r ⊙ Q satisfies detailed balance with respect to
 * p_{r,x} ∝ (π_{r,A(x)})^β φ_{x1} φ_{x2} φ_{x3}:
 *   S_r = diag(p_r^{1/2}) P_r diag(p_r^{-1/2})
 * is real symmetric, enabling a single O(N^3) SelfAdjointEigenSolver per site
 * and fast O(N^2) evaluation of P_{r,b}(t_b) = U_pi exp(t_b Λ_r) V_pi across all branches.
 * Includes an automatic symmetry guard that falls back to matrix exponential when non-reversible.
 */
struct ExpCMSiteEigen {
    Vector61Codon pi = Vector61Codon::Zero();
    Vector61Codon sqrt_pi = Vector61Codon::Zero();
    Vector61Codon inv_sqrt_pi = Vector61Codon::Zero();
    Vector61Codon eigenvalues = Vector61Codon::Zero();
    Matrix61Codon U_pi = Matrix61Codon::Zero(); // diag(p_r^{-1/2}) V
    Matrix61Codon V_pi = Matrix61Codon::Zero(); // V^T diag(p_r^{1/2})
    bool is_reversible = true;
    Scalar max_sym_scale = 1.0;
    Matrix61Codon P_fallback = Matrix61Codon::Zero();

    void decompose_symmetric(
        const Eigen::Ref<const Eigen::MatrixXd>& S_sym,
        const Vector61Codon& pi_site,
        const Vector61Codon& sqrt_p,
        const Vector61Codon& inv_sqrt_p
    ) {
        is_reversible = true;
        pi = pi_site;
        sqrt_pi = sqrt_p;
        inv_sqrt_pi = inv_sqrt_p;

        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(S_sym);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("ExpCM site eigendecomposition failed");
        }

        eigenvalues = solver.eigenvalues().cwiseMin(0.0);
        const auto& V = solver.eigenvectors();
        U_pi = inv_sqrt_pi.asDiagonal() * V;
        V_pi = V.transpose() * sqrt_pi.asDiagonal();
        max_sym_scale = (sqrt_pi.size() > 0) ? (sqrt_pi.maxCoeff() * inv_sqrt_pi.maxCoeff()) : Scalar(1.0);
    }

    void decompose(const Matrix61Codon& P, const Vector61Codon& pi_site) {
        const int N = static_cast<int>(pi_site.size());
        pi = pi_site;
        sqrt_pi.resize(N);
        inv_sqrt_pi.resize(N);
        for (int i = 0; i < N; ++i) {
            Scalar p = std::max(pi(i), Scalar(1e-160));
            sqrt_pi(i) = std::sqrt(p);
            inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
        }

        Eigen::MatrixXd S = (sqrt_pi.asDiagonal() * P * inv_sqrt_pi.asDiagonal()).eval();
        const Scalar asym = (S - S.transpose()).cwiseAbs().maxCoeff();
        const Scalar scale = std::max<Scalar>(1.0, S.cwiseAbs().maxCoeff());
        if (asym > Scalar(1e-7) * scale) {
            is_reversible = false;
            P_fallback = P;
            return;
        }
        is_reversible = true;
        S = 0.5 * (S + S.transpose());
        decompose_symmetric(S, pi_site, sqrt_pi, inv_sqrt_pi);
    }

    static Matrix61Codon matrix_exp_ss(const Matrix61Codon& M) {
        const Scalar norm_inf = M.rowwise().lpNorm<1>().maxCoeff();
        if (norm_inf < 1e-10) {
            return Matrix61Codon::Identity(M.rows(), M.cols()) + M;
        }
        int s = 0;
        Scalar scale = 1.0;
        Scalar cur = norm_inf;
        while (cur > 1.0 && s < 30) {
            cur *= 0.5;
            scale *= 0.5;
            ++s;
        }
        Matrix61Codon X = M * scale;
        Matrix61Codon I = Matrix61Codon::Identity(X.rows(), X.cols());
        Matrix61Codon X2 = X * X;
        Matrix61Codon X3 = X2 * X;
        Matrix61Codon X4 = X3 * X;
        Matrix61Codon X5 = X4 * X;
        Matrix61Codon num = 30240.0 * I + 15120.0 * X + 3360.0 * X2 + 420.0 * X3 + 30.0 * X4 + X5;
        Matrix61Codon den = 30240.0 * I - 15120.0 * X + 3360.0 * X2 - 420.0 * X3 + 30.0 * X4 - X5;
        Matrix61Codon res = den.inverse() * num;
        for (int i = 0; i < s; ++i) {
            res = res * res;
        }
        return res;
    }

    template <typename MatType>
    static inline void normalize_stochastic_rows(MatType& P) {
        for (Eigen::Index r = 0; r < P.rows(); ++r) {
            Scalar rs = P.row(r).sum();
            if (rs > Scalar(0.0) && std::abs(rs - Scalar(1.0)) > Scalar(1e-13)) {
                P.row(r) /= rs;
            }
        }
    }

    Matrix61Codon transition_matrix(Scalar branch_length) const {
        if (!is_reversible) {
            Matrix61Codon P_t = matrix_exp_ss(P_fallback * branch_length).cwiseMax(0.0);
            normalize_stochastic_rows(P_t);
            return P_t;
        }
        Vector61Codon exp_lambda = (eigenvalues * branch_length).array().exp().matrix();
        Matrix61Codon P_t = ((U_pi * exp_lambda.asDiagonal()) * V_pi).cwiseMax(0.0);
        normalize_stochastic_rows(P_t);
        return P_t;
    }

    void transition_matrix_into(Scalar branch_length, Matrix& P_out) const {
        if (!is_reversible) {
            P_out = matrix_exp_ss(P_fallback * branch_length).cwiseMax(0.0);
            normalize_stochastic_rows(P_out);
            return;
        }
        thread_local Vector61Codon exp_lambda;
        thread_local Matrix61Codon U_scaled;
        exp_lambda = (eigenvalues * branch_length).array().exp().matrix();
        U_scaled.noalias() = U_pi * exp_lambda.asDiagonal();
        P_out.resize(U_pi.rows(), V_pi.cols());
        P_out.noalias() = U_scaled * V_pi;
        P_out = P_out.cwiseMax(0.0);
        normalize_stochastic_rows(P_out);
    }

    template <typename VecInT, typename VecTmpT, typename VecOutT>
    void apply_transition_to_vec(Scalar branch_length, const VecInT& v, int8_t leaf_state,
                                 VecTmpT& tmp, VecOutT& out, Scalar min_floor = 0.0) const {
        const Scalar eff_floor = std::max<Scalar>(0.0, min_floor);
        if (branch_length <= Scalar(0.0)) {
            if (leaf_state >= 0 && leaf_state < (is_reversible ? V_pi.cols() : P_fallback.cols())) {
                out.setZero(is_reversible ? V_pi.rows() : P_fallback.rows());
                out(leaf_state) = std::max<Scalar>(Scalar(1.0), eff_floor);
            } else {
                out = v.cwiseMax(eff_floor);
            }
            return;
        }
        if (!is_reversible) {
            Matrix61Codon P_t = matrix_exp_ss(P_fallback * branch_length).cwiseMax(eff_floor);
            if (leaf_state >= 0 && leaf_state < P_t.cols()) {
                out = P_t.col(leaf_state);
            } else {
                out.noalias() = P_t * v;
            }
            return;
        }
        if (leaf_state >= 0 && leaf_state < V_pi.cols()) {
            tmp = V_pi.col(leaf_state);
            tmp.array() *= (eigenvalues * branch_length).array().exp();
            out.noalias() = U_pi * tmp;
            out = out.cwiseMax(eff_floor);
            return;
        }
        if (eff_floor == Scalar(0.0) && max_sym_scale <= Scalar(1e4)) {
            const Scalar v_max = v.maxCoeff();
            if (v_max <= Scalar(0.0)) {
                out.setZero(U_pi.rows());
                return;
            }
            tmp.noalias() = V_pi * v;
            tmp.array() *= (eigenvalues * branch_length).array().exp();
            out.noalias() = U_pi * tmp;
            if (out.minCoeff() > Scalar(1e-11) * v_max) {
                return;
            }
        }
        thread_local Matrix61Codon U_scaled;
        thread_local Matrix61Codon P_scratch;
        tmp = (eigenvalues * branch_length).array().exp();
        U_scaled.noalias() = U_pi * tmp.asDiagonal();
        P_scratch.noalias() = U_scaled * V_pi;
        P_scratch = P_scratch.cwiseMax(eff_floor);
        if (eff_floor == Scalar(0.0)) {
            normalize_stochastic_rows(P_scratch);
        }
        out.noalias() = P_scratch * v;
    }
};

// ---------------------------------------------------------------------------
// HyphAeon-Gen Capped Kimura-Halpern-Bruno Link & MultiHit Neutral Matrix
// ---------------------------------------------------------------------------

inline constexpr Scalar HYPHAEON_MIN_REL_LOG_FITNESS = -70.0;

/**
 * Overflow-free 4th-order capped Kimura-Halpern-Bruno fixation factor:
 *   phi_cap(d) / phi_cap(-d) == exp(d) everywhere, bounded for large +d.
 */
inline Scalar log_phi_cap(Scalar d, Scalar m_max = 15.0) {
    const Scalar abs_d = std::abs(d);
    const Scalar u = Scalar(0.5) * abs_d;
    Scalar a;
    if (u < Scalar(1e-4)) {
        const Scalar u2 = u * u;
        a = std::exp(-u) * (Scalar(1.0) + u2 / Scalar(6.0) + (u2 * u2) / Scalar(120.0));
    } else if (Scalar(2.0) * u > Scalar(700.0)) {
        a = Scalar(1.0) / (Scalar(2.0) * u);
    } else {
        a = -std::expm1(Scalar(-2.0) * u) / (Scalar(2.0) * u);
    }
    const Scalar neg_expm1_u = (u > Scalar(700.0)) ? Scalar(1.0) : -std::expm1(-u);
    const Scalar safe_m = std::max<Scalar>(m_max, Scalar(1e-12));
    const Scalar b = (neg_expm1_u * neg_expm1_u) / safe_m;
    const Scalar denom_log = Scalar(0.5) * std::log(std::max<Scalar>(a * a + b * b, Scalar(1e-300)));
    const Scalar num_log = (d >= Scalar(0.0)) ? Scalar(0.0) : d;
    return num_log - denom_log;
}

inline Scalar phi_cap(Scalar d, Scalar m_max = 15.0) {
    const Scalar abs_d = std::abs(d);
    const Scalar u = Scalar(0.5) * abs_d;
    Scalar a;
    if (u < Scalar(1e-4)) {
        const Scalar u2 = u * u;
        a = std::exp(-u) * (Scalar(1.0) + u2 / Scalar(6.0) + (u2 * u2) / Scalar(120.0));
    } else if (Scalar(2.0) * u > Scalar(700.0)) {
        a = Scalar(1.0) / (Scalar(2.0) * u);
    } else {
        a = -std::expm1(Scalar(-2.0) * u) / (Scalar(2.0) * u);
    }
    const Scalar neg_expm1_u = (u > Scalar(700.0)) ? Scalar(1.0) : -std::expm1(-u);
    const Scalar safe_m = std::max<Scalar>(m_max, Scalar(1e-12));
    const Scalar b = (neg_expm1_u * neg_expm1_u) / safe_m;
    const Scalar denom = std::sqrt(a * a + b * b);
    if (d < Scalar(-700.0)) {
        return std::exp(std::max<Scalar>(d - std::log(denom), Scalar(-745.0)));
    }
    const Scalar num = (d >= Scalar(0.0)) ? Scalar(1.0) : std::exp(d);
    return num / denom;
}

struct HyphAeonEmpiricalCF3x4 {
    Eigen::Matrix<Scalar, 3, 4> pi_pos_acgt = Eigen::Matrix<Scalar, 3, 4>::Zero(); // A, C, G, T
    Eigen::Matrix<Scalar, 3, 4> pi_pos_tcag = Eigen::Matrix<Scalar, 3, 4>::Zero(); // T, C, A, G
    std::vector<Scalar> pi_cf;
    std::array<Scalar, 20> pi_aa{};
};

inline HyphAeonEmpiricalCF3x4 compute_hyphaeon_empirical_cf3x4_from_pos(
    const Eigen::Matrix<Scalar, 3, 4>& raw_counts_acgt,
    const GeneticCode& gcode
) {
    HyphAeonEmpiricalCF3x4 res;
    res.pi_pos_acgt = raw_counts_acgt;
    for (int pos = 0; pos < 3; ++pos) {
        Scalar row_sum = res.pi_pos_acgt.row(pos).sum();
        if (row_sum > Scalar(0.0)) {
            res.pi_pos_acgt.row(pos) /= row_sum;
        } else {
            res.pi_pos_acgt.row(pos).setConstant(Scalar(0.25));
        }
        // ACGT: A=0, C=1, G=2, T=3 -> TCAG: T=3, C=1, A=0, G=2
        res.pi_pos_tcag(pos, 0) = res.pi_pos_acgt(pos, 3);
        res.pi_pos_tcag(pos, 1) = res.pi_pos_acgt(pos, 1);
        res.pi_pos_tcag(pos, 2) = res.pi_pos_acgt(pos, 0);
        res.pi_pos_tcag(pos, 3) = res.pi_pos_acgt(pos, 2);
    }
    const int S = gcode.num_sense_codons;
    res.pi_cf.assign(static_cast<size_t>(S), Scalar(0.0));
    Scalar cf_sum = 0.0;
    for (int idx = 0; idx < S; ++idx) {
        const std::string& cod = gcode.sense_codons[static_cast<size_t>(idx)];
        int8_t n0 = char_to_nuc(cod[0]);
        int8_t n1 = char_to_nuc(cod[1]);
        int8_t n2 = char_to_nuc(cod[2]);
        Scalar v = res.pi_pos_acgt(0, n0) * res.pi_pos_acgt(1, n1) * res.pi_pos_acgt(2, n2);
        res.pi_cf[static_cast<size_t>(idx)] = v;
        cf_sum += v;
    }
    if (cf_sum > Scalar(0.0)) {
        for (Scalar& v : res.pi_cf) v /= cf_sum;
    }
    res.pi_aa.fill(Scalar(0.0));
    Scalar aa_sum = 0.0;
    for (int idx = 0; idx < S; ++idx) {
        int8_t aa = expcm_aa_char_to_index(gcode.sense_codon_aa[static_cast<size_t>(idx)]);
        if (aa >= 0 && aa < 20) {
            res.pi_aa[static_cast<size_t>(aa)] += res.pi_cf[static_cast<size_t>(idx)];
            aa_sum += res.pi_cf[static_cast<size_t>(idx)];
        }
    }
    if (aa_sum > Scalar(0.0)) {
        for (Scalar& v : res.pi_aa) v /= aa_sum;
    }
    return res;
}

template <typename AlnT>
inline HyphAeonEmpiricalCF3x4 compute_hyphaeon_empirical_cf3x4_from_alignment(
    const AlnT& aln,
    Scalar pseudocount = Scalar(1e-3)
) {
    std::shared_ptr<const GeneticCode> gcode = aln.code ? aln.code : GeneticCode::universal();
    const int S = gcode->num_sense_codons;
    Eigen::Matrix<Scalar, 3, 4> counts_acgt = Eigen::Matrix<Scalar, 3, 4>::Constant(pseudocount);
    std::vector<std::array<int8_t, 3>> c_nucs(static_cast<size_t>(S));
    for (int idx = 0; idx < S; ++idx) {
        const std::string& cod = gcode->sense_codons[static_cast<size_t>(idx)];
        c_nucs[static_cast<size_t>(idx)] = {char_to_nuc(cod[0]), char_to_nuc(cod[1]), char_to_nuc(cod[2])};
    }
    for (const auto& seq : aln.sequences) {
        for (int8_t c : seq.codons) {
            if (c >= 0 && c < S) {
                const auto& cn = c_nucs[static_cast<size_t>(c)];
                counts_acgt(0, cn[0]) += Scalar(1.0);
                counts_acgt(1, cn[1]) += Scalar(1.0);
                counts_acgt(2, cn[2]) += Scalar(1.0);
            }
        }
    }
    return compute_hyphaeon_empirical_cf3x4_from_pos(counts_acgt, *gcode);
}

struct HyphAeonMultiHitQMut {
    Matrix61Codon Q_mut;
    Matrix61Codon Q_syn;
    Matrix61Codon Q_nsyn;
    Vector61Codon pi_cf;
    Scalar db_err = 0.0;
    bool has_2h = false;
    bool has_3h = false;
};

/**
 * Build exact reversible 1H+2H+3H neutral codon mutation matrix (expected neutral flux = 3.0)
 * in `code_struct` codon ordering, multiplying by target-position nucleotide product.
 */
inline HyphAeonMultiHitQMut build_hyphaeon_multihit_qmut(
    const ExpCMCodeStructure& code_struct,
    const Eigen::Matrix<Scalar, 3, 4>& pi_pos_acgt,
    const std::vector<Scalar>& pi_cf_vec,
    Scalar kappa,
    Scalar delta_2h = Scalar(0.02),
    Scalar delta_3h = Scalar(0.002)
) {
    const int N = code_struct.N;
    if (static_cast<int>(pi_cf_vec.size()) != N) {
        throw std::invalid_argument("build_hyphaeon_multihit_qmut: pi_cf size mismatch");
    }
    HyphAeonMultiHitQMut out;
    out.Q_mut = Matrix61Codon::Zero(N, N);
    out.Q_syn = Matrix61Codon::Zero(N, N);
    out.Q_nsyn = Matrix61Codon::Zero(N, N);
    out.pi_cf = Vector61Codon::Zero(N);
    for (int i = 0; i < N; ++i) {
        out.pi_cf(i) = pi_cf_vec[static_cast<size_t>(i)];
    }

    const Scalar d2 = std::max<Scalar>(Scalar(0.0), delta_2h);
    const Scalar d3 = std::max<Scalar>(Scalar(0.0), delta_3h);
    const Scalar k1 = kappa;
    const Scalar k2 = kappa * kappa;
    const Scalar k3 = k2 * kappa;

    for (const auto& e : code_struct.edges) {
        const Scalar tgt = pi_pos_acgt(e.nuc_pos, e.nuc_to);
        const Scalar kpow = e.is_ts ? k1 : Scalar(1.0);
        out.Q_mut(e.x, e.y) = kpow * tgt;
    }
    if (d2 > Scalar(0.0)) {
        for (const auto& e2 : code_struct.edges_2nt) {
            const int n_ti = (ExpCMCodeStructure::is_transition(e2.from[0], e2.to[0]) ? 1 : 0) +
                             (ExpCMCodeStructure::is_transition(e2.from[1], e2.to[1]) ? 1 : 0);
            const Scalar kpow = (n_ti == 0) ? Scalar(1.0) : (n_ti == 1 ? k1 : k2);
            const Scalar tgt = pi_pos_acgt(e2.pos[0], e2.to[0]) * pi_pos_acgt(e2.pos[1], e2.to[1]);
            out.Q_mut(e2.x, e2.y) = d2 * kpow * tgt;
        }
    }
    if (d3 > Scalar(0.0)) {
        for (const auto& e3 : code_struct.edges_3nt) {
            const int n_ti = (ExpCMCodeStructure::is_transition(e3.from[0], e3.to[0]) ? 1 : 0) +
                             (ExpCMCodeStructure::is_transition(e3.from[1], e3.to[1]) ? 1 : 0) +
                             (ExpCMCodeStructure::is_transition(e3.from[2], e3.to[2]) ? 1 : 0);
            const Scalar kpow = (n_ti == 0) ? Scalar(1.0) : (n_ti == 1 ? k1 : (n_ti == 2 ? k2 : k3));
            const Scalar tgt = pi_pos_acgt(e3.pos[0], e3.to[0]) *
                               pi_pos_acgt(e3.pos[1], e3.to[1]) *
                               pi_pos_acgt(e3.pos[2], e3.to[2]);
            out.Q_mut(e3.x, e3.y) = d3 * kpow * tgt;
        }
    }

    const Vector61Codon row_sums = out.Q_mut.rowwise().sum();
    const Scalar mean_rate = out.pi_cf.dot(row_sums);
    const Scalar scale = Scalar(3.0) / std::max<Scalar>(mean_rate, Scalar(1e-15));
    out.Q_mut *= scale;

    for (const auto& e : code_struct.edges) {
        if (e.is_syn) out.Q_syn(e.x, e.y) = out.Q_mut(e.x, e.y);
        else out.Q_nsyn(e.x, e.y) = out.Q_mut(e.x, e.y);
    }
    if (d2 > Scalar(0.0)) {
        for (const auto& e2 : code_struct.edges_2nt) {
            if (e2.is_syn) out.Q_syn(e2.x, e2.y) = out.Q_mut(e2.x, e2.y);
            else out.Q_nsyn(e2.x, e2.y) = out.Q_mut(e2.x, e2.y);
        }
    }
    if (d3 > Scalar(0.0)) {
        for (const auto& e3 : code_struct.edges_3nt) {
            if (e3.is_syn) out.Q_syn(e3.x, e3.y) = out.Q_mut(e3.x, e3.y);
            else out.Q_nsyn(e3.x, e3.y) = out.Q_mut(e3.x, e3.y);
        }
    }

    Scalar max_db = 0.0;
    for (int x = 0; x < N; ++x) {
        for (int y = x + 1; y < N; ++y) {
            Scalar err = std::abs(out.pi_cf(x) * out.Q_mut(x, y) - out.pi_cf(y) * out.Q_mut(y, x));
            if (err > max_db) max_db = err;
        }
    }
    out.db_err = max_db;
    out.has_2h = (d2 > Scalar(0.0));
    out.has_3h = (d3 > Scalar(0.0));
    return out;
}

using HyphAeonSiteEigen = ExpCMSiteEigen;

/**
 * Build sitewise reversible HyphAeon-Gen generator and eigendecomposition
 * with soft-floor MIN_REL_LOG_FITNESS = -70.0 and NO per-site avg_rate division.
 */
template <typename Derived>
inline void build_hyphaeon_site_eigen(
    const ExpCMCodeStructure& code_struct,
    const HyphAeonMultiHitQMut& qmut,
    const Eigen::MatrixBase<Derived>& w_aa,
    Scalar alpha_i,
    Scalar omega_i,
    Scalar m_max,
    HyphAeonSiteEigen& out_eigen
) {
    const int N = code_struct.N;
    Scalar max_w = -std::numeric_limits<Scalar>::infinity();
    for (int x = 0; x < N; ++x) {
        const int8_t aa = code_struct.codon_aa_idx[static_cast<size_t>(x)];
        if (aa >= 0 && aa < 20) {
            const Scalar wv = static_cast<Scalar>(w_aa(aa));
            if (wv > max_w) max_w = wv;
        }
    }
    if (!std::isfinite(max_w)) max_w = Scalar(0.0);

    Scalar w_aa_shift[20];
    for (int a = 0; a < 20; ++a) {
        w_aa_shift[a] = std::max<Scalar>(static_cast<Scalar>(w_aa(a)) - max_w, HYPHAEON_MIN_REL_LOG_FITNESS);
    }

    Scalar phi_aa[20][20];
    if (omega_i > Scalar(0.0)) {
        for (int a = 0; a < 20; ++a) {
            phi_aa[a][a] = Scalar(1.0);
            for (int b = 0; b < 20; ++b) {
                if (a != b) {
                    phi_aa[a][b] = phi_cap(w_aa_shift[b] - w_aa_shift[a], m_max);
                }
            }
        }
    }

    Vector61Codon w_shift(N);
    Vector61Codon pi_site(N);
    Scalar z_sum = 0.0;
    for (int x = 0; x < N; ++x) {
        const int8_t aa = code_struct.codon_aa_idx[static_cast<size_t>(x)];
        const Scalar ws = (aa >= 0 && aa < 20)
            ? w_aa_shift[aa]
            : std::max<Scalar>(Scalar(0.0) - max_w, HYPHAEON_MIN_REL_LOG_FITNESS);
        w_shift(x) = ws;
        const Scalar p = qmut.pi_cf(x) * std::exp(ws);
        pi_site(x) = p;
        z_sum += p;
    }
    if (z_sum > Scalar(0.0)) {
        pi_site /= z_sum;
    } else {
        pi_site = qmut.pi_cf;
    }

    Vector61Codon sqrt_p(N);
    Vector61Codon inv_sqrt_p(N);
    for (int x = 0; x < N; ++x) {
        const Scalar sp = std::sqrt(std::max<Scalar>(pi_site(x), Scalar(1e-300)));
        sqrt_p(x) = sp;
        inv_sqrt_p(x) = Scalar(1.0) / sp;
    }

    Matrix61Codon Q = Matrix61Codon::Zero(N, N);
    auto add_edges = [&](const auto& edge_list, Scalar omega_scale) {
        for (const auto& e : edge_list) {
            if (e.is_syn) {
                Q(e.x, e.y) = alpha_i * qmut.Q_syn(e.x, e.y);
            } else if (omega_scale > Scalar(0.0)) {
                const Scalar ph = (e.aa_x >= 0 && e.aa_y >= 0)
                    ? phi_aa[e.aa_x][e.aa_y]
                    : phi_cap(w_shift(e.y) - w_shift(e.x), m_max);
                Q(e.x, e.y) = alpha_i * omega_scale * qmut.Q_nsyn(e.x, e.y) * ph;
            }
        }
    };
    add_edges(code_struct.edges, omega_i);
    if (qmut.has_2h) {
        add_edges(code_struct.edges_2nt, omega_i);
    }
    if (qmut.has_3h) {
        add_edges(code_struct.edges_3nt, omega_i);
    }
    for (int x = 0; x < N; ++x) {
        Q(x, x) = -Q.row(x).sum();
    }

    Matrix61Codon::Base S = sqrt_p.asDiagonal() * Q * inv_sqrt_p.asDiagonal();
    S = Scalar(0.5) * (S + S.transpose());
    out_eigen.decompose_symmetric(S, pi_site, sqrt_p, inv_sqrt_p);
}

/**
 * Precomputed linear-in-omega symmetric split S(alpha, omega) = alpha * (S_syn + omega * S_nsyn)
 * for a fixed site landscape w_aa, allowing zero-edge / zero-phi_cap eigendecomposition across
 * omega grids and finite-difference probes.
 */
struct SiteHyphAeonLinearSplit {
    Vector61Codon pi_site;
    Vector61Codon sqrt_p;
    Vector61Codon inv_sqrt_p;
    Matrix61Codon::Base S_syn;
    Matrix61Codon::Base S_nsyn;

    void decompose_for_omega(Scalar omega_i, HyphAeonSiteEigen& out_eigen, Scalar alpha_i = Scalar(1.0)) const {
        if (omega_i <= Scalar(0.0)) {
            if (alpha_i == Scalar(1.0)) {
                out_eigen.decompose_symmetric(S_syn, pi_site, sqrt_p, inv_sqrt_p);
            } else {
                Matrix61Codon::Base S = alpha_i * S_syn;
                out_eigen.decompose_symmetric(S, pi_site, sqrt_p, inv_sqrt_p);
            }
            return;
        }
        Matrix61Codon::Base S = (alpha_i == Scalar(1.0))
            ? (S_syn + omega_i * S_nsyn).eval()
            : (alpha_i * (S_syn + omega_i * S_nsyn)).eval();
        out_eigen.decompose_symmetric(S, pi_site, sqrt_p, inv_sqrt_p);
    }
};

template <typename Derived>
inline void build_site_hyphaeon_linear_split(
    const ExpCMCodeStructure& code_struct,
    const HyphAeonMultiHitQMut& qmut,
    const Eigen::MatrixBase<Derived>& w_aa,
    Scalar m_max,
    SiteHyphAeonLinearSplit& out
) {
    const int N = code_struct.N;
    Scalar max_w = -std::numeric_limits<Scalar>::infinity();
    for (int x = 0; x < N; ++x) {
        const int8_t aa = code_struct.codon_aa_idx[static_cast<size_t>(x)];
        if (aa >= 0 && aa < 20) {
            const Scalar wv = static_cast<Scalar>(w_aa(aa));
            if (wv > max_w) max_w = wv;
        }
    }
    if (!std::isfinite(max_w)) max_w = Scalar(0.0);

    Scalar w_aa_shift[20];
    for (int a = 0; a < 20; ++a) {
        w_aa_shift[a] = std::max<Scalar>(static_cast<Scalar>(w_aa(a)) - max_w, HYPHAEON_MIN_REL_LOG_FITNESS);
    }

    Scalar phi_aa[20][20];
    for (int a = 0; a < 20; ++a) {
        phi_aa[a][a] = Scalar(1.0);
        for (int b = 0; b < 20; ++b) {
            if (a != b) {
                phi_aa[a][b] = phi_cap(w_aa_shift[b] - w_aa_shift[a], m_max);
            }
        }
    }

    Vector61Codon w_shift(N);
    out.pi_site.resize(N);
    Scalar z_sum = 0.0;
    for (int x = 0; x < N; ++x) {
        const int8_t aa = code_struct.codon_aa_idx[static_cast<size_t>(x)];
        const Scalar ws = (aa >= 0 && aa < 20)
            ? w_aa_shift[aa]
            : std::max<Scalar>(Scalar(0.0) - max_w, HYPHAEON_MIN_REL_LOG_FITNESS);
        w_shift(x) = ws;
        const Scalar p = qmut.pi_cf(x) * std::exp(ws);
        out.pi_site(x) = p;
        z_sum += p;
    }
    if (z_sum > Scalar(0.0)) {
        out.pi_site /= z_sum;
    } else {
        out.pi_site = qmut.pi_cf;
    }

    out.sqrt_p.resize(N);
    out.inv_sqrt_p.resize(N);
    for (int x = 0; x < N; ++x) {
        const Scalar sp = std::sqrt(std::max<Scalar>(out.pi_site(x), Scalar(1e-300)));
        out.sqrt_p(x) = sp;
        out.inv_sqrt_p(x) = Scalar(1.0) / sp;
    }

    Matrix61Codon Q_s = Matrix61Codon::Zero(N, N);
    Matrix61Codon Q_n = Matrix61Codon::Zero(N, N);
    auto add_edges = [&](const auto& edge_list) {
        for (const auto& e : edge_list) {
            if (e.is_syn) {
                Q_s(e.x, e.y) = qmut.Q_syn(e.x, e.y);
            } else {
                const Scalar ph = (e.aa_x >= 0 && e.aa_y >= 0)
                    ? phi_aa[e.aa_x][e.aa_y]
                    : phi_cap(w_shift(e.y) - w_shift(e.x), m_max);
                Q_n(e.x, e.y) = qmut.Q_nsyn(e.x, e.y) * ph;
            }
        }
    };
    add_edges(code_struct.edges);
    if (qmut.has_2h) add_edges(code_struct.edges_2nt);
    if (qmut.has_3h) add_edges(code_struct.edges_3nt);
    for (int x = 0; x < N; ++x) {
        Q_s(x, x) = -Q_s.row(x).sum();
        Q_n(x, x) = -Q_n.row(x).sum();
    }

    out.S_syn = out.sqrt_p.asDiagonal() * Q_s * out.inv_sqrt_p.asDiagonal();
    out.S_syn = Scalar(0.5) * (out.S_syn + out.S_syn.transpose());
    out.S_nsyn = out.sqrt_p.asDiagonal() * Q_n * out.inv_sqrt_p.asDiagonal();
    out.S_nsyn = Scalar(0.5) * (out.S_nsyn + out.S_nsyn.transpose());
}

} // namespace hyphy::core
