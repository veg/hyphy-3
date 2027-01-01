#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/esm_bridge.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/opt/nelder_mead.hpp"
#include "LBFGSB.h"
#include "nlohmann/json.hpp"

#include <Eigen/Core>
#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <random>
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

using hyphy::core::Alignment;
using hyphy::core::ExpCMCodeStructure;
using hyphy::core::GeneticCode;
using hyphy::core::HYPHAEON_MIN_REL_LOG_FITNESS;
using hyphy::core::HyphAeonEmpiricalCF3x4;
using hyphy::core::HyphAeonMultiHitQMut;
using hyphy::core::HyphAeonSiteEigen;
using hyphy::core::LandscapeCalib;
using hyphy::core::LandscapeEdge;
using hyphy::core::LandscapePriors;
using hyphy::core::Matrix61Codon;
using hyphy::core::Preferences;
using hyphy::core::Scalar;
using hyphy::core::Tree;
using hyphy::core::Vector;
using hyphy::core::Vector61Codon;
using hyphy::core::build_hyphaeon_multihit_qmut;
using hyphy::core::build_hyphaeon_site_eigen;
using hyphy::core::compute_hyphaeon_empirical_cf3x4_from_pos;
using hyphy::core::log_phi_cap;
using hyphy::core::phi_cap;

struct EpistaticConfig {
    bool run_fel = true;
    bool include_eb_baseline = false;
    int n_bridges = 64;
    int simulate_replicates = 0;
    int sample_denovo = 0;
    int mh_steps_per_site = 40;
    bool allow_imputed_ref = false;
    bool allow_unconverged = false;
    bool use_landscape_cf3x4 = false;
    bool run_asr = false;
    int asr_gibbs_sweeps = 12;
    int asr_order_bridges = 128;
    uint64_t seed = 42ULL;
    std::string field_for_downstream = "w_r3";
    std::vector<std::string> mutation_specs;
};

struct EpistaticBundle {
    std::shared_ptr<const GeneticCode> gcode;
    std::vector<std::string> taxa;
    size_t L = 0;
    size_t N = 0;
    size_t n_obs = 0;
    int num_sense_codons = 61;

    std::vector<size_t> orig_codon_pos_1based;
    std::vector<std::vector<int8_t>> enc_codons;      // [L][N], 0..K-1 or -1 for gap/stop/ambig
    std::vector<std::vector<int8_t>> enc_aas;         // [L][N], 0..19 or -1 for gap/stop/ambig
    std::vector<std::vector<int64_t>> enc_tcag;       // [L][N], TCAG 0..63 or TCAG_GAP_INDEX (64) for gap

    Tree tree;                                        // Rooted tree
    Eigen::MatrixXd dist_mat;                         // [N][N] patristic distance matrix
    std::vector<int> leaf_taxon_for_node;             // [n_nodes], -1 if internal

    static EpistaticBundle prepare(
        const Alignment& aln,
        const Tree& tree_in,
        const LandscapePriors* opt_land = nullptr
    ) {
        EpistaticBundle b;
        b.gcode = aln.code ? aln.code : GeneticCode::universal();
        b.num_sense_codons = b.gcode->num_sense_codons;
        b.N = aln.sequences.size();
        if (b.N == 0 || aln.num_codons == 0) {
            throw std::invalid_argument("EpistaticBundle::prepare: empty alignment");
        }
        b.taxa.resize(b.N);
        for (size_t t = 0; t < b.N; ++t) {
            b.taxa[t] = (t < aln.taxon_names.size()) ? aln.taxon_names[t] : aln.sequences[t].name;
        }

        // Determine retained codon columns (handling optional trailing stop column relative to opt_land)
        std::vector<size_t> kept_cols;
        if (opt_land != nullptr && opt_land->num_sites > 0 && aln.num_codons > opt_land->num_sites &&
            opt_land->orig_codon_pos_1based.size() == opt_land->num_sites) {
            bool all_in_range = true;
            for (size_t p1 : opt_land->orig_codon_pos_1based) {
                if (p1 == 0 || p1 > aln.num_codons) { all_in_range = false; break; }
            }
            if (all_in_range) {
                kept_cols.reserve(opt_land->num_sites);
                for (size_t p1 : opt_land->orig_codon_pos_1based) kept_cols.push_back(p1 - 1);
            }
        }
        if (kept_cols.empty()) {
            kept_cols.resize(aln.num_codons);
            for (size_t i = 0; i < aln.num_codons; ++i) kept_cols[i] = i;
        }

        b.L = kept_cols.size();
        b.orig_codon_pos_1based.resize(b.L);
        if (opt_land != nullptr && opt_land->orig_codon_pos_1based.size() == b.L) {
            b.orig_codon_pos_1based = opt_land->orig_codon_pos_1based;
        } else {
            for (size_t i = 0; i < b.L; ++i) b.orig_codon_pos_1based[i] = kept_cols[i] + 1;
        }

        const auto g2t = core::hyphaeon_sel::build_gcode_to_tcag61_map(*b.gcode);
        b.enc_codons.assign(b.L, std::vector<int8_t>(b.N, int8_t(-1)));
        b.enc_aas.assign(b.L, std::vector<int8_t>(b.N, int8_t(-1)));
        b.enc_tcag.assign(b.L, std::vector<int64_t>(b.N, core::hyphaeon_sel::TCAG_GAP_INDEX));
        b.n_obs = 0;

        for (size_t i = 0; i < b.L; ++i) {
            const size_t src_col = kept_cols[i];
            for (size_t t = 0; t < b.N; ++t) {
                const auto& cods = aln.sequences[t].codons;
                if (src_col < cods.size()) {
                    int8_t st = cods[src_col];
                    if (st >= 0 && st < b.num_sense_codons) {
                        b.enc_codons[i][t] = st;
                        int8_t aa = Preferences::aa_to_index(b.gcode->sense_codon_aa[static_cast<size_t>(st)]);
                        b.enc_aas[i][t] = aa;
                        b.enc_tcag[i][t] = g2t[static_cast<size_t>(st)];
                        ++b.n_obs;
                    }
                }
            }
        }
        if (b.n_obs == 0) {
            throw std::invalid_argument("EpistaticBundle::prepare: alignment has zero observed sense codons");
        }

        b.tree = tree_in;
        if (b.tree.nodes.empty()) {
            throw std::invalid_argument("EpistaticBundle::prepare: tree is empty");
        }
        core::LikelihoodEngine::reconcile_tree_leaf_names(b.tree, aln);
        b.tree.compute_post_order();
        b.dist_mat = core::hyphaeon_sel::compute_tree_patristic_matrix(b.tree, b.taxa);
        b.leaf_taxon_for_node.assign(b.tree.nodes.size(), -1);
        size_t matched_leaves = 0;
        for (size_t t = 0; t < b.N; ++t) {
            auto it = b.tree.leaf_name_to_id.find(b.taxa[t]);
            if (it != b.tree.leaf_name_to_id.end()) {
                b.leaf_taxon_for_node[static_cast<size_t>(it->second)] = static_cast<int>(t);
                ++matched_leaves;
            }
        }
        if (matched_leaves == 0) {
            throw std::invalid_argument("EpistaticBundle::prepare: tree leaves do not match any alignment taxa");
        }
        return b;
    }
};

namespace epistatic_detail {

inline double round_n(double val, int decimals) {
    if (!std::isfinite(val)) return val;
    double p = std::pow(10.0, decimals);
    double r = std::round(val * p) / p;
    return (r == 0.0) ? 0.0 : r;
}

inline double log_sum_exp(const std::vector<double>& v) {
    if (v.empty()) return -std::numeric_limits<double>::infinity();
    double mx = *std::max_element(v.begin(), v.end());
    if (!std::isfinite(mx)) return mx;
    double s = 0.0;
    for (double x : v) s += std::exp(x - mx);
    return mx + std::log(s);
}

inline double fisher_exact_greater(int n11, int n10, int n01, int n00) {
    const int row1 = n11 + n10;
    const int col1 = n11 + n01;
    const int tot = n11 + n10 + n01 + n00;
    const int k_max = std::min(row1, col1);
    if (tot <= 0 || row1 <= 0 || col1 <= 0 || n11 > k_max) return 1.0;
    if (n11 <= std::max(0, row1 + col1 - tot)) return 1.0;

    const double log_denom =
        std::lgamma(static_cast<double>(tot) + 1.0) -
        std::lgamma(static_cast<double>(row1) + 1.0) -
        std::lgamma(static_cast<double>(tot - row1) + 1.0);

    double sum_p = 0.0;
    for (int x = n11; x <= k_max; ++x) {
        int r2 = row1 - x;
        int rem_pop = tot - col1;
        if (r2 < 0 || rem_pop - r2 < 0) continue;
        double lp =
            (std::lgamma(static_cast<double>(col1) + 1.0) -
             std::lgamma(static_cast<double>(x) + 1.0) -
             std::lgamma(static_cast<double>(col1 - x) + 1.0)) +
            (std::lgamma(static_cast<double>(rem_pop) + 1.0) -
             std::lgamma(static_cast<double>(r2) + 1.0) -
             std::lgamma(static_cast<double>(rem_pop - r2) + 1.0)) -
            log_denom;
        sum_p += std::exp(lp);
    }
    return std::clamp(sum_p, 0.0, 1.0);
}

/**
 * Evaluate exact float64 Felsenstein log-likelihood at one site for a cached HyphAeonSiteEigen.
 * Preserves P(0) = I and returns -infinity on zero-length branch state conflicts.
 */
inline Scalar eval_site_felsenstein_f64(
    const EpistaticBundle& bundle,
    size_t site_idx,
    const HyphAeonSiteEigen& site_eig,
    Scalar c_tree_times_alpha
) {
    const auto& nodes = bundle.tree.nodes;
    const size_t n_nodes = nodes.size();
    const int K = bundle.num_sense_codons;
    std::vector<Vector61Codon> liks(n_nodes, Vector61Codon::Ones(K));
    std::vector<Scalar> lsc(n_nodes, 0.0);
    std::vector<int8_t> direct_state(n_nodes, -1);

    Vector61Codon tmp(K), msg(K);
    for (int uid : bundle.tree.post_order) {
        const auto& nd = nodes[static_cast<size_t>(uid)];
        if (nd.is_leaf || nd.children.empty()) {
            const int tidx = bundle.leaf_taxon_for_node[static_cast<size_t>(uid)];
            if (tidx >= 0) {
                int8_t st = bundle.enc_codons[site_idx][static_cast<size_t>(tidx)];
                if (st >= 0 && st < K) {
                    liks[static_cast<size_t>(uid)].setZero();
                    liks[static_cast<size_t>(uid)](st) = 1.0;
                    direct_state[static_cast<size_t>(uid)] = st;
                } else {
                    liks[static_cast<size_t>(uid)].setOnes();
                }
            } else {
                liks[static_cast<size_t>(uid)].setOnes();
            }
            continue;
        }

        Vector61Codon acc = Vector61Codon::Ones(K);
        Scalar sum_lsc = 0.0;
        for (int cid : nd.children) {
            const auto& cnd = nodes[static_cast<size_t>(cid)];
            const Scalar t_eff = std::max<Scalar>(0.0, cnd.branch_length) * c_tree_times_alpha;
            if (t_eff <= 0.0) {
                acc.array() *= liks[static_cast<size_t>(cid)].array();
            } else {
                site_eig.apply_transition_to_vec(
                    t_eff,
                    liks[static_cast<size_t>(cid)],
                    direct_state[static_cast<size_t>(cid)],
                    tmp,
                    msg,
                    0.0
                );
                acc.array() *= msg.array();
            }
            sum_lsc += lsc[static_cast<size_t>(cid)];
        }
        const Scalar mx = acc.maxCoeff();
        if (!std::isfinite(mx) || mx <= 0.0) {
            return -std::numeric_limits<Scalar>::infinity();
        }
        liks[static_cast<size_t>(uid)] = acc / mx;
        lsc[static_cast<size_t>(uid)] = sum_lsc + std::log(mx);
    }

    const size_t r = static_cast<size_t>(bundle.tree.root_id);
    const Scalar rp = liks[r].dot(site_eig.pi);
    if (!std::isfinite(rp) || rp <= 0.0 || !std::isfinite(lsc[r])) {
        return -std::numeric_limits<Scalar>::infinity();
    }
    return std::log(rp) + lsc[r];
}

/**
 * Evaluate exact float64 Felsenstein log-likelihood across G alpha multipliers in a single postorder pass.
 */
template <size_t G>
inline std::array<Scalar, G> eval_site_felsenstein_alpha_grid_f64(
    const EpistaticBundle& bundle,
    size_t site_idx,
    const HyphAeonSiteEigen& site_eig,
    Scalar c_tree,
    const std::array<Scalar, G>& alpha_grid
) {
    const auto& nodes = bundle.tree.nodes;
    const size_t n_nodes = nodes.size();
    const int K = bundle.num_sense_codons;
    using GridMat = Eigen::Matrix<Scalar, Eigen::Dynamic, static_cast<int>(G), Eigen::ColMajor>;
    using GridVec = Eigen::Matrix<Scalar, static_cast<int>(G), 1>;

    std::vector<GridMat> liks(n_nodes);
    std::vector<GridVec> lsc(n_nodes, GridVec::Zero());
    std::vector<int8_t> node_kind(n_nodes, 0); // 0: missing leaf (Ones), 1: observed leaf, 2: internal
    std::vector<int8_t> direct_state(n_nodes, -1);
    std::array<bool, G> dead{};
    dead.fill(false);

    GridMat acc(K, static_cast<Eigen::Index>(G));
    GridMat tmp_mat(K, static_cast<Eigen::Index>(G));
    GridMat msg_mat(K, static_cast<Eigen::Index>(G));
    GridVec sum_lsc;

    for (int uid : bundle.tree.post_order) {
        const size_t u = static_cast<size_t>(uid);
        const auto& nd = nodes[u];
        if (nd.is_leaf || nd.children.empty()) {
            const int tidx = bundle.leaf_taxon_for_node[u];
            if (tidx >= 0) {
                int8_t st = bundle.enc_codons[site_idx][static_cast<size_t>(tidx)];
                if (st >= 0 && st < K) {
                    node_kind[u] = 1;
                    direct_state[u] = st;
                }
            }
            continue;
        }

        acc.setOnes();
        sum_lsc.setZero();
        for (int cid : nd.children) {
            const size_t c = static_cast<size_t>(cid);
            const Scalar bl = std::max<Scalar>(0.0, nodes[c].branch_length);
            if (node_kind[c] == 0) {
                continue;
            }
            if (bl <= 0.0) {
                if (node_kind[c] == 1) {
                    const int st = direct_state[c];
                    for (int r = 0; r < K; ++r) {
                        if (r != st) acc.row(r).setZero();
                    }
                } else {
                    acc.array() *= liks[c].array();
                }
            } else if (!site_eig.is_reversible) {
                for (size_t g = 0; g < G; ++g) {
                    const Scalar t_eff = bl * c_tree * alpha_grid[g];
                    const Matrix61Codon Pt = site_eig.transition_matrix(t_eff);
                    if (node_kind[c] == 1) {
                        acc.col(static_cast<Eigen::Index>(g)).array() *= Pt.col(direct_state[c]).array();
                    } else {
                        acc.col(static_cast<Eigen::Index>(g)).array() *= (Pt * liks[c].col(static_cast<Eigen::Index>(g))).array();
                    }
                }
            } else if (node_kind[c] == 1) {
                const int st = direct_state[c];
                for (size_t g = 0; g < G; ++g) {
                    const Scalar t_eff = bl * c_tree * alpha_grid[g];
                    tmp_mat.col(static_cast<Eigen::Index>(g)).array() =
                        site_eig.V_pi.col(st).array() * (site_eig.eigenvalues * t_eff).array().exp();
                }
                msg_mat.noalias() = site_eig.U_pi * tmp_mat;
                msg_mat = msg_mat.cwiseMax(Scalar(0.0));
                acc.array() *= msg_mat.array();
            } else {
                tmp_mat.noalias() = site_eig.V_pi * liks[c];
                for (size_t g = 0; g < G; ++g) {
                    const Scalar t_eff = bl * c_tree * alpha_grid[g];
                    tmp_mat.col(static_cast<Eigen::Index>(g)).array() *=
                        (site_eig.eigenvalues * t_eff).array().exp();
                }
                msg_mat.noalias() = site_eig.U_pi * tmp_mat;
                msg_mat = msg_mat.cwiseMax(Scalar(0.0));
                acc.array() *= msg_mat.array();
            }
            sum_lsc += lsc[c];
        }

        liks[u].resize(K, static_cast<Eigen::Index>(G));
        for (size_t g = 0; g < G; ++g) {
            const Eigen::Index eg = static_cast<Eigen::Index>(g);
            if (dead[g]) {
                liks[u].col(eg).setZero();
                continue;
            }
            const Scalar mx = acc.col(eg).maxCoeff();
            if (!std::isfinite(mx) || mx <= 0.0) {
                dead[g] = true;
                liks[u].col(eg).setZero();
            } else {
                liks[u].col(eg) = acc.col(eg) / mx;
                lsc[u](eg) = sum_lsc(eg) + std::log(mx);
            }
        }
        node_kind[u] = 2;
    }

    std::array<Scalar, G> out{};
    const size_t r = static_cast<size_t>(bundle.tree.root_id);
    if (node_kind[r] != 2) {
        for (size_t g = 0; g < G; ++g) {
            out[g] = eval_site_felsenstein_f64(bundle, site_idx, site_eig, c_tree * alpha_grid[g]);
        }
        return out;
    }
    const GridVec rp = liks[r].transpose() * site_eig.pi;
    for (size_t g = 0; g < G; ++g) {
        const Eigen::Index eg = static_cast<Eigen::Index>(g);
        if (dead[g] || !std::isfinite(rp(eg)) || rp(eg) <= 0.0 || !std::isfinite(lsc[r](eg))) {
            out[g] = -std::numeric_limits<Scalar>::infinity();
        } else {
            out[g] = std::log(rp(eg)) + lsc[r](eg);
        }
    }
    return out;
}

/**
 * Evaluate exact Felsenstein root posterior marginals P(c_root | data) [L][K].
 */
inline std::vector<Vector61Codon> compute_felsenstein_root_posteriors(
    const EpistaticBundle& bundle,
    const std::vector<HyphAeonSiteEigen>& eigs,
    const std::vector<Scalar>& alpha_r3,
    Scalar c_scale
) {
    const size_t L = bundle.L;
    const int K = bundle.num_sense_codons;
    const auto& nodes = bundle.tree.nodes;
    const size_t n_nodes = nodes.size();
    std::vector<Vector61Codon> out(L, Vector61Codon::Zero(K));

    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) if(L >= 8)
    #endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
        const size_t s = static_cast<size_t>(ii);
        std::vector<Vector61Codon> liks(n_nodes, Vector61Codon::Ones(K));
        std::vector<int8_t> direct_state(n_nodes, -1);
        Vector61Codon tmp(K), msg(K);
        (void)alpha_r3;
        for (int uid : bundle.tree.post_order) {
            const auto& nd = nodes[static_cast<size_t>(uid)];
            if (nd.is_leaf || nd.children.empty()) {
                const int tidx = bundle.leaf_taxon_for_node[static_cast<size_t>(uid)];
                if (tidx >= 0) {
                    int8_t st = bundle.enc_codons[s][static_cast<size_t>(tidx)];
                    if (st >= 0 && st < K) {
                        liks[static_cast<size_t>(uid)].setZero();
                        liks[static_cast<size_t>(uid)](st) = 1.0;
                        direct_state[static_cast<size_t>(uid)] = st;
                    } else {
                        liks[static_cast<size_t>(uid)].setOnes();
                    }
                }
                continue;
            }
            Vector61Codon acc = Vector61Codon::Ones(K);
            for (int cid : nd.children) {
                const Scalar t_eff = std::max<Scalar>(0.0, nodes[static_cast<size_t>(cid)].branch_length) * c_scale;
                if (t_eff <= 0.0) {
                    acc.array() *= liks[static_cast<size_t>(cid)].array();
                } else {
                    eigs[s].apply_transition_to_vec(
                        t_eff, liks[static_cast<size_t>(cid)], direct_state[static_cast<size_t>(cid)], tmp, msg, 0.0
                    );
                    acc.array() *= msg.array();
                }
            }
            Scalar mx = acc.maxCoeff();
            if (mx > 0.0) acc /= mx;
            liks[static_cast<size_t>(uid)] = acc;
        }
        Vector61Codon rp = (liks[static_cast<size_t>(bundle.tree.root_id)].array() * eigs[s].pi.array()).matrix();
        Scalar rs = rp.sum();
        if (rs > 0.0 && std::isfinite(rs)) out[s] = rp / rs;
        else out[s] = eigs[s].pi;
    }
    return out;
}

inline HyphAeonSiteEigen build_r0_eigen(
    const ExpCMCodeStructure& code_struct,
    const HyphAeonMultiHitQMut& qmut,
    Scalar omega_0
) {
    Eigen::Matrix<Scalar, 20, 1> zero_w = Eigen::Matrix<Scalar, 20, 1>::Zero();
    HyphAeonSiteEigen eig;
    build_hyphaeon_site_eigen(code_struct, qmut, zero_w, 1.0, omega_0, 15.0, eig);
    return eig;
}

template <typename WMat>
inline std::vector<HyphAeonSiteEigen> build_all_site_eigs(
    const ExpCMCodeStructure& code_struct,
    const HyphAeonMultiHitQMut& qmut,
    const WMat& w_mat,
    const std::vector<Scalar>& alpha_vec,
    const std::vector<Scalar>& omega_vec,
    Scalar m_max
) {
    const size_t L = static_cast<size_t>(w_mat.rows());
    std::vector<HyphAeonSiteEigen> eigs(L);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) if(L >= 16)
    #endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
        const size_t s = static_cast<size_t>(ii);
        build_hyphaeon_site_eigen(
            code_struct, qmut, w_mat.row(static_cast<Eigen::Index>(s)),
            alpha_vec[s], omega_vec[s], m_max, eigs[s]
        );
    }
    return eigs;
}

inline std::vector<Scalar> eval_all_site_lls_given_eigs(
    const EpistaticBundle& bundle,
    const std::vector<HyphAeonSiteEigen>& eigs,
    Scalar c_tree
) {
    const size_t L = bundle.L;
    std::vector<Scalar> lls(L, 0.0);
    bool any_inf = false;
    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic) reduction(|:any_inf) if(L >= 16)
    #endif
    for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
        const size_t s = static_cast<size_t>(ii);
        Scalar ll = eval_site_felsenstein_f64(bundle, s, eigs[s], c_tree);
        lls[s] = ll;
        if (!std::isfinite(ll)) any_inf = true;
    }
    if (any_inf) {
        for (size_t s = 0; s < L; ++s) {
            if (!std::isfinite(lls[s])) return lls;
        }
    }
    return lls;
}

inline Scalar sum_site_lls(const std::vector<Scalar>& lls) {
    Scalar tot = 0.0;
    for (Scalar v : lls) {
        if (!std::isfinite(v)) return -std::numeric_limits<Scalar>::infinity();
        tot += v;
    }
    return tot;
}

struct BrentFitResult {
    Scalar x_opt = 0.0;
    Scalar ll_opt = 0.0;
    bool converged = false;
    bool at_bounds = false;
};

inline BrentFitResult fit_c_tree_brent(
    const EpistaticBundle& bundle,
    const std::vector<HyphAeonSiteEigen>& eigs,
    Scalar lo_log,
    Scalar init_log,
    Scalar hi_log
) {
    auto neg_ll = [&](Scalar log_c) -> Scalar {
        Scalar tot = sum_site_lls(eval_all_site_lls_given_eigs(bundle, eigs, std::exp(log_c)));
        return std::isfinite(tot) ? -tot : 1e30;
    };
    // Coarse 9-point scan (including init_log) to ensure unimodal bracket around minimum
    std::vector<Scalar> grid;
    for (int k = 0; k < 9; ++k) {
        grid.push_back(lo_log + (hi_log - lo_log) * (static_cast<Scalar>(k) / 8.0));
    }
    grid.push_back(std::clamp(init_log, lo_log, hi_log));
    std::sort(grid.begin(), grid.end());
    std::vector<Scalar> vals(grid.size());
    size_t best_i = 0;
    for (size_t k = 0; k < grid.size(); ++k) {
        vals[k] = neg_ll(grid[k]);
        if (vals[k] < vals[best_i]) best_i = k;
    }
    Scalar ax = (best_i > 0) ? grid[best_i - 1] : grid[0];
    Scalar cx = (best_i + 1 < grid.size()) ? grid[best_i + 1] : grid.back();
    Scalar bx = (best_i > 0 && best_i + 1 < grid.size()) ? grid[best_i] : 0.5 * (ax + cx);
    auto pt = hyphy::opt::Brent1D::minimize_point(neg_ll, ax, bx, cx, 1e-5, 60);
    Scalar log_c = std::clamp(pt.x, lo_log, hi_log);
    Scalar f_final = neg_ll(log_c);
    bool at_b = (std::abs(log_c - lo_log) < 2e-3) || (std::abs(log_c - hi_log) < 2e-3);
    return {std::exp(log_c), -f_final, std::isfinite(f_final) && f_final < 1e29, at_b};
}

} // namespace epistatic_detail

struct SparseJNeighbor {
    int nbr = 0;
    Eigen::Matrix<Scalar, 20, 20> J_self_nbr; // J_{self, nbr}(aa_self, aa_nbr)
};

using EpistaticAdjacency = std::vector<std::vector<SparseJNeighbor>>;

inline EpistaticAdjacency build_epistatic_adjacency(const LandscapePriors& land) {
    EpistaticAdjacency adj(land.num_sites);
    for (const auto& e : land.active_edges) {
        if (e.i < 0 || e.j < 0 ||
            static_cast<size_t>(e.i) >= land.num_sites ||
            static_cast<size_t>(e.j) >= land.num_sites ||
            e.i == e.j) {
            continue;
        }
        adj[static_cast<size_t>(e.i)].push_back({e.j, e.J_ij});
        adj[static_cast<size_t>(e.j)].push_back({e.i, e.J_ij.transpose()});
    }
    for (auto& lst : adj) {
        std::sort(lst.begin(), lst.end(),
                  [](const SparseJNeighbor& a, const SparseJNeighbor& b) { return a.nbr < b.nbr; });
    }
    return adj;
}

struct HobolthStoneStratumDiag {
    int n_pairs = 0;
    double mean_ess = 0.0;
    double min_ess = 0.0;
    double delta_nats = 0.0;
    double pure_dynamic_delta_nats = 0.0;
};

struct HobolthStoneResult {
    std::string status = "not_requested";
    std::string sampling_protocol = "distance_stratified_upper_triangle_tip_pairs";
    int n_cherries = 0;
    int n_pairs_selected = 0;
    int n_pairs_contributing = 0;
    int n_unique_tips = 0;
    int n_true_sister_pairs = 0;
    int n_bridges = 0;
    size_t n_cherry_codon_obs = 0;
    size_t n_sites_deleted_missing = 0;
    double r3_cherry_cond_ll_per_codon = 0.0;
    double r4_hobolth_stone_delta_total_nats = 0.0;
    double r4_hobolth_stone_delta_se_nats = 0.0;
    double r4_hobolth_stone_delta_per_codon = 0.0;
    double r4_cherry_cond_ll_per_codon = 0.0;
    double mean_ESS = 0.0;
    double min_ESS = 0.0;
    double median_ESS = 0.0;
    int n_truncated_site_caches = 0;
    double max_omitted_poisson_mass = 0.0;
    double max_dlam_drift = 0.0;

    // Addendum §3: Analytical 1-body decomposition, stratum ESS, and W_cherry
    double onebody_mf_rho_delta_nats = 0.0;
    double onebody_medoid_delta_nats = 0.0;
    double pure_dynamic_epistasis_delta_nats = 0.0;
    double pure_dynamic_over_medoid_delta_nats = 0.0;
    HobolthStoneStratumDiag shallow;
    HobolthStoneStratumDiag medium;
    HobolthStoneStratumDiag deep;
    int n_double_var_coupled_cherry_events = 0;
    std::optional<double> mean_cherry_chimera_work_W;
    int n_true_sister_double_var_events = 0;
    std::optional<double> true_sister_cherry_chimera_work_W;
};

struct FELSitewiseResult {
    std::vector<Scalar> alpha;
    std::vector<Scalar> omega;
    std::vector<Scalar> lls;
    std::vector<Scalar> pvals;
    Scalar total_ll = 0.0;
    int n_diversifying_p010 = 0;
    int n_purifying_p010 = 0;
    int n_sites_at_rate_bounds = 0;
};

struct LadderResult {
    size_t L = 0;
    size_t N = 0;
    size_t n_obs = 0;

    // Rung 0
    std::string r0_status = "converged";
    Scalar c_r0 = 1.0;
    Scalar omega_r0 = 0.25;
    Scalar ll_r0 = 0.0;
    int r0_nit = 0;

    // Rung 1 (optional)
    bool has_fel = false;
    FELSitewiseResult fel;

    // Rung 2a
    std::string r2a_status = "converged";
    Scalar c_r2a = 1.0;
    Scalar beta_r2a = 1.0;
    Scalar omega_r2a = 1.0;
    Scalar ll_r2a = 0.0;
    int r2a_nit = 0;

    // Rung 2b (optional)
    bool has_efel = false;
    FELSitewiseResult efel;

    // Rung 2c (optional Empirical-Bayes Dirichlet baseline)
    bool has_eb_dirichlet = false;
    std::string r2c_status = "not_requested";
    bool r2c_at_bounds = false;
    Scalar c_r2c = 1.0;
    Scalar ll_r2c = 0.0;

    // Rung 3
    std::string r3_status = "converged";
    bool r3_at_bounds = false;
    Scalar c_r3 = 1.0;
    Scalar ll_r3 = 0.0;
    std::vector<Scalar> site_lls_r3;
    int n_sites_omega_e_gt_1_05 = 0;

    // Rung 4 (Report v2)
    std::string r4_proxy_status = "converged";
    bool r4_at_bounds = false;
    Scalar c_r4 = 1.0;
    HobolthStoneResult hobolth_stone;
};

struct EpistaticPairRow {
    int rank = 0;
    int idx_i_0based = 0;
    int idx_j_0based = 0;
    int codon_i_1based = 0;
    int codon_j_1based = 0;
    char ref_aa_i = 'A';
    char ref_aa_j = 'A';
    int seq_sep = 0;
    int idx_sep_compact = 0;
    double J_frobenius = 0.0;
    double J_ref_pair = 0.0;
    double esm2_contact_prob = 0.0;
    double aeon_coevo_z = 0.0;
    double phylo_coevo_z = 0.0;
    bool coevo_z_is_clipped = false;
    int n_branches_total = 0;
    int n_branches_mut_i = 0;
    int n_branches_mut_j = 0;
    int n_same_branch_co_mut = 0;
    int n_parent_child_only_co_mut = 0;
    int n_same_or_parent_child_co_mut = 0;
    double same_branch_fisher_p_unadjusted = 1.0;
    double branch_co_mut_fisher_p = 1.0;
    std::string top_favorable_pairs;
    std::string top_clash_pairs;
    int n_cherry_events = 0;
    std::optional<double> mean_cherry_chimera_work_W;
};

struct ScoredVariantRow {
    std::string mutation;
    int depth = 1;
    double delta_E_rung3 = 0.0;
    double delta_E_rung4_sparsej = 0.0;
    double sum_single_delta_E_rung4 = 0.0;
    double epistatic_ddE_rung4 = 0.0;
    double predicted_damage_score = 0.0;
    bool ref_sites_imputed = false;
};

struct CoupledTreeSimResult {
    std::vector<std::vector<int8_t>> sim_codons; // [L][N] in gcode sense indices 0..K-1
    std::string jsd_status = "ok";
    int n_jsd_eligible_sites = 0;
    int n_jsd_excluded_sparse_sites = 0;
    double mean_site_jsd = 0.0;
    double median_site_jsd = 0.0;
    double mean_site_jsd_all_tips_unmatched = 0.0;
    int n_synonymous_jumps = 0;
    int n_nonsynonymous_jumps = 0;
    double nsyn_to_syn_jump_ratio = 0.0;
    double root_mh_acc_rate = 0.0;
};

struct DeNovoSampleRow {
    std::string sample_id;
    std::string nt_seq;
    std::string aa_seq;
    double aa_identity_vs_ref = 0.0;
    int n_steps = 0;
    double acc_rate = 0.0;
    double e_init = 0.0;
    double e_final = 0.0;
    double delta_e_relaxation = 0.0;
    double incremental_energy_drift = 0.0;
};

struct EpistaticASRNodeRow {
    int node_id = 0;
    std::string node_name;
    double mean_aa_entropy_r3 = 0.0;
    int n_r4_icm_diffs_vs_r3_marg = 0;
    std::string r3_marg_nt_seq;
    std::string r3_marg_aa_seq;
    std::string r3_joint_nt_seq;
    std::string r3_joint_aa_seq;
    std::string r4_map_nt_seq;
    std::string r4_map_aa_seq;
    std::vector<int8_t> s_r3_marg;
    std::vector<int8_t> s_r3_joint;
    std::vector<int8_t> s_r4_map;
    std::vector<std::array<double, 20>> p_r3_aa;
    std::vector<std::array<double, 20>> p_r4_aa;
    std::vector<Vector61Codon> p_r3_codon;
    double max_r3_codon_norm_err = 0.0;
};

struct EpistaticClashRow {
    int node_id = 0;
    std::string node_name;
    int idx_i_0based = 0;
    int idx_j_0based = 0;
    int codon_i_1based = 0;
    int codon_j_1based = 0;
    std::string r3_marg_pair_aa;
    std::string alt_pair_aa;
    double h_i = 0.0;
    double h_j = 0.0;
    double min_alt_p_r3 = 0.0;
    double delta_surrogate_nats = 0.0;
};

struct BranchMutationOrderRow {
    int parent_node_id = 0;
    int child_node_id = 0;
    std::string parent_name;
    std::string child_name;
    double branch_length_r3 = 0.0;
    int idx_i_0based = 0;
    int idx_j_0based = 0;
    int codon_i_1based = 0;
    int codon_j_1based = 0;
    char parent_aa_i = 'A';
    char child_aa_i = 'A';
    char parent_aa_j = 'A';
    char child_aa_j = 'A';
    int n_bridges = 0;
    double prob_i_before_j_r4 = 0.5;
    double prob_j_before_i_r4 = 0.5;
    double prob_tie_r4 = 0.0;
    double prob_i_before_j_r3_proposal = 0.5;
    double branch_ess = 0.0;
    double delta_E_int_i_first_minus_j_first = 0.0;
};

struct EpistaticASRResult {
    size_t L = 0;
    size_t N = 0;
    double c_tree_used = 1.0;
    int gibbs_sweeps = 12;
    int n_order_bridges = 128;
    double max_r3_codon_norm_err = 0.0;
    int n_total_icm_codon_diffs = 0;
    std::vector<EpistaticASRNodeRow> nodes;
    std::vector<EpistaticClashRow> clash_sites;
    std::vector<BranchMutationOrderRow> branch_orders;
    std::vector<size_t> orig_codon_pos_1based;

    nlohmann::json to_json(const EpistaticBundle& bundle) const;
    nlohmann::json to_json() const;
    std::string to_fasta() const;
    std::string to_fasta(const EpistaticBundle&) const { return to_fasta(); }
};

struct EpistaticProvenance {
#ifdef HYPHY3_VERSION
    std::string hyphy3_version = HYPHY3_VERSION;
#else
    std::string hyphy3_version = "3.0.0";
#endif
    std::string alignment_path;
    std::string alignment_sha256;
    std::string tree_path;
    std::string tree_sha256;
    std::string landscape_path;
    std::string landscape_sha256;
    std::string ref_taxon_name;
    double m_max = 15.0;
    bool depth_gate_pairs_active = false;
    int n_bridges = 0;
};

struct EpistaticStageTimings {
    double landscape_load_or_bridge_sec = 0.0;
    double rung0_to_2_sec = 0.0;
    double rung3_tree_mle_sec = 0.0;
    double rung4_hobolth_stone_bridges_sec = 0.0;
    double asr_sec = 0.0;
};

struct EpistaticAnalysisResult {
    std::string gene_id;
    size_t L = 0;
    size_t N = 0;
    size_t n_obs = 0;
    double db_61L_max_error = 0.0;
    double e_wt_ref = 0.0;
    size_t n_active_undir_edges = 0;
    double active_partners_per_site = 0.0;
    double mean_rho_all = 1.0;
    double mean_rho_coupled = 1.0;
    std::vector<double> global_k4_acl_weights;
    std::vector<std::string> medoid_taxon_names;

    LadderResult ladder;
    std::vector<EpistaticPairRow> epistatic_pairs;
    std::vector<ScoredVariantRow> scored_variants;
    std::vector<CoupledTreeSimResult> simulations;
    std::vector<DeNovoSampleRow> denovo_samples;
    std::optional<EpistaticASRResult> asr_result;
    EpistaticProvenance provenance;
    EpistaticStageTimings stage_timings;

    nlohmann::json to_v3_json(const LandscapePriors& land, const EpistaticBundle& bundle) const;
};

/**
 * Native C++20 coupled epistatic evolutionary landscape inference, evaluation,
 * Hobolth-Stone path-integral bridge estimator, Gillespie simulator, and MCMC sampler.
 */
class EpistaticLandscape {
public:
    static HyphAeonMultiHitQMut build_qmut_from_landscape(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        const ExpCMCodeStructure& code_struct,
        bool use_landscape_cf3x4 = false
    ) {
        Eigen::Matrix<Scalar, 3, 4> pi_pos_acgt;
        std::vector<Scalar> pi_cf;
        if (use_landscape_cf3x4 && !land.pi_cf_tcag.empty()) {
            // Convert landscape TCAG rows -> ACGT (A=2, C=1, G=3, T=0)
            for (int p = 0; p < 3; ++p) {
                pi_pos_acgt(p, 0) = land.pi_pos_tcag(p, 2);
                pi_pos_acgt(p, 1) = land.pi_pos_tcag(p, 1);
                pi_pos_acgt(p, 2) = land.pi_pos_tcag(p, 3);
                pi_pos_acgt(p, 3) = land.pi_pos_tcag(p, 0);
            }
            pi_cf = land.pi_cf_for_genetic_code(*bundle.gcode);
        } else {
            Eigen::Matrix<Scalar, 3, 4> counts_acgt = Eigen::Matrix<Scalar, 3, 4>::Constant(1e-3);
            for (size_t i = 0; i < bundle.L; ++i) {
                for (size_t t = 0; t < bundle.N; ++t) {
                    int8_t st = bundle.enc_codons[i][t];
                    if (st >= 0 && st < code_struct.N) {
                        const auto& cn = code_struct.codon_nucs[static_cast<size_t>(st)];
                        counts_acgt(0, cn[0]) += 1.0;
                        counts_acgt(1, cn[1]) += 1.0;
                        counts_acgt(2, cn[2]) += 1.0;
                    }
                }
            }
            HyphAeonEmpiricalCF3x4 cf = compute_hyphaeon_empirical_cf3x4_from_pos(counts_acgt, *bundle.gcode);
            pi_pos_acgt = cf.pi_pos_acgt;
            pi_cf = std::move(cf.pi_cf);
        }
        return build_hyphaeon_multihit_qmut(
            code_struct, pi_pos_acgt, pi_cf,
            land.calib.kappa_0, land.calib.delta_2h, land.calib.delta_3h
        );
    }

    static std::vector<int8_t> resolve_reference_aa_indices(
        const EpistaticBundle& bundle,
        const LandscapePriors& land
    ) {
        std::vector<int8_t> ref(bundle.L, 0);
        if (land.reference_sequence_aa.size() == bundle.L) {
            for (size_t i = 0; i < bundle.L; ++i) {
                int8_t aa = Preferences::aa_to_index(land.reference_sequence_aa[i]);
                if (aa >= 0) {
                    ref[i] = aa;
                    continue;
                }
                std::array<int, 20> cnt{};
                for (size_t t = 0; t < bundle.N; ++t) {
                    int8_t a = bundle.enc_aas[i][t];
                    if (a >= 0 && a < 20) ++cnt[static_cast<size_t>(a)];
                }
                ref[i] = static_cast<int8_t>(std::max_element(cnt.begin(), cnt.end()) - cnt.begin());
            }
            return ref;
        }
        for (size_t i = 0; i < bundle.L; ++i) {
            int8_t a0 = bundle.enc_aas[i][0];
            if (a0 >= 0 && a0 < 20) {
                ref[i] = a0;
            } else {
                std::array<int, 20> cnt{};
                for (size_t t = 0; t < bundle.N; ++t) {
                    int8_t a = bundle.enc_aas[i][t];
                    if (a >= 0 && a < 20) ++cnt[static_cast<size_t>(a)];
                }
                ref[i] = static_cast<int8_t>(std::max_element(cnt.begin(), cnt.end()) - cnt.begin());
            }
        }
        return ref;
    }

    static double compute_potts_energy_r4(
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        const std::vector<int8_t>& aa_seq
    ) {
        double e = 0.0;
        const size_t L = land.num_sites;
        for (size_t i = 0; i < L; ++i) {
            int8_t ai = aa_seq[i];
            if (ai >= 0 && ai < 20) {
                e += land.w_r4_unary(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(ai));
                for (const auto& nb : adj[i]) {
                    int8_t aj = aa_seq[static_cast<size_t>(nb.nbr)];
                    if (aj >= 0 && aj < 20) {
                        e += 0.5 * nb.J_self_nbr(static_cast<Eigen::Index>(ai), static_cast<Eigen::Index>(aj));
                    }
                }
            }
        }
        return e;
    }

    /**
     * Verify 61^L MultiHit microscopic detailed balance (< tol) across 1H/2H/3H and syn moves.
     */
    static double verify_61L_detailed_balance(
        const GeneticCode& gcode,
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        uint64_t seed = 2027ULL,
        int n_moves = 40,
        double tol = 1e-12
    ) {
        const size_t L = land.num_sites;
        const int K = code_struct.N;
        if (L == 0 || K < 2) {
            throw std::invalid_argument("verify_61L_detailed_balance: empty landscape");
        }
        std::vector<double> log_pi_cf(static_cast<size_t>(K), 0.0);
        for (int c = 0; c < K; ++c) {
            log_pi_cf[static_cast<size_t>(c)] = std::log(std::max<double>(qmut.pi_cf(c), 1e-300));
        }

        std::vector<std::vector<int>> nsyn_targets(static_cast<size_t>(K));
        for (int c = 0; c < K; ++c) {
            for (int cp = 0; cp < K; ++cp) {
                if (c != cp && qmut.Q_nsyn(c, cp) > 0.0) {
                    nsyn_targets[static_cast<size_t>(c)].push_back(cp);
                }
            }
        }

        auto full_E = [&](const std::vector<int8_t>& c_seq) -> double {
            std::vector<int8_t> aa_seq(L);
            for (size_t i = 0; i < L; ++i) {
                aa_seq[i] = code_struct.codon_aa_idx[static_cast<size_t>(c_seq[i])];
            }
            return compute_potts_energy_r4(land, adj, aa_seq);
        };
        auto sum_log_pi = [&](const std::vector<int8_t>& c_seq) -> double {
            double s = 0.0;
            for (size_t i = 0; i < L; ++i) s += log_pi_cf[static_cast<size_t>(c_seq[i])];
            return s;
        };

        std::mt19937_64 rng(seed);
        std::vector<int8_t> c_seq(L);
        for (size_t i = 0; i < L; ++i) c_seq[i] = static_cast<int8_t>(rng() % static_cast<uint64_t>(K));
        double e_cur = full_E(c_seq);
        double max_err = 0.0;

        for (int m = 0; m < n_moves; ++m) {
            size_t pos = static_cast<size_t>(rng() % static_cast<uint64_t>(L));
            int co = c_seq[pos];
            const auto& tgts = nsyn_targets[static_cast<size_t>(co)];
            if (tgts.empty()) continue;
            int cn = tgts[static_cast<size_t>(rng() % static_cast<uint64_t>(tgts.size()))];
            std::vector<int8_t> c_alt = c_seq;
            c_alt[pos] = static_cast<int8_t>(cn);
            double e_new = full_E(c_alt);
            double de = e_new - e_cur;
            double qf = land.alpha_r3[pos] * land.omega_r3[pos] * qmut.Q_nsyn(co, cn) * phi_cap(de, land.m_max);
            double qb = land.alpha_r3[pos] * land.omega_r3[pos] * qmut.Q_nsyn(cn, co) * phi_cap(-de, land.m_max);
            double err = std::abs(
                (sum_log_pi(c_seq) + e_cur + std::log(std::max(qf, 1e-300))) -
                (sum_log_pi(c_alt) + e_new + std::log(std::max(qb, 1e-300)))
            );
            max_err = std::max(max_err, err);
            c_seq = std::move(c_alt);
            e_cur = e_new;
        }

        // Stratified 1H, 2H, 3H nonsynonymous and synonymous checks
        for (int h = 1; h <= 3; ++h) {
            std::vector<std::pair<int, int>> pairs_h;
            for (int c = 0; c < K; ++c) {
                for (int cp = 0; cp < K; ++cp) {
                    if (gcode.diff_matrix[static_cast<size_t>(c)][static_cast<size_t>(cp)].num_diffs == h &&
                        qmut.Q_nsyn(c, cp) > 0.0) {
                        pairs_h.emplace_back(c, cp);
                    }
                }
            }
            if (!pairs_h.empty()) {
                auto [co, cn] = pairs_h[static_cast<size_t>(rng() % static_cast<uint64_t>(pairs_h.size()))];
                size_t pos = static_cast<size_t>(rng() % static_cast<uint64_t>(L));
                std::vector<int8_t> c_base = c_seq, c_alt = c_seq;
                c_base[pos] = static_cast<int8_t>(co);
                c_alt[pos] = static_cast<int8_t>(cn);
                double eb = full_E(c_base), ea = full_E(c_alt);
                double de = ea - eb;
                double qf = land.alpha_r3[pos] * land.omega_r3[pos] * qmut.Q_nsyn(co, cn) * phi_cap(de, land.m_max);
                double qb = land.alpha_r3[pos] * land.omega_r3[pos] * qmut.Q_nsyn(cn, co) * phi_cap(-de, land.m_max);
                double err = std::abs(
                    (sum_log_pi(c_base) + eb + std::log(std::max(qf, 1e-300))) -
                    (sum_log_pi(c_alt) + ea + std::log(std::max(qb, 1e-300)))
                );
                max_err = std::max(max_err, err);
            }
        }
        std::vector<std::pair<int, int>> syn_pairs;
        for (int c = 0; c < K; ++c) {
            for (int cp = 0; cp < K; ++cp) {
                if (c != cp && qmut.Q_syn(c, cp) > 0.0) syn_pairs.emplace_back(c, cp);
            }
        }
        if (!syn_pairs.empty()) {
            auto [co, cn] = syn_pairs[static_cast<size_t>(rng() % static_cast<uint64_t>(syn_pairs.size()))];
            size_t pos = static_cast<size_t>(rng() % static_cast<uint64_t>(L));
            std::vector<int8_t> c_base = c_seq, c_alt = c_seq;
            c_base[pos] = static_cast<int8_t>(co);
            c_alt[pos] = static_cast<int8_t>(cn);
            double eb = full_E(c_base), ea = full_E(c_alt);
            double qf = land.alpha_r3[pos] * qmut.Q_syn(co, cn);
            double qb = land.alpha_r3[pos] * qmut.Q_syn(cn, co);
            double err = std::abs(
                (sum_log_pi(c_base) + eb + std::log(std::max(qf, 1e-300))) -
                (sum_log_pi(c_alt) + ea + std::log(std::max(qb, 1e-300)))
            );
            max_err = std::max(max_err, err);
        }

        if (max_err >= tol) {
            throw std::runtime_error("61^L detailed balance violation: max_err=" + std::to_string(max_err));
        }
        return max_err;
    }

    /**
     * Exact float64 FEL / ExcessFEL sitewise rate fitting matching hyphaeon_gen.inference.fit_batched_site_rates.
     */
    template <typename WMat>
    static FELSitewiseResult fit_sitewise_rates(
        const EpistaticBundle& bundle,
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const WMat& w_mat,
        Scalar c_tree,
        Scalar m_max,
        bool deduplicate_zero_w = false
    ) {
        static constexpr std::array<Scalar, 15> ALPHA_GRID = {
            0.001, 0.005, 0.015, 0.04, 0.10, 0.22, 0.45, 0.75, 1.0, 1.4, 2.0, 3.2, 5.5, 10.0, 22.0
        };
        static constexpr std::array<Scalar, 14> OMEGA_GRID = {
            0.001, 0.005, 0.018, 0.05, 0.12, 0.25, 0.50, 0.75, 1.0, 1.4, 2.2, 4.0, 9.0, 20.0
        };
        const size_t L = bundle.L;
        std::vector<size_t> unique_rep;
        std::vector<size_t> site_to_rep(L);
        if (deduplicate_zero_w) {
            std::map<std::vector<int8_t>, size_t> seen;
            for (size_t i = 0; i < L; ++i) {
                auto [it, ins] = seen.emplace(bundle.enc_codons[i], unique_rep.size());
                if (ins) unique_rep.push_back(i);
                site_to_rep[i] = it->second;
            }
        } else {
            unique_rep.resize(L);
            for (size_t i = 0; i < L; ++i) {
                unique_rep[i] = i;
                site_to_rep[i] = i;
            }
        }
        const size_t U = unique_rep.size();
        std::vector<Scalar> best_ll_null(U, -1e30), best_a_null(U, 1.0);
        std::vector<Scalar> best_ll_alt(U, -1e30), best_a_alt(U, 1.0), best_om_alt(U, 0.25);

        std::vector<HyphAeonSiteEigen> eig_null(deduplicate_zero_w ? 1 : U);
        Eigen::Matrix<Scalar, 20, 1> zero_w = Eigen::Matrix<Scalar, 20, 1>::Zero();
        std::vector<hyphy::core::SiteHyphAeonLinearSplit> splits(deduplicate_zero_w ? 1 : U);
        if (deduplicate_zero_w) {
            build_site_hyphaeon_linear_split(code_struct, qmut, zero_w, m_max, splits[0]);
        } else {
            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic) if(U >= 16)
            #endif
            for (int64_t ui = 0; ui < static_cast<int64_t>(U); ++ui) {
                const size_t s = unique_rep[static_cast<size_t>(ui)];
                build_site_hyphaeon_linear_split(
                    code_struct, qmut, w_mat.row(static_cast<Eigen::Index>(s)), m_max, splits[static_cast<size_t>(ui)]
                );
            }
        }

        for (Scalar om_val : OMEGA_GRID) {
            std::vector<HyphAeonSiteEigen> eigs(deduplicate_zero_w ? 1 : U);
            if (deduplicate_zero_w) {
                splits[0].decompose_for_omega(om_val, eigs[0]);
                if (std::abs(om_val - 1.0) < 1e-12) eig_null[0] = eigs[0];
            } else {
                #ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic) if(U >= 16)
                #endif
                for (int64_t ui = 0; ui < static_cast<int64_t>(U); ++ui) {
                    splits[static_cast<size_t>(ui)].decompose_for_omega(om_val, eigs[static_cast<size_t>(ui)]);
                }
                if (std::abs(om_val - 1.0) < 1e-12) eig_null = eigs;
            }

            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic) if(U >= 8)
            #endif
            for (int64_t ui = 0; ui < static_cast<int64_t>(U); ++ui) {
                const size_t u = static_cast<size_t>(ui);
                const size_t s = unique_rep[u];
                const HyphAeonSiteEigen& eg = deduplicate_zero_w ? eigs[0] : eigs[u];
                const auto grid_lls = epistatic_detail::eval_site_felsenstein_alpha_grid_f64(
                    bundle, s, eg, c_tree, ALPHA_GRID
                );
                Scalar best_ll = -1e30, best_a = 1.0;
                for (size_t ag = 0; ag < ALPHA_GRID.size(); ++ag) {
                    if (grid_lls[ag] > best_ll) {
                        best_ll = grid_lls[ag];
                        best_a = ALPHA_GRID[ag];
                    }
                }
                if (best_ll > best_ll_alt[u]) {
                    best_ll_alt[u] = best_ll;
                    best_a_alt[u] = best_a;
                    best_om_alt[u] = om_val;
                }
                if (std::abs(om_val - 1.0) < 1e-12 && best_ll > best_ll_null[u]) {
                    best_ll_null[u] = best_ll;
                    best_a_null[u] = best_a;
                }
            }
        }

        // Refine a_null, then (a_alt, om_alt) cleanly per site u
        std::vector<Scalar> u_a(U), u_om(U), u_ll(U), u_p(U);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) if(U >= 8)
        #endif
        for (int64_t ui = 0; ui < static_cast<int64_t>(U); ++ui) {
            const size_t u = static_cast<size_t>(ui);
            const size_t s = unique_rep[u];
            const HyphAeonSiteEigen& eg_n = deduplicate_zero_w ? eig_null[0] : eig_null[u];
            Scalar an = best_a_null[u];
            Scalar lln = best_ll_null[u];
            for (Scalar mult : {Scalar(1.35), Scalar(1.15), Scalar(1.05)}) {
                for (Scalar cand : {
                    std::clamp<Scalar>(an / mult, 3.35e-4, 54.5),
                    std::clamp<Scalar>(an * mult, 3.35e-4, 54.5)
                }) {
                    Scalar ll = epistatic_detail::eval_site_felsenstein_f64(bundle, s, eg_n, c_tree * cand);
                    if (ll > lln) {
                        lln = ll;
                        an = cand;
                    }
                }
            }

            Scalar aa = best_a_alt[u];
            Scalar om = best_om_alt[u];
            Scalar lla = best_ll_alt[u];
            HyphAeonSiteEigen eg_a;
            const hyphy::core::SiteHyphAeonLinearSplit& sp_u = deduplicate_zero_w ? splits[0] : splits[u];
            sp_u.decompose_for_omega(om, eg_a);
            for (Scalar mult : {Scalar(1.35), Scalar(1.15), Scalar(1.06)}) {
                for (Scalar cand : {
                    std::clamp<Scalar>(aa / mult, 3.35e-4, 54.5),
                    std::clamp<Scalar>(aa * mult, 3.35e-4, 54.5)
                }) {
                    Scalar ll = epistatic_detail::eval_site_felsenstein_f64(bundle, s, eg_a, c_tree * cand);
                    if (ll > lla) {
                        lla = ll;
                        aa = cand;
                    }
                }
                for (Scalar fac : {Scalar(1.0) / mult, mult}) {
                    Scalar cand_om = std::clamp<Scalar>(om * fac, 3.35e-4, 54.5);
                    HyphAeonSiteEigen eg_c;
                    sp_u.decompose_for_omega(cand_om, eg_c);
                    Scalar ll = epistatic_detail::eval_site_felsenstein_f64(bundle, s, eg_c, c_tree * aa);
                    if (ll > lla) {
                        lla = ll;
                        om = cand_om;
                        eg_a = std::move(eg_c);
                    }
                }
            }
            if (lla >= lln) {
                u_a[u] = aa;
                u_om[u] = om;
                u_ll[u] = lla;
                u_p[u] = hyphy::core::stats::chi2_p_value(std::max<Scalar>(0.0, 2.0 * (lla - lln)), 1.0);
            } else {
                u_a[u] = an;
                u_om[u] = 1.0;
                u_ll[u] = lln;
                u_p[u] = 1.0;
            }
        }

        FELSitewiseResult res;
        res.alpha.resize(L);
        res.omega.resize(L);
        res.lls.resize(L);
        res.pvals.resize(L);
        for (size_t i = 0; i < L; ++i) {
            size_t u = site_to_rep[i];
            res.alpha[i] = u_a[u];
            res.omega[i] = u_om[u];
            res.lls[i] = u_ll[u];
            res.pvals[i] = u_p[u];
            res.total_ll += u_ll[u];
            if (u_om[u] > 1.0 && u_p[u] <= 0.10) ++res.n_diversifying_p010;
            if (u_om[u] < 1.0 && u_p[u] <= 0.10) ++res.n_purifying_p010;
            if (u_a[u] <= 3.4e-4 || u_a[u] >= 54.4 || u_om[u] <= 3.4e-4 || u_om[u] >= 54.4) {
                ++res.n_sites_at_rate_bounds;
            }
        }
        return res;
    }

    struct StratifiedTipPair {
        double d_patristic = 0.0;
        double T = 0.0;
        size_t ti = 0;
        size_t tj = 0;
        int stratum = 0; // 0: shallow (<=0.15), 1: medium (<=0.35), 2: deep (>0.35)
        bool is_true_sister = false;
    };

    static std::vector<StratifiedTipPair> select_stratified_tip_pairs(
        const EpistaticBundle& bundle,
        double c_tree
    ) {
        const size_t N = bundle.N;
        std::vector<size_t> p1, p2, p3, pall;
        std::vector<std::pair<size_t, size_t>> upper_pairs;
        upper_pairs.reserve((N * (N - 1)) / 2);
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = i + 1; j < N; ++j) {
                double d = bundle.dist_mat(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
                size_t pid = upper_pairs.size();
                upper_pairs.emplace_back(i, j);
                if (d > 1e-6) {
                    pall.push_back(pid);
                    if (d <= 0.15) p1.push_back(pid);
                    else if (d <= 0.35) p2.push_back(pid);
                    else p3.push_back(pid);
                }
            }
        }
        std::mt19937_64 rng_p(42ULL);
        auto sample_from_pool = [&](const std::vector<size_t>& pool, size_t need) {
            std::vector<size_t> tmp = pool;
            const size_t take = std::min(need, tmp.size());
            std::vector<size_t> picked;
            picked.reserve(take);
            for (size_t m = 0; m < take; ++m) {
                size_t pick = m + static_cast<size_t>(rng_p() % static_cast<uint64_t>(tmp.size() - m));
                std::swap(tmp[m], tmp[pick]);
                picked.push_back(tmp[m]);
            }
            return picked;
        };
        std::vector<StratifiedTipPair> cherries;
        auto add_pool = [&](const std::vector<size_t>& pool, size_t need) {
            for (size_t pid : sample_from_pool(pool, need)) {
                auto [ti, tj] = upper_pairs[pid];
                double d = bundle.dist_mat(static_cast<Eigen::Index>(ti), static_cast<Eigen::Index>(tj));
                StratifiedTipPair tp;
                tp.d_patristic = d;
                tp.T = c_tree * std::max(d, 1e-5);
                tp.ti = ti;
                tp.tj = tj;
                tp.stratum = (d <= 0.15) ? 0 : ((d <= 0.35) ? 1 : 2);
                int ni = -1, nj = -1;
                auto it_i = bundle.tree.leaf_name_to_id.find(bundle.taxa[ti]);
                auto it_j = bundle.tree.leaf_name_to_id.find(bundle.taxa[tj]);
                if (it_i != bundle.tree.leaf_name_to_id.end()) ni = it_i->second;
                if (it_j != bundle.tree.leaf_name_to_id.end()) nj = it_j->second;
                if (ni >= 0 && nj >= 0 &&
                    bundle.tree.nodes[static_cast<size_t>(ni)].parent_id >= 0 &&
                    bundle.tree.nodes[static_cast<size_t>(ni)].parent_id ==
                    bundle.tree.nodes[static_cast<size_t>(nj)].parent_id) {
                    tp.is_true_sister = true;
                }
                cherries.push_back(tp);
            }
        };
        add_pool(p1, 5);
        add_pool(p2, 6);
        add_pool(p3, 5);
        if (cherries.empty() && !pall.empty()) {
            add_pool(pall, 16);
        }
        return cherries;
    }

    static std::vector<std::pair<size_t, size_t>> collect_true_sister_leaf_pairs(
        const EpistaticBundle& bundle
    ) {
        std::vector<std::pair<size_t, size_t>> out;
        for (const auto& nd : bundle.tree.nodes) {
            if (nd.children.size() < 2) continue;
            std::vector<size_t> leaf_taxa;
            for (int cid : nd.children) {
                if (cid >= 0 && static_cast<size_t>(cid) < bundle.leaf_taxon_for_node.size()) {
                    int tidx = bundle.leaf_taxon_for_node[static_cast<size_t>(cid)];
                    if (tidx >= 0) leaf_taxa.push_back(static_cast<size_t>(tidx));
                }
            }
            for (size_t a = 0; a < leaf_taxa.size(); ++a) {
                for (size_t b = a + 1; b < leaf_taxa.size(); ++b) {
                    out.emplace_back(std::min(leaf_taxa[a], leaf_taxa[b]),
                                     std::max(leaf_taxa[a], leaf_taxa[b]));
                }
            }
        }
        return out;
    }

    /**
     * Exact one-body-invariant second-order chimera work W_cherry(i,j; x,y):
     *   0.5 * [J_ij(a_{x,i}, a_{x,j}) + J_ij(a_{y,i}, a_{y,j})
     *          - J_ij(a_{x,i}, a_{y,j}) - J_ij(a_{y,i}, a_{x,j})]
     * Adding any 1-body potentials u(a) + v(b) to J_ij(a,b) cancels identically.
     */
    static inline double compute_edge_chimera_work(
        const Eigen::Matrix<Scalar, 20, 20>& J_ij,
        int axi, int ayi, int axj, int ayj
    ) {
        return 0.5 * (
            static_cast<double>(J_ij(axi, axj)) + static_cast<double>(J_ij(ayi, ayj)) -
            static_cast<double>(J_ij(axi, ayj)) - static_cast<double>(J_ij(ayi, axj))
        );
    }

    struct CherryChimeraSummary {
        int n_sampled_events = 0;
        std::optional<double> sampled_mean_W;
        int n_sister_events = 0;
        std::optional<double> sister_mean_W;
        std::vector<int> per_edge_events;
        std::vector<std::optional<double>> per_edge_mean_W;
    };

    static CherryChimeraSummary compute_cherry_chimera_work(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        const std::vector<StratifiedTipPair>& sampled_pairs
    ) {
        CherryChimeraSummary sum;
        const size_t E = land.active_edges.size();
        sum.per_edge_events.assign(E, 0);
        sum.per_edge_mean_W.assign(E, std::nullopt);
        double tot_samp_w = 0.0;
        double tot_sis_w = 0.0;
        const auto sister_pairs = collect_true_sister_leaf_pairs(bundle);

        for (size_t ei = 0; ei < E; ++ei) {
            const auto& e = land.active_edges[ei];
            if (e.i < 0 || e.j < 0 ||
                static_cast<size_t>(e.i) >= bundle.L ||
                static_cast<size_t>(e.j) >= bundle.L) {
                continue;
            }
            const size_t ii = static_cast<size_t>(e.i);
            const size_t jj = static_cast<size_t>(e.j);

            int edge_cnt = 0;
            double edge_w = 0.0;
            for (const auto& tp : sampled_pairs) {
                int8_t axi = bundle.enc_aas[ii][tp.ti];
                int8_t ayi = bundle.enc_aas[ii][tp.tj];
                int8_t axj = bundle.enc_aas[jj][tp.ti];
                int8_t ayj = bundle.enc_aas[jj][tp.tj];
                if (axi < 0 || ayi < 0 || axj < 0 || ayj < 0) continue;
                if (axi == ayi || axj == ayj) continue;
                double w = compute_edge_chimera_work(e.J_ij, axi, ayi, axj, ayj);
                edge_w += w;
                ++edge_cnt;
                tot_samp_w += w;
                ++sum.n_sampled_events;
            }
            sum.per_edge_events[ei] = edge_cnt;
            if (edge_cnt > 0) {
                sum.per_edge_mean_W[ei] = edge_w / static_cast<double>(edge_cnt);
            }

            for (const auto& sp : sister_pairs) {
                int8_t axi = bundle.enc_aas[ii][sp.first];
                int8_t ayi = bundle.enc_aas[ii][sp.second];
                int8_t axj = bundle.enc_aas[jj][sp.first];
                int8_t ayj = bundle.enc_aas[jj][sp.second];
                if (axi < 0 || ayi < 0 || axj < 0 || ayj < 0) continue;
                if (axi == ayi || axj == ayj) continue;
                tot_sis_w += compute_edge_chimera_work(e.J_ij, axi, ayi, axj, ayj);
                ++sum.n_sister_events;
            }
        }
        if (sum.n_sampled_events > 0) {
            sum.sampled_mean_W = tot_samp_w / static_cast<double>(sum.n_sampled_events);
        }
        if (sum.n_sister_events > 0) {
            sum.sister_mean_W = tot_sis_w / static_cast<double>(sum.n_sister_events);
        }
        return sum;
    }

    struct HobolthStonePrecomp {
        size_t L = 0;
        int K = 61;
        std::vector<HyphAeonSiteEigen> eigs0;
        std::vector<Eigen::Matrix<double, 20, 1>> w0_shifted;
        std::vector<std::array<std::array<double, 20>, 20>> phi_dw0_all;
        std::vector<Matrix61Codon> Q0_b;
        std::vector<std::array<double, 20>> q_nsyn_aa;
        std::vector<uint8_t> is_uncoupled;
        std::vector<uint8_t> is_pure_r3_static;
        std::vector<std::vector<double>> static_dlam_uncoupled;
    };

    static HobolthStonePrecomp build_hobolth_stone_precomp(
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj
    ) {
        const size_t L = land.num_sites;
        const int K = code_struct.N;
        HobolthStonePrecomp pre;
        pre.L = L;
        pre.K = K;
        pre.eigs0 = epistatic_detail::build_all_site_eigs(
            code_struct, qmut, land.w_r3, land.alpha_r3, land.omega_r3, land.m_max
        );
        pre.w0_shifted.resize(L);
        pre.phi_dw0_all.resize(L);
        pre.Q0_b.assign(L, Matrix61Codon::Zero(K, K));

        pre.q_nsyn_aa.resize(static_cast<size_t>(K));
        for (int c = 0; c < K; ++c) pre.q_nsyn_aa[static_cast<size_t>(c)].fill(0.0);
        for (int c = 0; c < K; ++c) {
            for (int cp = 0; cp < K; ++cp) {
                int8_t b = code_struct.codon_aa_idx[static_cast<size_t>(cp)];
                if (b >= 0 && b < 20) pre.q_nsyn_aa[static_cast<size_t>(c)][static_cast<size_t>(b)] += qmut.Q_nsyn(c, cp);
            }
        }

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) if(L >= 16)
        #endif
        for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
            const size_t s = static_cast<size_t>(ii);
            double mx_w = -std::numeric_limits<double>::infinity();
            for (int x = 0; x < K; ++x) {
                int8_t aa = code_struct.codon_aa_idx[static_cast<size_t>(x)];
                if (aa >= 0 && aa < 20) {
                    double v = land.w_r3(static_cast<Eigen::Index>(s), static_cast<Eigen::Index>(aa));
                    if (v > mx_w) mx_w = v;
                }
            }
            for (int a = 0; a < 20; ++a) {
                pre.w0_shifted[s](a) = std::max<double>(
                    land.w_r3(static_cast<Eigen::Index>(s), a) - mx_w, HYPHAEON_MIN_REL_LOG_FITNESS
                );
            }
            for (int a = 0; a < 20; ++a) {
                for (int b = 0; b < 20; ++b) {
                    pre.phi_dw0_all[s][static_cast<size_t>(a)][static_cast<size_t>(b)] =
                        phi_cap(pre.w0_shifted[s](b) - pre.w0_shifted[s](a), land.m_max);
                }
            }
            const Scalar alpha_s = land.alpha_r3[s];
            const Scalar omega_s = land.omega_r3[s];
            Matrix61Codon Q = Matrix61Codon::Zero(K, K);
            auto add_e = [&](const auto& elist) {
                for (const auto& e : elist) {
                    if (e.is_syn) Q(e.x, e.y) = alpha_s * qmut.Q_syn(e.x, e.y);
                    else if (omega_s > 0.0) {
                        double d = pre.w0_shifted[s](e.aa_y) - pre.w0_shifted[s](e.aa_x);
                        Q(e.x, e.y) = alpha_s * omega_s * qmut.Q_nsyn(e.x, e.y) * phi_cap(d, land.m_max);
                    }
                }
            };
            add_e(code_struct.edges);
            add_e(code_struct.edges_2nt);
            add_e(code_struct.edges_3nt);
            for (int x = 0; x < K; ++x) Q(x, x) = -Q.row(x).sum();
            pre.Q0_b[s] = std::move(Q);
        }

        pre.static_dlam_uncoupled.resize(L);
        pre.is_uncoupled.assign(L, 0);
        pre.is_pure_r3_static.assign(L, 0);
        for (size_t s = 0; s < L; ++s) {
            if (adj[s].empty()) {
                pre.is_uncoupled[s] = 1;
                double max_wdiff = (land.w_r4_unary.row(static_cast<Eigen::Index>(s)) -
                                    land.w_r3.row(static_cast<Eigen::Index>(s))).cwiseAbs().maxCoeff();
                if (max_wdiff < 1e-12) {
                    pre.is_pure_r3_static[s] = 1;
                }
                pre.static_dlam_uncoupled[s].assign(static_cast<size_t>(K), 0.0);
                if (!pre.is_pure_r3_static[s]) {
                    double ao = land.alpha_r3[s] * land.omega_r3[s];
                    for (int c = 0; c < K; ++c) {
                        int8_t a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                        double acc = 0.0;
                        for (int b = 0; b < 20; ++b) {
                            double dw4 = land.w_r4_unary(static_cast<Eigen::Index>(s), b) -
                                         land.w_r4_unary(static_cast<Eigen::Index>(s), a);
                            double dphi = phi_cap(dw4, land.m_max) - pre.phi_dw0_all[s][static_cast<size_t>(a)][static_cast<size_t>(b)];
                            acc += pre.q_nsyn_aa[static_cast<size_t>(c)][static_cast<size_t>(b)] * dphi;
                        }
                        pre.static_dlam_uncoupled[s][static_cast<size_t>(c)] = ao * acc;
                    }
                }
            }
        }
        return pre;
    }

    struct PairBridgeEval {
        double ll_cond = 0.0;
        double d_est = 0.0;
        double ess = 0.0;
        double var_est = 0.0;
        int n_trunc = 0;
        double max_omit = 0.0;
        double max_drift = 0.0;
        std::vector<double> lws;
        std::vector<std::vector<double>> last_aa_jump_t; // [n_bridges][n_watch]
    };

    static PairBridgeEval eval_pair_hobolth_stone_bridges(
        const HobolthStonePrecomp& pre,
        const ExpCMCodeStructure& code_struct,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        const std::vector<size_t>& valid,
        const std::vector<int>& cx_v,
        const std::vector<int>& cy_v,
        double T,
        int n_bridges,
        uint64_t rng_seed,
        bool check_dlam_drift = false,
        const std::vector<int>* watch_slot_by_v = nullptr,
        size_t n_watch = 0
    ) {
        PairBridgeEval out;
        const size_t L = pre.L;
        const size_t Lv = valid.size();
        const int K = pre.K;
        if (Lv == 0 || n_bridges <= 0) return out;

        std::vector<int> g2v(L, -1);
        for (size_t vi = 0; vi < Lv; ++vi) g2v[valid[vi]] = static_cast<int>(vi);

        struct LocalNbr { int jj; Eigen::Matrix<Scalar, 20, 20> J_vi_jj; };
        std::vector<std::vector<LocalNbr>> nbr_v(Lv);
        std::vector<std::vector<int>> touched_sites(Lv);
        std::vector<uint8_t> local_unc(Lv, 0);
        std::vector<uint8_t> local_skip_bridge(Lv, 0);
        for (size_t vi = 0; vi < Lv; ++vi) {
            size_t g = valid[vi];
            touched_sites[vi].push_back(static_cast<int>(vi));
            for (const auto& nb : adj[g]) {
                int vj = g2v[static_cast<size_t>(nb.nbr)];
                if (vj >= 0) {
                    nbr_v[vi].push_back({vj, nb.J_self_nbr});
                    touched_sites[vi].push_back(vj);
                }
            }
            if (nbr_v[vi].empty()) local_unc[vi] = 1;
            bool watched = (watch_slot_by_v != nullptr && (*watch_slot_by_v)[vi] >= 0);
            if (!watched && pre.is_pure_r3_static[g]) {
                local_skip_bridge[vi] = 1;
            }
        }

        struct SiteCache {
            int cx = 0;
            int cy = 0;
            std::vector<int> ns;
            std::vector<double> cdf;
            double cdf0 = 1.0;
            int ns0 = 0;
            Eigen::MatrixXd R;
            std::vector<Eigen::VectorXd> u_vecs;
        };
        std::vector<SiteCache> caches(Lv);
        Vector61Codon tmp(K), Pcol(K);
        double ll_pair = 0.0;

        for (size_t vi = 0; vi < Lv; ++vi) {
            const size_t g = valid[vi];
            const int cx = cx_v[vi];
            const int cy = cy_v[vi];
            if (pre.eigs0[g].is_reversible) {
                tmp = pre.eigs0[g].V_pi.col(cy);
                tmp.array() *= (pre.eigs0[g].eigenvalues * T).array().exp();
                Pcol.noalias() = pre.eigs0[g].U_pi * tmp;
                double p_ab = std::max<double>(0.0, Pcol(cx));
                ll_pair += std::log(std::max<double>(p_ab, 1e-300));
            } else {
                Matrix61Codon Pmat = pre.eigs0[g].transition_matrix(T);
                ll_pair += std::log(std::max<double>(Pmat(cx, cy), 1e-300));
            }

            if (local_skip_bridge[vi]) {
                continue;
            }

            const auto& Q0 = pre.Q0_b[g];
            double max_diag = 0.0;
            for (int c = 0; c < K; ++c) max_diag = std::max(max_diag, -Q0(c, c));
            double mu = std::max(1.05 * max_diag, 1e-6);
            Eigen::MatrixXd R = Eigen::MatrixXd::Identity(K, K) + Q0 / mu;
            for (int r = 0; r < K; ++r) {
                double rs = 0.0;
                for (int c = 0; c < K; ++c) {
                    if (R(r, c) < 0.0) R(r, c) = 0.0;
                    rs += R(r, c);
                }
                if (rs > 0.0) R.row(r) /= rs;
            }
            double muT = mu * T;
            int uncapped = std::max(16, static_cast<int>(std::ceil(muT + 12.0 * std::sqrt(muT + 1.0))) + 8);
            int n_steps = std::min(384, uncapped);
            if (uncapped > 384) ++out.n_trunc;

            double lmuT = std::log(std::max(muT, 1e-300));
            std::vector<double> log_pois(static_cast<size_t>(n_steps));
            double ret_mass = 0.0;
            for (int k = 0; k < n_steps; ++k) {
                double lp = (k == 0) ? (-muT) : (-muT + static_cast<double>(k) * lmuT - std::lgamma(static_cast<double>(k) + 1.0));
                log_pois[static_cast<size_t>(k)] = lp;
                ret_mass += std::exp(std::min(lp, 0.0));
            }
            out.max_omit = std::max(out.max_omit, std::max(0.0, 1.0 - ret_mass));

            std::vector<Eigen::VectorXd> u_vecs(static_cast<size_t>(n_steps), Eigen::VectorXd::Zero(K));
            u_vecs[0](cy) = 1.0;
            for (int n = 1; n < n_steps; ++n) {
                u_vecs[static_cast<size_t>(n)].noalias() = R * u_vecs[static_cast<size_t>(n - 1)];
            }

            SiteCache sc;
            sc.cx = cx;
            sc.cy = cy;
            std::vector<double> lts;
            for (int n = 0; n < n_steps; ++n) {
                double ua = u_vecs[static_cast<size_t>(n)](cx);
                if (ua > 1e-300) {
                    sc.ns.push_back(n);
                    lts.push_back(log_pois[static_cast<size_t>(n)] + std::log(ua));
                }
            }
            if (sc.ns.empty()) {
                sc.ns = {0};
                sc.cdf = {1.0};
                sc.cdf0 = 1.0;
                sc.ns0 = 0;
                sc.u_vecs.push_back(std::move(u_vecs[0]));
            } else {
                double mx_l = *std::max_element(lts.begin(), lts.end());
                double ps = 0.0;
                sc.cdf.resize(lts.size());
                for (size_t k = 0; k < lts.size(); ++k) {
                    sc.cdf[k] = std::exp(lts[k] - mx_l);
                    ps += sc.cdf[k];
                }
                double run = 0.0;
                for (size_t k = 0; k < sc.cdf.size(); ++k) {
                    run += sc.cdf[k] / ps;
                    sc.cdf[k] = run;
                }
                sc.cdf.back() = 1.0;
                sc.cdf0 = sc.cdf[0];
                sc.ns0 = sc.ns[0];
                int max_nz = sc.ns.back();
                sc.u_vecs.reserve(static_cast<size_t>(max_nz + 1));
                for (int n = 0; n <= max_nz; ++n) sc.u_vecs.push_back(std::move(u_vecs[static_cast<size_t>(n)]));
            }
            sc.R = std::move(R);
            caches[vi] = std::move(sc);
        }
        out.ll_cond = ll_pair;

        std::vector<int> aa_init(Lv);
        std::vector<Eigen::Matrix<double, 20, 1>> w_loc_init(Lv);
        std::vector<double> site_dlam_init(Lv, 0.0);
        for (size_t vi = 0; vi < Lv; ++vi) {
            aa_init[vi] = code_struct.codon_aa_idx[static_cast<size_t>(cx_v[vi])];
        }
        double dlam_init = 0.0;
        for (size_t vi = 0; vi < Lv; ++vi) {
            if (local_skip_bridge[vi]) {
                site_dlam_init[vi] = 0.0;
                continue;
            }
            const size_t g = valid[vi];
            w_loc_init[vi] = land.w_r4_unary.row(static_cast<Eigen::Index>(g)).transpose();
            for (const auto& nb : nbr_v[vi]) {
                w_loc_init[vi].noalias() += nb.J_vi_jj.col(aa_init[static_cast<size_t>(nb.jj)]);
            }
            if (pre.is_uncoupled[g]) {
                site_dlam_init[vi] = pre.static_dlam_uncoupled[g][static_cast<size_t>(cx_v[vi])];
            } else {
                const int ao = aa_init[vi];
                const double ao_ao = land.alpha_r3[g] * land.omega_r3[g];
                double acc = 0.0;
                for (int b = 0; b < 20; ++b) {
                    double de = w_loc_init[vi](b) - w_loc_init[vi](ao);
                    double dphi = phi_cap(de, land.m_max) - pre.phi_dw0_all[g][static_cast<size_t>(ao)][static_cast<size_t>(b)];
                    acc += pre.q_nsyn_aa[static_cast<size_t>(cx_v[vi])][static_cast<size_t>(b)] * dphi;
                }
                site_dlam_init[vi] = ao_ao * acc;
            }
            dlam_init += site_dlam_init[vi];
        }

        std::mt19937_64 rng_hs(rng_seed);
        auto rand01 = [&]() -> double {
            return static_cast<double>(rng_hs() >> 11) * 0x1.0p-53;
        };

        struct JumpEv { double t; int si; int co; int cn; };
        std::vector<JumpEv> jmps;
        out.lws.assign(static_cast<size_t>(n_bridges), 0.0);
        if (n_watch > 0 && watch_slot_by_v != nullptr) {
            out.last_aa_jump_t.assign(static_cast<size_t>(n_bridges), std::vector<double>(n_watch, -1.0));
        }

        std::vector<int> c_cur(Lv), aa_cur(Lv);
        std::vector<Eigen::Matrix<double, 20, 1>> w_loc(Lv);
        std::vector<double> site_dlam(Lv);
        std::vector<double> ts_buf;
        double cdf_c[64];

        for (int m = 0; m < n_bridges; ++m) {
            jmps.clear();
            for (size_t vi = 0; vi < Lv; ++vi) {
                if (local_skip_bridge[vi]) continue;
                const auto& sc = caches[vi];
                double u_draw = rand01();
                int n = 0;
                if (u_draw < sc.cdf0) {
                    n = sc.ns0;
                } else {
                    auto it = std::upper_bound(sc.cdf.begin(), sc.cdf.end(), u_draw);
                    size_t pos = static_cast<size_t>(std::distance(sc.cdf.begin(), it));
                    if (pos >= sc.ns.size()) pos = sc.ns.size() - 1;
                    n = sc.ns[pos];
                }
                if (n <= 0) continue;
                ts_buf.resize(static_cast<size_t>(n));
                for (int k = 0; k < n; ++k) ts_buf[static_cast<size_t>(k)] = rand01() * T;
                std::sort(ts_buf.begin(), ts_buf.end());

                int c_prev = sc.cx;
                for (int sm = 1; sm < n; ++sm) {
                    const auto& urem = sc.u_vecs[static_cast<size_t>(n - sm)];
                    double ws = 0.0;
                    for (int c = 0; c < K; ++c) {
                        ws += sc.R(c_prev, c) * urem(c);
                        cdf_c[c] = ws;
                    }
                    if (ws <= 0.0) {
                        ws = 0.0;
                        for (int c = 0; c < K; ++c) {
                            ws += sc.R(c_prev, c);
                            cdf_c[c] = ws;
                        }
                    }
                    int c_nxt = K - 1;
                    if (ws > 0.0) {
                        double target = rand01() * ws;
                        auto it_c = std::lower_bound(cdf_c, cdf_c + K, target);
                        c_nxt = static_cast<int>(std::min<std::ptrdiff_t>(K - 1, it_c - cdf_c));
                    }
                    if (c_nxt != c_prev) {
                        jmps.push_back({ts_buf[static_cast<size_t>(sm - 1)], static_cast<int>(vi), c_prev, c_nxt});
                    }
                    c_prev = c_nxt;
                }
                if (sc.cy != c_prev) {
                    jmps.push_back({ts_buf[static_cast<size_t>(n - 1)], static_cast<int>(vi), c_prev, sc.cy});
                }
            }
            std::sort(jmps.begin(), jmps.end(), [](const JumpEv& a, const JumpEv& b) { return a.t < b.t; });

            c_cur = cx_v;
            aa_cur = aa_init;
            w_loc = w_loc_init;
            site_dlam = site_dlam_init;
            double dlam = dlam_init;
            double lw = 0.0;
            double t_prev = 0.0;

            for (const auto& jv : jmps) {
                if (jv.t > t_prev) {
                    lw -= (jv.t - t_prev) * dlam;
                }
                t_prev = jv.t;
                const size_t si = static_cast<size_t>(jv.si);
                const size_t gs = valid[si];
                const int ao = code_struct.codon_aa_idx[static_cast<size_t>(jv.co)];
                const int an = code_struct.codon_aa_idx[static_cast<size_t>(jv.cn)];
                c_cur[si] = jv.cn;

                auto eval_site_dlam_cur = [&](size_t tvi) -> double {
                    const size_t tg = valid[tvi];
                    const int a_t = aa_cur[tvi];
                    const double ao_tg = land.alpha_r3[tg] * land.omega_r3[tg];
                    double acc = 0.0;
                    for (int b = 0; b < 20; ++b) {
                        double de = w_loc[tvi](b) - w_loc[tvi](a_t);
                        double dphi = phi_cap(de, land.m_max) - pre.phi_dw0_all[tg][static_cast<size_t>(a_t)][static_cast<size_t>(b)];
                        acc += pre.q_nsyn_aa[static_cast<size_t>(c_cur[tvi])][static_cast<size_t>(b)] * dphi;
                    }
                    return ao_tg * acc;
                };

                if (ao == an) {
                    double new_sd = pre.is_uncoupled[gs]
                        ? pre.static_dlam_uncoupled[gs][static_cast<size_t>(jv.cn)]
                        : eval_site_dlam_cur(si);
                    dlam += new_sd - site_dlam[si];
                    site_dlam[si] = new_sd;
                } else {
                    if (n_watch > 0 && watch_slot_by_v != nullptr) {
                        int ws_idx = (*watch_slot_by_v)[si];
                        if (ws_idx >= 0) {
                            out.last_aa_jump_t[static_cast<size_t>(m)][static_cast<size_t>(ws_idx)] = jv.t;
                        }
                    }
                    double de_j = w_loc[si](an) - w_loc[si](ao);
                    double dw0_j = pre.w0_shifted[gs](an) - pre.w0_shifted[gs](ao);
                    lw += log_phi_cap(de_j, land.m_max) - log_phi_cap(dw0_j, land.m_max);
                    aa_cur[si] = an;
                    if (local_unc[si]) {
                        double new_sd = pre.is_uncoupled[gs]
                            ? pre.static_dlam_uncoupled[gs][static_cast<size_t>(jv.cn)]
                            : eval_site_dlam_cur(si);
                        dlam += new_sd - site_dlam[si];
                        site_dlam[si] = new_sd;
                    } else {
                        for (const auto& nb : nbr_v[si]) {
                            w_loc[static_cast<size_t>(nb.jj)].noalias() +=
                                (nb.J_vi_jj.row(an) - nb.J_vi_jj.row(ao)).transpose();
                        }
                        for (int tvi_int : touched_sites[si]) {
                            size_t tvi = static_cast<size_t>(tvi_int);
                            double new_sd = eval_site_dlam_cur(tvi);
                            dlam += new_sd - site_dlam[tvi];
                            site_dlam[tvi] = new_sd;
                        }
                    }
                }
            }
            if (T > t_prev) {
                lw -= (T - t_prev) * dlam;
            }
            if (check_dlam_drift) {
                double exact_dlam = 0.0;
                for (size_t tvi = 0; tvi < Lv; ++tvi) {
                    if (local_skip_bridge[tvi]) continue;
                    const size_t tg = valid[tvi];
                    const int a_t = aa_cur[tvi];
                    const double ao_tg = land.alpha_r3[tg] * land.omega_r3[tg];
                    double acc = 0.0;
                    for (int b = 0; b < 20; ++b) {
                        double de = w_loc[tvi](b) - w_loc[tvi](a_t);
                        double dphi = phi_cap(de, land.m_max) - pre.phi_dw0_all[tg][static_cast<size_t>(a_t)][static_cast<size_t>(b)];
                        acc += pre.q_nsyn_aa[static_cast<size_t>(c_cur[tvi])][static_cast<size_t>(b)] * dphi;
                    }
                    exact_dlam += ao_tg * acc;
                }
                out.max_drift = std::max(out.max_drift, std::abs(dlam - exact_dlam));
            }
            out.lws[static_cast<size_t>(m)] = lw;
        }

        const double lse = epistatic_detail::log_sum_exp(out.lws);
        out.d_est = lse - std::log(static_cast<double>(n_bridges));
        double sum_w2 = 0.0, var_sum = 0.0;
        const double inv_m = 1.0 / static_cast<double>(n_bridges);
        for (double lw_m : out.lws) {
            double wn = std::exp(lw_m - lse);
            sum_w2 += wn * wn;
            double diff = wn - inv_m;
            var_sum += diff * diff;
        }
        out.ess = 1.0 / std::max(sum_w2, 1e-300);
        out.var_est = var_sum;
        return out;
    }

    /**
     * Evaluate OpenMP 61-state MultiHit Hobolth-Stone uniformization bridge path integral across
     * distance-stratified upper-triangle tip pairs, with exact 1-body decomposition, stratum ESS & W_cherry.
     */
    static HobolthStoneResult eval_hobolth_stone_sparsej(
        const EpistaticBundle& bundle,
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        Scalar c_tree,
        int n_bridges = 64,
        bool check_dlam_drift = false
    ) {
        if (n_bridges < 0) {
            throw std::invalid_argument("eval_hobolth_stone_sparsej: n_bridges must be >= 0");
        }
        HobolthStoneResult res;
        res.n_bridges = n_bridges;
        if (n_bridges == 0) {
            res.status = "not_requested";
            return res;
        }

        const size_t N = bundle.N;
        const size_t L = bundle.L;
        const int K = code_struct.N;
        const std::vector<StratifiedTipPair> cherries = select_stratified_tip_pairs(bundle, static_cast<double>(c_tree));

        res.n_cherries = static_cast<int>(cherries.size());
        res.n_pairs_selected = res.n_cherries;
        {
            std::vector<uint8_t> seen_tip(N, 0);
            for (const auto& ch : cherries) {
                seen_tip[ch.ti] = 1;
                seen_tip[ch.tj] = 1;
                if (ch.is_true_sister) ++res.n_true_sister_pairs;
            }
            for (uint8_t v : seen_tip) if (v) ++res.n_unique_tips;
        }

        const HobolthStonePrecomp pre = build_hobolth_stone_precomp(code_struct, qmut, land, adj);
        const auto eigs_rho = epistatic_detail::build_all_site_eigs(
            code_struct, qmut, land.w_r4_unary, land.alpha_r3, land.omega_r3, land.m_max
        );
        const auto eigs_med = epistatic_detail::build_all_site_eigs(
            code_struct, qmut, land.w_eff_medoid, land.alpha_r3, land.omega_r3, land.m_max
        );

        struct PairOut {
            bool contributed = false;
            int stratum = 0;
            size_t Lv = 0;
            size_t deleted = 0;
            double ll_cond = 0.0;
            double d_est = 0.0;
            double onebody_rho_delta = 0.0;
            double onebody_med_delta = 0.0;
            double ess = 0.0;
            double var_est = 0.0;
            int n_trunc = 0;
            double max_omit = 0.0;
            double max_drift = 0.0;
        };
        const size_t n_pairs = cherries.size();
        std::vector<PairOut> pair_outs(n_pairs);

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) if(n_pairs >= 2)
        #endif
        for (int64_t pi = 0; pi < static_cast<int64_t>(n_pairs); ++pi) {
            const auto& ch = cherries[static_cast<size_t>(pi)];
            const double T = ch.T;
            std::vector<size_t> valid;
            for (size_t g = 0; g < L; ++g) {
                if (bundle.enc_codons[g][ch.ti] >= 0 && bundle.enc_codons[g][ch.tj] >= 0) {
                    valid.push_back(g);
                }
            }
            const size_t Lv = valid.size();
            PairOut pout;
            pout.stratum = ch.stratum;
            pout.Lv = Lv;
            pout.deleted = L - Lv;
            if (Lv == 0) {
                pair_outs[static_cast<size_t>(pi)] = pout;
                continue;
            }
            pout.contributed = true;

            std::vector<int> cx_v(Lv), cy_v(Lv);
            for (size_t vi = 0; vi < Lv; ++vi) {
                cx_v[vi] = bundle.enc_codons[valid[vi]][ch.ti];
                cy_v[vi] = bundle.enc_codons[valid[vi]][ch.tj];
            }

            Vector61Codon tmp(K), Pcol(K);
            auto log_p_eig = [&](const HyphAeonSiteEigen& eg, int cx, int cy) -> double {
                if (!eg.is_reversible) {
                    Matrix61Codon Pmat = eg.transition_matrix(T);
                    return std::log(std::max<double>(Pmat(cx, cy), 1e-300));
                }
                tmp = eg.V_pi.col(cy);
                tmp.array() *= (eg.eigenvalues * T).array().exp();
                Pcol.noalias() = eg.U_pi * tmp;
                return std::log(std::max<double>(std::max<double>(0.0, Pcol(cx)), 1e-300));
            };
            for (size_t vi = 0; vi < Lv; ++vi) {
                const size_t g = valid[vi];
                double ll0 = log_p_eig(pre.eigs0[g], cx_v[vi], cy_v[vi]);
                double ll_rho = log_p_eig(eigs_rho[g], cx_v[vi], cy_v[vi]);
                double ll_med = log_p_eig(eigs_med[g], cx_v[vi], cy_v[vi]);
                pout.onebody_rho_delta += (ll_rho - ll0);
                pout.onebody_med_delta += (ll_med - ll0);
            }

            const PairBridgeEval pev = eval_pair_hobolth_stone_bridges(
                pre, code_struct, land, adj, valid, cx_v, cy_v, T, n_bridges,
                2027ULL + static_cast<uint64_t>(pi) * 0x9E3779B97F4A7C15ULL,
                check_dlam_drift
            );
            pout.ll_cond = pev.ll_cond;
            pout.d_est = pev.d_est;
            pout.ess = pev.ess;
            pout.var_est = pev.var_est;
            pout.n_trunc = pev.n_trunc;
            pout.max_omit = pev.max_omit;
            pout.max_drift = pev.max_drift;
            pair_outs[static_cast<size_t>(pi)] = std::move(pout);
        }

        double ll_r3_cond = 0.0, delta_tot = 0.0, var_tot = 0.0;
        double rho_tot = 0.0, med_tot = 0.0;
        std::vector<double> ess_list;
        HobolthStoneStratumDiag* strat_ptrs[3] = {&res.shallow, &res.medium, &res.deep};
        for (int s = 0; s < 3; ++s) {
            strat_ptrs[s]->min_ess = std::numeric_limits<double>::infinity();
        }

        for (const auto& po : pair_outs) {
            res.n_sites_deleted_missing += po.deleted;
            res.n_truncated_site_caches += po.n_trunc;
            res.max_omitted_poisson_mass = std::max(res.max_omitted_poisson_mass, po.max_omit);
            res.max_dlam_drift = std::max(res.max_dlam_drift, po.max_drift);
            if (po.contributed) {
                ++res.n_pairs_contributing;
                res.n_cherry_codon_obs += po.Lv;
                ll_r3_cond += po.ll_cond;
                delta_tot += po.d_est;
                rho_tot += po.onebody_rho_delta;
                med_tot += po.onebody_med_delta;
                var_tot += po.var_est;
                ess_list.push_back(po.ess);

                HobolthStoneStratumDiag& sd = *strat_ptrs[std::clamp(po.stratum, 0, 2)];
                ++sd.n_pairs;
                sd.mean_ess += po.ess;
                sd.min_ess = std::min(sd.min_ess, po.ess);
                sd.delta_nats += po.d_est;
                sd.pure_dynamic_delta_nats += (po.d_est - po.onebody_rho_delta);
            }
        }
        for (int s = 0; s < 3; ++s) {
            if (strat_ptrs[s]->n_pairs > 0) {
                strat_ptrs[s]->mean_ess /= static_cast<double>(strat_ptrs[s]->n_pairs);
            } else {
                strat_ptrs[s]->min_ess = 0.0;
            }
        }

        const CherryChimeraSummary w_sum = compute_cherry_chimera_work(bundle, land, cherries);
        res.n_double_var_coupled_cherry_events = w_sum.n_sampled_events;
        res.mean_cherry_chimera_work_W = w_sum.sampled_mean_W;
        res.n_true_sister_double_var_events = w_sum.n_sister_events;
        res.true_sister_cherry_chimera_work_W = w_sum.sister_mean_W;

        if (res.n_cherry_codon_obs == 0 || ess_list.empty()) {
            res.status = "no_observations";
            return res;
        }
        res.status = "ok";
        res.r3_cherry_cond_ll_per_codon = ll_r3_cond / static_cast<double>(res.n_cherry_codon_obs);
        res.r4_hobolth_stone_delta_total_nats = delta_tot;
        res.r4_hobolth_stone_delta_se_nats = std::sqrt(std::max(var_tot, 0.0));
        res.r4_hobolth_stone_delta_per_codon = delta_tot / static_cast<double>(res.n_cherry_codon_obs);
        res.r4_cherry_cond_ll_per_codon = (ll_r3_cond + delta_tot) / static_cast<double>(res.n_cherry_codon_obs);
        res.onebody_mf_rho_delta_nats = rho_tot;
        res.onebody_medoid_delta_nats = med_tot;
        res.pure_dynamic_epistasis_delta_nats = delta_tot - rho_tot;
        res.pure_dynamic_over_medoid_delta_nats = delta_tot - med_tot;

        std::sort(ess_list.begin(), ess_list.end());
        double ess_sum = std::accumulate(ess_list.begin(), ess_list.end(), 0.0);
        res.mean_ESS = ess_sum / static_cast<double>(ess_list.size());
        res.min_ESS = ess_list.front();
        const size_t mid = ess_list.size() / 2;
        res.median_ESS = (ess_list.size() % 2 == 1)
            ? ess_list[mid]
            : 0.5 * (ess_list[mid - 1] + ess_list[mid]);
        return res;
    }

    /**
     * Exact O(N * L) sitewise effective tree depth T_eff[i] computed directly on `bundle.tree`.
     * Sums branch lengths of edges separating valid non-gap leaves (0.0 when < 2 valid leaves).
     */
    static std::vector<double> compute_site_teff_from_tree(const EpistaticBundle& bundle) {
        const size_t L = bundle.L;
        const size_t n_nodes = bundle.tree.nodes.size();
        std::vector<double> teff(L, 0.0);
        if (bundle.N <= 1 || n_nodes == 0) return teff;

        for (size_t i = 0; i < L; ++i) {
            int n_valid = 0;
            for (size_t u = 0; u < n_nodes; ++u) {
                const auto& nd = bundle.tree.nodes[u];
                if (nd.is_leaf || nd.children.empty()) {
                    int tidx = bundle.leaf_taxon_for_node[u];
                    if (tidx >= 0 && bundle.enc_codons[i][static_cast<size_t>(tidx)] >= 0) {
                        ++n_valid;
                    }
                }
            }
            if (n_valid < 2) {
                teff[i] = 0.0;
                continue;
            }
            std::vector<int> sub_cnt(n_nodes, 0);
            double t_sum = 0.0;
            for (int uid : bundle.tree.post_order) {
                const size_t u = static_cast<size_t>(uid);
                const auto& nd = bundle.tree.nodes[u];
                if (nd.is_leaf || nd.children.empty()) {
                    int tidx = bundle.leaf_taxon_for_node[u];
                    if (tidx >= 0 && bundle.enc_codons[i][static_cast<size_t>(tidx)] >= 0) {
                        sub_cnt[u] = 1;
                    }
                } else {
                    int s = 0;
                    for (int cid : nd.children) {
                        const size_t c = static_cast<size_t>(cid);
                        int sc = sub_cnt[c];
                        s += sc;
                        if (sc > 0 && sc < n_valid) {
                            t_sum += std::max(0.0, bundle.tree.nodes[c].branch_length);
                        }
                    }
                    sub_cnt[u] = s;
                }
            }
            teff[i] = t_sum;
        }
        return teff;
    }

    /**
     * Non-neural Empirical-Bayes Dirichlet-shrunk log-fitness matrix w_EB [L x 20] (Addendum §4).
     * Combines all-leaf ACL empirical counts (weighted by T_eff) with K=4 ESM-2 prior w_esm.
     */
    static Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> build_eb_dirichlet_w_site(
        const EpistaticBundle& bundle,
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const LandscapePriors& land,
        const std::vector<double>* teff_override = nullptr
    ) {
        const size_t L = bundle.L;
        const size_t N = bundle.N;
        const int K = code_struct.N;
        Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> w_eb(static_cast<Eigen::Index>(L), 20);
        if (L == 0) return w_eb;

        std::array<double, 20> pi_aa{};
        pi_aa.fill(0.0);
        for (int c = 0; c < K; ++c) {
            int8_t a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
            if (a >= 0 && a < 20) pi_aa[static_cast<size_t>(a)] += static_cast<double>(qmut.pi_cf(c));
        }
        std::array<double, 20> log_pi_aa{};
        for (int a = 0; a < 20; ++a) {
            log_pi_aa[static_cast<size_t>(a)] = std::log(std::max(pi_aa[static_cast<size_t>(a)], 1e-12));
        }

        std::vector<std::vector<uint8_t>> valid_mask(L, std::vector<uint8_t>(N, 0));
        for (size_t i = 0; i < L; ++i) {
            for (size_t t = 0; t < N; ++t) {
                valid_mask[i][t] = (bundle.enc_codons[i][t] >= 0) ? 1 : 0;
            }
        }
        const auto acl_w = core::hyphaeon_sel::compute_site_acl_tree_weights(
            bundle.dist_mat, valid_mask, 0.02, &bundle.enc_tcag
        );
        const std::vector<double> teff = (teff_override != nullptr)
            ? *teff_override
            : compute_site_teff_from_tree(bundle);

        const double beta_0 = static_cast<double>(land.calib.beta_0);
        constexpr double gamma_eb = 1.0;
        constexpr double tau_eb = 0.01832;
        constexpr double alpha_eb = 14.51;

        for (size_t i = 0; i < L; ++i) {
            const Eigen::Index ei = static_cast<Eigen::Index>(i);
            std::array<double, 20> w_esm_i{};
            double mean_esm = 0.0;
            for (int a = 0; a < 20; ++a) {
                w_esm_i[static_cast<size_t>(a)] = static_cast<double>(land.w_esm(ei, a));
                mean_esm += w_esm_i[static_cast<size_t>(a)];
            }
            mean_esm /= 20.0;
            for (int a = 0; a < 20; ++a) w_esm_i[static_cast<size_t>(a)] -= mean_esm;

            std::array<double, 20> lp0{};
            double max_lp0 = -std::numeric_limits<double>::infinity();
            for (int a = 0; a < 20; ++a) {
                double v = log_pi_aa[static_cast<size_t>(a)] + beta_0 * w_esm_i[static_cast<size_t>(a)];
                lp0[static_cast<size_t>(a)] = v;
                if (v > max_lp0) max_lp0 = v;
            }
            std::array<double, 20> p0{};
            double sp0 = 0.0;
            for (int a = 0; a < 20; ++a) {
                p0[static_cast<size_t>(a)] = std::exp(lp0[static_cast<size_t>(a)] - max_lp0);
                sp0 += p0[static_cast<size_t>(a)];
            }
            for (int a = 0; a < 20; ++a) p0[static_cast<size_t>(a)] /= std::max(sp0, 1e-300);

            std::array<double, 20> p_acl{};
            p_acl.fill(0.0);
            for (size_t t = 0; t < N; ++t) {
                if (bundle.enc_codons[i][t] >= 0) {
                    int8_t a = bundle.enc_aas[i][t];
                    if (a >= 0 && a < 20) p_acl[static_cast<size_t>(a)] += acl_w[i][t];
                }
            }
            double s_acl = std::accumulate(p_acl.begin(), p_acl.end(), 0.0);
            double T_i = (i < teff.size()) ? std::max(0.0, teff[i]) : 0.0;
            if (s_acl > 1e-12) {
                for (int a = 0; a < 20; ++a) p_acl[static_cast<size_t>(a)] /= s_acl;
            } else {
                p_acl = p0;
                T_i = 0.0;
            }

            const double denom = std::max(T_i + alpha_eb, 1e-30);
            std::array<double, 20> ell{};
            double mean_ell = 0.0;
            for (int a = 0; a < 20; ++a) {
                double p_post = std::max(T_i * p_acl[static_cast<size_t>(a)] + alpha_eb * p0[static_cast<size_t>(a)], 1e-30) / denom;
                double v = std::log(p_post) - log_pi_aa[static_cast<size_t>(a)];
                ell[static_cast<size_t>(a)] = v;
                mean_ell += v;
            }
            mean_ell /= 20.0;
            for (int a = 0; a < 20; ++a) ell[static_cast<size_t>(a)] -= mean_ell;

            const double eta_i = (T_i > 0.0) ? (T_i / (T_i + tau_eb)) : 0.0;
            std::array<double, 20> wt{};
            double mean_wt = 0.0;
            for (int a = 0; a < 20; ++a) {
                double b0w = beta_0 * w_esm_i[static_cast<size_t>(a)];
                double v = b0w + eta_i * (gamma_eb * ell[static_cast<size_t>(a)] - b0w);
                wt[static_cast<size_t>(a)] = v;
                mean_wt += v;
            }
            mean_wt /= 20.0;
            for (int a = 0; a < 20; ++a) {
                w_eb(ei, a) = static_cast<Scalar>(wt[static_cast<size_t>(a)] - mean_wt);
            }
        }
        return w_eb;
    }

    /**
     * Evaluate evolutionary ladder Rung 0 -> Rung 4 Sparse-J under Report v2 diagnostic contracts.
     */
    static LadderResult evaluate_ladder(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const EpistaticAdjacency& adj,
        const EpistaticConfig& cfg,
        double* out_rung0_to_2_sec = nullptr,
        double* out_rung3_sec = nullptr,
        double* out_rung4_sec = nullptr
    ) {
        const auto t_r02_start = std::chrono::steady_clock::now();
        const size_t L = bundle.L;
        LadderResult out;
        out.L = L;
        out.N = bundle.N;
        out.n_obs = bundle.n_obs;

        // Preflight conflict check
        {
            auto eig_chk = epistatic_detail::build_r0_eigen(code_struct, qmut, std::max<Scalar>(land.calib.omega_0, 0.05));
            auto lls_chk = epistatic_detail::eval_all_site_lls_given_eigs(bundle, std::vector<HyphAeonSiteEigen>(L, eig_chk), std::max<Scalar>(land.calib.c_0, 0.05));
            Scalar ll_chk = epistatic_detail::sum_site_lls(lls_chk);
            if (!std::isfinite(ll_chk)) {
                throw std::runtime_error("Alignment has -inf log-likelihood on tree (zero-length branch state conflict)");
            }
        }

        // 1. Rung 0: MG94 + Empirical CF3x4 + MultiHit (2 params: log c_tree, log omega_0)
        {
            auto obj_r0 = [&](const std::array<Scalar, 2>& th) -> Scalar {
                Scalar c = std::exp(th[0]);
                Scalar om = std::exp(th[1]);
                auto eig = epistatic_detail::build_r0_eigen(code_struct, qmut, om);
                Scalar sum = 0.0;
                #ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic) reduction(+:sum) if(L >= 16)
                #endif
                for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
                    Scalar sll = epistatic_detail::eval_site_felsenstein_f64(bundle, static_cast<size_t>(ii), eig, c);
                    sum += sll;
                }
                return std::isfinite(sum) ? -sum : 1e30;
            };
            std::array<Scalar, 2> x0 = {
                std::log(std::max<Scalar>(land.calib.c_0, 0.05)),
                std::log(std::max<Scalar>(land.calib.omega_0, 0.05))
            };
            std::array<Scalar, 2> lb = {std::log(1e-3), std::log(1e-4)};
            std::array<Scalar, 2> ub = {std::log(100.0), std::log(50.0)};
            auto pt = hyphy::opt::NelderMeadND<2>::minimize(obj_r0, x0, lb, ub, 1e-4, 300);
            pt = hyphy::opt::NelderMeadND<2>::minimize(obj_r0, pt.x, lb, ub, 1e-5, 200);
            if (!pt.converged && !cfg.allow_unconverged) {
                throw std::runtime_error("Rung0_MG94_CF3x4_MultiHit optimizer did not converge");
            }
            out.r0_status = pt.converged ? "converged" : "unconverged_warning";
            out.c_r0 = std::exp(pt.x[0]);
            out.omega_r0 = std::exp(pt.x[1]);
            out.ll_r0 = -pt.f;
            out.r0_nit = pt.iterations;
        }

        // 2. Rung 1: Sitewise FEL (optional)
        if (cfg.run_fel) {
            out.has_fel = true;
            Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> zmat =
                Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor>::Zero(static_cast<Eigen::Index>(L), 20);
            out.fel = fit_sitewise_rates(bundle, code_struct, qmut, zmat, out.c_r0, land.m_max, true);
        }

        // 3. Rung 2a: + K=4 Dispersed ESM-2 Prior via LBFGSpp (L-BFGS-B) + Nelder-Mead fallback
        {
            std::vector<Scalar> ones_L(L, 1.0);
            auto obj_r2a = [&](const std::array<Scalar, 3>& th) -> Scalar {
                Scalar c = std::exp(th[0]);
                Scalar beta = std::exp(th[1]);
                Scalar om = std::exp(th[2]);
                std::vector<Scalar> oms(L, om);
                auto eigs = epistatic_detail::build_all_site_eigs(
                    code_struct, qmut, beta * land.w_esm, ones_L, oms, land.m_max
                );
                Scalar sum = epistatic_detail::sum_site_lls(
                    epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs, c)
                );
                return std::isfinite(sum) ? -sum : 1e30;
            };
            const std::array<Scalar, 3> lb_arr = {std::log(1e-3), std::log(1e-4), std::log(1e-4)};
            const std::array<Scalar, 3> ub_arr = {std::log(100.0), std::log(20.0), std::log(50.0)};
            Eigen::VectorXd lb(3), ub(3);
            for (int k = 0; k < 3; ++k) {
                lb(k) = lb_arr[static_cast<size_t>(k)];
                ub(k) = ub_arr[static_cast<size_t>(k)];
            }

            std::vector<std::array<Scalar, 3>> init_probes = {
                {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(std::max<Scalar>(land.calib.beta_0, 0.05)), std::log(std::max<Scalar>(out.omega_r0, 0.05))},
                {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(2.5),  std::log(0.5)},
                {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(0.85), std::log(1.5)}
            };
            std::array<Scalar, 3> best_probe = init_probes[0];
            Scalar best_f = std::numeric_limits<Scalar>::infinity();
            for (const auto& pr : init_probes) {
                Scalar fval = obj_r2a(pr);
                if (fval < best_f) {
                    best_f = fval;
                    best_probe = pr;
                }
            }
            std::array<Scalar, 3> best_x = best_probe;

            auto obj_grad_r2a = [&](const Eigen::VectorXd& xv, Eigen::VectorXd& grad) -> Scalar {
                const Scalar eps_fd = 1e-6;
                const Scalar xc = std::clamp(xv(0), lb(0), ub(0));
                const Scalar xb = std::clamp(xv(1), lb(1), ub(1));
                const Scalar xo = std::clamp(xv(2), lb(2), ub(2));
                const Scalar c = std::exp(xc);
                const Scalar beta = std::exp(xb);
                const Scalar om = std::exp(xo);

                std::vector<Scalar> oms(L, om);
                std::vector<hyphy::core::SiteHyphAeonLinearSplit> splits0(L);
                std::vector<HyphAeonSiteEigen> eigs0(L);
                const auto w_scaled = (beta * land.w_esm).eval();
                #ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic) if(L >= 16)
                #endif
                for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
                    const size_t s = static_cast<size_t>(ii);
                    build_site_hyphaeon_linear_split(
                        code_struct, qmut, w_scaled.row(static_cast<Eigen::Index>(s)), land.m_max, splits0[s]
                    );
                    splits0[s].decompose_for_omega(om, eigs0[s]);
                }
                Scalar s0 = epistatic_detail::sum_site_lls(
                    epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs0, c)
                );
                Scalar f0 = std::isfinite(s0) ? -s0 : 1e30;
                if (f0 < best_f) {
                    best_f = f0;
                    best_x = {xc, xb, xo};
                }

                // Central FD on log c_tree reusing cached [L] eigs0
                Scalar xc_p = std::min(ub(0), xc + eps_fd);
                Scalar xc_m = std::max(lb(0), xc - eps_fd);
                Scalar sp_c = epistatic_detail::sum_site_lls(
                    epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs0, std::exp(xc_p))
                );
                Scalar sm_c = epistatic_detail::sum_site_lls(
                    epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs0, std::exp(xc_m))
                );
                Scalar fp_c = std::isfinite(sp_c) ? -sp_c : 1e30;
                Scalar fm_c = std::isfinite(sm_c) ? -sm_c : 1e30;
                grad(0) = (fp_c - fm_c) / std::max<Scalar>(xc_p - xc_m, 1e-12);

                // Forward (or backward at ub) FD on log beta
                bool fwd_b = (xb + eps_fd <= ub(1));
                Scalar xb_p = fwd_b ? (xb + eps_fd) : (xb - eps_fd);
                auto eigs_b = epistatic_detail::build_all_site_eigs(
                    code_struct, qmut, std::exp(xb_p) * land.w_esm, ones_L, oms, land.m_max
                );
                Scalar s_b = epistatic_detail::sum_site_lls(
                    epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs_b, c)
                );
                Scalar f_b = std::isfinite(s_b) ? -s_b : 1e30;
                if (f_b < best_f) {
                    best_f = f_b;
                    best_x = {xc, xb_p, xo};
                }
                grad(1) = fwd_b ? ((f_b - f0) / eps_fd) : ((f0 - f_b) / eps_fd);

                // Forward (or backward at ub) FD on log omega reusing splits0
                bool fwd_o = (xo + eps_fd <= ub(2));
                Scalar xo_p = fwd_o ? (xo + eps_fd) : (xo - eps_fd);
                const Scalar om_p = std::exp(xo_p);
                std::vector<HyphAeonSiteEigen> eigs_o(L);
                #ifdef _OPENMP
                #pragma omp parallel for schedule(dynamic) if(L >= 16)
                #endif
                for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
                    const size_t s = static_cast<size_t>(ii);
                    splits0[s].decompose_for_omega(om_p, eigs_o[s]);
                }
                Scalar s_o = epistatic_detail::sum_site_lls(
                    epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs_o, c)
                );
                Scalar f_o = std::isfinite(s_o) ? -s_o : 1e30;
                if (f_o < best_f) {
                    best_f = f_o;
                    best_x = {xc, xb, xo_p};
                }
                grad(2) = fwd_o ? ((f_o - f0) / eps_fd) : ((f0 - f_o) / eps_fd);
                return f0;
            };

            LBFGSpp::LBFGSBParam<Scalar> lparam;
            lparam.m = 6;
            lparam.epsilon = 1e-5;
            lparam.epsilon_rel = 1e-6;
            lparam.past = 3;
            lparam.delta = 1e-7;
            lparam.max_iterations = 80;
            LBFGSpp::LBFGSBSolver<Scalar> lsolver(lparam);

            Eigen::VectorXd x_lb(3);
            x_lb << best_probe[0], best_probe[1], best_probe[2];
            Scalar fx_lb = best_f;
            int lbfgs_nit = 0;
            bool lbfgs_ok = false;
            try {
                lbfgs_nit = lsolver.minimize(obj_grad_r2a, x_lb, fx_lb, lb, ub);
                if (std::isfinite(fx_lb) && fx_lb < 1e29) {
                    lbfgs_ok = true;
                    if (fx_lb < best_f) {
                        best_f = fx_lb;
                        best_x = {
                            std::clamp(x_lb(0), lb(0), ub(0)),
                            std::clamp(x_lb(1), lb(1), ub(1)),
                            std::clamp(x_lb(2), lb(2), ub(2))
                        };
                    }
                }
            } catch (...) {
                lbfgs_ok = false;
            }

            std::array<Scalar, 3> final_x = best_x;
            Scalar final_f = best_f;
            int final_nit = std::max(lbfgs_nit, 1);
            bool final_conv = lbfgs_ok;

            if (!lbfgs_ok || lbfgs_nit >= lparam.max_iterations) {
                auto pt_pol = hyphy::opt::NelderMeadND<3>::minimize(obj_r2a, best_x, lb_arr, ub_arr, 1e-5, 180);
                if (pt_pol.f < final_f) {
                    final_f = pt_pol.f;
                    final_x = pt_pol.x;
                }
                final_nit += pt_pol.iterations;
                final_conv = final_conv || pt_pol.converged || (best_f < 1e29);
                if (!pt_pol.converged && !lbfgs_ok) {
                    std::vector<std::array<Scalar, 3>> seeds = {
                        {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(0.85), std::log(1.5)},
                        {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(2.0),  std::log(0.6)},
                        {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(3.5),  std::log(0.4)},
                        {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(6.0),  std::log(0.3)},
                        {std::log(1.5),                               std::log(1.2),  std::log(1.8)},
                        {std::log(std::max<Scalar>(out.c_r0, 0.05)), std::log(0.5),  std::log(0.5)}
                    };
                    auto pt_fb = hyphy::opt::NelderMeadND<3>::minimize(obj_r2a, best_x, lb_arr, ub_arr, 1e-4, 300, seeds);
                    pt_fb = hyphy::opt::NelderMeadND<3>::minimize(obj_r2a, pt_fb.x, lb_arr, ub_arr, 1e-5, 250);
                    if (pt_fb.f < final_f) {
                        final_f = pt_fb.f;
                        final_x = pt_fb.x;
                    }
                    final_nit += pt_fb.iterations;
                    final_conv = pt_fb.converged;
                }
            }

            if (!final_conv && !cfg.allow_unconverged) {
                throw std::runtime_error("Rung2a_Dispersed_K4_ESM2 optimizer did not converge");
            }
            out.r2a_status = final_conv ? "converged" : "unconverged_warning";
            out.c_r2a = std::exp(final_x[0]);
            out.beta_r2a = std::exp(final_x[1]);
            out.omega_r2a = std::exp(final_x[2]);
            out.ll_r2a = -final_f;
            out.r2a_nit = final_nit;
        }

        // 4. Rung 2b: Sitewise ExcessFEL at (c_r2a, beta_r2a * w_esm)
        if (cfg.run_fel) {
            out.has_efel = true;
            Eigen::Matrix<Scalar, Eigen::Dynamic, 20, Eigen::RowMajor> bw = out.beta_r2a * land.w_esm;
            out.efel = fit_sitewise_rates(bundle, code_struct, qmut, bw, out.c_r2a, land.m_max, false);
        }

        // 4b. Rung 2c: Optional Non-Neural Empirical-Bayes Dirichlet Baseline (k=1 scalar c_tree)
        if (cfg.include_eb_baseline) {
            out.has_eb_dirichlet = true;
            auto w_eb = build_eb_dirichlet_w_site(bundle, code_struct, qmut, land);
            std::vector<Scalar> ones_L(L, 1.0);
            auto eigs_r2c = epistatic_detail::build_all_site_eigs(
                code_struct, qmut, w_eb, ones_L, ones_L, land.m_max
            );
            auto fit_r2c = epistatic_detail::fit_c_tree_brent(
                bundle, eigs_r2c, std::log(0.05), std::log(std::clamp<Scalar>(out.c_r0, 0.05, 20.0)), std::log(20.0)
            );
            if (!fit_r2c.converged && !cfg.allow_unconverged) {
                throw std::runtime_error("Rung2c_EB_Dirichlet optimizer did not converge");
            }
            out.r2c_status = fit_r2c.converged ? "converged" : "unconverged_warning";
            out.r2c_at_bounds = fit_r2c.at_bounds;
            out.c_r2c = fit_r2c.x_opt;
            out.ll_r2c = fit_r2c.ll_opt;
        }
        const auto t_r02_end = std::chrono::steady_clock::now();
        if (out_rung0_to_2_sec != nullptr) {
            *out_rung0_to_2_sec = std::chrono::duration<double>(t_r02_end - t_r02_start).count();
        }

        // 5. Rung 3: HyphAeon-Site (1 free scalar c_tree on pre-calibrated site eigensystems)
        const auto t_r3_start = std::chrono::steady_clock::now();
        {
            auto eigs_r3 = epistatic_detail::build_all_site_eigs(
                code_struct, qmut, land.w_r3, land.alpha_r3, land.omega_r3, land.m_max
            );
            auto fit_r3 = epistatic_detail::fit_c_tree_brent(
                bundle, eigs_r3, std::log(0.05), std::log(std::clamp<Scalar>(land.calib.c_tree, 0.05, 20.0)), std::log(20.0)
            );
            if (!fit_r3.converged && !cfg.allow_unconverged) {
                throw std::runtime_error("Rung3_HyphAeon_Site optimizer did not converge");
            }
            out.r3_status = fit_r3.converged ? "converged" : "unconverged_warning";
            out.r3_at_bounds = fit_r3.at_bounds;
            out.c_r3 = fit_r3.x_opt;
            out.site_lls_r3 = epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs_r3, out.c_r3);
            out.ll_r3 = epistatic_detail::sum_site_lls(out.site_lls_r3);
            for (Scalar om : land.omega_r3) if (om > 1.05) ++out.n_sites_omega_e_gt_1_05;
        }
        const auto t_r3_end = std::chrono::steady_clock::now();
        if (out_rung3_sec != nullptr) {
            *out_rung3_sec = std::chrono::duration<double>(t_r3_end - t_r3_start).count();
        }

        // 6. Rung 4: Medoid proxy c_r4 + Hobolth-Stone pair diagnostic at c_tree = c_r3
        const auto t_r4_start = std::chrono::steady_clock::now();
        {
            auto eigs_r4 = epistatic_detail::build_all_site_eigs(
                code_struct, qmut, land.w_eff_medoid, land.alpha_r3, land.omega_r3, land.m_max
            );
            auto fit_r4 = epistatic_detail::fit_c_tree_brent(
                bundle, eigs_r4, std::log(0.05), std::log(std::clamp<Scalar>(out.c_r3, 0.05, 20.0)), std::log(20.0)
            );
            out.r4_proxy_status = fit_r4.converged ? "converged" : "unconverged_warning";
            out.r4_at_bounds = fit_r4.at_bounds;
            out.c_r4 = fit_r4.x_opt;
            out.hobolth_stone = eval_hobolth_stone_sparsej(
                bundle, code_struct, qmut, land, adj, out.c_r3, cfg.n_bridges, false
            );
        }
        const auto t_r4_end = std::chrono::steady_clock::now();
        if (out_rung4_sec != nullptr) {
            *out_rung4_sec = std::chrono::duration<double>(t_r4_end - t_r4_start).count();
        }
        return out;
    }

    /**
     * Rooted unordered-plurality Fitch co-mutation + Fisher exact test across active Sparse-J edges,
     * optionally attaching per-edge one-body-invariant chimera work W_cherry.
     */
    static std::vector<EpistaticPairRow> extract_epistatic_pairs(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        const std::vector<int8_t>& ref_aa,
        const CherryChimeraSummary* opt_cherry = nullptr
    ) {
        const size_t L = bundle.L;
        const size_t n_nodes = bundle.tree.nodes.size();
        const int root_id = bundle.tree.root_id;

        // Precompute postorder & preorder node lists on bundle.tree
        std::vector<int> preorder;
        preorder.reserve(n_nodes);
        {
            std::vector<int> stack = {root_id};
            while (!stack.empty()) {
                int u = stack.back();
                stack.pop_back();
                preorder.push_back(u);
                const auto& ch = bundle.tree.nodes[static_cast<size_t>(u)].children;
                for (auto it = ch.rbegin(); it != ch.rend(); ++it) stack.push_back(*it);
            }
        }
        std::vector<int> branches;
        std::vector<int> node_to_bidx(n_nodes, -1);
        for (int u : preorder) {
            if (u != root_id) {
                node_to_bidx[static_cast<size_t>(u)] = static_cast<int>(branches.size());
                branches.push_back(u);
            }
        }
        const size_t B = branches.size();
        std::vector<int> parent_bidx(B, -1);
        for (size_t bi = 0; bi < B; ++bi) {
            int p = bundle.tree.nodes[static_cast<size_t>(branches[bi])].parent_id;
            if (p >= 0 && p != root_id) {
                parent_bidx[bi] = node_to_bidx[static_cast<size_t>(p)];
            }
        }

        constexpr uint32_t ALL_20 = (1U << 20) - 1U;
        std::vector<std::vector<uint8_t>> mut_mask(L, std::vector<uint8_t>(B, 0));

        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) if(L >= 8)
        #endif
        for (int64_t ii = 0; ii < static_cast<int64_t>(L); ++ii) {
            const size_t site = static_cast<size_t>(ii);
            std::vector<uint32_t> fsets(n_nodes, ALL_20);
            for (int u : bundle.tree.post_order) {
                const auto& nd = bundle.tree.nodes[static_cast<size_t>(u)];
                if (nd.is_leaf || nd.children.empty()) {
                    int tidx = bundle.leaf_taxon_for_node[static_cast<size_t>(u)];
                    if (tidx >= 0) {
                        int8_t aa = bundle.enc_aas[site][static_cast<size_t>(tidx)];
                        fsets[static_cast<size_t>(u)] = (aa >= 0 && aa < 20) ? (1U << static_cast<unsigned>(aa)) : ALL_20;
                    }
                    continue;
                }
                if (nd.children.size() == 1) {
                    fsets[static_cast<size_t>(u)] = fsets[static_cast<size_t>(nd.children[0])];
                } else if (nd.children.size() == 2) {
                    uint32_t s0 = fsets[static_cast<size_t>(nd.children[0])];
                    uint32_t s1 = fsets[static_cast<size_t>(nd.children[1])];
                    uint32_t both = s0 & s1;
                    fsets[static_cast<size_t>(u)] = (both != 0U) ? both : (s0 | s1);
                } else {
                    std::array<int, 20> cnt{};
                    int max_c = 0;
                    for (int cid : nd.children) {
                        uint32_t cs = fsets[static_cast<size_t>(cid)];
                        for (int a = 0; a < 20; ++a) {
                            if ((cs >> a) & 1U) {
                                int c = ++cnt[static_cast<size_t>(a)];
                                if (c > max_c) max_c = c;
                            }
                        }
                    }
                    uint32_t plur = 0U;
                    for (int a = 0; a < 20; ++a) {
                        if (cnt[static_cast<size_t>(a)] == max_c) plur |= (1U << a);
                    }
                    fsets[static_cast<size_t>(u)] = plur;
                }
            }

            std::vector<int8_t> assigned(n_nodes, 0);
            auto smallest_bit = [](uint32_t mask) -> int8_t {
                for (int a = 0; a < 20; ++a) {
                    if ((mask >> a) & 1U) return static_cast<int8_t>(a);
                }
                return 0;
            };
            for (int u : preorder) {
                uint32_t fset = fsets[static_cast<size_t>(u)];
                if (u == root_id) {
                    assigned[static_cast<size_t>(u)] = smallest_bit(fset);
                } else {
                    int8_t pst = assigned[static_cast<size_t>(bundle.tree.nodes[static_cast<size_t>(u)].parent_id)];
                    if ((fset & (1U << static_cast<unsigned>(pst))) != 0U) {
                        assigned[static_cast<size_t>(u)] = pst;
                    } else {
                        assigned[static_cast<size_t>(u)] = smallest_bit(fset);
                    }
                }
            }
            for (size_t bi = 0; bi < B; ++bi) {
                int u = branches[bi];
                int p = bundle.tree.nodes[static_cast<size_t>(u)].parent_id;
                mut_mask[site][bi] = (assigned[static_cast<size_t>(u)] != assigned[static_cast<size_t>(p)]) ? 1 : 0;
            }
        }

        std::vector<EpistaticPairRow> rows;
        rows.reserve(land.active_edges.size());
        for (size_t ei = 0; ei < land.active_edges.size(); ++ei) {
            const auto& e = land.active_edges[ei];
            if (e.i < 0 || e.j < 0 ||
                static_cast<size_t>(e.i) >= L ||
                static_cast<size_t>(e.j) >= L) {
                continue;
            }
            const size_t ii = static_cast<size_t>(e.i);
            const size_t jj = static_cast<size_t>(e.j);
            const double fro = e.J_ij.norm();
            if (fro <= 0.0) continue;

            EpistaticPairRow r;
            r.idx_i_0based = e.i;
            r.idx_j_0based = e.j;
            r.codon_i_1based = static_cast<int>(bundle.orig_codon_pos_1based[ii]);
            r.codon_j_1based = static_cast<int>(bundle.orig_codon_pos_1based[jj]);
            int ai = ref_aa[ii], aj = ref_aa[jj];
            r.ref_aa_i = Preferences::INDEX_TO_AA[static_cast<size_t>(ai)];
            r.ref_aa_j = Preferences::INDEX_TO_AA[static_cast<size_t>(aj)];
            r.seq_sep = std::abs(r.codon_i_1based - r.codon_j_1based);
            r.idx_sep_compact = std::abs(e.i - e.j);
            r.J_frobenius = epistatic_detail::round_n(fro, 5);
            r.J_ref_pair = epistatic_detail::round_n(e.J_ij(ai, aj), 5);
            r.esm2_contact_prob = epistatic_detail::round_n(e.esm2_contact, 4);
            r.aeon_coevo_z = epistatic_detail::round_n(e.aeon_coevo_z, 3);
            r.phylo_coevo_z = epistatic_detail::round_n(e.phylo_coevo_z, 3);
            r.coevo_z_is_clipped = (e.aeon_coevo_z <= -4.999995 || e.aeon_coevo_z >= 9.999995 ||
                                    e.phylo_coevo_z <= -4.999995 || e.phylo_coevo_z >= 9.999995);

            // Top favorable (+ve) & clash (-ve) residue pairs
            struct PairEntry { double val; int a; int b; };
            std::vector<PairEntry> entries;
            entries.reserve(400);
            for (int a = 0; a < 20; ++a) {
                for (int b = 0; b < 20; ++b) {
                    entries.push_back({e.J_ij(a, b), a, b});
                }
            }
            std::partial_sort(entries.begin(), entries.begin() + 3, entries.end(),
                              [](const PairEntry& x, const PairEntry& y) { return x.val > y.val; });
            {
                std::ostringstream fav;
                fav << std::fixed << std::setprecision(2);
                bool first = true;
                for (size_t k = 0; k < 3; ++k) {
                    if (entries[k].val > 0.0) {
                        if (!first) fav << ";";
                        first = false;
                        fav << Preferences::INDEX_TO_AA[static_cast<size_t>(entries[k].a)]
                            << Preferences::INDEX_TO_AA[static_cast<size_t>(entries[k].b)]
                            << "(" << (entries[k].val >= 0.0 ? "+" : "") << entries[k].val << ")";
                    }
                }
                r.top_favorable_pairs = fav.str();
            }
            std::partial_sort(entries.begin(), entries.begin() + 2, entries.end(),
                              [](const PairEntry& x, const PairEntry& y) { return x.val < y.val; });
            {
                std::ostringstream cl;
                cl << std::fixed << std::setprecision(2);
                bool first = true;
                for (size_t k = 0; k < 2; ++k) {
                    if (entries[k].val < 0.0) {
                        if (!first) cl << ";";
                        first = false;
                        cl << Preferences::INDEX_TO_AA[static_cast<size_t>(entries[k].a)]
                           << Preferences::INDEX_TO_AA[static_cast<size_t>(entries[k].b)]
                           << "(" << entries[k].val << ")";
                    }
                }
                r.top_clash_pairs = cl.str();
            }

            r.n_branches_total = static_cast<int>(B);
            int n_bi = 0, n_bj = 0, n_same = 0, n_adj = 0;
            for (size_t bi = 0; bi < B; ++bi) {
                bool mi = mut_mask[ii][bi] != 0;
                bool mj = mut_mask[jj][bi] != 0;
                if (mi) ++n_bi;
                if (mj) ++n_bj;
                if (mi && mj) ++n_same;
                int pb = parent_bidx[bi];
                bool mi_p = (pb >= 0) && (mut_mask[ii][static_cast<size_t>(pb)] != 0);
                bool mj_p = (pb >= 0) && (mut_mask[jj][static_cast<size_t>(pb)] != 0);
                if ((mi && mj) || (mi && mj_p) || (mj && mi_p)) ++n_adj;
            }
            r.n_branches_mut_i = n_bi;
            r.n_branches_mut_j = n_bj;
            r.n_same_branch_co_mut = n_same;
            r.n_parent_child_only_co_mut = std::max(0, n_adj - n_same);
            r.n_same_or_parent_child_co_mut = n_adj;
            double p_fish = 1.0;
            if (B > 0) {
                int n11 = n_same;
                int n10 = std::max(0, n_bi - n11);
                int n01 = std::max(0, n_bj - n11);
                int n00 = std::max(0, static_cast<int>(B) - n11 - n10 - n01);
                p_fish = epistatic_detail::fisher_exact_greater(n11, n10, n01, n00);
            }
            {
                double p_val = std::isfinite(p_fish) ? std::clamp(p_fish, 0.0, 1.0) : 1.0;
                double p_round = p_val;
                if (p_val > 0.0) {
                    double exp10 = std::floor(std::log10(p_val));
                    double scale = std::pow(10.0, 4.0 - exp10);
                    p_round = std::round(p_val * scale) / scale;
                }
                r.branch_co_mut_fisher_p = std::clamp(p_round, 0.0, 1.0);
                r.same_branch_fisher_p_unadjusted = r.branch_co_mut_fisher_p;
            }
            if (opt_cherry != nullptr && ei < opt_cherry->per_edge_events.size()) {
                r.n_cherry_events = opt_cherry->per_edge_events[ei];
                r.mean_cherry_chimera_work_W = opt_cherry->per_edge_mean_W[ei];
            }
            rows.push_back(std::move(r));
        }

        std::sort(rows.begin(), rows.end(), [](const EpistaticPairRow& a, const EpistaticPairRow& b) {
            if (a.J_frobenius != b.J_frobenius) return a.J_frobenius > b.J_frobenius;
            if (a.idx_i_0based != b.idx_i_0based) return a.idx_i_0based < b.idx_i_0based;
            return a.idx_j_0based < b.idx_j_0based;
        });
        for (size_t k = 0; k < rows.size(); ++k) rows[k].rank = static_cast<int>(k + 1);
        return rows;
    }

    /**
     * Score single or multi-mutant AA specifications (e.g. "T196A:L204A") against reference AA & Rung 3/4.
     */
    static std::vector<ScoredVariantRow> score_mutation_specs(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        const std::vector<int8_t>& ref_aa,
        const std::vector<std::string>& mutation_specs,
        bool allow_imputed_ref = false
    ) {
        if (mutation_specs.empty()) return {};
        std::unordered_map<size_t, size_t> pos1_to_idx;
        for (size_t idx = 0; idx < bundle.orig_codon_pos_1based.size(); ++idx) {
            pos1_to_idx[bundle.orig_codon_pos_1based[idx]] = idx;
        }
        std::vector<uint8_t> imputed_mask(bundle.L, 0);
        for (size_t p1 : land.reference_imputed_positions_1based) {
            auto it = pos1_to_idx.find(p1);
            if (it != pos1_to_idx.end()) imputed_mask[it->second] = 1;
        }

        auto energy_r3 = [&](const std::vector<int8_t>& seq) -> double {
            double s = 0.0;
            for (size_t i = 0; i < bundle.L; ++i) {
                s += land.w_r3(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(seq[i]));
            }
            return s;
        };
        const double e_wt_r4 = compute_potts_energy_r4(land, adj, ref_aa);
        const double e_wt_r3 = energy_r3(ref_aa);

        std::vector<ScoredVariantRow> out;
        out.reserve(mutation_specs.size());

        auto trim_ws = [](std::string s) -> std::string {
            size_t b = 0, e = s.size();
            while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
            while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
            return s.substr(b, e - b);
        };

        for (const std::string& raw_spec : mutation_specs) {
            std::string spec = trim_ws(raw_spec);
            if (spec.empty()) {
                throw std::invalid_argument("score_mutation_specs: empty mutation specification");
            }
            std::vector<std::string> tokens;
            size_t start = 0;
            while (start <= spec.size()) {
                size_t sep = spec.find_first_of(":+/;", start);
                if (sep == std::string::npos) {
                    tokens.push_back(trim_ws(spec.substr(start)));
                    break;
                }
                tokens.push_back(trim_ws(spec.substr(start, sep - start)));
                start = sep + 1;
            }
            for (const auto& t : tokens) {
                if (t.empty()) {
                    throw std::invalid_argument("Malformed mutation spec '" + spec + "': empty token");
                }
            }

            struct Step { size_t idx; int8_t alt; };
            std::vector<Step> steps;
            std::unordered_map<size_t, bool> seen_pos;
            bool any_imp = false;

            for (const std::string& tok_raw : tokens) {
                std::string tok = tok_raw;
                for (char& c : tok) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                if (tok.size() < 2) {
                    throw std::invalid_argument("Invalid mutation token '" + tok_raw + "' in '" + spec + "'");
                }
                size_t p_start = 0;
                int8_t wt_given = -1;
                if (std::isalpha(static_cast<unsigned char>(tok[0]))) {
                    wt_given = Preferences::aa_to_index(tok[0]);
                    if (wt_given < 0) {
                        throw std::invalid_argument("Invalid WT amino acid in token '" + tok_raw + "'");
                    }
                    p_start = 1;
                }
                if (tok.size() <= p_start + 1) {
                    throw std::invalid_argument("Invalid mutation token '" + tok_raw + "'");
                }
                int8_t alt = Preferences::aa_to_index(tok.back());
                if (alt < 0) {
                    throw std::invalid_argument("Invalid mutant amino acid in token '" + tok_raw + "'");
                }
                std::string pos_str = tok.substr(p_start, tok.size() - p_start - 1);
                for (char c : pos_str) {
                    if (!std::isdigit(static_cast<unsigned char>(c))) {
                        throw std::invalid_argument("Invalid codon position in token '" + tok_raw + "'");
                    }
                }
                size_t p1 = std::stoull(pos_str);
                auto it = pos1_to_idx.find(p1);
                if (it == pos1_to_idx.end()) {
                    throw std::invalid_argument("1-based position " + std::to_string(p1) + " not in core positions");
                }
                if (seen_pos.count(p1)) {
                    throw std::invalid_argument("Duplicate codon position " + std::to_string(p1) + " in '" + spec + "'");
                }
                seen_pos[p1] = true;
                size_t idx = it->second;
                if (imputed_mask[idx]) {
                    if (!allow_imputed_ref) {
                        throw std::invalid_argument(
                            "Reference sequence is gapped/imputed at codon " + std::to_string(p1) +
                            "; pass --allow-imputed-ref to override.");
                    }
                    any_imp = true;
                }
                if (wt_given >= 0 && ref_aa[idx] != wt_given) {
                    throw std::invalid_argument(
                        "Reference AA mismatch at codon " + std::to_string(p1) + ": expected '" +
                        std::string(1, Preferences::INDEX_TO_AA[static_cast<size_t>(ref_aa[idx])]) +
                        "', got '" + std::string(1, tok[0]) + "'");
                }
                steps.push_back({idx, alt});
            }

            std::vector<int8_t> mut_seq = ref_aa;
            double single_sum = 0.0;
            for (const auto& st : steps) {
                mut_seq[st.idx] = st.alt;
                std::vector<int8_t> single_seq = ref_aa;
                single_seq[st.idx] = st.alt;
                single_sum += compute_potts_energy_r4(land, adj, single_seq) - e_wt_r4;
            }
            double de_r3 = energy_r3(mut_seq) - e_wt_r3;
            double de_r4 = compute_potts_energy_r4(land, adj, mut_seq) - e_wt_r4;
            double dde = de_r4 - single_sum;

            ScoredVariantRow r;
            r.mutation = spec;
            r.depth = static_cast<int>(steps.size());
            r.delta_E_rung3 = epistatic_detail::round_n(de_r3, 5);
            r.delta_E_rung4_sparsej = epistatic_detail::round_n(de_r4, 5);
            r.sum_single_delta_E_rung4 = epistatic_detail::round_n(single_sum, 5);
            r.epistatic_ddE_rung4 = epistatic_detail::round_n(dde, 5);
            r.predicted_damage_score = epistatic_detail::round_n(-de_r4, 5);
            r.ref_sites_imputed = any_imp;
            out.push_back(std::move(r));
        }
        return out;
    }

    /**
     * Continuous-time coupled Gillespie tree simulator initialized from Felsenstein Rung-3 root posterior
     * relaxed under the coupled root Potts surrogate (15 * L MH steps).
     */
    static CoupledTreeSimResult simulate_coupled_tree(
        const EpistaticBundle& bundle,
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        Scalar c_scale,
        uint64_t seed = 42ULL
    ) {
        const size_t L = bundle.L;
        const size_t N = bundle.N;
        const int K = code_struct.N;
        std::mt19937_64 rng(seed);
        auto rand01 = [&]() -> double {
            return static_cast<double>(rng() >> 11) * 0x1.0p-53;
        };

        auto eigs_r3 = epistatic_detail::build_all_site_eigs(
            code_struct, qmut, land.w_r3, land.alpha_r3, land.omega_r3, land.m_max
        );
        auto P_root = epistatic_detail::compute_felsenstein_root_posteriors(bundle, eigs_r3, land.alpha_r3, c_scale);

        std::vector<int8_t> c_root(L, 0);
        for (size_t i = 0; i < L; ++i) {
            double u = rand01(), cum = 0.0;
            int pick = K - 1;
            for (int c = 0; c < K; ++c) {
                cum += P_root[i](c);
                if (cum > u) { pick = c; break; }
            }
            c_root[i] = static_cast<int8_t>(pick);
        }

        // Coupled ancestral root MH relaxation (15 * L steps)
        std::vector<int8_t> a_seq(L);
        for (size_t i = 0; i < L; ++i) a_seq[i] = code_struct.codon_aa_idx[static_cast<size_t>(c_root[i])];
        std::vector<Eigen::Matrix<double, 20, 1>> w_loc_mh(L);
        for (size_t i = 0; i < L; ++i) {
            Eigen::Matrix<double, 20, 1> wd =
                (land.w_r4_unary.row(static_cast<Eigen::Index>(i)) - land.w_r3.row(static_cast<Eigen::Index>(i))).transpose();
            w_loc_mh[i] = wd;
            for (const auto& nb : adj[i]) w_loc_mh[i].noalias() += nb.J_self_nbr.col(a_seq[static_cast<size_t>(nb.nbr)]);
        }
        const int n_mh_steps = static_cast<int>(15 * L);
        int mh_acc = 0;
        for (int step = 0; step < n_mh_steps; ++step) {
            size_t i = static_cast<size_t>(rng() % static_cast<uint64_t>(L));
            int co = c_root[i];
            int offset = 1 + static_cast<int>(rng() % static_cast<uint64_t>(K - 1));
            int cn = (co + offset) % K;
            int ao = a_seq[i];
            int an = code_struct.codon_aa_idx[static_cast<size_t>(cn)];
            double dlp = std::log(std::max<double>(P_root[i](cn), 1e-300)) -
                         std::log(std::max<double>(P_root[i](co), 1e-300));
            double de = (an == ao) ? 0.0 : (w_loc_mh[i](an) - w_loc_mh[i](ao));
            double la = dlp + de;
            if (la >= 0.0 || std::log(std::max(rand01(), 1e-300)) < la) {
                ++mh_acc;
                c_root[i] = static_cast<int8_t>(cn);
                if (an != ao) {
                    a_seq[i] = static_cast<int8_t>(an);
                    for (const auto& nb : adj[i]) {
                        w_loc_mh[static_cast<size_t>(nb.nbr)].noalias() +=
                            (nb.J_self_nbr.row(an) - nb.J_self_nbr.row(ao)).transpose();
                    }
                }
            }
        }

        // Precompute Gillespie jump tables
        std::vector<double> q_syn_sum(static_cast<size_t>(K), 0.0);
        std::vector<std::vector<std::pair<int, double>>> syn_cdf(static_cast<size_t>(K));
        std::vector<std::array<double, 20>> q_nsyn_aa(static_cast<size_t>(K));
        std::vector<std::array<std::vector<std::pair<int, double>>, 20>> nsyn_cod_cdf(static_cast<size_t>(K));

        for (int c = 0; c < K; ++c) {
            q_nsyn_aa[static_cast<size_t>(c)].fill(0.0);
            double ss = 0.0;
            for (int cp = 0; cp < K; ++cp) {
                double v = qmut.Q_syn(c, cp);
                if (v > 0.0) { ss += v; syn_cdf[static_cast<size_t>(c)].emplace_back(cp, ss); }
                double vn = qmut.Q_nsyn(c, cp);
                if (vn > 0.0) {
                    int b = code_struct.codon_aa_idx[static_cast<size_t>(cp)];
                    q_nsyn_aa[static_cast<size_t>(c)][static_cast<size_t>(b)] += vn;
                    nsyn_cod_cdf[static_cast<size_t>(c)][static_cast<size_t>(b)].emplace_back(
                        cp, q_nsyn_aa[static_cast<size_t>(c)][static_cast<size_t>(b)]
                    );
                }
            }
            q_syn_sum[static_cast<size_t>(c)] = ss;
            if (ss > 0.0) for (auto& pr : syn_cdf[static_cast<size_t>(c)]) pr.second /= ss;
            for (int b = 0; b < 20; ++b) {
                double tot = q_nsyn_aa[static_cast<size_t>(c)][static_cast<size_t>(b)];
                if (tot > 0.0) {
                    for (auto& pr : nsyn_cod_cdf[static_cast<size_t>(c)][static_cast<size_t>(b)]) pr.second /= tot;
                }
            }
        }

        std::vector<int8_t> a0(L);
        std::vector<Eigen::Matrix<double, 20, 1>> w0(L);
        for (size_t i = 0; i < L; ++i) a0[i] = code_struct.codon_aa_idx[static_cast<size_t>(c_root[i])];
        for (size_t i = 0; i < L; ++i) {
            w0[i] = land.w_r4_unary.row(static_cast<Eigen::Index>(i)).transpose();
            for (const auto& nb : adj[i]) w0[i].noalias() += nb.J_self_nbr.col(a0[static_cast<size_t>(nb.nbr)]);
        }

        int syn_cnt = 0, nsyn_cnt = 0;
        std::vector<std::vector<int8_t>> leaf_seqs(N, std::vector<int8_t>(L, 0));

        auto sim_branch = [&](
            std::vector<int8_t> c_s,
            std::vector<int8_t> a_s,
            std::vector<Eigen::Matrix<double, 20, 1>> w_l,
            double tb
        ) -> std::tuple<std::vector<int8_t>, std::vector<int8_t>, std::vector<Eigen::Matrix<double, 20, 1>>> {
            if (tb <= 1e-9) return {std::move(c_s), std::move(a_s), std::move(w_l)};
            std::vector<double> r_syn(L), d_tot(L);
            std::vector<std::array<double, 20>> r_nsyn(L);
            auto update_site_rates = [&](size_t s) {
                int c = c_s[s];
                int a = a_s[s];
                r_syn[s] = land.alpha_r3[s] * q_syn_sum[static_cast<size_t>(c)];
                double ao = land.alpha_r3[s] * land.omega_r3[s];
                double rns = 0.0;
                for (int b = 0; b < 20; ++b) {
                    double r = ao * q_nsyn_aa[static_cast<size_t>(c)][static_cast<size_t>(b)] *
                               phi_cap(w_l[s](b) - w_l[s](a), land.m_max);
                    r_nsyn[s][static_cast<size_t>(b)] = r;
                    rns += r;
                }
                d_tot[s] = r_syn[s] + rns;
            };
            for (size_t s = 0; s < L; ++s) update_site_rates(s);
            double R_tot = std::accumulate(d_tot.begin(), d_tot.end(), 0.0);
            double tc = 0.0;
            while (R_tot > 1e-12) {
                double u_exp = std::max(rand01(), 1e-300);
                double dt = -std::log(u_exp) / R_tot;
                if (tc + dt > tb) break;
                tc += dt;
                double pick_r = rand01() * R_tot;
                double cum = 0.0;
                size_t site = L - 1;
                for (size_t s = 0; s < L; ++s) {
                    cum += d_tot[s];
                    if (cum > pick_r) { site = s; break; }
                }
                double ti = d_tot[site];
                if (ti <= 0.0) continue;
                int c_old = c_s[site];
                if (rand01() < (r_syn[site] / ti) && !syn_cdf[static_cast<size_t>(c_old)].empty()) {
                    const auto& scdf = syn_cdf[static_cast<size_t>(c_old)];
                    double us = rand01();
                    int c_new = scdf.back().first;
                    for (const auto& pr : scdf) if (pr.second > us) { c_new = pr.first; break; }
                    c_s[site] = static_cast<int8_t>(c_new);
                    ++syn_cnt;
                    double old_d = d_tot[site];
                    update_site_rates(site);
                    R_tot += d_tot[site] - old_d;
                } else {
                    double rns = ti - r_syn[site];
                    if (rns <= 0.0) continue;
                    double ub = rand01() * rns;
                    double cb = 0.0;
                    int b_new = 19;
                    for (int b = 0; b < 20; ++b) {
                        cb += r_nsyn[site][static_cast<size_t>(b)];
                        if (cb > ub) { b_new = b; break; }
                    }
                    const auto& ccdf = nsyn_cod_cdf[static_cast<size_t>(c_old)][static_cast<size_t>(b_new)];
                    if (ccdf.empty()) continue;
                    double uc = rand01();
                    int c_new = ccdf.back().first;
                    for (const auto& pr : ccdf) if (pr.second > uc) { c_new = pr.first; break; }
                    int a_old = a_s[site];
                    c_s[site] = static_cast<int8_t>(c_new);
                    a_s[site] = static_cast<int8_t>(b_new);
                    ++nsyn_cnt;
                    for (const auto& nb : adj[site]) {
                        w_l[static_cast<size_t>(nb.nbr)].noalias() +=
                            (nb.J_self_nbr.row(b_new) - nb.J_self_nbr.row(a_old)).transpose();
                    }
                    double old_s = d_tot[site];
                    update_site_rates(site);
                    R_tot += d_tot[site] - old_s;
                    for (const auto& nb : adj[site]) {
                        size_t j = static_cast<size_t>(nb.nbr);
                        double old_j = d_tot[j];
                        update_site_rates(j);
                        R_tot += d_tot[j] - old_j;
                    }
                }
            }
            return {std::move(c_s), std::move(a_s), std::move(w_l)};
        };

        struct SimFrame {
            int node;
            std::vector<int8_t> c;
            std::vector<int8_t> a;
            std::vector<Eigen::Matrix<double, 20, 1>> w;
        };
        std::vector<SimFrame> stack;
        stack.push_back({bundle.tree.root_id, std::move(c_root), std::move(a0), std::move(w0)});
        while (!stack.empty()) {
            SimFrame cur = std::move(stack.back());
            stack.pop_back();
            const auto& nd = bundle.tree.nodes[static_cast<size_t>(cur.node)];
            if (nd.is_leaf || nd.children.empty()) {
                int tidx = bundle.leaf_taxon_for_node[static_cast<size_t>(cur.node)];
                if (tidx >= 0) leaf_seqs[static_cast<size_t>(tidx)] = std::move(cur.c);
                continue;
            }
            std::vector<SimFrame> kids;
            kids.reserve(nd.children.size());
            for (int cid : nd.children) {
                auto [cn, an, wn] = sim_branch(
                    cur.c, cur.a, cur.w,
                    static_cast<double>(c_scale) * std::max<double>(0.0, bundle.tree.nodes[static_cast<size_t>(cid)].branch_length)
                );
                kids.push_back({cid, std::move(cn), std::move(an), std::move(wn)});
            }
            for (auto it = kids.rbegin(); it != kids.rend(); ++it) stack.push_back(std::move(*it));
        }

        CoupledTreeSimResult res;
        res.sim_codons.assign(L, std::vector<int8_t>(N, 0));
        for (size_t t = 0; t < N; ++t) {
            for (size_t i = 0; i < L; ++i) res.sim_codons[i][t] = leaf_seqs[t][i];
        }

        std::vector<double> jsds, jsds_unmatched;
        constexpr double eps = 1e-3;
        for (size_t i = 0; i < L; ++i) {
            std::array<double, 20> cnt_obs{}, cnt_sim_mat{}, cnt_sim_all{};
            cnt_obs.fill(eps);
            cnt_sim_mat.fill(eps);
            cnt_sim_all.fill(eps);
            size_t n_obs_site = 0;
            for (size_t t = 0; t < N; ++t) {
                int8_t sa = code_struct.codon_aa_idx[static_cast<size_t>(res.sim_codons[i][t])];
                cnt_sim_all[static_cast<size_t>(sa)] += 1.0;
                int8_t oa = bundle.enc_aas[i][t];
                if (oa >= 0 && oa < 20) {
                    ++n_obs_site;
                    cnt_obs[static_cast<size_t>(oa)] += 1.0;
                    cnt_sim_mat[static_cast<size_t>(sa)] += 1.0;
                }
            }
            if (n_obs_site >= 4) {
                double so = static_cast<double>(n_obs_site) + 20.0 * eps;
                double sa = static_cast<double>(N) + 20.0 * eps;
                double jsd_m = 0.0, jsd_u = 0.0;
                for (int a = 0; a < 20; ++a) {
                    double p = cnt_obs[static_cast<size_t>(a)] / so;
                    double qm = cnt_sim_mat[static_cast<size_t>(a)] / so;
                    double mm = 0.5 * (p + qm);
                    jsd_m += 0.5 * (p * std::log(p / mm) + qm * std::log(qm / mm));
                    double qu = cnt_sim_all[static_cast<size_t>(a)] / sa;
                    double mu = 0.5 * (p + qu);
                    jsd_u += 0.5 * (p * std::log(p / mu) + qu * std::log(qu / mu));
                }
                jsds.push_back(jsd_m);
                jsds_unmatched.push_back(jsd_u);
            }
        }
        res.n_jsd_eligible_sites = static_cast<int>(jsds.size());
        res.n_jsd_excluded_sparse_sites = static_cast<int>(L - jsds.size());
        if (jsds.empty()) {
            res.jsd_status = "no_observations";
        } else {
            res.jsd_status = "ok";
            double ms = std::accumulate(jsds.begin(), jsds.end(), 0.0) / static_cast<double>(jsds.size());
            double mu = std::accumulate(jsds_unmatched.begin(), jsds_unmatched.end(), 0.0) / static_cast<double>(jsds_unmatched.size());
            std::sort(jsds.begin(), jsds.end());
            double med = (jsds.size() % 2 == 1)
                ? jsds[jsds.size() / 2]
                : 0.5 * (jsds[jsds.size() / 2 - 1] + jsds[jsds.size() / 2]);
            res.mean_site_jsd = epistatic_detail::round_n(ms, 5);
            res.median_site_jsd = epistatic_detail::round_n(med, 5);
            res.mean_site_jsd_all_tips_unmatched = epistatic_detail::round_n(mu, 5);
        }
        res.n_synonymous_jumps = syn_cnt;
        res.n_nonsynonymous_jumps = nsyn_cnt;
        res.nsyn_to_syn_jump_ratio = epistatic_detail::round_n(
            static_cast<double>(nsyn_cnt) / static_cast<double>(std::max(syn_cnt, 1)), 4
        );
        res.root_mh_acc_rate = static_cast<double>(mh_acc) / static_cast<double>(std::max(n_mh_steps, 1));
        return res;
    }

    /**
     * Sample sequences targeting stationary coupled Boltzmann distribution pi(c) via MH.
     */
    static std::vector<DeNovoSampleRow> sample_denovo_equilibrium(
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        const std::vector<int8_t>& ref_aa,
        int n_samples = 5,
        int mh_steps_per_site = 40,
        uint64_t seed = 101ULL
    ) {
        if (n_samples < 1 || mh_steps_per_site < 0) {
            throw std::invalid_argument("sample_denovo_equilibrium: invalid n_samples or mh_steps_per_site");
        }
        const size_t L = land.num_sites;
        const int K = code_struct.N;
        std::vector<double> log_pi_cf(static_cast<size_t>(K));
        for (int c = 0; c < K; ++c) log_pi_cf[static_cast<size_t>(c)] = std::log(std::max<double>(qmut.pi_cf(c), 1e-300));

        std::vector<Vector61Codon> pi_indep(L, Vector61Codon::Zero(K));
        for (size_t i = 0; i < L; ++i) {
            double mx = -std::numeric_limits<double>::infinity();
            for (int c = 0; c < K; ++c) {
                int a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                double v = land.w_r4_unary(static_cast<Eigen::Index>(i), a);
                if (v > mx) mx = v;
            }
            double s = 0.0;
            for (int c = 0; c < K; ++c) {
                int a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                double ws = std::max<double>(land.w_r4_unary(static_cast<Eigen::Index>(i), a) - mx, HYPHAEON_MIN_REL_LOG_FITNESS);
                pi_indep[i](c) = qmut.pi_cf(c) * std::exp(ws);
                s += pi_indep[i](c);
            }
            if (s > 0.0) pi_indep[i] /= s;
        }

        std::mt19937_64 rng(seed);
        auto rand01 = [&]() -> double {
            return static_cast<double>(rng() >> 11) * 0x1.0p-53;
        };

        std::vector<DeNovoSampleRow> out;
        out.reserve(static_cast<size_t>(n_samples));
        const int n_steps = static_cast<int>(mh_steps_per_site * static_cast<int>(L));

        for (int sidx = 0; sidx < n_samples; ++sidx) {
            std::vector<int8_t> c_seq(L, 0), a_seq(L, 0);
            for (size_t i = 0; i < L; ++i) {
                double u = rand01(), cum = 0.0;
                int pick = K - 1;
                for (int c = 0; c < K; ++c) {
                    cum += pi_indep[i](c);
                    if (cum > u) { pick = c; break; }
                }
                c_seq[i] = static_cast<int8_t>(pick);
                a_seq[i] = code_struct.codon_aa_idx[static_cast<size_t>(pick)];
            }

            std::vector<Eigen::Matrix<double, 20, 1>> w_loc(L);
            for (size_t i = 0; i < L; ++i) {
                w_loc[i] = land.w_r4_unary.row(static_cast<Eigen::Index>(i)).transpose();
                for (const auto& nb : adj[i]) w_loc[i].noalias() += nb.J_self_nbr.col(a_seq[static_cast<size_t>(nb.nbr)]);
            }
            double e_cur = compute_potts_energy_r4(land, adj, a_seq);
            double e_init = e_cur;
            int n_acc = 0;
            for (int st = 0; st < n_steps; ++st) {
                size_t i = static_cast<size_t>(rng() % static_cast<uint64_t>(L));
                int co = c_seq[i];
                int offset = 1 + static_cast<int>(rng() % static_cast<uint64_t>(K - 1));
                int cn = (co + offset) % K;
                int ao = a_seq[i];
                int an = code_struct.codon_aa_idx[static_cast<size_t>(cn)];
                double de = (an == ao) ? 0.0 : (w_loc[i](an) - w_loc[i](ao));
                double log_acc = (log_pi_cf[static_cast<size_t>(cn)] - log_pi_cf[static_cast<size_t>(co)]) + de;
                if (log_acc >= 0.0 || std::log(std::max(rand01(), 1e-300)) < log_acc) {
                    ++n_acc;
                    c_seq[i] = static_cast<int8_t>(cn);
                    if (an != ao) {
                        a_seq[i] = static_cast<int8_t>(an);
                        e_cur += de;
                        for (const auto& nb : adj[i]) {
                            w_loc[static_cast<size_t>(nb.nbr)].noalias() +=
                                (nb.J_self_nbr.row(an) - nb.J_self_nbr.row(ao)).transpose();
                        }
                    }
                }
            }
            double e_chk = compute_potts_energy_r4(land, adj, a_seq);
            double drift = std::abs(e_cur - e_chk);
            if (drift >= 1e-7) {
                throw std::runtime_error("Coupled MH incremental energy drift exceeded 1e-7");
            }
            DeNovoSampleRow row;
            row.sample_id = "denovo_" + std::to_string(sidx + 1);
            row.nt_seq.reserve(3 * L);
            row.aa_seq.reserve(L);
            size_t matches = 0;
            for (size_t i = 0; i < L; ++i) {
                row.nt_seq += code_struct.sense_codons[static_cast<size_t>(c_seq[i])];
                row.aa_seq.push_back(Preferences::INDEX_TO_AA[static_cast<size_t>(a_seq[i])]);
                if (a_seq[i] == ref_aa[i]) ++matches;
            }
            row.aa_identity_vs_ref = epistatic_detail::round_n(
                static_cast<double>(matches) / static_cast<double>(L), 4
            );
            row.n_steps = n_steps;
            row.acc_rate = static_cast<double>(n_acc) / static_cast<double>(std::max(n_steps, 1));
            row.e_init = e_init;
            row.e_final = e_cur;
            row.delta_e_relaxation = e_cur - e_init;
            row.incremental_energy_drift = drift;
            out.push_back(std::move(row));
        }
        return out;
    }

    /**
     * Evaluate endpoint-conditioned Hobolth-Stone mutation-order posteriors P(i < j | s_u, s_v, T_b)
     * across one or more coupled double-substituting edges on branch u -> v, sharing a single
     * Hobolth-Stone precomputation and per-branch uniformization bridge ensemble.
     */
    static std::vector<BranchMutationOrderRow> eval_branch_mutation_orders_batch(
        const HobolthStonePrecomp& pre,
        const ExpCMCodeStructure& code_struct,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        const std::vector<int8_t>& c_start,
        const std::vector<int8_t>& c_end,
        double T_b,
        const std::vector<std::pair<int, int>>& edge_pairs,
        const std::vector<size_t>& orig_codon_pos_1based,
        int n_bridges = 128,
        uint64_t seed = 2027ULL,
        int parent_node_id = 0,
        int child_node_id = 0,
        const std::string& parent_name = "",
        const std::string& child_name = ""
    ) {
        const size_t L = land.num_sites;
        if (c_start.size() != L || c_end.size() != L) {
            throw std::invalid_argument("eval_branch_mutation_orders_batch: sequence length mismatch");
        }
        std::vector<BranchMutationOrderRow> out;
        if (edge_pairs.empty() || n_bridges <= 0 || T_b <= 1e-9) return out;

        std::vector<int8_t> aa_u(L, 0), aa_v(L, 0);
        for (size_t s = 0; s < L; ++s) {
            aa_u[s] = code_struct.codon_aa_idx[static_cast<size_t>(c_start[s])];
            aa_v[s] = code_struct.codon_aa_idx[static_cast<size_t>(c_end[s])];
        }

        std::vector<std::pair<int, int>> valid_edges;
        std::vector<int> watch_slot_by_v(L, -1);
        std::vector<int> watch_sites;
        auto add_watch = [&](int site) {
            if (site < 0 || static_cast<size_t>(site) >= L) return -1;
            if (watch_slot_by_v[static_cast<size_t>(site)] < 0) {
                watch_slot_by_v[static_cast<size_t>(site)] = static_cast<int>(watch_sites.size());
                watch_sites.push_back(site);
            }
            return watch_slot_by_v[static_cast<size_t>(site)];
        };

        for (const auto& ep : edge_pairs) {
            int i = ep.first, j = ep.second;
            if (i < 0 || j < 0 || static_cast<size_t>(i) >= L || static_cast<size_t>(j) >= L || i == j) continue;
            if (aa_u[static_cast<size_t>(i)] == aa_v[static_cast<size_t>(i)] ||
                aa_u[static_cast<size_t>(j)] == aa_v[static_cast<size_t>(j)]) {
                continue;
            }
            add_watch(i);
            add_watch(j);
            valid_edges.push_back(ep);
        }
        if (valid_edges.empty()) return out;

        std::vector<size_t> all_cols(L);
        std::vector<int> cx_v(L), cy_v(L);
        for (size_t s = 0; s < L; ++s) {
            all_cols[s] = s;
            cx_v[s] = static_cast<int>(c_start[s]);
            cy_v[s] = static_cast<int>(c_end[s]);
        }

        const PairBridgeEval pev = eval_pair_hobolth_stone_bridges(
            pre, code_struct, land, adj, all_cols, cx_v, cy_v, T_b, n_bridges, seed,
            false, &watch_slot_by_v, watch_sites.size()
        );
        const double lse = epistatic_detail::log_sum_exp(pev.lws);
        const double inv_m = 1.0 / static_cast<double>(n_bridges);

        out.reserve(valid_edges.size());
        for (const auto& ep : valid_edges) {
            const int i = ep.first;
            const int j = ep.second;
            const int si = watch_slot_by_v[static_cast<size_t>(i)];
            const int sj = watch_slot_by_v[static_cast<size_t>(j)];
            double p0_ij = 0.0;
            double pr4_ij = 0.0, pr4_ji = 0.0, pr4_tie = 0.0;
            for (int m = 0; m < n_bridges; ++m) {
                const double w_m = std::exp(pev.lws[static_cast<size_t>(m)] - lse);
                const double ti = pev.last_aa_jump_t[static_cast<size_t>(m)][static_cast<size_t>(si)];
                const double tj = pev.last_aa_jump_t[static_cast<size_t>(m)][static_cast<size_t>(sj)];
                if (ti >= 0.0 && tj >= 0.0) {
                    if (ti < tj) {
                        p0_ij += inv_m;
                        pr4_ij += w_m;
                    } else if (tj < ti) {
                        pr4_ji += w_m;
                    } else {
                        pr4_tie += w_m;
                    }
                } else {
                    pr4_tie += w_m;
                }
            }

            std::vector<int8_t> aa_i_first = aa_u;
            aa_i_first[static_cast<size_t>(i)] = aa_v[static_cast<size_t>(i)];
            std::vector<int8_t> aa_j_first = aa_u;
            aa_j_first[static_cast<size_t>(j)] = aa_v[static_cast<size_t>(j)];
            const double de_barrier =
                compute_potts_energy_r4(land, adj, aa_i_first) -
                compute_potts_energy_r4(land, adj, aa_j_first);

            BranchMutationOrderRow row;
            row.parent_node_id = parent_node_id;
            row.child_node_id = child_node_id;
            row.parent_name = parent_name;
            row.child_name = child_name;
            row.branch_length_r3 = T_b;
            row.idx_i_0based = i;
            row.idx_j_0based = j;
            row.codon_i_1based = (static_cast<size_t>(i) < orig_codon_pos_1based.size())
                ? static_cast<int>(orig_codon_pos_1based[static_cast<size_t>(i)]) : (i + 1);
            row.codon_j_1based = (static_cast<size_t>(j) < orig_codon_pos_1based.size())
                ? static_cast<int>(orig_codon_pos_1based[static_cast<size_t>(j)]) : (j + 1);
            row.parent_aa_i = Preferences::INDEX_TO_AA[static_cast<size_t>(aa_u[static_cast<size_t>(i)])];
            row.child_aa_i = Preferences::INDEX_TO_AA[static_cast<size_t>(aa_v[static_cast<size_t>(i)])];
            row.parent_aa_j = Preferences::INDEX_TO_AA[static_cast<size_t>(aa_u[static_cast<size_t>(j)])];
            row.child_aa_j = Preferences::INDEX_TO_AA[static_cast<size_t>(aa_v[static_cast<size_t>(j)])];
            row.n_bridges = n_bridges;
            row.prob_i_before_j_r4 = pr4_ij;
            row.prob_j_before_i_r4 = pr4_ji;
            row.prob_tie_r4 = pr4_tie;
            row.prob_i_before_j_r3_proposal = p0_ij;
            row.branch_ess = pev.ess;
            row.delta_E_int_i_first_minus_j_first = de_barrier;
            out.push_back(std::move(row));
        }
        return out;
    }

    static BranchMutationOrderRow eval_branch_mutation_order(
        const ExpCMCodeStructure& code_struct,
        const HyphAeonMultiHitQMut& qmut,
        const LandscapePriors& land,
        const EpistaticAdjacency& adj,
        const std::vector<int8_t>& c_start,
        const std::vector<int8_t>& c_end,
        double T_b,
        int idx_i,
        int idx_j,
        int n_bridges = 128,
        uint64_t seed = 2027ULL,
        int parent_node_id = 0,
        int child_node_id = 0,
        const std::string& parent_name = "",
        const std::string& child_name = ""
    ) {
        const HobolthStonePrecomp pre = build_hobolth_stone_precomp(code_struct, qmut, land, adj);
        std::vector<size_t> pos1 = land.orig_codon_pos_1based;
        if (pos1.size() != land.num_sites) {
            pos1.resize(land.num_sites);
            for (size_t s = 0; s < land.num_sites; ++s) pos1[s] = s + 1;
        }
        auto batch = eval_branch_mutation_orders_batch(
            pre, code_struct, land, adj, c_start, c_end, T_b, {{idx_i, idx_j}},
            pos1, n_bridges, seed, parent_node_id, child_node_id, parent_name, child_name
        );
        if (batch.empty()) {
            throw std::invalid_argument("eval_branch_mutation_order: endpoints do not form a double AA substitution on (idx_i, idx_j)");
        }
        return batch.front();
    }

    /**
     * Exact Rung 3 Inside-Outside + Pupko (2000) joint ASR, Rung 4 Alt-All clash detection,
     * coupled ICM + blocked Gibbs ancestral refinement, and branch mutation-order posteriors.
     */
    static EpistaticASRResult run_epistatic_asr(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        Scalar c_tree,
        int gibbs_sweeps = 12,
        int n_order_bridges = 128,
        bool use_landscape_cf3x4 = false,
        uint64_t seed = 42ULL
    ) {
        if (land.num_sites != bundle.L) {
            throw std::invalid_argument("run_epistatic_asr: landscape site count mismatch");
        }
        const size_t L = bundle.L;
        const size_t N = bundle.N;
        const auto& nodes = bundle.tree.nodes;
        const size_t n_nodes = nodes.size();
        const int root_id = bundle.tree.root_id;
        if (n_nodes == 0 || root_id < 0 || static_cast<size_t>(root_id) >= n_nodes) {
            throw std::invalid_argument("run_epistatic_asr: invalid tree");
        }

        const ExpCMCodeStructure& code_struct = ExpCMCodeStructure::get(*bundle.gcode);
        const int K = code_struct.N;
        const HyphAeonMultiHitQMut qmut = build_qmut_from_landscape(bundle, land, code_struct, use_landscape_cf3x4);
        const EpistaticAdjacency adj = build_epistatic_adjacency(land);

        // Identify preorder traversal and internal nodes
        std::vector<int> preorder;
        preorder.reserve(n_nodes);
        {
            std::vector<int> stack = {root_id};
            while (!stack.empty()) {
                int u = stack.back();
                stack.pop_back();
                preorder.push_back(u);
                const auto& ch = nodes[static_cast<size_t>(u)].children;
                for (auto it = ch.rbegin(); it != ch.rend(); ++it) stack.push_back(*it);
            }
        }
        std::vector<int> internal_nodes;
        std::vector<int> node_to_internal(n_nodes, -1);
        for (int uid : preorder) {
            const auto& nd = nodes[static_cast<size_t>(uid)];
            if (!nd.is_leaf && !nd.children.empty()) {
                node_to_internal[static_cast<size_t>(uid)] = static_cast<int>(internal_nodes.size());
                internal_nodes.push_back(uid);
            }
        }
        const size_t n_int = internal_nodes.size();

        EpistaticASRResult asr;
        asr.L = L;
        asr.N = N;
        asr.c_tree_used = static_cast<double>(c_tree);
        asr.gibbs_sweeps = gibbs_sweeps;
        asr.n_order_bridges = n_order_bridges;
        asr.orig_codon_pos_1based = bundle.orig_codon_pos_1based;
        asr.nodes.resize(n_int);
        for (size_t iu = 0; iu < n_int; ++iu) {
            const int uid = internal_nodes[iu];
            const auto& nd = nodes[static_cast<size_t>(uid)];
            auto& row = asr.nodes[iu];
            row.node_id = uid;
            row.node_name = nd.name.empty() ? ("node_" + std::to_string(uid)) : nd.name;
            row.s_r3_marg.assign(L, 0);
            row.s_r3_joint.assign(L, 0);
            row.s_r4_map.assign(L, 0);
            row.p_r3_aa.resize(L);
            row.p_r4_aa.resize(L);
            row.p_r3_codon.assign(L, Vector61Codon::Zero(K));
        }

        // Precompute site eigensystems (alpha_r3[s] already embedded in build_hyphaeon_site_eigen!)
        const auto eigs_r3 = epistatic_detail::build_all_site_eigs(
            code_struct, qmut, land.w_r3, land.alpha_r3, land.omega_r3, land.m_max
        );

        std::vector<double> site_norm_err(L, 0.0);
        std::vector<std::vector<double>> aa_entropies(n_int, std::vector<double>(L, 0.0));

        // 1. Exact Rung 3 Upward/Downward Inside-Outside + Pupko Joint MAP DP (O(N * L * K^2))
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) if(L >= 8)
        #endif
        for (int64_t si = 0; si < static_cast<int64_t>(L); ++si) {
            const size_t s = static_cast<size_t>(si);
            const auto& eig = eigs_r3[s];

            std::vector<Matrix61Codon> P_child(n_nodes);
            std::vector<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>> log_P_child(n_nodes);
            for (size_t uid = 0; uid < n_nodes; ++uid) {
                if (static_cast<int>(uid) == root_id) continue;
                const Scalar t_eff = std::max<Scalar>(0.0, nodes[uid].branch_length) * c_tree;
                if (t_eff <= 0.0) {
                    P_child[uid] = Matrix61Codon::Identity(K, K);
                } else {
                    P_child[uid] = eig.transition_matrix(t_eff);
                }
                log_P_child[uid].resize(K, K);
                for (int r = 0; r < K; ++r) {
                    for (int c = 0; c < K; ++c) {
                        log_P_child[uid](r, c) = std::log(std::max<double>(P_child[uid](r, c), 1e-300));
                    }
                }
            }

            std::vector<Vector61Codon> L_up(n_nodes, Vector61Codon::Ones(K));
            std::vector<Vector61Codon> M_edge(n_nodes, Vector61Codon::Ones(K));
            for (int uid : bundle.tree.post_order) {
                const size_t u = static_cast<size_t>(uid);
                const auto& nd = nodes[u];
                if (nd.is_leaf || nd.children.empty()) {
                    const int tidx = bundle.leaf_taxon_for_node[u];
                    if (tidx >= 0) {
                        const int8_t st = bundle.enc_codons[s][static_cast<size_t>(tidx)];
                        if (st >= 0 && st < K) {
                            L_up[u].setZero();
                            L_up[u](st) = 1.0;
                        } else {
                            L_up[u].setOnes();
                        }
                    } else {
                        L_up[u].setOnes();
                    }
                } else {
                    Vector61Codon acc = Vector61Codon::Ones(K);
                    for (int cid : nd.children) {
                        const size_t c = static_cast<size_t>(cid);
                        Vector61Codon mvec = (P_child[c] * L_up[c]).cwiseMax(Scalar(0.0));
                        Scalar mmx = mvec.maxCoeff();
                        if (mmx > 0.0 && std::isfinite(mmx)) mvec /= mmx;
                        M_edge[c] = mvec;
                        acc.array() *= mvec.array();
                    }
                    Scalar mx = acc.maxCoeff();
                    if (mx > 0.0 && std::isfinite(mx)) L_up[u] = acc / mx;
                    else L_up[u] = Vector61Codon::Ones(K);
                }
            }

            // Downward pass with prefix/suffix sibling products
            std::vector<Vector61Codon> R_out(n_nodes, Vector61Codon::Zero(K));
            R_out[static_cast<size_t>(root_id)] = eig.pi;
            {
                Scalar rs = R_out[static_cast<size_t>(root_id)].sum();
                if (rs > 0.0) R_out[static_cast<size_t>(root_id)] /= rs;
            }
            for (int uid : preorder) {
                const size_t u = static_cast<size_t>(uid);
                const auto& ch = nodes[u].children;
                const size_t d = ch.size();
                if (d == 0) continue;
                std::vector<Vector61Codon> pref(d), suff(d);
                pref[0] = R_out[u];
                for (size_t k = 1; k < d; ++k) {
                    pref[k] = pref[k - 1].cwiseProduct(M_edge[static_cast<size_t>(ch[k - 1])]);
                    Scalar mx = pref[k].maxCoeff();
                    if (mx > 0.0) pref[k] /= mx;
                }
                suff[d - 1] = Vector61Codon::Ones(K);
                for (size_t k = d - 1; k-- > 0;) {
                    suff[k] = suff[k + 1].cwiseProduct(M_edge[static_cast<size_t>(ch[k + 1])]);
                    Scalar mx = suff[k].maxCoeff();
                    if (mx > 0.0) suff[k] /= mx;
                }
                for (size_t k = 0; k < d; ++k) {
                    const size_t c = static_cast<size_t>(ch[k]);
                    Vector61Codon excl = pref[k].cwiseProduct(suff[k]);
                    Scalar mx_e = excl.maxCoeff();
                    if (mx_e > 0.0) excl /= mx_e;
                    Vector61Codon rv = (P_child[c].transpose() * excl).cwiseMax(Scalar(0.0));
                    Scalar rs = rv.sum();
                    if (rs > 0.0 && std::isfinite(rs)) rv /= rs;
                    else rv = Vector61Codon::Constant(K, Scalar(1.0) / static_cast<Scalar>(K));
                    R_out[c] = std::move(rv);
                }
            }

            // Pupko (2000) joint MAP DP
            std::vector<Eigen::VectorXd> L_best(n_nodes, Eigen::VectorXd::Zero(K));
            std::vector<std::vector<int>> C_best(n_nodes, std::vector<int>(static_cast<size_t>(K), 0));
            std::vector<int8_t> joint_cod(n_nodes, 0);
            for (int uid : bundle.tree.post_order) {
                const size_t u = static_cast<size_t>(uid);
                const auto& nd = nodes[u];
                if (uid == root_id) continue;
                if (nd.is_leaf || nd.children.empty()) {
                    const int tidx = bundle.leaf_taxon_for_node[u];
                    const int8_t st = (tidx >= 0) ? bundle.enc_codons[s][static_cast<size_t>(tidx)] : -1;
                    if (st >= 0 && st < K) {
                        for (int xp = 0; xp < K; ++xp) {
                            C_best[u][static_cast<size_t>(xp)] = st;
                            L_best[u](xp) = log_P_child[u](xp, st);
                        }
                    } else {
                        for (int xp = 0; xp < K; ++xp) {
                            int best_y = 0;
                            double best_lp = log_P_child[u](xp, 0);
                            for (int y = 1; y < K; ++y) {
                                if (log_P_child[u](xp, y) > best_lp) {
                                    best_lp = log_P_child[u](xp, y);
                                    best_y = y;
                                }
                            }
                            C_best[u][static_cast<size_t>(xp)] = best_y;
                            L_best[u](xp) = 0.0;
                        }
                    }
                } else {
                    Eigen::VectorXd score_y = Eigen::VectorXd::Zero(K);
                    for (int cid : nd.children) score_y += L_best[static_cast<size_t>(cid)];
                    for (int xp = 0; xp < K; ++xp) {
                        int best_y = 0;
                        double best_v = -std::numeric_limits<double>::infinity();
                        for (int y = 0; y < K; ++y) {
                            double v = log_P_child[u](xp, y) + score_y(y);
                            if (v > best_v) {
                                best_v = v;
                                best_y = y;
                            }
                        }
                        C_best[u][static_cast<size_t>(xp)] = best_y;
                        L_best[u](xp) = best_v;
                    }
                }
            }
            {
                const size_t r = static_cast<size_t>(root_id);
                Eigen::VectorXd score_root(K);
                for (int y = 0; y < K; ++y) {
                    score_root(y) = std::log(std::max<double>(eig.pi(y), 1e-300));
                }
                for (int cid : nodes[r].children) score_root += L_best[static_cast<size_t>(cid)];
                int best_r = 0;
                double best_rv = -std::numeric_limits<double>::infinity();
                for (int y = 0; y < K; ++y) {
                    if (score_root(y) > best_rv) {
                        best_rv = score_root(y);
                        best_r = y;
                    }
                }
                joint_cod[r] = static_cast<int8_t>(best_r);
                for (int uid : preorder) {
                    if (uid == root_id) continue;
                    const int p = nodes[static_cast<size_t>(uid)].parent_id;
                    joint_cod[static_cast<size_t>(uid)] =
                        static_cast<int8_t>(C_best[static_cast<size_t>(uid)][static_cast<size_t>(joint_cod[static_cast<size_t>(p)])]);
                }
            }

            // Record R3 marginals, marginal MAP, joint MAP, & Shannon entropy on internal nodes
            double max_nerr = 0.0;
            for (size_t iu = 0; iu < n_int; ++iu) {
                const size_t u = static_cast<size_t>(internal_nodes[iu]);
                Vector61Codon post = R_out[u].cwiseProduct(L_up[u]).cwiseMax(Scalar(0.0));
                Scalar ps = post.sum();
                if (ps > 0.0 && std::isfinite(ps)) post /= ps;
                else {
                    post = eig.pi;
                    Scalar pis = post.sum();
                    if (pis > 0.0) post /= pis;
                }
                max_nerr = std::max(max_nerr, std::abs(static_cast<double>(post.sum()) - 1.0));

                int best_c = 0;
                double best_pc = -1.0;
                std::array<double, 20> p_aa{};
                p_aa.fill(0.0);
                for (int c = 0; c < K; ++c) {
                    double pc = static_cast<double>(post(c));
                    if (pc > best_pc) {
                        best_pc = pc;
                        best_c = c;
                    }
                    int8_t a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                    if (a >= 0 && a < 20) p_aa[static_cast<size_t>(a)] += pc;
                }
                double h_aa = 0.0;
                for (int a = 0; a < 20; ++a) {
                    double pa = p_aa[static_cast<size_t>(a)];
                    if (pa > 1e-300) h_aa -= pa * std::log(pa);
                }

                asr.nodes[iu].p_r3_codon[s] = std::move(post);
                asr.nodes[iu].s_r3_marg[s] = static_cast<int8_t>(best_c);
                asr.nodes[iu].s_r3_joint[s] = joint_cod[u];
                asr.nodes[iu].p_r3_aa[s] = p_aa;
                aa_entropies[iu][s] = h_aa;
            }
            site_norm_err[s] = max_nerr;
        }
        for (double err : site_norm_err) {
            asr.max_r3_codon_norm_err = std::max(asr.max_r3_codon_norm_err, err);
        }

        // Precompute unary R4 shift (w_r4_unary - w_r3) & active site mask
        Eigen::Matrix<double, Eigen::Dynamic, 20, Eigen::RowMajor> unary_diff =
            (land.w_r4_unary - land.w_r3).template cast<double>();
        std::vector<uint8_t> site_coupled_or_shifted(L, 0);
        for (size_t i = 0; i < L; ++i) {
            if (!adj[i].empty() || unary_diff.row(static_cast<Eigen::Index>(i)).cwiseAbs().maxCoeff() > 1e-12) {
                site_coupled_or_shifted[i] = 1;
            }
        }

        // 2. Node-wise Epistatic Alt-All Clash Detection + Deterministic ICM + Blocked Gibbs
        std::vector<std::vector<EpistaticClashRow>> node_clashes(n_int);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic) if(n_int >= 4)
        #endif
        for (int64_t iui = 0; iui < static_cast<int64_t>(n_int); ++iui) {
            const size_t iu = static_cast<size_t>(iui);
            auto& row = asr.nodes[iu];

            double sum_h = 0.0;
            for (size_t i = 0; i < L; ++i) sum_h += aa_entropies[iu][i];
            row.mean_aa_entropy_r3 = (L > 0) ? (sum_h / static_cast<double>(L)) : 0.0;
            for (size_t i = 0; i < L; ++i) {
                row.max_r3_codon_norm_err = std::max(
                    row.max_r3_codon_norm_err,
                    std::abs(static_cast<double>(row.p_r3_codon[i].sum()) - 1.0)
                );
            }

            std::vector<std::vector<double>> log_p_r3(L, std::vector<double>(static_cast<size_t>(K), 0.0));
            std::vector<std::array<int, 20>> modal_codon(L);
            std::vector<int8_t> a_marg(L, 0);
            for (size_t i = 0; i < L; ++i) {
                modal_codon[i].fill(-1);
                std::array<double, 20> best_aa_pc{};
                best_aa_pc.fill(-1.0);
                for (int c = 0; c < K; ++c) {
                    double pc = static_cast<double>(row.p_r3_codon[i](c));
                    log_p_r3[i][static_cast<size_t>(c)] = std::log(std::max(pc, 1e-300));
                    int8_t a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                    if (a >= 0 && a < 20 && pc > best_aa_pc[static_cast<size_t>(a)]) {
                        best_aa_pc[static_cast<size_t>(a)] = pc;
                        modal_codon[i][static_cast<size_t>(a)] = c;
                    }
                }
                a_marg[i] = code_struct.codon_aa_idx[static_cast<size_t>(row.s_r3_marg[i])];
            }

            // Epistatic Alt-All Clash Detection in modal-codon space
            for (const auto& e : land.active_edges) {
                if (e.i < 0 || e.j < 0 || static_cast<size_t>(e.i) >= L || static_cast<size_t>(e.j) >= L) continue;
                const size_t ii = static_cast<size_t>(e.i);
                const size_t jj = static_cast<size_t>(e.j);
                const double hi = aa_entropies[iu][ii];
                const double hj = aa_entropies[iu][jj];
                if (std::min(hi, hj) <= 0.10) continue;

                const int c_hi = row.s_r3_marg[ii];
                const int c_hj = row.s_r3_marg[jj];
                const int a_hi = a_marg[ii];
                const int a_hj = a_marg[jj];

                std::array<double, 20> bg_i{}, bg_j{};
                for (int a = 0; a < 20; ++a) {
                    double vi = unary_diff(static_cast<Eigen::Index>(ii), a);
                    for (const auto& nb : adj[ii]) {
                        if (nb.nbr != e.j) {
                            vi += static_cast<double>(nb.J_self_nbr(a, a_marg[static_cast<size_t>(nb.nbr)]));
                        }
                    }
                    bg_i[static_cast<size_t>(a)] = vi;

                    double vj = unary_diff(static_cast<Eigen::Index>(jj), a);
                    for (const auto& nb : adj[jj]) {
                        if (nb.nbr != e.i) {
                            vj += static_cast<double>(nb.J_self_nbr(a, a_marg[static_cast<size_t>(nb.nbr)]));
                        }
                    }
                    bg_j[static_cast<size_t>(a)] = vj;
                }

                const double s_base =
                    log_p_r3[ii][static_cast<size_t>(c_hi)] +
                    log_p_r3[jj][static_cast<size_t>(c_hj)] +
                    bg_i[static_cast<size_t>(a_hi)] +
                    bg_j[static_cast<size_t>(a_hj)] +
                    static_cast<double>(e.J_ij(a_hi, a_hj));

                double best_delta = 0.0;
                int best_ai = -1, best_aj = -1;
                double best_min_p = 0.0;
                for (int ai = 0; ai < 20; ++ai) {
                    if (ai == a_hi) continue;
                    const double pi = row.p_r3_aa[ii][static_cast<size_t>(ai)];
                    const int cpi = modal_codon[ii][static_cast<size_t>(ai)];
                    if (pi < 0.05 || cpi < 0) continue;
                    for (int aj = 0; aj < 20; ++aj) {
                        if (aj == a_hj) continue;
                        const double pj = row.p_r3_aa[jj][static_cast<size_t>(aj)];
                        const int cpj = modal_codon[jj][static_cast<size_t>(aj)];
                        if (pj < 0.05 || cpj < 0) continue;
                        const double s_alt =
                            log_p_r3[ii][static_cast<size_t>(cpi)] +
                            log_p_r3[jj][static_cast<size_t>(cpj)] +
                            bg_i[static_cast<size_t>(ai)] +
                            bg_j[static_cast<size_t>(aj)] +
                            static_cast<double>(e.J_ij(ai, aj));
                        const double delta = s_alt - s_base;
                        if (delta > best_delta) {
                            best_delta = delta;
                            best_ai = ai;
                            best_aj = aj;
                            best_min_p = std::min(pi, pj);
                        }
                    }
                }
                if (best_delta > 0.25 && best_ai >= 0 && best_aj >= 0) {
                    EpistaticClashRow cr;
                    cr.node_id = row.node_id;
                    cr.node_name = row.node_name;
                    cr.idx_i_0based = e.i;
                    cr.idx_j_0based = e.j;
                    cr.codon_i_1based = static_cast<int>(bundle.orig_codon_pos_1based[ii]);
                    cr.codon_j_1based = static_cast<int>(bundle.orig_codon_pos_1based[jj]);
                    cr.r3_marg_pair_aa = std::string{
                        Preferences::INDEX_TO_AA[static_cast<size_t>(a_hi)],
                        Preferences::INDEX_TO_AA[static_cast<size_t>(a_hj)]
                    };
                    cr.alt_pair_aa = std::string{
                        Preferences::INDEX_TO_AA[static_cast<size_t>(best_ai)],
                        Preferences::INDEX_TO_AA[static_cast<size_t>(best_aj)]
                    };
                    cr.h_i = hi;
                    cr.h_j = hj;
                    cr.min_alt_p_r3 = best_min_p;
                    cr.delta_surrogate_nats = best_delta;
                    node_clashes[iu].push_back(std::move(cr));
                }
            }

            // Coupled Coordinate Ascent (ICM) initializing at Rung 3 marginal MAP
            std::vector<int8_t> c_cur = row.s_r3_marg;
            std::vector<int8_t> a_cur = a_marg;
            const int n_icm_sweeps = std::max(1, gibbs_sweeps);
            std::vector<double> c_scores(static_cast<size_t>(K));
            std::array<double, 20> aa_cond{};
            for (int sw = 0; sw < n_icm_sweeps; ++sw) {
                bool any_chg = false;
                for (size_t i = 0; i < L; ++i) {
                    if (!site_coupled_or_shifted[i]) continue;
                    for (int a = 0; a < 20; ++a) {
                        double v = unary_diff(static_cast<Eigen::Index>(i), a);
                        for (const auto& nb : adj[i]) {
                            v += static_cast<double>(nb.J_self_nbr(a, a_cur[static_cast<size_t>(nb.nbr)]));
                        }
                        aa_cond[static_cast<size_t>(a)] = v;
                    }
                    double cur_sc = log_p_r3[i][static_cast<size_t>(c_cur[i])] +
                                    aa_cond[static_cast<size_t>(a_cur[i])];
                    int best_c = c_cur[i];
                    double best_sc = cur_sc;
                    for (int c = 0; c < K; ++c) {
                        int8_t a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                        double sc = log_p_r3[i][static_cast<size_t>(c)] + aa_cond[static_cast<size_t>(a)];
                        if (sc > best_sc + 1e-14) {
                            best_sc = sc;
                            best_c = c;
                        }
                    }
                    if (best_c != c_cur[i]) {
                        c_cur[i] = static_cast<int8_t>(best_c);
                        a_cur[i] = code_struct.codon_aa_idx[static_cast<size_t>(best_c)];
                        any_chg = true;
                    }
                }
                if (!any_chg) break;
            }
            row.s_r4_map = c_cur;
            int n_diffs = 0;
            for (size_t i = 0; i < L; ++i) {
                if (row.s_r4_map[i] != row.s_r3_marg[i]) ++n_diffs;
            }
            row.n_r4_icm_diffs_vs_r3_marg = n_diffs;

            // Blocked/sitewise Rao-Blackwellized Gibbs sweeps
            row.p_r4_aa = row.p_r3_aa;
            std::vector<double> r4_aa_accum_sites(L * 20, 0.0);
            std::mt19937_64 rng_g(seed + 7919ULL * static_cast<uint64_t>(iu + 1));
            auto rand01 = [&]() -> double {
                return static_cast<double>(rng_g() >> 11) * 0x1.0p-53;
            };
            const int burn_sw = std::max(0, gibbs_sweeps);
            const int samp_sw = 64;
            for (int sw = 0; sw < burn_sw + samp_sw; ++sw) {
                const bool record = (sw >= burn_sw);
                for (size_t i = 0; i < L; ++i) {
                    if (!site_coupled_or_shifted[i]) continue;
                    for (int a = 0; a < 20; ++a) {
                        double v = unary_diff(static_cast<Eigen::Index>(i), a);
                        for (const auto& nb : adj[i]) {
                            v += static_cast<double>(nb.J_self_nbr(a, a_cur[static_cast<size_t>(nb.nbr)]));
                        }
                        aa_cond[static_cast<size_t>(a)] = v;
                    }
                    double max_lp = -std::numeric_limits<double>::infinity();
                    for (int c = 0; c < K; ++c) {
                        int8_t a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                        double lp = log_p_r3[i][static_cast<size_t>(c)] + aa_cond[static_cast<size_t>(a)];
                        c_scores[static_cast<size_t>(c)] = lp;
                        if (lp > max_lp) max_lp = lp;
                    }
                    double sum_w = 0.0;
                    std::array<double, 20> p_aa_cond{};
                    p_aa_cond.fill(0.0);
                    double cdf_g[64];
                    for (int c = 0; c < K; ++c) {
                        double w = std::exp(c_scores[static_cast<size_t>(c)] - max_lp);
                        sum_w += w;
                        cdf_g[c] = sum_w;
                        int8_t a = code_struct.codon_aa_idx[static_cast<size_t>(c)];
                        if (a >= 0 && a < 20) p_aa_cond[static_cast<size_t>(a)] += w;
                    }
                    if (record && sum_w > 0.0) {
                        for (int a = 0; a < 20; ++a) {
                            r4_aa_accum_sites[i * 20 + static_cast<size_t>(a)] += p_aa_cond[static_cast<size_t>(a)] / sum_w;
                        }
                    }
                    if (sum_w > 0.0) {
                        double target = rand01() * sum_w;
                        auto it = std::lower_bound(cdf_g, cdf_g + K, target);
                        int pick = static_cast<int>(std::min<std::ptrdiff_t>(K - 1, it - cdf_g));
                        c_cur[i] = static_cast<int8_t>(pick);
                        a_cur[i] = code_struct.codon_aa_idx[static_cast<size_t>(pick)];
                    }
                }
            }
            for (size_t i = 0; i < L; ++i) {
                if (site_coupled_or_shifted[i]) {
                    for (int a = 0; a < 20; ++a) {
                        row.p_r4_aa[i][static_cast<size_t>(a)] = r4_aa_accum_sites[i * 20 + static_cast<size_t>(a)] / static_cast<double>(samp_sw);
                    }
                }
            }

            // Build NT & AA strings for R3 marginal, R3 joint Pupko, and R4 MAP
            row.r3_marg_nt_seq.reserve(3 * L);
            row.r3_marg_aa_seq.reserve(L);
            row.r3_joint_nt_seq.reserve(3 * L);
            row.r3_joint_aa_seq.reserve(L);
            row.r4_map_nt_seq.reserve(3 * L);
            row.r4_map_aa_seq.reserve(L);
            for (size_t i = 0; i < L; ++i) {
                auto add_state = [&](int8_t c, std::string& nt, std::string& aa) {
                    nt += code_struct.sense_codons[static_cast<size_t>(c)];
                    aa.push_back(Preferences::INDEX_TO_AA[static_cast<size_t>(code_struct.codon_aa_idx[static_cast<size_t>(c)])]);
                };
                add_state(row.s_r3_marg[i], row.r3_marg_nt_seq, row.r3_marg_aa_seq);
                add_state(row.s_r3_joint[i], row.r3_joint_nt_seq, row.r3_joint_aa_seq);
                add_state(row.s_r4_map[i], row.r4_map_nt_seq, row.r4_map_aa_seq);
            }
        }

        for (size_t iu = 0; iu < n_int; ++iu) {
            asr.n_total_icm_codon_diffs += asr.nodes[iu].n_r4_icm_diffs_vs_r3_marg;
            asr.clash_sites.insert(
                asr.clash_sites.end(),
                std::make_move_iterator(node_clashes[iu].begin()),
                std::make_move_iterator(node_clashes[iu].end())
            );
        }
        std::sort(asr.clash_sites.begin(), asr.clash_sites.end(),
                  [](const EpistaticClashRow& a, const EpistaticClashRow& b) {
                      return a.delta_surrogate_nats > b.delta_surrogate_nats;
                  });

        // 3. Branch Mutation-Order Posteriors P(i < j | s_u, s_v, T_b)
        if (n_order_bridges > 0 && !land.active_edges.empty()) {
            const HobolthStonePrecomp pre = build_hobolth_stone_precomp(code_struct, qmut, land, adj);
            std::vector<std::vector<BranchMutationOrderRow>> branch_orders_per_node(n_nodes);

            auto node_name_str = [&](int uid) -> std::string {
                const auto& nd = nodes[static_cast<size_t>(uid)];
                if (!nd.name.empty()) return nd.name;
                int iu = node_to_internal[static_cast<size_t>(uid)];
                if (iu >= 0) return asr.nodes[static_cast<size_t>(iu)].node_name;
                return "node_" + std::to_string(uid);
            };

            #ifdef _OPENMP
            #pragma omp parallel for schedule(dynamic) if(n_nodes >= 4)
            #endif
            for (int64_t vi = 0; vi < static_cast<int64_t>(n_nodes); ++vi) {
                const int v = static_cast<int>(vi);
                if (v == root_id) continue;
                const int u = nodes[static_cast<size_t>(v)].parent_id;
                if (u < 0 || static_cast<size_t>(u) >= n_nodes) continue;
                const double T_b = static_cast<double>(c_tree) * std::max<double>(0.0, nodes[static_cast<size_t>(v)].branch_length);
                if (T_b <= 1e-9) continue;

                const int iu_p = node_to_internal[static_cast<size_t>(u)];
                if (iu_p < 0) continue;
                const std::vector<int8_t>& c_u = asr.nodes[static_cast<size_t>(iu_p)].s_r4_map;

                const int iu_c = node_to_internal[static_cast<size_t>(v)];
                std::vector<int8_t> c_v(L, -1);
                if (iu_c >= 0) {
                    c_v = asr.nodes[static_cast<size_t>(iu_c)].s_r4_map;
                } else {
                    const int tidx = bundle.leaf_taxon_for_node[static_cast<size_t>(v)];
                    if (tidx < 0) continue;
                    for (size_t s = 0; s < L; ++s) {
                        int8_t st = bundle.enc_codons[s][static_cast<size_t>(tidx)];
                        c_v[s] = (st >= 0 && st < K) ? st : c_u[s]; // unobserved leaf column -> keep parent codon (no change)
                    }
                }

                std::vector<std::pair<int, int>> active_branch_edges;
                for (const auto& e : land.active_edges) {
                    if (e.i < 0 || e.j < 0 || static_cast<size_t>(e.i) >= L || static_cast<size_t>(e.j) >= L) continue;
                    const size_t ii = static_cast<size_t>(e.i);
                    const size_t jj = static_cast<size_t>(e.j);
                    if (iu_c < 0) {
                        const int tidx = bundle.leaf_taxon_for_node[static_cast<size_t>(v)];
                        if (tidx < 0 || bundle.enc_codons[ii][static_cast<size_t>(tidx)] < 0 ||
                            bundle.enc_codons[jj][static_cast<size_t>(tidx)] < 0) {
                            continue;
                        }
                    }
                    int aui = code_struct.codon_aa_idx[static_cast<size_t>(c_u[ii])];
                    int avi = code_struct.codon_aa_idx[static_cast<size_t>(c_v[ii])];
                    int auj = code_struct.codon_aa_idx[static_cast<size_t>(c_u[jj])];
                    int avj = code_struct.codon_aa_idx[static_cast<size_t>(c_v[jj])];
                    if (aui != avi && auj != avj) {
                        active_branch_edges.emplace_back(e.i, e.j);
                    }
                }
                if (active_branch_edges.empty()) continue;

                branch_orders_per_node[static_cast<size_t>(v)] = eval_branch_mutation_orders_batch(
                    pre, code_struct, land, adj, c_u, c_v, T_b, active_branch_edges,
                    bundle.orig_codon_pos_1based, n_order_bridges,
                    seed + 131071ULL * static_cast<uint64_t>(v + 1),
                    u, v, node_name_str(u), node_name_str(v)
                );
            }
            for (size_t v = 0; v < n_nodes; ++v) {
                asr.branch_orders.insert(
                    asr.branch_orders.end(),
                    std::make_move_iterator(branch_orders_per_node[v].begin()),
                    std::make_move_iterator(branch_orders_per_node[v].end())
                );
            }
        }
        return asr;
    }

    static std::vector<Scalar> eval_rung3_site_log_likelihoods(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        Scalar c_tree,
        bool use_landscape_cf3x4 = false
    ) {
        if (land.num_sites != bundle.L) {
            throw std::invalid_argument("eval_rung3_site_log_likelihoods: site count mismatch");
        }
        const ExpCMCodeStructure& code_struct = ExpCMCodeStructure::get(*bundle.gcode);
        const HyphAeonMultiHitQMut qmut = build_qmut_from_landscape(
            bundle, land, code_struct, use_landscape_cf3x4
        );
        auto eigs = epistatic_detail::build_all_site_eigs(
            code_struct, qmut, land.w_r3, land.alpha_r3, land.omega_r3, land.m_max
        );
        return epistatic_detail::eval_all_site_lls_given_eigs(bundle, eigs, c_tree);
    }

    static EpistaticAnalysisResult run(
        const EpistaticBundle& bundle,
        const LandscapePriors& land,
        const EpistaticConfig& cfg = EpistaticConfig{}
    ) {
        if (land.num_sites != bundle.L) {
            throw std::invalid_argument(
                "EpistaticLandscape::run: landscape sites (" + std::to_string(land.num_sites) +
                ") != bundle sites (" + std::to_string(bundle.L) + ")"
            );
        }
        const ExpCMCodeStructure& code_struct = ExpCMCodeStructure::get(*bundle.gcode);
        const HyphAeonMultiHitQMut qmut = build_qmut_from_landscape(
            bundle, land, code_struct, cfg.use_landscape_cf3x4
        );
        const EpistaticAdjacency adj = build_epistatic_adjacency(land);
        const std::vector<int8_t> ref_aa = resolve_reference_aa_indices(bundle, land);

        EpistaticAnalysisResult res;
        res.gene_id = land.gene_id;
        res.L = bundle.L;
        res.N = bundle.N;
        res.n_obs = bundle.n_obs;
        res.e_wt_ref = compute_potts_energy_r4(land, adj, ref_aa);
        res.n_active_undir_edges = land.active_edges.size();
        res.active_partners_per_site = (bundle.L > 0)
            ? (2.0 * static_cast<double>(res.n_active_undir_edges) / static_cast<double>(bundle.L)) : 0.0;
        if (!land.rho_i.empty()) {
            double s_all = 0.0, s_c = 0.0;
            size_t nc = 0;
            for (size_t i = 0; i < bundle.L; ++i) {
                s_all += land.rho_i[i];
                if (!adj[i].empty()) { s_c += land.rho_i[i]; ++nc; }
            }
            res.mean_rho_all = s_all / static_cast<double>(bundle.L);
            res.mean_rho_coupled = (nc > 0) ? (s_c / static_cast<double>(nc)) : 1.0;
        }
        res.db_61L_max_error = verify_61L_detailed_balance(
            *bundle.gcode, code_struct, qmut, land, adj, cfg.seed + 1985ULL
        );

        auto med_idxs = core::hyphaeon_sel::select_k_dispersed_medoids(bundle.dist_mat, bundle.enc_tcag, 4);
        const size_t Kmed = med_idxs.size();
        Eigen::MatrixXd sub_d = Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(Kmed), static_cast<Eigen::Index>(Kmed));
        std::vector<std::vector<int64_t>> sub_enc(bundle.L, std::vector<int64_t>(Kmed, 61));
        for (size_t a = 0; a < Kmed; ++a) {
            res.medoid_taxon_names.push_back(bundle.taxa[med_idxs[a]]);
            for (size_t b = 0; b < Kmed; ++b) {
                sub_d(static_cast<Eigen::Index>(a), static_cast<Eigen::Index>(b)) =
                    bundle.dist_mat(static_cast<Eigen::Index>(med_idxs[a]), static_cast<Eigen::Index>(med_idxs[b]));
            }
            for (size_t i = 0; i < bundle.L; ++i) sub_enc[i][a] = bundle.enc_tcag[i][med_idxs[a]];
        }
        res.global_k4_acl_weights = core::hyphaeon_sel::compute_global_acl_tree_weights(sub_d, 0.02, &sub_enc);

        res.provenance.ref_taxon_name = land.reference_taxon;
        res.provenance.m_max = static_cast<double>(land.m_max);
        res.provenance.depth_gate_pairs_active = land.depth_gate_pairs_active;
        res.provenance.n_bridges = cfg.n_bridges;

        res.ladder = evaluate_ladder(
            bundle, land, code_struct, qmut, adj, cfg,
            &res.stage_timings.rung0_to_2_sec,
            &res.stage_timings.rung3_tree_mle_sec,
            &res.stage_timings.rung4_hobolth_stone_bridges_sec
        );
        const std::vector<StratifiedTipPair> cherry_pairs = select_stratified_tip_pairs(
            bundle, static_cast<double>(res.ladder.c_r3)
        );
        const CherryChimeraSummary cherry_sum = compute_cherry_chimera_work(bundle, land, cherry_pairs);
        res.epistatic_pairs = extract_epistatic_pairs(bundle, land, ref_aa, &cherry_sum);

        if (!cfg.mutation_specs.empty()) {
            res.scored_variants = score_mutation_specs(
                bundle, land, adj, ref_aa, cfg.mutation_specs, cfg.allow_imputed_ref
            );
        }
        for (int rep = 0; rep < cfg.simulate_replicates; ++rep) {
            res.simulations.push_back(simulate_coupled_tree(
                bundle, code_struct, qmut, land, adj, res.ladder.c_r3, cfg.seed + static_cast<uint64_t>(rep)
            ));
        }
        if (cfg.sample_denovo > 0) {
            res.denovo_samples = sample_denovo_equilibrium(
                code_struct, qmut, land, adj, ref_aa,
                cfg.sample_denovo, cfg.mh_steps_per_site, cfg.seed + 59ULL
            );
        }
        if (cfg.run_asr) {
            const auto t_asr0 = std::chrono::steady_clock::now();
            res.asr_result = run_epistatic_asr(
                bundle, land, res.ladder.c_r3,
                cfg.asr_gibbs_sweeps, cfg.asr_order_bridges,
                cfg.use_landscape_cf3x4, cfg.seed
            );
            const auto t_asr1 = std::chrono::steady_clock::now();
            res.stage_timings.asr_sec = std::chrono::duration<double>(t_asr1 - t_asr0).count();
        }
        return res;
    }

    static std::string render_standalone_html_from_json_string(const std::string& json_str) {
        nlohmann::json doc = nlohmann::json::parse(json_str);
        auto esc_html = [](const std::string& s) -> std::string {
            std::string out;
            out.reserve(s.size());
            for (char c : s) {
                switch (c) {
                    case '&': out += "&amp;"; break;
                    case '<': out += "&lt;"; break;
                    case '>': out += "&gt;"; break;
                    case '"': out += "&quot;"; break;
                    case '\'': out += "&#39;"; break;
                    default: out += c; break;
                }
            }
            return out;
        };
        const std::string safe_json = [&]() {
            std::string raw = doc.dump();
            std::string out;
            out.reserve(raw.size());
            for (size_t i = 0; i < raw.size(); ++i) {
                if (raw[i] == '<') out += "\\u003c";
                else out += raw[i];
            }
            return out;
        }();
        std::string title = "HyphAeon-Gen Epistatic Landscape Report";
        if (doc.contains("input") && doc["input"].is_object() &&
            doc["input"].contains("gene_id") && doc["input"]["gene_id"].is_string()) {
            std::string gid = doc["input"]["gene_id"].get<std::string>();
            if (!gid.empty()) title += " — " + esc_html(gid);
        }
        std::ostringstream html;
        html << "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">\n"
             << "<title>" << title << "</title>\n"
             << "<style>"
             << "body{font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Roboto,sans-serif;margin:0;padding:24px;background:#f7f9fc;color:#1b2430;}"
             << ".card{background:#fff;border:1px solid #dfe5ee;border-radius:10px;padding:18px;margin-bottom:18px;box-shadow:0 1px 3px rgba(0,0,0,0.04);}"
             << "h1,h2{margin:0 0 12px 0;font-weight:600;} table{width:100%;border-collapse:collapse;font-size:13px;}"
             << "th,td{padding:7px 10px;border-bottom:1px solid #eaeef4;text-align:left;} th{background:#f1f5f9;font-weight:600;}"
             << ".grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:12px;}"
             << ".kpi{background:#f8fafc;border:1px solid #e2e8f0;border-radius:8px;padding:12px;}"
             << ".kpi .k{font-size:12px;color:#64748b;} .kpi .v{font-size:20px;font-weight:600;margin-top:4px;}"
             << "</style></head><body>\n"
             << "<div class=\"card\"><h1>" << title << "</h1><div id=\"kpis\" class=\"grid\"></div></div>\n"
             << "<div class=\"card\"><h2>Evolutionary Model Ladder (Rung 0 &rarr; Rung 4 Sparse-J)</h2><div id=\"ladder\"></div></div>\n"
             << "<div class=\"card\"><h2>Top Coupled Epistatic Residue Pairs</h2><div id=\"pairs\"></div></div>\n"
             << "<div class=\"card\" id=\"variants-card\" style=\"display:none;\"><h2>Scored Mutants (&Delta;E / &Delta;&Delta;E)</h2><div id=\"variants\"></div></div>\n"
             << "<script>const DATA=" << safe_json << ";\n"
             << "(function(){\n"
             << "const fmt=(x,d=3)=>(x===null||x===undefined||Number.isNaN(Number(x)))?'n/a':Number(x).toFixed(d);\n"
             << "const esc=s=>String(s==null?'':s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/\"/g,'&quot;').replace(/'/g,'&#39;');\n"
             << "const inp=DATA.input||{}, inv=DATA.sparsej_invariants||{}, hs=DATA.hobolth_stone_diagnostic||{};\n"
             << "const kpis=[['Codons (L)',inp.num_sites],['Taxa (N)',inp.num_taxa],['Observed Codons',inp.n_observed_codons],"
             << "['Active Edges',inv.n_active_undir_edges],['DB 61^L Max Err',(inv.db_61L_max_error!=null&&Number.isFinite(Number(inv.db_61L_max_error)))?Number(inv.db_61L_max_error).toExponential(2):'n/a'],"
             << "['Hobolth-Stone dLL (nats)',hs.hobolth_stone_delta_nats!==undefined?fmt(hs.hobolth_stone_delta_nats,2):'n/a']];\n"
             << "document.getElementById('kpis').innerHTML=kpis.map(([k,v])=>`<div class='kpi'><div class='k'>${esc(k)}</div><div class='v'>${esc(v)}</div></div>`).join('');\n"
             << "const rungs=(DATA.fits||{}).ladder_rungs||{};\n"
             << "const rkeys=Object.keys(rungs);\n"
             << "document.getElementById('ladder').innerHTML='<table><thead><tr><th>Rung</th><th>k</th><th>Status</th><th>LogL</th><th>AIC</th><th>BIC</th><th>Details</th></tr></thead><tbody>'+"
             << "rkeys.map(k=>{const r=rungs[k];const det=r.c_tree!==undefined?`c=${fmt(r.c_tree,4)}`:(r.hobolth_stone_delta_nats!==undefined&&r.hobolth_stone_delta_nats!==null?`dHS=${fmt(r.hobolth_stone_delta_nats,2)}, ESS=${fmt(r.hobolth_stone_mean_ESS,1)}`:'-');"
             << "return `<tr><td><b>${esc(k)}</b></td><td>${esc(r.n_params)}</td><td>${esc(r.fit_status||'-')}</td><td>${fmt(r.tree_total_ll,3)}</td><td>${fmt(r.aic,2)}</td><td>${fmt(r.bic,2)}</td><td>${esc(det)}</td></tr>`;}).join('')+'</tbody></table>';\n"
             << "const prs=(DATA.epistatic_pairs||[]).slice(0,50);\n"
             << "document.getElementById('pairs').innerHTML='<table><thead><tr><th>#</th><th>Sites (1b)</th><th>Ref AA</th><th>||J||_F</th><th>J_ref</th><th>ESM2</th><th>Co-mut / Tot</th><th>Fisher p</th><th>Favorable</th></tr></thead><tbody>'+"
             << "prs.map(p=>`<tr><td>${esc(p.rank)}</td><td>${esc(p.codon_i_1based)}:${esc(p.codon_j_1based)}</td><td>${esc(p.ref_aa_i)}${esc(p.ref_aa_j)}</td><td>${fmt(p.J_frobenius,4)}</td><td>${fmt(p.J_ref_pair,4)}</td><td>${fmt(p.esm2_contact_prob,3)}</td><td>${esc(p.n_same_branch_co_mut)}/${esc(p.n_branches_total)}</td><td>${(p.branch_co_mut_fisher_p!=null&&Number.isFinite(Number(p.branch_co_mut_fisher_p)))?Number(p.branch_co_mut_fisher_p).toExponential(2):'n/a'}</td><td>${esc(p.top_favorable_pairs||'-')}</td></tr>`).join('')+'</tbody></table>';\n"
             << "const vs=DATA.scored_variants||[]; if(vs.length>0){document.getElementById('variants-card').style.display='block';"
             << "document.getElementById('variants').innerHTML='<table><thead><tr><th>Mutation</th><th>Depth</th><th>dE Rung3</th><th>dE Rung4</th><th>Sum Singles</th><th>ddE Epistasis</th><th>Damage</th></tr></thead><tbody>'+"
             << "vs.map(v=>`<tr><td><b>${esc(v.mutation)}</b></td><td>${esc(v.depth)}</td><td>${fmt(v.delta_E_rung3,4)}</td><td>${fmt(v.delta_E_rung4_sparsej,4)}</td><td>${fmt(v.sum_single_delta_E_rung4,4)}</td><td>${fmt(v.epistatic_ddE_rung4,4)}</td><td>${fmt(v.predicted_damage_score,4)}</td></tr>`).join('')+'</tbody></table>';}\n"
             << "})();\n</script></body></html>\n";
        return html.str();
    }
};

inline nlohmann::json EpistaticASRResult::to_json(const EpistaticBundle& bundle) const {
    return [&]() {
        nlohmann::json j = to_json();
        j["orig_codon_pos_1based"] = bundle.orig_codon_pos_1based;
        return j;
    }();
}

inline nlohmann::json EpistaticASRResult::to_json() const {
    nlohmann::json nodes_j = nlohmann::json::array();
    for (const auto& nd : nodes) {
        nlohmann::json r3_aa_j = nlohmann::json::array();
        nlohmann::json r4_aa_j = nlohmann::json::array();
        for (size_t s = 0; s < nd.p_r3_aa.size(); ++s) {
            nlohmann::json r3_row = nlohmann::json::array();
            nlohmann::json r4_row = nlohmann::json::array();
            for (int a = 0; a < 20; ++a) {
                r3_row.push_back(epistatic_detail::round_n(nd.p_r3_aa[s][static_cast<size_t>(a)], 6));
                r4_row.push_back(epistatic_detail::round_n(nd.p_r4_aa[s][static_cast<size_t>(a)], 6));
            }
            r3_aa_j.push_back(std::move(r3_row));
            r4_aa_j.push_back(std::move(r4_row));
        }
        nodes_j.push_back({
            {"node_id", nd.node_id},
            {"node_name", nd.node_name},
            {"mean_aa_entropy_r3", epistatic_detail::round_n(nd.mean_aa_entropy_r3, 5)},
            {"n_r4_icm_diffs_vs_r3_marg", nd.n_r4_icm_diffs_vs_r3_marg},
            {"max_r3_codon_norm_err", nd.max_r3_codon_norm_err},
            {"r3_marg_nt_seq", nd.r3_marg_nt_seq},
            {"r3_marg_aa_seq", nd.r3_marg_aa_seq},
            {"r3_joint_nt_seq", nd.r3_joint_nt_seq},
            {"r3_joint_aa_seq", nd.r3_joint_aa_seq},
            {"r4_map_nt_seq", nd.r4_map_nt_seq},
            {"r4_map_aa_seq", nd.r4_map_aa_seq},
            {"p_r3_aa", std::move(r3_aa_j)},
            {"p_r4_aa", std::move(r4_aa_j)}
        });
    }

    nlohmann::json clashes_j = nlohmann::json::array();
    for (const auto& cr : clash_sites) {
        clashes_j.push_back({
            {"node_id", cr.node_id},
            {"node_name", cr.node_name},
            {"idx_i_0based", cr.idx_i_0based},
            {"idx_j_0based", cr.idx_j_0based},
            {"codon_i_1based", cr.codon_i_1based},
            {"codon_j_1based", cr.codon_j_1based},
            {"r3_marg_pair_aa", cr.r3_marg_pair_aa},
            {"alt_pair_aa", cr.alt_pair_aa},
            {"h_i", epistatic_detail::round_n(cr.h_i, 5)},
            {"h_j", epistatic_detail::round_n(cr.h_j, 5)},
            {"min_alt_p_r3", epistatic_detail::round_n(cr.min_alt_p_r3, 5)},
            {"delta_surrogate_nats", epistatic_detail::round_n(cr.delta_surrogate_nats, 5)}
        });
    }

    nlohmann::json orders_j = nlohmann::json::array();
    for (const auto& bo : branch_orders) {
        orders_j.push_back({
            {"parent_node_id", bo.parent_node_id},
            {"child_node_id", bo.child_node_id},
            {"parent_name", bo.parent_name},
            {"child_name", bo.child_name},
            {"branch_length_r3", epistatic_detail::round_n(bo.branch_length_r3, 5)},
            {"idx_i_0based", bo.idx_i_0based},
            {"idx_j_0based", bo.idx_j_0based},
            {"codon_i_1based", bo.codon_i_1based},
            {"codon_j_1based", bo.codon_j_1based},
            {"mutation_i", std::string(1, bo.parent_aa_i) + std::to_string(bo.codon_i_1based) + bo.child_aa_i},
            {"mutation_j", std::string(1, bo.parent_aa_j) + std::to_string(bo.codon_j_1based) + bo.child_aa_j},
            {"n_bridges", bo.n_bridges},
            {"prob_i_before_j_r4", epistatic_detail::round_n(bo.prob_i_before_j_r4, 5)},
            {"prob_j_before_i_r4", epistatic_detail::round_n(bo.prob_j_before_i_r4, 5)},
            {"prob_tie_r4", epistatic_detail::round_n(bo.prob_tie_r4, 5)},
            {"prob_i_before_j_r3_proposal", epistatic_detail::round_n(bo.prob_i_before_j_r3_proposal, 5)},
            {"branch_ess", epistatic_detail::round_n(bo.branch_ess, 3)},
            {"delta_E_int_i_first_minus_j_first", epistatic_detail::round_n(bo.delta_E_int_i_first_minus_j_first, 5)}
        });
    }

    return {
        {"schema", "hyphy3_hyphaeon_asr_v1"},
        {"num_sites", L},
        {"num_taxa", N},
        {"n_internal_nodes", nodes.size()},
        {"orig_codon_pos_1based", orig_codon_pos_1based},
        {"c_tree_used", epistatic_detail::round_n(c_tree_used, 5)},
        {"gibbs_sweeps", gibbs_sweeps},
        {"n_order_bridges", n_order_bridges},
        {"max_r3_codon_norm_err", max_r3_codon_norm_err},
        {"n_total_icm_codon_diffs", n_total_icm_codon_diffs},
        {"epistatic_clash_sites", std::move(clashes_j)},
        {"branch_mutation_orders", std::move(orders_j)},
        {"nodes", std::move(nodes_j)}
    };
}

inline std::string EpistaticASRResult::to_fasta() const {
    std::ostringstream os;
    for (const auto& nd : nodes) {
        os << ">" << nd.node_name << "\n" << nd.r4_map_nt_seq << "\n";
    }
    return os.str();
}

inline nlohmann::json EpistaticAnalysisResult::to_v3_json(
    const LandscapePriors& land,
    const EpistaticBundle& bundle
) const {
    auto pack_rung = [&](Scalar ll, int k, const std::string& status, bool amortized, nlohmann::json extra) {
        const bool valid_mle = (status == "converged" || status == "approximate_grid") && std::isfinite(ll);
        const double dn = static_cast<double>(std::max<size_t>(n_obs, 1));
        nlohmann::json d = {
            {"fit_status", status},
            {"n_params", k},
            {"uses_alignment_conditioned_neural_fields", amortized},
            {"bic_n_obs_basis", "non_gap_sense_codons"},
            {"bic_n_obs", n_obs},
            {"tree_total_ll", std::isfinite(ll) ? nlohmann::json(epistatic_detail::round_n(ll, 4)) : nlohmann::json(nullptr)},
            {"tree_ll_per_codon", std::isfinite(ll) ? nlohmann::json(epistatic_detail::round_n(ll / static_cast<double>(std::max<size_t>(L, 1)), 5)) : nlohmann::json(nullptr)},
            {"aic", valid_mle ? nlohmann::json(epistatic_detail::round_n(2.0 * k - 2.0 * ll, 3)) : nlohmann::json(nullptr)},
            {"bic", valid_mle ? nlohmann::json(epistatic_detail::round_n(static_cast<double>(k) * std::log(dn) - 2.0 * ll, 3)) : nlohmann::json(nullptr)}
        };
        for (auto it = extra.begin(); it != extra.end(); ++it) d[it.key()] = it.value();
        return d;
    };

    nlohmann::json rungs_j = nlohmann::json::object();
    rungs_j["Rung0_MG94_CF3x4_MultiHit"] = pack_rung(
        ladder.ll_r0, 2, ladder.r0_status, false,
        {{"c_tree", epistatic_detail::round_n(ladder.c_r0, 5)},
         {"omega_0", epistatic_detail::round_n(ladder.omega_r0, 5)},
         {"optimizer_nit", ladder.r0_nit}}
    );
    if (ladder.has_fel) {
        rungs_j["Rung1_Sitewise_FEL"] = pack_rung(
            ladder.fel.total_ll, static_cast<int>(2 * L + 1), "approximate_grid", false,
            {{"estimation_method", "coarse_f64_grid_plus_3step_refinement"},
             {"p_value_adjustment", "nominal_unadjusted_chi2_df1"},
             {"n_sites_at_rate_bounds", ladder.fel.n_sites_at_rate_bounds},
             {"n_diversifying_p010", ladder.fel.n_diversifying_p010},
             {"n_purifying_p010", ladder.fel.n_purifying_p010}}
        );
    }
    rungs_j["Rung2a_Dispersed_K4_ESM2"] = pack_rung(
        ladder.ll_r2a, 3, ladder.r2a_status, false,
        {{"c_tree", epistatic_detail::round_n(ladder.c_r2a, 5)},
         {"beta_0", epistatic_detail::round_n(ladder.beta_r2a, 5)},
         {"omega_2a", epistatic_detail::round_n(ladder.omega_r2a, 5)},
         {"optimizer_nit", ladder.r2a_nit}}
    );
    if (ladder.has_efel) {
        rungs_j["Rung2b_Sitewise_ExcessFEL"] = pack_rung(
            ladder.efel.total_ll, static_cast<int>(2 * L + 2), "approximate_grid", false,
            {{"estimation_method", "coarse_f64_grid_plus_3step_refinement"},
             {"p_value_adjustment", "nominal_unadjusted_chi2_df1"},
             {"n_sites_at_rate_bounds", ladder.efel.n_sites_at_rate_bounds},
             {"n_diversifying_excess_p010", ladder.efel.n_diversifying_p010},
             {"n_purifying_excess_p010", ladder.efel.n_purifying_p010}}
        );
    }
    if (ladder.has_eb_dirichlet) {
        rungs_j["Rung2c_EB_Dirichlet"] = pack_rung(
            ladder.ll_r2c, 1, ladder.r2c_status, false,
            {{"c_tree", epistatic_detail::round_n(ladder.c_r2c, 5)},
             {"optimizer_at_bounds", ladder.r2c_at_bounds},
             {"tau_eb", 0.01832},
             {"alpha_eb", 14.51},
             {"gamma_eb", 1.0},
             {"omega_eb", 1.0}}
        );
    }
    rungs_j["Rung3_HyphAeon_Site"] = pack_rung(
        ladder.ll_r3, 1, ladder.r3_status, true,
        {{"c_tree", epistatic_detail::round_n(ladder.c_r3, 5)},
         {"optimizer_at_bounds", ladder.r3_at_bounds},
         {"n_sites_omega_e_gt_1_05", ladder.n_sites_omega_e_gt_1_05}}
    );

    const auto& hs = ladder.hobolth_stone;
    const bool hs_ok = (hs.status == "ok");
    auto pack_stratum = [](const HobolthStoneStratumDiag& sd) -> nlohmann::json {
        return {
            {"n_pairs", sd.n_pairs},
            {"mean_ess", sd.n_pairs > 0 ? epistatic_detail::round_n(sd.mean_ess, 2) : 0.0},
            {"min_ess", sd.n_pairs > 0 ? epistatic_detail::round_n(sd.min_ess, 2) : 0.0},
            {"delta_nats", epistatic_detail::round_n(sd.delta_nats, 4)},
            {"pure_dynamic_delta_nats", epistatic_detail::round_n(sd.pure_dynamic_delta_nats, 4)}
        };
    };
    nlohmann::json ess_stratum_j = {
        {"shallow", pack_stratum(hs.shallow)},
        {"medium", pack_stratum(hs.medium)},
        {"deep", pack_stratum(hs.deep)}
    };
    nlohmann::json w_samp_j = hs.mean_cherry_chimera_work_W.has_value()
        ? nlohmann::json(epistatic_detail::round_n(*hs.mean_cherry_chimera_work_W, 5))
        : nlohmann::json(nullptr);
    nlohmann::json w_sis_j = hs.true_sister_cherry_chimera_work_W.has_value()
        ? nlohmann::json(epistatic_detail::round_n(*hs.true_sister_cherry_chimera_work_W, 5))
        : nlohmann::json(nullptr);

    nlohmann::json hs_pair_diag = {
        {"status", hs.status},
        {"sampling_protocol", hs.sampling_protocol},
        {"c_tree_used", epistatic_detail::round_n(ladder.c_r3, 5)},
        {"n_bridges", hs.n_bridges},
        {"n_pairs_selected", hs.n_pairs_selected},
        {"n_pairs_contributing", hs.n_pairs_contributing},
        {"n_unique_tips", hs.n_unique_tips},
        {"n_true_sister_pairs", hs.n_true_sister_pairs},
        {"n_pair_codon_obs", hs.n_cherry_codon_obs},
        {"n_sites_deleted_missing", hs.n_sites_deleted_missing},
        {"delta_total_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.r4_hobolth_stone_delta_total_nats, 4)) : nlohmann::json(nullptr)},
        {"delta_se_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.r4_hobolth_stone_delta_se_nats, 4)) : nlohmann::json(nullptr)},
        {"onebody_mf_rho_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.onebody_mf_rho_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"onebody_medoid_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.onebody_medoid_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"pure_dynamic_epistasis_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.pure_dynamic_epistasis_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"pure_dynamic_over_medoid_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.pure_dynamic_over_medoid_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"composite_r3_plus_sampled_pair_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(ladder.ll_r3 + hs.r4_hobolth_stone_delta_total_nats, 4)) : nlohmann::json(nullptr)},
        {"mean_ESS", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.mean_ESS, 2)) : nlohmann::json(nullptr)},
        {"min_ESS", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.min_ESS, 2)) : nlohmann::json(nullptr)},
        {"median_ESS", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.median_ESS, 2)) : nlohmann::json(nullptr)},
        {"ess_by_stratum", ess_stratum_j},
        {"n_double_var_coupled_cherry_events", hs.n_double_var_coupled_cherry_events},
        {"mean_cherry_chimera_work_W", w_samp_j},
        {"n_true_sister_double_var_events", hs.n_true_sister_double_var_events},
        {"true_sister_cherry_chimera_work_W", w_sis_j},
        {"n_truncated_site_caches", hs.n_truncated_site_caches},
        {"max_omitted_poisson_mass", hs.max_omitted_poisson_mass}
    };

    rungs_j["Rung4_HyphAeon_SparseJ"] = {
        {"fit_status", ladder.r4_proxy_status},
        {"n_params", 1},
        {"uses_alignment_conditioned_neural_fields", true},
        {"tree_likelihood_status", "unsupported"},
        {"tree_likelihood_reason", "Exact 61^L coupled Felsenstein tree marginalization is intractable; sampled tip-pair Hobolth-Stone bridge gains are reported separately."},
        {"tree_total_ll", nullptr},
        {"tree_ll_per_codon", nullptr},
        {"aic", nullptr},
        {"bic", nullptr},
        {"c_tree_bridge_eval", epistatic_detail::round_n(ladder.c_r3, 5)},
        {"c_tree_medoid_proxy", epistatic_detail::round_n(ladder.c_r4, 5)},
        {"medoid_proxy_at_bounds", ladder.r4_at_bounds},
        {"hobolth_stone_status", hs.status},
        {"hobolth_stone_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.r4_hobolth_stone_delta_total_nats, 3)) : nlohmann::json(nullptr)},
        {"hobolth_stone_delta_se_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.r4_hobolth_stone_delta_se_nats, 3)) : nlohmann::json(nullptr)},
        {"onebody_mf_rho_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.onebody_mf_rho_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"onebody_medoid_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.onebody_medoid_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"pure_dynamic_epistasis_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.pure_dynamic_epistasis_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"pure_dynamic_over_medoid_delta_nats", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.pure_dynamic_over_medoid_delta_nats, 4)) : nlohmann::json(nullptr)},
        {"hobolth_stone_mean_ESS", hs_ok ? nlohmann::json(epistatic_detail::round_n(hs.mean_ESS, 2)) : nlohmann::json(nullptr)},
        {"ess_by_stratum", std::move(ess_stratum_j)},
        {"n_double_var_coupled_cherry_events", hs.n_double_var_coupled_cherry_events},
        {"mean_cherry_chimera_work_W", w_samp_j},
        {"n_true_sister_double_var_events", hs.n_true_sister_double_var_events},
        {"true_sister_cherry_chimera_work_W", w_sis_j},
        {"coupled_pair_diagnostic", hs_pair_diag},
        {"n_active_undir_edges", n_active_undir_edges},
        {"active_partners_per_site", epistatic_detail::round_n(active_partners_per_site, 3)},
        {"mean_rho_coupled", epistatic_detail::round_n(mean_rho_coupled, 4)},
        {"db_61L_max_error", db_61L_max_error}
    };

    nlohmann::json pairs_j = nlohmann::json::array();
    for (const auto& p : epistatic_pairs) {
        pairs_j.push_back({
            {"rank", p.rank},
            {"idx_i_0based", p.idx_i_0based},
            {"idx_j_0based", p.idx_j_0based},
            {"codon_i_1based", p.codon_i_1based},
            {"codon_j_1based", p.codon_j_1based},
            {"ref_aa_i", std::string(1, p.ref_aa_i)},
            {"ref_aa_j", std::string(1, p.ref_aa_j)},
            {"seq_sep", p.seq_sep},
            {"idx_sep_compact", p.idx_sep_compact},
            {"J_frobenius", p.J_frobenius},
            {"J_ref_pair", p.J_ref_pair},
            {"esm2_contact_prob", p.esm2_contact_prob},
            {"aeon_coevo_z", p.aeon_coevo_z},
            {"phylo_coevo_z", p.phylo_coevo_z},
            {"coevo_z_is_clipped", p.coevo_z_is_clipped},
            {"n_branches_total", p.n_branches_total},
            {"n_branches_mut_i", p.n_branches_mut_i},
            {"n_branches_mut_j", p.n_branches_mut_j},
            {"n_same_branch_co_mut", p.n_same_branch_co_mut},
            {"n_parent_child_only_co_mut", p.n_parent_child_only_co_mut},
            {"n_same_or_parent_child_co_mut", p.n_same_or_parent_child_co_mut},
            {"same_branch_fisher_p_unadjusted", p.same_branch_fisher_p_unadjusted},
            {"branch_co_mut_fisher_p", p.branch_co_mut_fisher_p},
            {"top_favorable_pairs", p.top_favorable_pairs},
            {"top_clash_pairs", p.top_clash_pairs},
            {"n_cherry_events", p.n_cherry_events},
            {"mean_cherry_chimera_work_W", p.mean_cherry_chimera_work_W.has_value()
                ? nlohmann::json(epistatic_detail::round_n(*p.mean_cherry_chimera_work_W, 5))
                : nlohmann::json(nullptr)}
        });
    }

    nlohmann::json sites_j = nlohmann::json::array();
    for (size_t i = 0; i < L; ++i) {
        nlohmann::json row = {
            {"site_index_0based", i},
            {"codon_pos_1based", (i < bundle.orig_codon_pos_1based.size()) ? bundle.orig_codon_pos_1based[i] : (i + 1)},
            {"alpha_r3", (i < land.alpha_r3.size()) ? land.alpha_r3[i] : 1.0},
            {"omega_r3", (i < land.omega_r3.size()) ? land.omega_r3[i] : 1.0},
            {"rho_i", (i < land.rho_i.size()) ? land.rho_i[i] : 1.0},
            {"gamma_prior_weight", (i < land.gamma_prior_weight.size()) ? land.gamma_prior_weight[i] : 0.0},
            {"eta_evidence_gate", (i < land.eta_evidence_gate.size()) ? land.eta_evidence_gate[i] : 0.0},
            {"log_l_r3", (i < ladder.site_lls_r3.size()) ? ladder.site_lls_r3[i] : 0.0}
        };
        if (ladder.has_fel && i < ladder.fel.omega.size()) {
            row["omega_fel"] = ladder.fel.omega[i];
            row["p_fel"] = ladder.fel.pvals[i];
        }
        if (ladder.has_efel && i < ladder.efel.omega.size()) {
            row["omega_excess_fel"] = ladder.efel.omega[i];
            row["p_excess_fel"] = ladder.efel.pvals[i];
        }
        sites_j.push_back(std::move(row));
    }

    nlohmann::json stage_timings_j = {
        {"landscape_load_or_bridge_sec", epistatic_detail::round_n(stage_timings.landscape_load_or_bridge_sec, 4)},
        {"rung0_to_2_sec", epistatic_detail::round_n(stage_timings.rung0_to_2_sec, 4)},
        {"rung3_tree_mle_sec", epistatic_detail::round_n(stage_timings.rung3_tree_mle_sec, 4)},
        {"rung4_hobolth_stone_bridges_sec", epistatic_detail::round_n(stage_timings.rung4_hobolth_stone_bridges_sec, 4)}
    };
    if (asr_result.has_value()) {
        stage_timings_j["asr_sec"] = epistatic_detail::round_n(stage_timings.asr_sec, 4);
    }

    nlohmann::json doc = {
        {"$schema", "https://raw.githubusercontent.com/veg/hyphy-3/main/schemas/v3/hyphaeon_gen.v3.schema.json"},
        {"schema", "hyphy3_v3"},
        {"schema_version", "3.0.0"},
        {"analysis", {
            {"id", "hyphaeon-gen"},
            {"name", "HyphAeon-Gen Epistatic Landscape"},
            {"version", "3.0.0"}
        }},
        {"method", "HYPHAEON-GEN"},
        {"version", "3.0"},
        {"provenance", {
            {"hyphy3_version", provenance.hyphy3_version},
            {"alignment_path", provenance.alignment_path},
            {"alignment_sha256", provenance.alignment_sha256},
            {"tree_path", provenance.tree_path},
            {"tree_sha256", provenance.tree_sha256},
            {"landscape_path", provenance.landscape_path},
            {"landscape_sha256", provenance.landscape_sha256},
            {"ref_taxon_name", provenance.ref_taxon_name},
            {"m_max", provenance.m_max},
            {"depth_gate_pairs_active", provenance.depth_gate_pairs_active},
            {"n_bridges", provenance.n_bridges}
        }},
        {"stage_timings_sec", std::move(stage_timings_j)},
        {"input", {
            {"gene_id", gene_id},
            {"num_sites", L},
            {"num_taxa", N},
            {"n_observed_codons", n_obs},
            {"genetic_code", bundle.gcode ? bundle.gcode->name : "Universal"},
            {"m_max", land.m_max},
            {"medoid_taxon_names", medoid_taxon_names},
            {"global_k4_acl_weights", global_k4_acl_weights}
        }},
        {"fits", {
            {"ladder_rungs", rungs_j}
        }},
        {"sparsej_invariants", {
            {"n_active_undir_edges", n_active_undir_edges},
            {"active_partners_per_site", epistatic_detail::round_n(active_partners_per_site, 3)},
            {"mean_rho_all", epistatic_detail::round_n(mean_rho_all, 6)},
            {"mean_rho_coupled", epistatic_detail::round_n(mean_rho_coupled, 6)},
            {"db_61L_max_error", db_61L_max_error},
            {"e_wt_ref", epistatic_detail::round_n(e_wt_ref, 6)}
        }},
        {"hobolth_stone_diagnostic", rungs_j["Rung4_HyphAeon_SparseJ"]},
        {"epistatic_pairs", pairs_j},
        {"site_table", sites_j}
    };

    if (!scored_variants.empty()) {
        nlohmann::json vj = nlohmann::json::array();
        for (const auto& v : scored_variants) {
            vj.push_back({
                {"mutation", v.mutation},
                {"depth", v.depth},
                {"delta_E_rung3", v.delta_E_rung3},
                {"delta_E_rung4_sparsej", v.delta_E_rung4_sparsej},
                {"sum_single_delta_E_rung4", v.sum_single_delta_E_rung4},
                {"epistatic_ddE_rung4", v.epistatic_ddE_rung4},
                {"predicted_damage_score", v.predicted_damage_score},
                {"ref_sites_imputed", v.ref_sites_imputed}
            });
        }
        doc["scored_variants"] = std::move(vj);
    }
    if (!simulations.empty()) {
        nlohmann::json sj = nlohmann::json::array();
        for (size_t k = 0; k < simulations.size(); ++k) {
            const auto& sim = simulations[k];
            sj.push_back({
                {"replicate", k},
                {"jsd_status", sim.jsd_status},
                {"n_jsd_eligible_sites", sim.n_jsd_eligible_sites},
                {"n_jsd_excluded_sparse_sites", sim.n_jsd_excluded_sparse_sites},
                {"mean_site_jsd", sim.mean_site_jsd},
                {"median_site_jsd", sim.median_site_jsd},
                {"mean_site_jsd_all_tips_unmatched", sim.mean_site_jsd_all_tips_unmatched},
                {"n_synonymous_jumps", sim.n_synonymous_jumps},
                {"n_nonsynonymous_jumps", sim.n_nonsynonymous_jumps},
                {"nsyn_to_syn_jump_ratio", sim.nsyn_to_syn_jump_ratio},
                {"root_mh_acc_rate", sim.root_mh_acc_rate}
            });
        }
        doc["simulation_summary"] = std::move(sj);
    }
    if (!denovo_samples.empty()) {
        nlohmann::json dj = nlohmann::json::array();
        for (const auto& ds : denovo_samples) {
            dj.push_back({
                {"sample_id", ds.sample_id},
                {"nt_seq", ds.nt_seq},
                {"aa_seq", ds.aa_seq},
                {"aa_identity_vs_ref", ds.aa_identity_vs_ref},
                {"n_steps", ds.n_steps},
                {"acc_rate", ds.acc_rate},
                {"e_init", ds.e_init},
                {"e_final", ds.e_final},
                {"delta_e_relaxation", ds.delta_e_relaxation},
                {"incremental_energy_drift", ds.incremental_energy_drift}
            });
        }
        doc["denovo_samples"] = std::move(dj);
    }
    if (asr_result.has_value()) {
        doc["asr_summary"] = {
            {"n_internal_nodes", asr_result->nodes.size()},
            {"gibbs_sweeps", asr_result->gibbs_sweeps},
            {"n_order_bridges", asr_result->n_order_bridges},
            {"max_r3_codon_norm_err", asr_result->max_r3_codon_norm_err},
            {"n_total_icm_codon_diffs", asr_result->n_total_icm_codon_diffs},
            {"n_epistatic_clash_sites", asr_result->clash_sites.size()},
            {"n_branch_mutation_orders", asr_result->branch_orders.size()}
        };
    }
    return doc;
}

} // namespace hyphy::analyses
