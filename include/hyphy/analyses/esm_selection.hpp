#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "LBFGSB.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

struct ESMSelectionSettings {
    Scalar p_value_threshold = 0.10;
    Scalar fdr_threshold = 0.10;
    bool srv = true;
    bool refine_branch_lengths = true;
    bool error_sink = false;
    Scalar error_sink_max_weight = 0.01;
    Scalar error_sink_omega = 50.0;
    bool weight_homology = false;
    Scalar beta_fixed = -1.0; // < 0 => jointly optimize beta_0; >= 0 => hold fixed
    Scalar delta_2h = 0.0;    // Optional baseline 2-nucleotide substitution rate multiplier
    std::string test_branches = "All";
    std::string test_branch_regex = "";
    std::string reference_branches = "";
    std::string reference_branch_regex = "";
    bool quiet = false;
};

struct ESMBaselineFit {
    std::string model_name = "esm2_t33_650M_UR50D";
    std::string reference_mode = "map_root";
    std::string alignment_sha256;
    bool windowed_inference = false;

    Scalar mg94_log_l = 0.0;
    Scalar mg94_omega = 1.0;
    Scalar esm_log_l = 0.0;
    Scalar delta_log_l = 0.0;
    Scalar delta_aic = 0.0;

    Scalar beta_0 = 0.0;
    Scalar omega_0 = 1.0;
    Scalar expected_omega_esm = 1.0;

    // Nested gene-wide ESM-omega test (H0: omega_e <= 1 vs H1: omega_e > 1 at fixed beta_0)
    Scalar omega_test_h0_omega = 1.0;
    Scalar omega_test_h1_omega = 1.0;
    Scalar omega_test_null_log_l = 0.0;
    Scalar omega_test_alt_log_l = 0.0;
    Scalar omega_test_lrt = 0.0;
    Scalar omega_test_p_value = 1.0;

    GTRParameters gtr{};
    Eigen::Matrix<Scalar, 3, 4> pos_nuc_freqs = Eigen::Matrix<Scalar, 3, 4>::Constant(0.25);
    ExpCMParameters params;
    Tree fitted_tree;
    std::vector<Scalar> site_expected_omega_esm;
};

struct ESMBustedResult {
    bool escape_mode = true; // true = 4-class ESM-BUSTED-E; false = 2-class ESM-BUSTED
    bool error_sink_active = false;
    std::array<Scalar, 4> class_omegas = {0.1, 0.8, 1.0, 1.0};
    std::array<Scalar, 4> class_weights = {0.5, 0.4, 0.1, 0.0};
    std::array<Scalar, 4> null_omegas = {0.1, 0.8, 1.0, 1.0};
    std::array<Scalar, 4> null_weights = {0.5, 0.4, 0.1, 0.0};
    Scalar error_sink_omega = 50.0;
    Scalar error_sink_weight = 0.0;

    Scalar null_log_l = 0.0;
    Scalar alt_log_l = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;
    bool has_positive_selection = false;

    std::vector<Scalar> site_alt_log_l;
    std::vector<Scalar> site_null_log_l;
    std::vector<Scalar> evidence_ratios;
    std::vector<Scalar> site_posterior_adaptive;
    std::vector<Scalar> site_ebf_adaptive;
    std::vector<Scalar> site_posterior_neutral_escape;
    std::vector<Scalar> site_ebf_neutral_escape;
};

struct ESMFelSiteResult {
    size_t site_index = 0; // 0-indexed
    size_t n_unique_codons = 0;
    size_t n_unique_aa = 0;
    bool invariant_aa_gated = false;

    Scalar alpha = 1.0;
    Scalar alpha_null = 1.0;
    Scalar omega_e = 1.0;
    Scalar null_log_l = 0.0;
    Scalar alt_log_l = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;          // Two-sided chi2(1): diversifying OR hyper-purifying
    Scalar p_diversifying = 1.0;   // One-sided 0.5*chi2(0) + 0.5*chi2(1) (gated when n_unique_aa <= 1)
    Scalar bh_q_value = 1.0;
    Scalar bh_q_diversifying = 1.0;
    std::string classification = "Neutral"; // "Invariant", "Diversifying", "Hyper-Purifying", "Neutral"
};

struct ESMFelResult {
    Scalar total_null_log_l = 0.0;
    Scalar total_alt_log_l = 0.0;
    size_t sites_diversifying = 0;
    size_t sites_hyper_purifying = 0;
    size_t sites_diversifying_fdr = 0;
    size_t sites_invariant = 0;
    std::vector<ESMFelSiteResult> sites;
};

struct ESMMemeSiteResult {
    size_t site_index = 0;
    size_t n_unique_aa = 0;
    Scalar alpha = 1.0;
    Scalar omega_minus = 0.5;
    Scalar omega_plus = 1.0;
    Scalar weight_plus = 0.0;
    Scalar null_log_l = 0.0;
    Scalar alt_log_l = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;
    Scalar bh_q_value = 1.0;
    Scalar max_branch_ebf = 0.0;
    size_t num_episodic_branches = 0;
    std::vector<std::string> top_episodic_branches;
    std::vector<Scalar> branch_ebfs; // indexed by tree node_id (non-root tested nodes)
};

struct ESMMemeResult {
    size_t sites_episodic = 0;
    size_t sites_episodic_fdr = 0;
    std::vector<ESMMemeSiteResult> sites;
};

struct ESMRelaxResult {
    size_t num_test_branches = 0;
    size_t num_reference_branches = 0;
    Scalar k_relax = 1.0;
    std::array<Scalar, 3> ref_omegas = {0.1, 0.7, 2.0};
    std::array<Scalar, 3> weights = {0.5, 0.4, 0.1};
    Scalar null_log_l = 0.0;
    Scalar alt_log_l = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;
    std::string call = "Baseline"; // "Intensified", "Relaxed", "Baseline"
};

struct ESMContrastFelSiteResult {
    size_t site_index = 0;
    size_t n_unique_aa = 0;
    Scalar alpha = 1.0;
    Scalar omega_shared = 1.0;
    std::vector<Scalar> group_omegas;
    Scalar null_log_l = 0.0;
    Scalar alt_log_l = 0.0;
    Scalar lrt = 0.0;
    Scalar p_value = 1.0;
    Scalar bh_q_value = 1.0;
};

struct ESMContrastFelResult {
    std::vector<std::string> group_names;
    size_t sites_differential = 0;
    size_t sites_differential_fdr = 0;
    std::vector<ESMContrastFelSiteResult> sites;
};

namespace esm_internal {

inline int32_t bridge_branch_node_id(const WheatstoneBridge& wb) {
    return (wb.bridge_node_id >= 0 && wb.bridge_node_id != wb.hub_node_id)
        ? wb.bridge_node_id : wb.hub_node_id;
}

struct SiteLinearSplit {
    Vector61Codon pi_site;
    Vector61Codon sqrt_pi;
    Vector61Codon inv_sqrt_pi;
    Eigen::MatrixXd S_syn;
    Eigen::MatrixXd S_nonsyn;
    bool reversible = true;
    Matrix61Codon P_syn;
    Matrix61Codon P_nonsyn;

    void decompose_for_omega(Scalar omega, ExpCMSiteEigen& out_eigen, Scalar alpha_scale = 1.0) const {
        if (reversible) {
            Eigen::MatrixXd S_mat = alpha_scale * (S_syn + omega * S_nonsyn);
            out_eigen.decompose_symmetric(S_mat, pi_site, sqrt_pi, inv_sqrt_pi);
        } else {
            Matrix61Codon P_mat = alpha_scale * (P_syn + omega * P_nonsyn);
            out_eigen.decompose(P_mat, pi_site);
        }
    }
};

inline void build_site_linear_split(
    const ExpCMCodeStructure& topo,
    const ExpCMQMatrix& q0_mat,
    const Preferences& prefs,
    size_t site,
    Scalar beta,
    Scalar delta_2h,
    SiteLinearSplit& out
) {
    const int N = topo.N;
    const Matrix61Codon& Q = q0_mat.Q;
    const Vector61Codon& pi0 = q0_mat.pi_0;

    Scalar b_rel[20], dh_eff[20];
    compute_clamped_site_potentials(prefs, site, beta, b_rel, dh_eff);
    const bool beta_zero = (std::abs(beta) < Scalar(1e-15));

    Scalar F1[20][20], Psi1[20][20];
    for (int ax = 0; ax < 20; ++ax) {
        F1[ax][ax] = 1.0;
        Psi1[ax][ax] = 1.0;
        for (int ay = 0; ay < 20; ++ay) {
            if (ax == ay) continue;
            if (beta_zero) {
                F1[ax][ay] = 1.0;
                Psi1[ax][ay] = 1.0;
            } else {
                const Scalar x = b_rel[ay] - b_rel[ax];
                F1[ax][ay] = std::exp(kimura_log_phi(x));
                Psi1[ax][ay] = std::exp(kimura_log_psi(x));
            }
        }
    }

    out.pi_site = Vector61Codon::Zero(N);
    Scalar max_log_pi = -std::numeric_limits<Scalar>::infinity();
    Scalar log_u[64];
    for (int x = 0; x < N; ++x) {
        int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
        Scalar bx = (ax >= 0) ? b_rel[ax] : Scalar(0.0);
        Scalar lu = std::log(std::max<Scalar>(pi0(x), Scalar(1e-300))) + bx;
        log_u[x] = lu;
        if (lu > max_log_pi) max_log_pi = lu;
    }
    Scalar Z = 0.0;
    for (int x = 0; x < N; ++x) {
        Scalar v = std::exp(log_u[x] - max_log_pi);
        out.pi_site(x) = v;
        Z += v;
    }
    if (Z > 0.0) out.pi_site /= Z;

    out.sqrt_pi.resize(N);
    out.inv_sqrt_pi.resize(N);
    for (int i = 0; i < N; ++i) {
        Scalar p = std::max(out.pi_site(i), Scalar(1e-160));
        out.sqrt_pi(i) = std::sqrt(p);
        out.inv_sqrt_pi(i) = 1.0 / out.sqrt_pi(i);
    }

    Scalar q0_asym = 0.0, q0_max = 1e-12;
    for (const auto& e : topo.edges) {
        Scalar f1 = pi0(e.x) * Q(e.x, e.y);
        Scalar f2 = pi0(e.y) * Q(e.y, e.x);
        q0_asym = std::max(q0_asym, std::abs(f1 - f2));
        q0_max = std::max(q0_max, std::max(f1, f2));
    }
    out.reversible = (q0_asym <= Scalar(1e-7) * q0_max);

    out.S_syn = Eigen::MatrixXd::Zero(N, N);
    out.S_nonsyn = Eigen::MatrixXd::Zero(N, N);
    Vector61Codon diag_syn = Vector61Codon::Zero(N);
    Vector61Codon diag_non = Vector61Codon::Zero(N);
    if (!out.reversible) {
        out.P_syn = Matrix61Codon::Zero(N, N);
        out.P_nonsyn = Matrix61Codon::Zero(N, N);
    }

    auto accum_edge = [&](int x, int y, bool is_syn, int8_t ax, int8_t ay) {
        const Scalar q_xy = Q(x, y);
        const Scalar q_yx = Q(y, x);
        if (q_xy <= 0.0 && q_yx <= 0.0) return;
        if (is_syn) {
            diag_syn(x) -= q_xy;
            if (out.reversible) {
                out.S_syn(x, y) = std::sqrt(std::max<Scalar>(0.0, q_xy * q_yx));
            } else {
                out.P_syn(x, y) = q_xy;
            }
        } else {
            Scalar f_u = (ax >= 0 && ay >= 0) ? F1[ax][ay] : Scalar(1.0);
            Scalar psi_u = (ax >= 0 && ay >= 0) ? Psi1[ax][ay] : Scalar(1.0);
            Scalar rate_u = f_u * q_xy;
            diag_non(x) -= rate_u;
            if (out.reversible) {
                out.S_nonsyn(x, y) = psi_u * std::sqrt(std::max<Scalar>(0.0, q_xy * q_yx));
            } else {
                out.P_nonsyn(x, y) = rate_u;
            }
        }
    };

    for (const auto& e : topo.edges) {
        accum_edge(e.x, e.y, e.is_syn, e.aa_x, e.aa_y);
    }
    if (delta_2h > 0.0) {
        for (const auto& e2 : topo.edges_2nt) {
            accum_edge(e2.x, e2.y, e2.is_syn, e2.aa_x, e2.aa_y);
        }
    }

    if (out.reversible) {
        out.S_syn.diagonal() = diag_syn;
        out.S_nonsyn.diagonal() = diag_non;
        out.S_syn = 0.5 * (out.S_syn + out.S_syn.transpose());
        out.S_nonsyn = 0.5 * (out.S_nonsyn + out.S_nonsyn.transpose());
    } else {
        out.P_syn.diagonal() = diag_syn;
        out.P_nonsyn.diagonal() = diag_non;
    }
}

inline void count_site_diversity(
    const Alignment& aln,
    const GeneticCode& gcode,
    size_t site,
    size_t& out_unique_codons,
    size_t& out_unique_aa
) {
    uint64_t codon_mask = 0;
    uint32_t aa_mask = 0;
    const int S = gcode.num_sense_codons;
    for (const auto& seq : aln.sequences) {
        if (site >= seq.codons.size()) continue;
        int8_t cod = seq.codons[site];
        if (cod >= 0 && cod < S) {
            codon_mask |= (uint64_t(1) << static_cast<unsigned>(cod));
            int8_t aa_i = Preferences::aa_to_index(gcode.sense_codon_aa[static_cast<size_t>(cod)]);
            if (aa_i >= 0 && aa_i < 20) {
                aa_mask |= (uint32_t(1) << static_cast<unsigned>(aa_i));
            }
        }
    }
    out_unique_codons = static_cast<size_t>(__builtin_popcountll(codon_mask));
    out_unique_aa = static_cast<size_t>(__builtin_popcount(aa_mask));
}

inline Scalar logsumexp_weighted(const std::vector<Scalar>& lls, const std::vector<Scalar>& weights) {
    Scalar max_ll = -std::numeric_limits<Scalar>::infinity();
    for (size_t k = 0; k < lls.size(); ++k) {
        if (weights[k] > 0.0 && lls[k] > max_ll) max_ll = lls[k];
    }
    if (!std::isfinite(max_ll)) return -1e20;
    Scalar sum_exp = 0.0;
    for (size_t k = 0; k < lls.size(); ++k) {
        if (weights[k] > 0.0) {
            sum_exp += weights[k] * std::exp(lls[k] - max_ll);
        }
    }
    if (sum_exp <= 0.0) return -1e20;
    return max_ll + std::log(sum_exp);
}

template <size_t K>
inline std::array<Scalar, K> softmax_simplex_from_logits(const Scalar* logits, size_t n_free) {
    std::array<Scalar, K> vals{};
    Scalar max_v = 0.0; // logit for class 0 fixed to 0
    for (size_t i = 0; i < n_free; ++i) {
        if (logits[i] > max_v) max_v = logits[i];
    }
    Scalar z = std::exp(-max_v);
    vals[0] = z;
    for (size_t i = 0; i < n_free; ++i) {
        Scalar e = std::exp(logits[i] - max_v);
        vals[i + 1] = e;
        z += e;
    }
    for (size_t i = 0; i < n_free + 1; ++i) vals[i] /= z;
    return vals;
}

inline Scalar eval_pattern_custom_matrices(
    const Tree& tree,
    const SitePattern& pattern,
    const std::vector<size_t>& leaf_to_taxon,
    const std::vector<Matrix>& P_branches,
    const Vector& root_pi,
    int N,
    LikelihoodEngine::ExpCMSiteEvalWorkspace& ws,
    const std::vector<std::array<Matrix, 3>>* P_bridges = nullptr
) {
    for (int32_t node_id : tree.post_order) {
        const auto& node = tree.nodes[static_cast<size_t>(node_id)];
        if (node.is_leaf) {
            size_t t_idx = leaf_to_taxon[static_cast<size_t>(node_id)];
            LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, N, ws.node_L[static_cast<size_t>(node_id)]);
            ws.node_log_scale[static_cast<size_t>(node_id)] = 0.0;
        } else {
            double child_scale_sum = 0.0;
            tree.eval_internal_node(
                node_id, P_branches, ws.node_L, ws.node_log_scale,
                ws.node_L[static_cast<size_t>(node_id)], child_scale_sum, P_bridges
            );
            ws.node_log_scale[static_cast<size_t>(node_id)] = child_scale_sum;
        }
    }
    Scalar site_likelihood = root_pi.dot(ws.node_L[static_cast<size_t>(tree.root_id)]);
    if (site_likelihood > 0.0) {
        return std::log(site_likelihood) + ws.node_log_scale[static_cast<size_t>(tree.root_id)];
    }
    return -1e20;
}

} // namespace esm_internal

class ESMSelectionAnalyzer {
public:
    ESMSelectionAnalyzer(
        Tree tree,
        Alignment aln,
        Preferences prefs,
        ESMSelectionSettings settings = ESMSelectionSettings{}
    )
        : tree_(std::move(tree)),
          aln_(std::move(aln)),
          prefs_(std::move(prefs)),
          settings_(std::move(settings)) {
        gcode_ = aln_.code ? aln_.code : GeneticCode::universal();
        if (prefs_.num_sites() != aln_.num_codons) {
            throw std::invalid_argument(
                "ESMSelectionAnalyzer: site priors length (" + std::to_string(prefs_.num_sites()) +
                ") does not match alignment codon count (" + std::to_string(aln_.num_codons) + ")");
        }
        if (aln_.site_to_pattern.size() != aln_.num_codons) {
            aln_.finalize();
        }
        LikelihoodEngine::reconcile_tree_leaf_names(tree_, aln_);
        leaf_to_taxon_ = LikelihoodEngine::build_leaf_to_taxon_map(tree_, aln_);
    }

    const ESMBaselineFit& baseline() const { return baseline_; }
    const Alignment& alignment() const { return aln_; }
    const Tree& fitted_tree() const { return baseline_ready_ ? baseline_.fitted_tree : tree_; }
    const Preferences& site_priors() const { return prefs_; }
    const ESMSelectionSettings& settings() const { return settings_; }

    /**
     * Allow callers (e.g. CharacterizeEngine / FEL / BUSTED) to warm-start from an existing MG94 fit
     * to avoid re-running GTR/MG94 optimization before fitting ESM beta_0/omega_0.
     */
    void set_precomputed_mg94(const FitResult& mg_fit) {
        precomputed_mg94_ = mg_fit;
    }

    /**
     * Fit Stage 0-1 MG94xREV_F3x4 + ESM-2 (beta_0, omega_0, GTR, branch lengths) baseline
     * using exact analytical Inside-Outside Fréchet derivatives + O(9N) branch gradients.
     */
    const ESMBaselineFit& fit_baseline() {
        const auto& topo = ExpCMCodeStructure::get(*gcode_);
        const size_t L = aln_.num_codons;

        Alignment aln_weighted = aln_;
        aln_weighted.apply_homology_weights(settings_.weight_homology);

        // 1. MG94xREV_F3x4 warm-start & reference log-likelihood
        MG94Parameters init_mg_params;
        Tree mg_raw_tree = tree_;
        Scalar mg_scale_factor = 1.0;

        if (precomputed_mg94_.has_value()) {
            init_mg_params = precomputed_mg94_->params;
            mg_raw_tree = precomputed_mg94_->tree;
            MG94Matrix mg_tmp;
            mg_tmp.update(init_mg_params, aln_.pos_nuc_frequencies, aln_.codon_frequencies_f3x4, *gcode_);
            Scalar conv = (mg_tmp.scale_factor > 1e-12) ? (3.0 / mg_tmp.scale_factor) : 1.0;
            for (auto& node : mg_raw_tree.nodes) {
                if (node.id != mg_raw_tree.root_id) {
                    node.branch_length = std::max<Scalar>(1e-5, node.branch_length * conv);
                }
            }
            mg_raw_tree.scale_bridge_lengths(conv);
        } else {
            GTRFitter gtr_f(tree_, aln_weighted);
            GTRFitResult gtr_res = gtr_f.fit();
            MG94Fitter mg_f(gtr_res.tree, aln_weighted);
            MG94Parameters base_mg;
            base_mg.alpha = 1.0;
            base_mg.beta = 0.5;
            base_mg.theta_AC = gtr_res.params.theta_AC;
            base_mg.theta_AT = gtr_res.params.theta_AT;
            base_mg.theta_CG = gtr_res.params.theta_CG;
            base_mg.theta_CT = gtr_res.params.theta_CT;
            base_mg.theta_GT = gtr_res.params.theta_GT;
            FitResult mg_res = mg_f.fit_omega_and_scale(0.5, base_mg);
            init_mg_params = mg_res.params;
            MG94Matrix mg_tmp;
            mg_tmp.update(init_mg_params, aln_.pos_nuc_frequencies, aln_.codon_frequencies_f3x4, *gcode_);
            Scalar conv = (mg_tmp.scale_factor > 1e-12) ? (3.0 / mg_tmp.scale_factor) : 1.0;
            mg_raw_tree = mg_res.tree;
            for (auto& node : mg_raw_tree.nodes) {
                if (node.id != mg_raw_tree.root_id) {
                    node.branch_length = std::max<Scalar>(1e-5, node.branch_length * conv);
                }
            }
            mg_raw_tree.scale_bridge_lengths(conv);
        }

        GTRParameters gtr_cur;
        gtr_cur.theta_AC = std::clamp<Scalar>(init_mg_params.theta_AC, 0.02, 50.0);
        gtr_cur.theta_AT = std::clamp<Scalar>(init_mg_params.theta_AT, 0.02, 50.0);
        gtr_cur.theta_CG = std::clamp<Scalar>(init_mg_params.theta_CG, 0.02, 50.0);
        gtr_cur.theta_CT = std::clamp<Scalar>(init_mg_params.theta_CT, 0.02, 50.0);
        gtr_cur.theta_GT = std::clamp<Scalar>(init_mg_params.theta_GT, 0.02, 50.0);
        Scalar mg_omega = std::clamp<Scalar>(init_mg_params.beta, 0.01, 20.0);

        ExpCMParameters mg_eq_p = ExpCMParameters::from_mg94(
            gtr_cur, aln_.pos_nuc_frequencies, 0.0, mg_omega, settings_.delta_2h, 1.0
        );
        Scalar mg_ll = LikelihoodEngine::compute_expcm_log_likelihood(
            mg_raw_tree, aln_, *gcode_, prefs_, mg_eq_p, 1.0, settings_.weight_homology
        );

        // Helper: optimize (beta_0 if free, omega_0, GTR) + optional O(9N) branch-length polish
        auto fit_nuisance_space = [&](
            bool hold_beta_fixed,
            Scalar fixed_beta_val,
            Scalar start_beta,
            Scalar start_omega,
            GTRParameters start_gtr,
            const Tree& start_tree
        ) -> std::tuple<Scalar, Scalar, Scalar, GTRParameters, Tree> {
            Scalar b_cur = hold_beta_fixed
                ? std::clamp<Scalar>(fixed_beta_val, 0.0, 20.0)
                : std::clamp<Scalar>(start_beta, 0.0, 20.0);
            Scalar w_cur = std::clamp<Scalar>(start_omega, 5e-3, 20.0);
            GTRParameters g_cur = start_gtr;
            Tree work_t = start_tree;
            for (auto& node : work_t.nodes) {
                if (node.id != work_t.root_id && node.branch_length < 1e-5) {
                    node.branch_length = 1e-4;
                }
            }

            std::vector<int32_t> active_branches;
            for (const auto& node : work_t.nodes) {
                if (node.id != work_t.root_id && node.parent_id != INVALID_INDEX) {
                    active_branches.push_back(node.id);
                }
            }

            const int n_cycles = settings_.refine_branch_lengths ? 2 : 1;
            Scalar best_ll = -std::numeric_limits<Scalar>::infinity();

            for (int cyc = 0; cyc < n_cycles; ++cyc) {
                const int dim = hold_beta_fixed ? 6 : 7;
                Eigen::VectorXd x(dim), lb(dim), ub(dim);
                if (!hold_beta_fixed) {
                    x(0) = std::log(std::clamp<Scalar>(b_cur, 1e-3, 15.0));
                    x(1) = std::log(std::clamp<Scalar>(w_cur, 5e-3, 20.0));
                    x(2) = std::log(g_cur.theta_AC);
                    x(3) = std::log(g_cur.theta_AT);
                    x(4) = std::log(g_cur.theta_CG);
                    x(5) = std::log(g_cur.theta_CT);
                    x(6) = std::log(g_cur.theta_GT);
                    lb << std::log(1e-4), std::log(1e-3), std::log(0.02), std::log(0.02), std::log(0.02), std::log(0.02), std::log(0.02);
                    ub << std::log(15.0), std::log(25.0), std::log(50.0), std::log(50.0), std::log(50.0), std::log(50.0), std::log(50.0);
                } else {
                    x(0) = std::log(std::clamp<Scalar>(w_cur, 5e-3, 20.0));
                    x(1) = std::log(g_cur.theta_AC);
                    x(2) = std::log(g_cur.theta_AT);
                    x(3) = std::log(g_cur.theta_CG);
                    x(4) = std::log(g_cur.theta_CT);
                    x(5) = std::log(g_cur.theta_GT);
                    lb << std::log(1e-3), std::log(0.02), std::log(0.02), std::log(0.02), std::log(0.02), std::log(0.02);
                    ub << std::log(25.0), std::log(50.0), std::log(50.0), std::log(50.0), std::log(50.0), std::log(50.0);
                }

                auto unpack_params = [&](const Eigen::VectorXd& xv) -> ExpCMParameters {
                    GTRParameters g;
                    int off = hold_beta_fixed ? 1 : 2;
                    Scalar bv = hold_beta_fixed ? std::clamp<Scalar>(fixed_beta_val, 0.0, 20.0) : std::exp(xv(0));
                    Scalar wv = std::exp(xv(off - 1));
                    g.theta_AC = std::exp(xv(off));
                    g.theta_AT = std::exp(xv(off + 1));
                    g.theta_CG = std::exp(xv(off + 2));
                    g.theta_CT = std::exp(xv(off + 3));
                    g.theta_GT = std::exp(xv(off + 4));
                    return ExpCMParameters::from_mg94(
                        g, aln_.pos_nuc_frequencies, bv, wv, settings_.delta_2h, 1.0
                    );
                };

                auto obj_global = [&](const Eigen::VectorXd& xv, Eigen::VectorXd& grad) -> double {
                    ExpCMParameters p = unpack_params(xv);
                    auto gr = LikelihoodEngine::compute_expcm_joint_frechet_gradients(
                        work_t, aln_, *gcode_, prefs_, p, 1.0, settings_.weight_homology, false
                    );
                    grad.resize(dim);
                    int off = hold_beta_fixed ? 1 : 2;
                    if (!hold_beta_fixed) {
                        grad(0) = -gr.grad_beta * p.beta;
                    }
                    grad(off - 1) = -gr.grad_omega * p.omega;
                    grad(off)     = -gr.grad_theta_AC * p.gtr.theta_AC;
                    grad(off + 1) = -gr.grad_theta_AT * p.gtr.theta_AT;
                    grad(off + 2) = -gr.grad_theta_CG * p.gtr.theta_CG;
                    grad(off + 3) = -gr.grad_theta_CT * p.gtr.theta_CT;
                    grad(off + 4) = -gr.grad_theta_GT * p.gtr.theta_GT;
                    return -gr.log_likelihood;
                };

                LBFGSpp::LBFGSBParam<Scalar> lparam;
                lparam.m = 6;
                lparam.epsilon = 1e-5;
                lparam.max_iterations = 25;
                LBFGSpp::LBFGSBSolver<Scalar> lsolver(lparam);
                Scalar fx = 0.0;
                Eigen::VectorXd x_init = x;
                try {
                    lsolver.minimize(obj_global, x, fx, lb, ub);
                    ExpCMParameters p_opt = unpack_params(x);
                    Scalar ll_opt = LikelihoodEngine::compute_expcm_log_likelihood(
                        work_t, aln_, *gcode_, prefs_, p_opt, 1.0, settings_.weight_homology
                    );
                    ExpCMParameters p_ini = unpack_params(x_init);
                    Scalar ll_ini = LikelihoodEngine::compute_expcm_log_likelihood(
                        work_t, aln_, *gcode_, prefs_, p_ini, 1.0, settings_.weight_homology
                    );
                    if (ll_ini > ll_opt) {
                        p_opt = p_ini;
                        ll_opt = ll_ini;
                    }
                    b_cur = p_opt.beta;
                    w_cur = p_opt.omega;
                    g_cur = p_opt.gtr;
                    best_ll = ll_opt;
                } catch (...) {
                    ExpCMParameters p_opt = unpack_params(x_init);
                    b_cur = p_opt.beta;
                    w_cur = p_opt.omega;
                    g_cur = p_opt.gtr;
                    best_ll = LikelihoodEngine::compute_expcm_log_likelihood(
                        work_t, aln_, *gcode_, prefs_, p_opt, 1.0, settings_.weight_homology
                    );
                }

                // Boundary check at beta_0 = 0 (only when beta_0 is free)
                if (!hold_beta_fixed) {
                    ExpCMParameters p_b0 = ExpCMParameters::from_mg94(
                        g_cur, aln_.pos_nuc_frequencies, 0.0, w_cur, settings_.delta_2h, 1.0
                    );
                    Scalar ll_b0 = LikelihoodEngine::compute_expcm_log_likelihood(
                        work_t, aln_, *gcode_, prefs_, p_b0, 1.0, settings_.weight_homology
                    );
                    if (ll_b0 >= best_ll - 1e-9) {
                        b_cur = 0.0;
                        best_ll = ll_b0;
                    }
                }

                // Branch-length & bridge polish using precomputed site eigensystems (0 eigendecompositions!)
                if (settings_.refine_branch_lengths && !active_branches.empty()) {
                    ExpCMParameters cur_p = ExpCMParameters::from_mg94(
                        g_cur, aln_.pos_nuc_frequencies, b_cur, w_cur, settings_.delta_2h, 1.0
                    );
                    ExpCMQMatrix q0_cur;
                    q0_cur.build(*gcode_, cur_p);
                    std::vector<ExpCMSiteEigen> site_eigens(L);
                    #ifdef _OPENMP
                    #pragma omp parallel for schedule(dynamic, 4) if(!omp_in_parallel() && L >= 16)
                    #endif
                    for (size_t s = 0; s < L; ++s) {
                        LikelihoodEngine::build_expcm_site_eigen_from_Q(
                            topo, q0_cur.Q, prefs_, s, b_cur, w_cur, cur_p.phi, q0_cur.pi_0.data(),
                            site_eigens[s], 1.0, settings_.delta_2h
                        );
                    }

                    const size_t n_br = active_branches.size();
                    const size_t n_wb = work_t.bridges.size();
                    std::vector<std::pair<size_t, int>> active_wb_segs;
                    for (size_t b = 0; b < n_wb; ++b) {
                        for (int r = 0; r < 3; ++r) {
                            if (work_t.bridges[b].weights[r] > 0.0) {
                                active_wb_segs.emplace_back(b, r);
                            }
                        }
                    }
                    const size_t n_wb_segs = active_wb_segs.size();

                    const int bdim = static_cast<int>(n_br + n_wb_segs);
                    Eigen::VectorXd bx(bdim), blb(bdim), bub(bdim);
                    for (size_t i = 0; i < n_br; ++i) {
                        bx(static_cast<Eigen::Index>(i)) = std::log(std::clamp<Scalar>(work_t.nodes[active_branches[i]].branch_length, 1e-6, 20.0));
                    }
                    for (size_t i = 0; i < n_wb_segs; ++i) {
                        auto [bi, ri] = active_wb_segs[i];
                        bx(static_cast<Eigen::Index>(n_br + i)) = std::log(std::clamp<Scalar>(work_t.bridges[bi].branch_lengths[ri], 1e-6, 20.0));
                    }
                    blb.setConstant(std::log(1e-6));
                    bub.setConstant(std::log(25.0));

                    Tree trial_tree = work_t;
                    std::vector<Scalar> br_g;
                    std::vector<std::array<Scalar, 3>> wb_g;

                    auto obj_branches = [&](const Eigen::VectorXd& bvec, Eigen::VectorXd& grad) -> double {
                        for (size_t i = 0; i < n_br; ++i) {
                            trial_tree.nodes[active_branches[i]].branch_length = std::exp(bvec(static_cast<Eigen::Index>(i)));
                        }
                        for (size_t i = 0; i < n_wb_segs; ++i) {
                            auto [bi, ri] = active_wb_segs[i];
                            trial_tree.bridges[bi].branch_lengths[ri] = std::exp(bvec(static_cast<Eigen::Index>(n_br + i)));
                        }
                        Scalar ll = LikelihoodEngine::compute_expcm_value_and_branch_gradients(
                            trial_tree, aln_, topo, q0_cur.Q, prefs_, cur_p, site_eigens, leaf_to_taxon_,
                            1.0, settings_.weight_homology, br_g, n_wb > 0 ? &wb_g : nullptr
                        );
                        grad.resize(bdim);
                        for (size_t i = 0; i < n_br; ++i) {
                            int32_t bid = active_branches[i];
                            grad(static_cast<Eigen::Index>(i)) = -br_g[static_cast<size_t>(bid)] * trial_tree.nodes[bid].branch_length;
                        }
                        for (size_t i = 0; i < n_wb_segs; ++i) {
                            auto [bi, ri] = active_wb_segs[i];
                            grad(static_cast<Eigen::Index>(n_br + i)) = -wb_g[bi][ri] * trial_tree.bridges[bi].branch_lengths[ri];
                        }
                        return -ll;
                    };

                    LBFGSpp::LBFGSBParam<Scalar> bp;
                    bp.m = 6;
                    bp.epsilon = 1e-5;
                    bp.max_iterations = 20;
                    LBFGSpp::LBFGSBSolver<Scalar> bsolver(bp);
                    Scalar bfx = 0.0;
                    try {
                        bsolver.minimize(obj_branches, bx, bfx, blb, bub);
                        for (size_t i = 0; i < n_br; ++i) {
                            trial_tree.nodes[active_branches[i]].branch_length = std::exp(bx(static_cast<Eigen::Index>(i)));
                        }
                        for (size_t i = 0; i < n_wb_segs; ++i) {
                            auto [bi, ri] = active_wb_segs[i];
                            trial_tree.bridges[bi].branch_lengths[ri] = std::exp(bx(static_cast<Eigen::Index>(n_br + i)));
                        }
                        Scalar ll_after = LikelihoodEngine::compute_expcm_log_likelihood_from_site_eigens(
                            trial_tree, aln_, site_eigens, leaf_to_taxon_, 1.0, settings_.weight_homology
                        );
                        if (ll_after >= best_ll) {
                            work_t = std::move(trial_tree);
                            best_ll = ll_after;
                        }
                    } catch (...) {
                    }
                }
            }

            return {best_ll, b_cur, w_cur, g_cur, std::move(work_t)};
        };

        // Fit MG94 (beta_0 = 0) over the exact same nuisance parameter space as ESM
        auto [mg_ll_opt, mg_b_opt, mg_w_opt, mg_g_opt, mg_t_opt] =
            fit_nuisance_space(true, 0.0, 0.0, mg_omega, gtr_cur, mg_raw_tree);
        (void)mg_b_opt;
        if (mg_ll_opt >= mg_ll) {
            mg_ll = mg_ll_opt;
            mg_omega = mg_w_opt;
            gtr_cur = mg_g_opt;
            mg_eq_p = ExpCMParameters::from_mg94(
                gtr_cur, aln_.pos_nuc_frequencies, 0.0, mg_omega, settings_.delta_2h, 1.0
            );
            mg_raw_tree = std::move(mg_t_opt);
        }

        // 2. Initialize beta_0 and omega_0
        const bool fix_beta = (settings_.beta_fixed >= 0.0);
        Scalar beta_cur = fix_beta ? std::clamp<Scalar>(settings_.beta_fixed, 0.0, 20.0) : Scalar(0.75);
        Scalar omega_cur = std::clamp<Scalar>(mg_omega, 0.05, 5.0);
        Tree cur_tree = mg_raw_tree;
        for (auto& node : cur_tree.nodes) {
            if (node.id != cur_tree.root_id && node.branch_length < 1e-5) {
                node.branch_length = 1e-4;
            }
        }

        Scalar best_esm_ll = mg_ll;
        if (fix_beta && std::abs(settings_.beta_fixed) <= 1e-12) {
            beta_cur = 0.0;
            omega_cur = mg_omega;
            best_esm_ll = mg_ll;
        } else {
            if (!fix_beta) {
                // Coarse probe to locate optimal starting beta_0 cleanly
                Scalar best_b = 0.0;
                Scalar best_ll = mg_ll;
                for (Scalar cand_b : {0.25, 0.60, 1.00, 1.50}) {
                    ExpCMParameters tp = ExpCMParameters::from_mg94(
                        gtr_cur, aln_.pos_nuc_frequencies, cand_b, std::max<Scalar>(0.3, mg_omega), settings_.delta_2h, 1.0
                    );
                    Scalar cll = LikelihoodEngine::compute_expcm_log_likelihood(
                        cur_tree, aln_, *gcode_, prefs_, tp, 1.0, settings_.weight_homology
                    );
                    if (cll > best_ll) {
                        best_ll = cll;
                        best_b = cand_b;
                    }
                }
                beta_cur = (best_b > 0.0) ? best_b : 0.1;
                if (best_b > 0.0 && omega_cur < 0.25) omega_cur = 0.5;
            }

            // 3. Alternating Global Fréchet L-BFGS-B <-> O(9N) Branch Polish (2 cycles)
            std::tie(best_esm_ll, beta_cur, omega_cur, gtr_cur, cur_tree) =
                fit_nuisance_space(fix_beta, settings_.beta_fixed, beta_cur, omega_cur, gtr_cur, cur_tree);
        }

        // Guarantee ESM log-likelihood >= MG94 reference when beta_0 is free (collapse ties to beta_0 = 0)
        if (!fix_beta && mg_ll >= best_esm_ll - 1e-9) {
            beta_cur = 0.0;
            omega_cur = mg_omega;
            gtr_cur = mg_eq_p.gtr;
            cur_tree = mg_raw_tree;
            best_esm_ll = mg_ll;
        }

        // 4. Global single-scale Q_0 normalization once: convert tree branch lengths into
        //    expected neutral codon substitutions per branch (at beta = 0, omega = 1)
        ExpCMParameters raw_p = ExpCMParameters::from_mg94(
            gtr_cur, aln_.pos_nuc_frequencies, beta_cur, omega_cur, settings_.delta_2h, 1.0
        );
        ExpCMQMatrix q0_raw;
        q0_raw.build(*gcode_, raw_p);
        mg_scale_factor = std::max<Scalar>(q0_raw.neutral_scale_factor, Scalar(1e-12));

        Tree norm_tree = cur_tree;
        for (auto& node : norm_tree.nodes) {
            if (node.id != norm_tree.root_id && node.parent_id != INVALID_INDEX) {
                node.branch_length *= mg_scale_factor;
            }
        }
        norm_tree.scale_bridge_lengths(mg_scale_factor);

        ExpCMParameters norm_p = ExpCMParameters::from_mg94(
            gtr_cur, aln_.pos_nuc_frequencies, beta_cur, omega_cur, settings_.delta_2h, mg_scale_factor
        );
        q0_baseline_.build(*gcode_, norm_p);

        // 5. Populate baseline result & compute expected omega_ESM per site and global mean
        baseline_ = ESMBaselineFit{};
        baseline_.model_name = prefs_.metadata().model_name.empty() ? "custom_priors" : prefs_.metadata().model_name;
        baseline_.reference_mode = prefs_.metadata().reference_mode.empty() ? "priors" : prefs_.metadata().reference_mode;
        baseline_.alignment_sha256 = prefs_.metadata().alignment_sha256;
        baseline_.windowed_inference = prefs_.metadata().windowed_inference;
        baseline_.mg94_log_l = mg_ll;
        baseline_.mg94_omega = mg_omega;
        baseline_.esm_log_l = best_esm_ll;
        baseline_.delta_log_l = best_esm_ll - mg_ll;
        baseline_.delta_aic = (fix_beta ? 0.0 : 2.0) - 2.0 * baseline_.delta_log_l;
        baseline_.beta_0 = beta_cur;
        baseline_.omega_0 = omega_cur;
        baseline_.gtr = gtr_cur;
        baseline_.pos_nuc_freqs = aln_.pos_nuc_frequencies;
        baseline_.params = norm_p;
        baseline_.fitted_tree = std::move(norm_tree);

        baseline_.site_expected_omega_esm.assign(L, 1.0);
        Scalar sum_exp_w = 0.0;
        Scalar sum_w = 0.0;
        for (size_t r = 0; r < L; ++r) {
            Scalar sw = LikelihoodEngine::effective_site_weight(aln_, r, settings_.weight_homology);
            if (sw <= 0.0) continue;
            Scalar ew = compute_site_expected_omega_esm(r, beta_cur);
            baseline_.site_expected_omega_esm[r] = ew;
            sum_exp_w += sw * ew;
            sum_w += sw;
        }
        baseline_.expected_omega_esm = (sum_w > 0.0) ? (sum_exp_w / sum_w) : 1.0;

        // 6. Precompute per-site linear splits S_r(beta_0, 1) = S_syn + omega * S_nonsyn + beta=0 reference splits
        baseline_splits_.resize(L);
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 4) if(!omp_in_parallel() && L >= 16)
        #endif
        for (size_t r = 0; r < L; ++r) {
            esm_internal::build_site_linear_split(
                topo, q0_baseline_, prefs_, r, beta_cur, settings_.delta_2h, baseline_splits_[r]
            );
        }
        Preferences zero_prefs = Preferences::uniform(1);
        esm_internal::build_site_linear_split(
            topo, q0_baseline_, zero_prefs, 0, 0.0, settings_.delta_2h, neutral_split_
        );

        // 7. Nested gene-wide ESM-omega test (fixed beta_0, H0: omega_e <= 1 vs H1: omega_e > 1)
        run_global_omega_lrt();

        baseline_ready_ = true;
        return baseline_;
    }

    /**
     * Fit and test gene-wide ESM-BUSTED-E (4 classes: 2 under beta_0, Neutral Escape (beta=0,w=1),
     * Adaptive Escape (beta=0, w_+ >= 1), + optional alignment error-sink) or 2-class ESM-BUSTED.
     */
    ESMBustedResult run_busted(bool escape_mode = true) {
        ensure_baseline();
        const size_t L = aln_.num_codons;
        const auto& tree = baseline_.fitted_tree;
        const auto& topo = ExpCMCodeStructure::get(*gcode_);
        const int N = topo.N;

        std::string tb_low = settings_.test_branches;
        std::transform(tb_low.begin(), tb_low.end(), tb_low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        const bool explicit_branch_filter = !settings_.test_branch_regex.empty() ||
            (!tb_low.empty() && tb_low != "all");
        auto br_sel = tree.select_branches(
            settings_.test_branches, settings_.test_branch_regex, {}, true, explicit_branch_filter
        );
        bool all_branches_tested = (br_sel.num_unselected == 0);
        if (all_branches_tested) {
            br_sel.is_selected.assign(tree.num_nodes(), true);
        }

        const bool use_err = settings_.error_sink && settings_.error_sink_max_weight > 1e-6;
        const Scalar w_err_max = use_err ? std::clamp<Scalar>(settings_.error_sink_max_weight, 1e-5, 0.25) : 0.0;
        const Scalar w_err_omega = settings_.error_sink_omega;

        // Precompute neutral (beta=0) omega=1 and error-sink site log-likelihoods ONCE
        std::vector<Scalar> ll_beta0_w1(L, 0.0);
        std::vector<Scalar> ll_beta0_err(L, 0.0);
        std::vector<Scalar> weights_site(L, 1.0);
        for (size_t s = 0; s < L; ++s) {
            weights_site[s] = LikelihoodEngine::effective_site_weight(aln_, s, settings_.weight_homology);
        }
        {
            ExpCMSiteEigen eig_neut, eig_err;
            neutral_split_.decompose_for_omega(1.0, eig_neut, 1.0);
            if (use_err) neutral_split_.decompose_for_omega(w_err_omega, eig_err, 1.0);

            #ifdef _OPENMP
            #pragma omp parallel if(!omp_in_parallel() && L >= 16)
            #endif
            {
                LikelihoodEngine::ExpCMSiteEvalWorkspace ws;
                ws.init(tree.num_nodes(), tree.bridges.size(), N);
                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 4)
                #endif
                for (size_t s = 0; s < L; ++s) {
                    if (weights_site[s] <= 0.0) continue;
                    const auto& pat = aln_.patterns[aln_.site_to_pattern[s]];
                    ll_beta0_w1[s] = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                        tree, pat, leaf_to_taxon_, eig_neut, N, 1.0, ws
                    );
                    if (use_err) {
                        ll_beta0_err[s] = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                            tree, pat, leaf_to_taxon_, eig_err, N, 1.0, ws
                        );
                    }
                }
            }
        }

        // Helper: evaluate log-likelihood vectors for each class at every site
        // Fast path when all branches tested: site mixture (0 per-branch blending overhead)
        // Branch-subset path: blend P_bg and P_fg on tested branches only for Adaptive Escape class
        auto eval_site_class_lls = [&](
            const std::array<Scalar, 4>& omegas,
            bool is_escape,
            std::vector<std::array<Scalar, 5>>& out_class_lls
        ) {
            out_class_lls.assign(L, std::array<Scalar, 5>{0, 0, 0, 0, 0});
            const Scalar w0 = std::clamp<Scalar>(omegas[0], 1e-4, 1.0);
            const Scalar w1 = std::clamp<Scalar>(omegas[1], w0, 1.0);
            const Scalar w3 = std::clamp<Scalar>(omegas[3], 1.0, 200.0);

            ExpCMSiteEigen eig_b0_w3;
            if (is_escape) {
                neutral_split_.decompose_for_omega(w3, eig_b0_w3, 1.0);
            }

            // Precompute neutral (beta=0) foreground branch transition matrices once if branch-subset branch-site mode
            std::vector<Matrix> P_fg_neut;
            std::vector<std::array<Matrix, 3>> P_bridges_fg_neut;
            if (!all_branches_tested && is_escape) {
                P_fg_neut.resize(tree.num_nodes(), Matrix::Identity(N, N));
                for (const auto& node : tree.nodes) {
                    if (node.id != tree.root_id && br_sel.is_selected[node.id]) {
                        eig_b0_w3.transition_matrix_into(node.branch_length, P_fg_neut[node.id]);
                    }
                }
                if (!tree.bridges.empty()) {
                    P_bridges_fg_neut.resize(tree.bridges.size());
                    for (size_t bi = 0; bi < tree.bridges.size(); ++bi) {
                        int32_t bid = esm_internal::bridge_branch_node_id(tree.bridges[bi]);
                        bool is_sel = (bid >= 0 && static_cast<size_t>(bid) < br_sel.is_selected.size() && br_sel.is_selected[bid]);
                        if (is_sel) {
                            for (int ri = 0; ri < 3; ++ri) {
                                P_bridges_fg_neut[bi][ri] = eig_b0_w3.transition_matrix(tree.bridges[bi].branch_lengths[ri]);
                            }
                        }
                    }
                }
            }

            #ifdef _OPENMP
            #pragma omp parallel if(!omp_in_parallel() && L >= 16)
            #endif
            {
                LikelihoodEngine::ExpCMSiteEvalWorkspace ws;
                ws.init(tree.num_nodes(), tree.bridges.size(), N);
                ExpCMSiteEigen site_eig;
                Vector pi_dyn(N);
                std::vector<Matrix> P_custom(tree.num_nodes(), Matrix::Identity(N, N));
                std::vector<std::array<Matrix, 3>> P_bridges_custom(tree.bridges.size());

                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 4)
                #endif
                for (size_t s = 0; s < L; ++s) {
                    if (weights_site[s] <= 0.0) continue;
                    const auto& pat = aln_.patterns[aln_.site_to_pattern[s]];

                    // Class 0: (beta_0, w0 <= 1)
                    baseline_splits_[s].decompose_for_omega(w0, site_eig, 1.0);
                    out_class_lls[s][0] = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                        tree, pat, leaf_to_taxon_, site_eig, N, 1.0, ws
                    );

                    if (is_escape) {
                        // Class 1: (beta_0, w1 <= 1)
                        baseline_splits_[s].decompose_for_omega(w1, site_eig, 1.0);
                        out_class_lls[s][1] = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                            tree, pat, leaf_to_taxon_, site_eig, N, 1.0, ws
                        );
                        // Class 2: Neutral Escape (beta=0, omega=1)
                        out_class_lls[s][2] = ll_beta0_w1[s];
                        // Class 3: Adaptive Escape (beta=0, omega=w3 >= 1)
                        if (all_branches_tested) {
                            out_class_lls[s][3] = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                                tree, pat, leaf_to_taxon_, eig_b0_w3, N, 1.0, ws
                            );
                        } else {
                            // Keep background branches on the site's ESM background transition matrix (beta_0, w1)
                            for (const auto& node : tree.nodes) {
                                if (node.id != tree.root_id) {
                                    if (br_sel.is_selected[node.id]) {
                                        P_custom[node.id] = P_fg_neut[node.id];
                                    } else {
                                        site_eig.transition_matrix_into(node.branch_length, P_custom[node.id]);
                                    }
                                }
                            }
                            if (!tree.bridges.empty()) {
                                for (size_t bi = 0; bi < tree.bridges.size(); ++bi) {
                                    int32_t bid = esm_internal::bridge_branch_node_id(tree.bridges[bi]);
                                    bool is_sel = (bid >= 0 && static_cast<size_t>(bid) < br_sel.is_selected.size() && br_sel.is_selected[bid]);
                                    for (int ri = 0; ri < 3; ++ri) {
                                        if (is_sel) {
                                            P_bridges_custom[bi][ri] = P_bridges_fg_neut[bi][ri];
                                        } else {
                                            site_eig.transition_matrix_into(tree.bridges[bi].branch_lengths[ri], P_bridges_custom[bi][ri]);
                                        }
                                    }
                                }
                            }
                            pi_dyn = site_eig.pi;
                            out_class_lls[s][3] = esm_internal::eval_pattern_custom_matrices(
                                tree, pat, leaf_to_taxon_, P_custom, pi_dyn, N, ws,
                                tree.bridges.empty() ? nullptr : &P_bridges_custom
                            );
                        }
                    } else {
                        // 2-class ESM-BUSTED: Class 1 is (beta_0, w3 >= 1)
                        if (all_branches_tested) {
                            baseline_splits_[s].decompose_for_omega(w3, site_eig, 1.0);
                            out_class_lls[s][3] = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                                tree, pat, leaf_to_taxon_, site_eig, N, 1.0, ws
                            );
                        } else {
                            ExpCMSiteEigen eig_fg;
                            baseline_splits_[s].decompose_for_omega(w0, site_eig, 1.0);
                            baseline_splits_[s].decompose_for_omega(w3, eig_fg, 1.0);
                            for (const auto& node : tree.nodes) {
                                if (node.id != tree.root_id) {
                                    P_custom[node.id] = br_sel.is_selected[node.id]
                                        ? eig_fg.transition_matrix(node.branch_length)
                                        : site_eig.transition_matrix(node.branch_length);
                                }
                            }
                            pi_dyn = site_eig.pi;
                            for (size_t bi = 0; bi < tree.bridges.size(); ++bi) {
                                int32_t bid = esm_internal::bridge_branch_node_id(tree.bridges[bi]);
                                bool is_sel = (bid >= 0 && static_cast<size_t>(bid) < br_sel.is_selected.size() && br_sel.is_selected[bid]);
                                const ExpCMSiteEigen& br_eig = is_sel ? eig_fg : site_eig;
                                for (int ri = 0; ri < 3; ++ri) {
                                    P_bridges_custom[bi][ri] = br_eig.transition_matrix(tree.bridges[bi].branch_lengths[ri]);
                                }
                            }
                            out_class_lls[s][3] = esm_internal::eval_pattern_custom_matrices(
                                tree, pat, leaf_to_taxon_, P_custom, pi_dyn, N, ws,
                                tree.bridges.empty() ? nullptr : &P_bridges_custom
                            );
                        }
                    }
                    if (use_err) out_class_lls[s][4] = ll_beta0_err[s];
                }
            }
        };

        auto eval_mixture_total = [&](
            const std::vector<std::array<Scalar, 5>>& cls_lls,
            const std::vector<Scalar>& mix_w,
            bool is_escape
        ) -> Scalar {
            std::vector<Scalar> terms(L, 0.0);
            std::vector<Scalar> sub_l, sub_w;
            if (is_escape) {
                sub_l.resize(use_err ? 5 : 4);
                sub_w.resize(use_err ? 5 : 4);
            } else {
                sub_l.resize(use_err ? 3 : 2);
                sub_w.resize(use_err ? 3 : 2);
            }
            for (size_t s = 0; s < L; ++s) {
                if (weights_site[s] <= 0.0) continue;
                if (is_escape) {
                    sub_l[0] = cls_lls[s][0]; sub_l[1] = cls_lls[s][1];
                    sub_l[2] = cls_lls[s][2]; sub_l[3] = cls_lls[s][3];
                    sub_w[0] = mix_w[0]; sub_w[1] = mix_w[1];
                    sub_w[2] = mix_w[2]; sub_w[3] = mix_w[3];
                    if (use_err) { sub_l[4] = cls_lls[s][4]; sub_w[4] = mix_w[4]; }
                } else {
                    sub_l[0] = cls_lls[s][0]; sub_l[1] = cls_lls[s][3];
                    sub_w[0] = mix_w[0]; sub_w[1] = mix_w[1];
                    if (use_err) { sub_l[2] = cls_lls[s][4]; sub_w[2] = mix_w[2]; }
                }
                terms[s] = weights_site[s] * esm_internal::logsumexp_weighted(sub_l, sub_w);
            }
            return LikelihoodEngine::neumaier_sum(terms);
        };

        // EM optimization of mixture weights for fixed class log-likelihoods
        auto em_fit_weights = [&](
            const std::vector<std::array<Scalar, 5>>& cls_lls,
            std::vector<Scalar> w_init,
            bool is_escape,
            int max_em = 35
        ) -> std::pair<std::vector<Scalar>, Scalar> {
            const size_t n_base = is_escape ? 4 : 2;
            const size_t K = n_base + (use_err ? 1 : 0);
            std::vector<Scalar> w = std::move(w_init);
            for (int it = 0; it < max_em; ++it) {
                std::vector<Scalar> accum(K, 0.0);
                Scalar tot_w = 0.0;
                for (size_t s = 0; s < L; ++s) {
                    Scalar sw = weights_site[s];
                    if (sw <= 0.0) continue;
                    Scalar post[5] = {0, 0, 0, 0, 0};
                    Scalar max_l = -std::numeric_limits<Scalar>::infinity();
                    for (size_t k = 0; k < K; ++k) {
                        Scalar lval = is_escape
                            ? cls_lls[s][k]
                            : (k == 0 ? cls_lls[s][0] : (k == 1 ? cls_lls[s][3] : cls_lls[s][4]));
                        if (w[k] > 0.0 && lval > max_l) max_l = lval;
                    }
                    Scalar z = 0.0;
                    for (size_t k = 0; k < K; ++k) {
                        Scalar lval = is_escape
                            ? cls_lls[s][k]
                            : (k == 0 ? cls_lls[s][0] : (k == 1 ? cls_lls[s][3] : cls_lls[s][4]));
                        Scalar p = (w[k] > 0.0) ? (w[k] * std::exp(lval - max_l)) : 0.0;
                        post[k] = p;
                        z += p;
                    }
                    if (z > 0.0) {
                        for (size_t k = 0; k < K; ++k) accum[k] += sw * (post[k] / z);
                        tot_w += sw;
                    }
                }
                if (tot_w <= 0.0) break;
                for (size_t k = 0; k < K; ++k) w[k] = accum[k] / tot_w;
                if (use_err && w[K - 1] > w_err_max) {
                    Scalar excess = w[K - 1] - w_err_max;
                    w[K - 1] = w_err_max;
                    Scalar rem_sum = 0.0;
                    for (size_t k = 0; k < n_base; ++k) rem_sum += w[k];
                    if (rem_sum > 0.0) {
                        Scalar scale = (rem_sum + excess) / rem_sum;
                        for (size_t k = 0; k < n_base; ++k) w[k] *= scale;
                    }
                }
            }
            Scalar ll = eval_mixture_total(cls_lls, w, is_escape);
            return {w, ll};
        };

        auto optimize_model = [&](bool constrained_null) {
            struct FitState {
                std::array<Scalar, 4> omegas{0.2, 0.9, 1.0, 1.0};
                std::vector<Scalar> weights;
                Scalar ll = -1e20;
                std::vector<std::array<Scalar, 5>> cls_lls;
            };
            FitState best;
            const size_t n_base = escape_mode ? 4 : 2;
            const size_t K = n_base + (use_err ? 1 : 0);
            std::vector<Scalar> w_seed(K, (1.0 - w_err_max * 0.5) / static_cast<Scalar>(n_base));
            if (use_err) w_seed[K - 1] = w_err_max * 0.5;

            const std::vector<Scalar> w3_grid = constrained_null
                ? std::vector<Scalar>{1.0}
                : std::vector<Scalar>{1.5, 3.0, 6.0, 15.0};
            const std::vector<std::pair<Scalar, Scalar>> pair_grid = escape_mode
                ? std::vector<std::pair<Scalar, Scalar>>{{0.2, 0.95}, {0.5, 1.0}}
                : std::vector<std::pair<Scalar, Scalar>>{{std::clamp<Scalar>(baseline_.omega_0, 0.05, 1.0), 1.0}};

            for (auto [g_w0, g_w1] : pair_grid) {
                for (Scalar g_w3 : w3_grid) {
                    std::array<Scalar, 4> cand_om = {g_w0, g_w1, 1.0, g_w3};
                    std::vector<std::array<Scalar, 5>> cls;
                    eval_site_class_lls(cand_om, escape_mode, cls);
                    auto [fw, fll] = em_fit_weights(cls, w_seed, escape_mode, 30);
                    if (fll > best.ll) {
                        best.omegas = cand_om;
                        best.weights = std::move(fw);
                        best.ll = fll;
                        best.cls_lls = std::move(cls);
                    }
                }
            }

            // Continuous coordinate refinement of omegas + EM weights
            if (!constrained_null) {
                auto eval_w3 = [&](Scalar log_w3) -> Scalar {
                    std::array<Scalar, 4> om = best.omegas;
                    om[3] = std::exp(log_w3);
                    std::vector<std::array<Scalar, 5>> cls;
                    eval_site_class_lls(om, escape_mode, cls);
                    auto [fw, fll] = em_fit_weights(cls, best.weights, escape_mode, 25);
                    if (fll > best.ll) {
                        best.omegas = om;
                        best.weights = std::move(fw);
                        best.ll = fll;
                        best.cls_lls = std::move(cls);
                    }
                    return -fll;
                };
                Scalar x_center = std::log(std::max<Scalar>(1.01, best.omegas[3]));
                Brent1D::minimize(
                    eval_w3,
                    std::max<Scalar>(0.0, x_center - 1.2),
                    x_center,
                    std::min<Scalar>(std::log(80.0), x_center + 1.2),
                    1e-3,
                    12
                );
            }

            // Refine w0 (and w1 in escape_mode)
            {
                auto eval_w0 = [&](Scalar log_w0) -> Scalar {
                    std::array<Scalar, 4> om = best.omegas;
                    om[0] = std::exp(log_w0);
                    if (om[1] < om[0]) om[1] = om[0];
                    std::vector<std::array<Scalar, 5>> cls;
                    eval_site_class_lls(om, escape_mode, cls);
                    auto [fw, fll] = em_fit_weights(cls, best.weights, escape_mode, 20);
                    if (fll > best.ll) {
                        best.omegas = om;
                        best.weights = std::move(fw);
                        best.ll = fll;
                        best.cls_lls = std::move(cls);
                    }
                    return -fll;
                };
                Brent1D::minimize(eval_w0, std::log(1e-3), std::log(std::clamp<Scalar>(best.omegas[0], 0.002, 0.99)), std::log(1.0), 1e-3, 10);
            }
            return best;
        };

        auto alt_fit = optimize_model(false);
        auto null_fit = optimize_model(true);

        // Enforce nestedness: null optimum projected into alt space if numeric drift occurred
        if (null_fit.ll > alt_fit.ll) {
            alt_fit = null_fit;
        }

        ESMBustedResult res;
        res.escape_mode = escape_mode;
        res.error_sink_active = use_err;
        res.class_omegas = alt_fit.omegas;
        res.null_omegas = null_fit.omegas;
        res.error_sink_omega = w_err_omega;
        if (escape_mode) {
            for (size_t i = 0; i < 4; ++i) {
                res.class_weights[i] = alt_fit.weights[i];
                res.null_weights[i] = null_fit.weights[i];
            }
            if (use_err) res.error_sink_weight = alt_fit.weights[4];
        } else {
            res.class_weights = {alt_fit.weights[0], 0.0, 0.0, alt_fit.weights[1]};
            res.null_weights = {null_fit.weights[0], 0.0, 0.0, null_fit.weights[1]};
            if (use_err) res.error_sink_weight = alt_fit.weights[2];
        }

        res.null_log_l = null_fit.ll;
        res.alt_log_l = alt_fit.ll;
        res.lrt = std::max<Scalar>(0.0, 2.0 * (res.alt_log_l - res.null_log_l));
        res.p_value = (res.lrt <= 1e-12)
            ? 1.0
            : std::clamp<Scalar>(0.5 * stats::chi2_p_value(res.lrt, 1.0), 0.0, 1.0);
        res.has_positive_selection = (res.p_value <= settings_.p_value_threshold);

        // Compute per-site log-likelihoods, evidence ratios, and EBFs
        res.site_alt_log_l.assign(L, 0.0);
        res.site_null_log_l.assign(L, 0.0);
        res.evidence_ratios.assign(L, 1.0);
        res.site_posterior_adaptive.assign(L, 0.0);
        res.site_ebf_adaptive.assign(L, 0.0);
        res.site_posterior_neutral_escape.assign(L, 0.0);
        res.site_ebf_neutral_escape.assign(L, 0.0);

        const size_t n_base = escape_mode ? 4 : 2;
        const size_t K = n_base + (use_err ? 1 : 0);
        const Scalar w_adapt_prior = escape_mode ? res.class_weights[3] : res.class_weights[3];
        const Scalar w_neut_prior = escape_mode ? res.class_weights[2] : 0.0;
        const bool adapt_active = (res.class_omegas[3] > 1.005 && w_adapt_prior > 1e-6 && w_adapt_prior < 1.0 - 1e-6);
        const bool neut_active = (escape_mode && w_neut_prior > 1e-6 && w_neut_prior < 1.0 - 1e-6);

        for (size_t s = 0; s < L; ++s) {
            if (weights_site[s] <= 0.0) continue;
            std::vector<Scalar> a_lls(K), a_w(K), n_lls(K), n_w(K);
            for (size_t k = 0; k < K; ++k) {
                size_t src = escape_mode ? k : (k == 0 ? 0 : (k == 1 ? 3 : 4));
                a_lls[k] = alt_fit.cls_lls[s][src];
                a_w[k] = alt_fit.weights[k];
                n_lls[k] = null_fit.cls_lls[s][src];
                n_w[k] = null_fit.weights[k];
            }
            res.site_alt_log_l[s] = esm_internal::logsumexp_weighted(a_lls, a_w);
            res.site_null_log_l[s] = esm_internal::logsumexp_weighted(n_lls, n_w);
            res.evidence_ratios[s] = std::exp(std::clamp<Scalar>(res.site_alt_log_l[s] - res.site_null_log_l[s], -50.0, 50.0));

            size_t adapt_k = escape_mode ? 3 : 1;
            if (adapt_active) {
                Scalar post_ad = std::clamp<Scalar>(
                    a_w[adapt_k] * std::exp(std::clamp<Scalar>(a_lls[adapt_k] - res.site_alt_log_l[s], -80.0, 80.0)),
                    0.0, 1.0 - 1e-12
                );
                res.site_posterior_adaptive[s] = post_ad;
                Scalar prior_odds = w_adapt_prior / (1.0 - w_adapt_prior);
                Scalar post_odds = post_ad / std::max<Scalar>(1e-12, 1.0 - post_ad);
                res.site_ebf_adaptive[s] = post_odds / prior_odds;
            }
            if (neut_active) {
                Scalar post_ne = std::clamp<Scalar>(
                    a_w[2] * std::exp(std::clamp<Scalar>(a_lls[2] - res.site_alt_log_l[s], -80.0, 80.0)),
                    0.0, 1.0 - 1e-12
                );
                res.site_posterior_neutral_escape[s] = post_ne;
                Scalar prior_odds = w_neut_prior / (1.0 - w_neut_prior);
                Scalar post_odds = post_ne / std::max<Scalar>(1e-12, 1.0 - post_ne);
                res.site_ebf_neutral_escape[s] = post_odds / prior_odds;
            }
        }
        return res;
    }

    /**
     * ESM-FEL: per-site joint (alpha_r, omega_{e,r}) test under fixed beta_0 landscape.
     * Exploits exact alpha_r eigensystem invariance (profiling alpha_r requires zero
     * extra N x N eigendecompositions) and enforces the invariant-AA diversifying guard.
     */
    ESMFelResult run_fel() {
        ensure_baseline();
        const size_t L = aln_.num_codons;
        const auto& tree = baseline_.fitted_tree;
        const int N = ExpCMCodeStructure::get(*gcode_).N;

        std::string tb_low = settings_.test_branches;
        std::transform(tb_low.begin(), tb_low.end(), tb_low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        const bool explicit_branch_filter = !settings_.test_branch_regex.empty() ||
            (!tb_low.empty() && tb_low != "all");
        auto br_sel = tree.select_branches(
            settings_.test_branches, settings_.test_branch_regex, {}, true, explicit_branch_filter
        );
        const bool all_branches_tested = (br_sel.num_unselected == 0);
        const Scalar bg_omega = std::clamp<Scalar>(baseline_.omega_0, 1e-3, 20.0);

        ESMFelResult res;
        res.sites.resize(L);

        #ifdef _OPENMP
        #pragma omp parallel if(!omp_in_parallel() && L >= 8)
        #endif
        {
            LikelihoodEngine::ExpCMSiteEvalWorkspace ws;
            ws.init(tree.num_nodes(), tree.bridges.size(), N);
            ExpCMSiteEigen eig_test, eig_bg;
            std::vector<Matrix> P_custom(tree.num_nodes(), Matrix::Identity(N, N));
            std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.size());
            Vector pi_dyn(N);

            #ifdef _OPENMP
            #pragma omp for schedule(dynamic, 2)
            #endif
            for (size_t s = 0; s < L; ++s) {
                ESMFelSiteResult sr;
                sr.site_index = s;
                esm_internal::count_site_diversity(aln_, *gcode_, s, sr.n_unique_codons, sr.n_unique_aa);
                const Scalar sw = LikelihoodEngine::effective_site_weight(aln_, s, settings_.weight_homology);

                if (sw <= 0.0) {
                    sr.alpha = 0.0;
                    sr.alpha_null = 0.0;
                    sr.omega_e = 1.0;
                    sr.classification = "Invariant";
                    res.sites[s] = std::move(sr);
                    continue;
                }

                const auto& pat = aln_.patterns[aln_.site_to_pattern[s]];
                const auto& split = baseline_splits_[s];

                if (sr.n_unique_codons <= 1 && settings_.srv) {
                    split.decompose_for_omega(1.0, eig_test, 1.0);
                    Scalar ll_inv = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                        tree, pat, leaf_to_taxon_, eig_test, N, 0.0, ws
                    );
                    sr.alpha = 0.0;
                    sr.alpha_null = 0.0;
                    sr.omega_e = 1.0;
                    sr.null_log_l = sw * ll_inv;
                    sr.alt_log_l = sw * ll_inv;
                    sr.classification = "Invariant";
                    res.sites[s] = std::move(sr);
                    continue;
                }
                if (!all_branches_tested) {
                    split.decompose_for_omega(bg_omega, eig_bg, 1.0);
                }

                // Given already-decomposed eig_test at (omega_e, alpha=1), evaluate any alpha in O(N^2 * B)
                auto eval_given_eig = [&](Scalar alpha) -> Scalar {
                    if (all_branches_tested) {
                        return LikelihoodEngine::eval_expcm_pattern_from_eigen(
                            tree, pat, leaf_to_taxon_, eig_test, N, alpha, ws
                        );
                    }
                    for (const auto& node : tree.nodes) {
                        if (node.id != tree.root_id) {
                            P_custom[node.id] = br_sel.is_selected[node.id]
                                ? eig_test.transition_matrix(node.branch_length * alpha)
                                : eig_bg.transition_matrix(node.branch_length * alpha);
                        }
                    }
                    pi_dyn = eig_test.pi;
                    for (size_t bi = 0; bi < tree.bridges.size(); ++bi) {
                        int32_t bid = esm_internal::bridge_branch_node_id(tree.bridges[bi]);
                        bool is_sel = (bid >= 0 && static_cast<size_t>(bid) < br_sel.is_selected.size() && br_sel.is_selected[bid]);
                        const ExpCMSiteEigen& br_eig = is_sel ? eig_test : eig_bg;
                        for (int ri = 0; ri < 3; ++ri) {
                            P_bridges[bi][ri] = br_eig.transition_matrix(tree.bridges[bi].branch_lengths[ri] * alpha);
                        }
                    }
                    return esm_internal::eval_pattern_custom_matrices(
                        tree, pat, leaf_to_taxon_, P_custom, pi_dyn, N, ws,
                        tree.bridges.empty() ? nullptr : &P_bridges
                    );
                };

                auto opt_alpha_given_eig = [&](Scalar a_hint) -> std::pair<Scalar, Scalar> {
                    if (!settings_.srv) {
                        return {1.0, eval_given_eig(1.0)};
                    }
                    auto nll_log_a = [&](Scalar log_a) -> Scalar {
                        return -eval_given_eig(std::exp(log_a));
                    };
                    Scalar best_a = std::clamp<Scalar>(a_hint, 0.01, 25.0);
                    Scalar best_ll = eval_given_eig(best_a);
                    for (Scalar cand_a : {0.15, 0.5, 1.0, 2.5, 6.0}) {
                        Scalar ll = eval_given_eig(cand_a);
                        if (ll > best_ll) {
                            best_ll = ll;
                            best_a = cand_a;
                        }
                    }
                    Scalar lc = std::log(best_a);
                    auto [opt_la, opt_nll] = Brent1D::minimize(
                        nll_log_a,
                        std::max<Scalar>(std::log(0.005), lc - 2.0),
                        lc,
                        std::min<Scalar>(std::log(30.0), lc + 2.0),
                        1e-4, 18
                    );
                    if (-opt_nll > best_ll) {
                        return {std::exp(opt_la), -opt_nll};
                    }
                    return {best_a, best_ll};
                };

                // H0: omega_e = 1.0
                split.decompose_for_omega(1.0, eig_test, 1.0);
                auto [a0, ll0] = opt_alpha_given_eig(1.0);
                sr.alpha_null = a0;
                sr.null_log_l = sw * ll0;

                // H1: profile omega_e in [0.005, 50.0] (only 1 eigendecomposition per omega_e probe!)
                Scalar last_alpha = a0;
                Scalar best_w = 1.0;
                Scalar best_a = a0;
                Scalar best_ll = ll0;
                auto eval_profile_omega = [&](Scalar log_w) -> Scalar {
                    Scalar w = std::exp(log_w);
                    split.decompose_for_omega(w, eig_test, 1.0);
                    auto [a_hat, ll_hat] = opt_alpha_given_eig(last_alpha);
                    if (ll_hat > best_ll) {
                        best_ll = ll_hat;
                        best_w = w;
                        best_a = a_hat;
                        last_alpha = a_hat;
                    }
                    return -ll_hat;
                };

                const Scalar w_grid[] = {0.02, 0.1, 0.35, 0.7, 1.0, 1.5, 3.0, 8.0, 25.0};
                Scalar best_grid_w = 1.0;
                Scalar best_grid_ll = ll0;
                for (Scalar gw : w_grid) {
                    Scalar ll_gw = -eval_profile_omega(std::log(gw));
                    if (ll_gw > best_grid_ll) {
                        best_grid_ll = ll_gw;
                        best_grid_w = gw;
                    }
                }
                Scalar lw_c = std::log(best_grid_w);
                Brent1D::minimize(
                    eval_profile_omega,
                    std::max<Scalar>(std::log(0.005), lw_c - 1.8),
                    lw_c,
                    std::min<Scalar>(std::log(50.0), lw_c + 1.8),
                    1e-4, 16
                );

                // Invariant-AA diversifying guard (prevents 6-fold Leu/Ser/Arg transient double-hit false positives)
                if (sr.n_unique_aa <= 1 && best_w > 1.0) {
                    best_w = 1.0;
                    best_a = a0;
                    best_ll = ll0;
                    sr.invariant_aa_gated = true;
                }

                sr.omega_e = best_w;
                sr.alpha = best_a;
                sr.alt_log_l = sw * std::max(best_ll, ll0);
                sr.lrt = std::max<Scalar>(0.0, 2.0 * (sr.alt_log_l - sr.null_log_l));
                sr.p_value = (sr.lrt <= 1e-12) ? 1.0 : std::clamp<Scalar>(stats::chi2_p_value(sr.lrt, 1.0), 0.0, 1.0);
                sr.p_diversifying = (!sr.invariant_aa_gated && sr.omega_e > 1.0 && sr.lrt > 1e-12)
                    ? std::clamp<Scalar>(0.5 * stats::chi2_p_value(sr.lrt, 1.0), 0.0, 1.0)
                    : 1.0;

                if (sr.p_value <= settings_.p_value_threshold) {
                    if (sr.omega_e > 1.0 && !sr.invariant_aa_gated) sr.classification = "Diversifying";
                    else if (sr.omega_e < 1.0) sr.classification = "Hyper-Purifying";
                }
                res.sites[s] = std::move(sr);
            }
        }

        std::vector<Scalar> p_two(L, 1.0), p_div(L, 1.0);
        for (size_t s = 0; s < L; ++s) {
            res.total_null_log_l += res.sites[s].null_log_l;
            res.total_alt_log_l += res.sites[s].alt_log_l;
            p_two[s] = res.sites[s].p_value;
            p_div[s] = res.sites[s].p_diversifying;
        }
        auto q_two = stats::benjamini_hochberg_fdr(p_two);
        auto q_div = stats::benjamini_hochberg_fdr(p_div);
        for (size_t s = 0; s < L; ++s) {
            auto& sr = res.sites[s];
            sr.bh_q_value = q_two[s];
            sr.bh_q_diversifying = q_div[s];
            if (sr.classification == "Invariant") res.sites_invariant++;
            else if (sr.classification == "Diversifying") res.sites_diversifying++;
            else if (sr.classification == "Hyper-Purifying") res.sites_hyper_purifying++;
            if (sr.bh_q_diversifying <= settings_.fdr_threshold && sr.omega_e > 1.0 && !sr.invariant_aa_gated) {
                res.sites_diversifying_fdr++;
            }
        }
        return res;
    }

    /**
     * Matched-Landscape ESM-MEME: both branch classes (-: omega_e <= 1, +: omega_e >= 1)
     * share identical site landscape beta_0 * h_r and stationary pi_r(beta_0),
     * guaranteeing strict H0 nestedness and eliminating neutral relaxation confounding.
     */
    ESMMemeResult run_meme(const ESMFelResult* fel_opt = nullptr) {
        ensure_baseline();
        const size_t L = aln_.num_codons;
        const auto& tree = baseline_.fitted_tree;
        const size_t num_nodes = tree.num_nodes();
        const int N = ExpCMCodeStructure::get(*gcode_).N;

        std::string tb_low = settings_.test_branches;
        std::transform(tb_low.begin(), tb_low.end(), tb_low.begin(),
                       [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
        const bool explicit_branch_filter = !settings_.test_branch_regex.empty() ||
            (!tb_low.empty() && tb_low != "all");
        auto br_sel = tree.select_branches(
            settings_.test_branches, settings_.test_branch_regex, {}, true, explicit_branch_filter
        );
        const bool all_branches_tested = (br_sel.num_unselected == 0);
        if (all_branches_tested) br_sel.is_selected.assign(num_nodes, true);

        ESMMemeResult res;
        res.sites.resize(L);

        #ifdef _OPENMP
        #pragma omp parallel if(!omp_in_parallel() && L >= 8)
        #endif
        {
            LikelihoodEngine::ExpCMSiteEvalWorkspace ws;
            ws.init(num_nodes, tree.bridges.size(), N);
            LikelihoodEngine::InsideOutsideWorkspace io_ws;
            io_ws.init(num_nodes, N);
            ExpCMSiteEigen eig_m, eig_p;
            std::vector<Matrix> P_m(num_nodes, Matrix::Identity(N, N));
            std::vector<Matrix> P_p(num_nodes, Matrix::Identity(N, N));
            std::vector<Matrix> P_mix(num_nodes, Matrix::Identity(N, N));
            std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.size());
            Vector pi_dyn(N);
            Vector D_leaf(N), PD_m(N), PD_p(N);
            std::vector<Vector> spec_node_L(num_nodes, Vector::Zero(N));
            std::vector<double> spec_node_scale(num_nodes, 0.0);
            std::vector<int8_t> spec_exact_st(num_nodes, -1);
            Vector spec_msg(N), spec_tmp(N), spec_out_m(N), spec_out_p(N);

            #ifdef _OPENMP
            #pragma omp for schedule(dynamic, 2)
            #endif
            for (size_t s = 0; s < L; ++s) {
                ESMMemeSiteResult mr;
                mr.site_index = s;
                mr.branch_ebfs.assign(num_nodes, 0.0);
                size_t uniq_cod = 0;
                esm_internal::count_site_diversity(aln_, *gcode_, s, uniq_cod, mr.n_unique_aa);
                const Scalar sw = LikelihoodEngine::effective_site_weight(aln_, s, settings_.weight_homology);

                if (sw <= 0.0) {
                    if (fel_opt && s < fel_opt->sites.size()) {
                        mr.alpha = fel_opt->sites[s].alpha;
                    }
                    res.sites[s] = std::move(mr);
                    continue;
                }

                const auto& pat = aln_.patterns[aln_.site_to_pattern[s]];
                const auto& split = baseline_splits_[s];

                if (uniq_cod <= 1 && settings_.srv) {
                    split.decompose_for_omega(1.0, eig_m, 1.0);
                    Scalar ll_inv = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                        tree, pat, leaf_to_taxon_, eig_m, N, 0.0, ws
                    );
                    mr.alpha = 0.0;
                    mr.null_log_l = sw * ll_inv;
                    mr.alt_log_l = sw * ll_inv;
                    mr.lrt = 0.0;
                    mr.p_value = 1.0;
                    res.sites[s] = std::move(mr);
                    continue;
                }

                // Helper: evaluate Matched-Landscape 2-class branch-site mixture
                Scalar cached_wm = -1.0, cached_wp = -1.0;
                bool has_eig_m = false, has_eig_p = false;
                auto eval_meme = [&](Scalar alpha, Scalar w_m, Scalar p_p, Scalar w_p, bool keep_P_mats) -> Scalar {
                    if (!has_eig_m || std::abs(w_m - cached_wm) > 1e-12) {
                        split.decompose_for_omega(w_m, eig_m, 1.0);
                        cached_wm = w_m;
                        has_eig_m = true;
                    }
                    const bool need_p = (!tree.bridges.empty() ? (p_p > 0.0) : (p_p > 1e-8)) && std::abs(w_p - w_m) > 1e-8;
                    if (need_p && (!has_eig_p || std::abs(w_p - cached_wp) > 1e-12)) {
                        split.decompose_for_omega(w_p, eig_p, 1.0);
                        cached_wp = w_p;
                        has_eig_p = true;
                    }
                    const Scalar p_m = 1.0 - p_p;
                    if (tree.bridges.empty() && !keep_P_mats && eig_m.is_reversible && (!need_p || eig_p.is_reversible)) {
                        auto apply_br = [&](int32_t cid, const Vector& v, int8_t leaf_st, Vector& out) {
                            const Scalar tb = tree.nodes[static_cast<size_t>(cid)].branch_length * alpha;
                            if (br_sel.is_selected[static_cast<size_t>(cid)] && need_p) {
                                eig_m.apply_transition_to_vec(tb, v, leaf_st, spec_tmp, spec_out_m, 0.0);
                                eig_p.apply_transition_to_vec(tb, v, leaf_st, spec_tmp, spec_out_p, 0.0);
                                out.noalias() = p_m * spec_out_m + p_p * spec_out_p;
                            } else {
                                eig_m.apply_transition_to_vec(tb, v, leaf_st, spec_tmp, out, 0.0);
                            }
                        };
                        return LikelihoodEngine::compute_pattern_log_likelihood_spectral(
                            tree, pat, leaf_to_taxon_, eig_m.pi, apply_br,
                            spec_node_L, spec_node_scale, spec_exact_st, spec_msg
                        );
                    }
                    for (const auto& node : tree.nodes) {
                        if (node.id != tree.root_id) {
                            Scalar tb = node.branch_length * alpha;
                            eig_m.transition_matrix_into(tb, P_m[node.id]);
                            if (br_sel.is_selected[node.id] && need_p) {
                                eig_p.transition_matrix_into(tb, P_p[node.id]);
                                P_mix[node.id].noalias() = p_m * P_m[node.id] + p_p * P_p[node.id];
                            } else {
                                if (keep_P_mats) P_p[node.id] = P_m[node.id];
                                P_mix[node.id] = P_m[node.id];
                            }
                        }
                    }
                    pi_dyn = eig_m.pi;
                    for (size_t bi = 0; bi < tree.bridges.size(); ++bi) {
                        int32_t bid = esm_internal::bridge_branch_node_id(tree.bridges[bi]);
                        bool is_sel = (bid >= 0 && static_cast<size_t>(bid) < br_sel.is_selected.size() && br_sel.is_selected[bid]);
                        for (int ri = 0; ri < 3; ++ri) {
                            Scalar tb = tree.bridges[bi].branch_lengths[ri] * alpha;
                            if (is_sel && need_p) {
                                P_bridges[bi][ri].noalias() = p_m * eig_m.transition_matrix(tb) + p_p * eig_p.transition_matrix(tb);
                            } else {
                                eig_m.transition_matrix_into(tb, P_bridges[bi][ri]);
                            }
                        }
                    }
                    return esm_internal::eval_pattern_custom_matrices(
                        tree, pat, leaf_to_taxon_, P_mix, pi_dyn, N, ws,
                        tree.bridges.empty() ? nullptr : &P_bridges
                    );
                };

                // Fit H0: p_plus = 0 (single constrained class omega_e <= 1 + optional alpha_r)
                Scalar a_init = settings_.srv
                    ? ((fel_opt && s < fel_opt->sites.size() && fel_opt->sites[s].alpha > 1e-3)
                        ? fel_opt->sites[s].alpha : 1.0)
                    : 1.0;
                Scalar w0_init = (fel_opt && s < fel_opt->sites.size())
                    ? std::clamp<Scalar>(fel_opt->sites[s].omega_e, 0.01, 1.0) : 0.5;
                Scalar best_a0 = a_init, best_w0 = w0_init;
                Scalar best_ll0 = eval_meme(best_a0, best_w0, 0.0, 1.0, false);

                if (settings_.srv) {
                    std::array<Scalar, 2> x0_h0 = {
                        std::log(std::clamp<Scalar>(a_init, 0.005, 30.0)),
                        std::log(std::clamp<Scalar>(w0_init, 0.005, 1.0))
                    };
                    std::array<Scalar, 2> lb_h0 = {std::log(0.005), std::log(0.005)};
                    std::array<Scalar, 2> ub_h0 = {std::log(30.0), Scalar(0.0)};
                    auto opt_h0_res = NelderMeadND<2>::minimize(
                        [&](const std::array<Scalar, 2>& v) -> Scalar {
                            return -eval_meme(std::exp(v[0]), std::exp(v[1]), 0.0, 1.0, false);
                        },
                        x0_h0, lb_h0, ub_h0, 1e-4, 40
                    );
                    if (-opt_h0_res.f > best_ll0) {
                        best_ll0 = -opt_h0_res.f;
                        best_a0 = std::exp(opt_h0_res.x[0]);
                        best_w0 = std::exp(opt_h0_res.x[1]);
                    }
                } else {
                    Scalar lw_c = std::log(std::clamp<Scalar>(w0_init, 0.005, 1.0));
                    for (Scalar cw : {Scalar(0.01), Scalar(0.1), Scalar(0.5), Scalar(1.0)}) {
                        Scalar ll_c = eval_meme(1.0, cw, 0.0, 1.0, false);
                        if (ll_c > best_ll0) {
                            best_ll0 = ll_c;
                            best_w0 = cw;
                            lw_c = std::log(cw);
                        }
                    }
                    auto [opt_lw, opt_nll] = Brent1D::minimize(
                        [&](Scalar lw) -> Scalar {
                            return -eval_meme(1.0, std::exp(lw), 0.0, 1.0, false);
                        },
                        std::log(0.005),
                        std::clamp<Scalar>(lw_c, std::log(0.006), std::log(0.99)),
                        Scalar(0.0), 1e-4, 24
                    );
                    if (-opt_nll > best_ll0) {
                        best_ll0 = -opt_nll;
                        best_w0 = std::exp(opt_lw);
                    }
                    best_a0 = 1.0;
                }

                // H1 candidate screen (w_-, w_+, p_+) at alpha = best_a0
                Scalar b_a = best_a0, b_wm = best_w0, b_pp = 0.0, b_wp = 1.0;
                Scalar b_ll1 = best_ll0;
                for (Scalar cw_m : {Scalar(0.1), best_w0}) {
                    for (Scalar cw_p : {Scalar(2.5), Scalar(8.0), Scalar(25.0)}) {
                        for (Scalar cp_p : {Scalar(0.08), Scalar(0.25)}) {
                            Scalar ll = eval_meme(best_a0, cw_m, cp_p, cw_p, false);
                            if (ll > b_ll1) {
                                b_ll1 = ll; b_wm = cw_m; b_pp = cp_p; b_wp = cw_p;
                            }
                        }
                    }
                }

                // Refine optimum if screen found an adaptive candidate
                if (b_ll1 > best_ll0 + 1e-4) {
                    if (settings_.srv) {
                        std::array<Scalar, 4> x_start = {
                            std::log(std::clamp<Scalar>(b_a, 0.005, 30.0)),
                            std::log(std::clamp<Scalar>(b_wm, 1e-3, 1.0)),
                            std::clamp<Scalar>(b_pp, 1e-3, 0.99),
                            std::log(std::clamp<Scalar>(b_wp, 1.0, 80.0))
                        };
                        std::array<Scalar, 4> lb = {std::log(0.005), std::log(1e-3), 0.0, std::log(1.0)};
                        std::array<Scalar, 4> ub = {std::log(30.0),  std::log(1.0),  1.0, std::log(80.0)};
                        auto nm4 = NelderMeadND<4>::minimize(
                            [&](const std::array<Scalar, 4>& v) -> Scalar {
                                return -eval_meme(std::exp(v[0]), std::exp(v[1]), v[2], std::exp(v[3]), false);
                            },
                            x_start, lb, ub, 1e-4, 55
                        );
                        if (-nm4.f > b_ll1) {
                            b_ll1 = -nm4.f;
                            b_a = std::exp(nm4.x[0]);
                            b_wm = std::exp(nm4.x[1]);
                            b_pp = nm4.x[2];
                            b_wp = std::exp(nm4.x[3]);
                        }
                    } else {
                        std::array<Scalar, 3> x_start = {
                            std::log(std::clamp<Scalar>(b_wm, 1e-3, 1.0)),
                            std::clamp<Scalar>(b_pp, 1e-3, 0.99),
                            std::log(std::clamp<Scalar>(b_wp, 1.0, 80.0))
                        };
                        std::array<Scalar, 3> lb = {std::log(1e-3), 0.0, std::log(1.0)};
                        std::array<Scalar, 3> ub = {std::log(1.0),  1.0, std::log(80.0)};
                        auto nm3 = NelderMeadND<3>::minimize(
                            [&](const std::array<Scalar, 3>& v) -> Scalar {
                                return -eval_meme(1.0, std::exp(v[0]), v[1], std::exp(v[2]), false);
                            },
                            x_start, lb, ub, 1e-4, 55
                        );
                        if (-nm3.f > b_ll1) {
                            b_ll1 = -nm3.f;
                            b_a = 1.0;
                            b_wm = std::exp(nm3.x[0]);
                            b_pp = nm3.x[1];
                            b_wp = std::exp(nm3.x[2]);
                        }
                    }
                }

                mr.alpha = b_a;
                mr.omega_minus = b_wm;
                mr.omega_plus = b_wp;
                mr.weight_plus = b_pp;
                mr.null_log_l = sw * best_ll0;
                mr.alt_log_l = sw * std::max(b_ll1, best_ll0);
                mr.lrt = std::max<Scalar>(0.0, 2.0 * (mr.alt_log_l - mr.null_log_l));
                mr.p_value = (mr.lrt <= 1e-12)
                    ? 1.0
                    : std::clamp<Scalar>(stats::mixture_chi2_p_value(mr.lrt, 0.30, 0.37), 0.0, 1.0);

                // Exact O(B) Inside-Outside Empirical Bayes branch EBFs
                if (mr.weight_plus > 1e-5 && mr.weight_plus < 1.0 - 1e-5 && mr.omega_plus > 1.005) {
                    eval_meme(b_a, b_wm, b_pp, b_wp, true);
                    LikelihoodEngine::compute_inside_outside_in_place(
                        tree, pat, leaf_to_taxon_, P_mix, pi_dyn, N, io_ws,
                        tree.bridges.empty() ? nullptr : &P_bridges
                    );
                    const Scalar prior_odds = mr.weight_plus / (1.0 - mr.weight_plus);
                    std::vector<std::pair<Scalar, std::string>> ranked_br;
                    for (const auto& node : tree.nodes) {
                        if (node.id == tree.root_id || node.parent_id == INVALID_INDEX) continue;
                        if (!br_sel.is_selected[node.id]) continue;
                        if (node.is_leaf) {
                            LikelihoodEngine::init_leaf_likelihood(pat, leaf_to_taxon_[node.id], N, D_leaf);
                            PD_m.noalias() = P_m[node.id] * D_leaf;
                            PD_p.noalias() = P_p[node.id] * D_leaf;
                        } else {
                            PD_m.noalias() = P_m[node.id] * io_ws.D[node.id];
                            PD_p.noalias() = P_p[node.id] * io_ws.D[node.id];
                        }
                        Scalar Lm = std::max<Scalar>(0.0, io_ws.V[node.id].head(N).dot(PD_m));
                        Scalar Lp = std::max<Scalar>(0.0, io_ws.V[node.id].head(N).dot(PD_p));
                        Scalar num = mr.weight_plus * Lp;
                        Scalar den = (1.0 - mr.weight_plus) * Lm + num;
                        if (den > 0.0 && num > 0.0) {
                            Scalar post = std::clamp<Scalar>(num / den, 0.0, 1.0 - 1e-12);
                            Scalar ebf = (post / std::max<Scalar>(1e-12, 1.0 - post)) / prior_odds;
                            mr.branch_ebfs[node.id] = ebf;
                            if (ebf > mr.max_branch_ebf) mr.max_branch_ebf = ebf;
                            if (ebf >= 10.0) {
                                mr.num_episodic_branches++;
                                ranked_br.emplace_back(ebf, node.name.empty() ? ("Node" + std::to_string(node.id)) : node.name);
                            }
                        }
                    }
                    std::sort(ranked_br.begin(), ranked_br.end(), [](const auto& a, const auto& b) {
                        return a.first > b.first;
                    });
                    for (size_t i = 0; i < std::min<size_t>(5, ranked_br.size()); ++i) {
                        mr.top_episodic_branches.push_back(ranked_br[i].second);
                    }
                }
                res.sites[s] = std::move(mr);
            }
        }

        std::vector<Scalar> p_vals(L, 1.0);
        for (size_t s = 0; s < L; ++s) p_vals[s] = res.sites[s].p_value;
        auto q_vals = stats::benjamini_hochberg_fdr(p_vals);
        for (size_t s = 0; s < L; ++s) {
            res.sites[s].bh_q_value = q_vals[s];
            if (res.sites[s].p_value <= settings_.p_value_threshold) res.sites_episodic++;
            if (res.sites[s].bh_q_value <= settings_.fdr_threshold) res.sites_episodic_fdr++;
        }
        return res;
    }

    /**
     * ESM-RELAX: Test branches scale both landscape stringency and residual selection rate:
     *   (beta_test, omega_{e,k,test}) = (K * beta_0, omega_{e,k}^K)
     * vs. H0: K = 1.0.
     */
    ESMRelaxResult run_relax(
        const std::vector<bool>& is_test_branch,
        const std::vector<bool>& is_ref_branch
    ) {
        ensure_baseline();
        const size_t L = aln_.num_codons;
        const auto& tree = baseline_.fitted_tree;
        const size_t num_nodes = tree.num_nodes();
        const auto& topo = ExpCMCodeStructure::get(*gcode_);
        const int N = topo.N;

        size_t n_test = 0, n_ref = 0, n_uncl = 0;
        for (const auto& node : tree.nodes) {
            if (node.id == tree.root_id || node.parent_id == INVALID_INDEX) continue;
            if (static_cast<size_t>(node.id) < is_test_branch.size() && is_test_branch[node.id]) n_test++;
            else if (static_cast<size_t>(node.id) < is_ref_branch.size() && is_ref_branch[node.id]) n_ref++;
            else n_uncl++;
        }
        const bool has_uncl = (n_uncl > 0);
        if (n_test == 0 || n_ref == 0) {
            throw std::invalid_argument("ESM-RELAX requires non-empty Test and Reference branch partitions");
        }

        std::vector<Scalar> site_w(L, 1.0);
        for (size_t s = 0; s < L; ++s) site_w[s] = LikelihoodEngine::effective_site_weight(aln_, s, settings_.weight_homology);

        auto eval_relax = [&](Scalar K, const std::array<Scalar, 3>& omegas, const std::array<Scalar, 3>& mix_w, std::vector<std::array<Scalar, 3>>& out_lls) -> Scalar {
            out_lls.assign(L, std::array<Scalar, 3>{0, 0, 0});
            const Scalar beta_t = std::clamp<Scalar>(K * baseline_.beta_0, 0.0, 20.0);
            std::array<Scalar, 3> w_test = {
                std::clamp<Scalar>(std::pow(std::max<Scalar>(1e-4, omegas[0]), K), 1e-4, 100.0),
                std::clamp<Scalar>(std::pow(std::max<Scalar>(1e-4, omegas[1]), K), 1e-4, 100.0),
                std::clamp<Scalar>(std::pow(std::max<Scalar>(1e-4, omegas[2]), K), 1e-4, 100.0)
            };
            const bool k_is_one = (std::abs(K - 1.0) <= 1e-9);
            const Scalar uncl_omega = std::clamp<Scalar>(baseline_.omega_0, 1e-3, 50.0);

            #ifdef _OPENMP
            #pragma omp parallel if(!omp_in_parallel() && L >= 16)
            #endif
            {
                LikelihoodEngine::ExpCMSiteEvalWorkspace ws;
                ws.init(num_nodes, tree.bridges.size(), N);
                esm_internal::SiteLinearSplit split_test;
                ExpCMSiteEigen eig_ref, eig_tst, eig_uncl;
                std::vector<Matrix> P_br(num_nodes, Matrix::Identity(N, N));
                std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.size());
                Vector pi_dyn(N);

                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 4)
                #endif
                for (size_t s = 0; s < L; ++s) {
                    if (site_w[s] <= 0.0) continue;
                    const auto& pat = aln_.patterns[aln_.site_to_pattern[s]];
                    if (!k_is_one) {
                        esm_internal::build_site_linear_split(
                            topo, q0_baseline_, prefs_, s, beta_t, settings_.delta_2h, split_test
                        );
                    }
                    if (has_uncl) {
                        baseline_splits_[s].decompose_for_omega(uncl_omega, eig_uncl, 1.0);
                    }
                    for (size_t k = 0; k < 3; ++k) {
                        baseline_splits_[s].decompose_for_omega(omegas[k], eig_ref, 1.0);
                        if (k_is_one && !has_uncl) {
                            out_lls[s][k] = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                                tree, pat, leaf_to_taxon_, eig_ref, N, 1.0, ws
                            );
                        } else {
                            if (!k_is_one) {
                                split_test.decompose_for_omega(w_test[k], eig_tst, 1.0);
                            }
                            for (const auto& node : tree.nodes) {
                                if (node.id != tree.root_id) {
                                    bool is_t = (static_cast<size_t>(node.id) < is_test_branch.size() && is_test_branch[node.id]);
                                    bool is_r = (static_cast<size_t>(node.id) < is_ref_branch.size() && is_ref_branch[node.id]);
                                    const ExpCMSiteEigen& br_eig = is_t ? (k_is_one ? eig_ref : eig_tst)
                                        : ((is_r || !has_uncl) ? eig_ref : eig_uncl);
                                    P_br[node.id] = br_eig.transition_matrix(node.branch_length);
                                }
                            }
                            pi_dyn = eig_ref.pi;
                            for (size_t bi = 0; bi < tree.bridges.size(); ++bi) {
                                int32_t bid = esm_internal::bridge_branch_node_id(tree.bridges[bi]);
                                bool is_t = (bid >= 0 && static_cast<size_t>(bid) < is_test_branch.size() && is_test_branch[bid]);
                                bool is_r = (bid >= 0 && static_cast<size_t>(bid) < is_ref_branch.size() && is_ref_branch[bid]);
                                const ExpCMSiteEigen& br_eig = is_t ? (k_is_one ? eig_ref : eig_tst)
                                    : ((is_r || !has_uncl) ? eig_ref : eig_uncl);
                                for (int ri = 0; ri < 3; ++ri) {
                                    P_bridges[bi][ri] = br_eig.transition_matrix(tree.bridges[bi].branch_lengths[ri]);
                                }
                            }
                            out_lls[s][k] = esm_internal::eval_pattern_custom_matrices(
                                tree, pat, leaf_to_taxon_, P_br, pi_dyn, N, ws,
                                tree.bridges.empty() ? nullptr : &P_bridges
                            );
                        }
                    }
                }
            }
            Scalar total = 0.0;
            std::vector<Scalar> sub_l(3), sub_w(mix_w.begin(), mix_w.end());
            for (size_t s = 0; s < L; ++s) {
                if (site_w[s] <= 0.0) continue;
                sub_l[0] = out_lls[s][0]; sub_l[1] = out_lls[s][1]; sub_l[2] = out_lls[s][2];
                total += site_w[s] * esm_internal::logsumexp_weighted(sub_l, sub_w);
            }
            return total;
        };

        auto fit_given_k = [&](Scalar K, std::array<Scalar, 3>& om, std::array<Scalar, 3>& mw) -> Scalar {
            std::vector<std::array<Scalar, 3>> cls_lls;
            Scalar best_ll = eval_relax(K, om, mw, cls_lls);
            // EM steps on weights for current class omegas
            for (int em = 0; em < 15; ++em) {
                std::array<Scalar, 3> acc = {0, 0, 0};
                Scalar tot = 0.0;
                for (size_t s = 0; s < L; ++s) {
                    if (site_w[s] <= 0.0) continue;
                    Scalar m = std::max({cls_lls[s][0], cls_lls[s][1], cls_lls[s][2]});
                    Scalar p0 = mw[0] * std::exp(cls_lls[s][0] - m);
                    Scalar p1 = mw[1] * std::exp(cls_lls[s][1] - m);
                    Scalar p2 = mw[2] * std::exp(cls_lls[s][2] - m);
                    Scalar z = p0 + p1 + p2;
                    if (z > 0.0) {
                        acc[0] += site_w[s] * (p0 / z);
                        acc[1] += site_w[s] * (p1 / z);
                        acc[2] += site_w[s] * (p2 / z);
                        tot += site_w[s];
                    }
                }
                if (tot > 0.0) {
                    mw = {acc[0] / tot, acc[1] / tot, acc[2] / tot};
                }
            }
            std::vector<Scalar> sub_l(3), sub_w(mw.begin(), mw.end());
            best_ll = 0.0;
            for (size_t s = 0; s < L; ++s) {
                if (site_w[s] <= 0.0) continue;
                sub_l[0] = cls_lls[s][0]; sub_l[1] = cls_lls[s][1]; sub_l[2] = cls_lls[s][2];
                best_ll += site_w[s] * esm_internal::logsumexp_weighted(sub_l, sub_w);
            }
            return best_ll;
        };

        std::array<Scalar, 3> ref_om = {0.15, 0.85, 2.5};
        std::array<Scalar, 3> ref_w = {0.5, 0.4, 0.1};
        // Null: K = 1.0 (optimize 3 omegas + weights)
        Scalar null_ll = fit_given_k(1.0, ref_om, ref_w);
        {
            std::array<Scalar, 3> x0 = {std::log(ref_om[0]), std::log(ref_om[1]), std::log(ref_om[2])};
            std::array<Scalar, 3> lb = {std::log(1e-3), std::log(0.1), std::log(1.0)};
            std::array<Scalar, 3> ub = {std::log(0.95), std::log(1.0), std::log(25.0)};
            auto nm = NelderMeadND<3>::minimize([&](const std::array<Scalar, 3>& xv) {
                std::array<Scalar, 3> cand_om = {std::exp(xv[0]), std::exp(xv[1]), std::exp(xv[2])};
                std::array<Scalar, 3> cand_w = ref_w;
                Scalar ll = fit_given_k(1.0, cand_om, cand_w);
                if (ll > null_ll) { null_ll = ll; ref_om = cand_om; ref_w = cand_w; }
                return -ll;
            }, x0, lb, ub, 1e-3, 18);
            (void)nm;
        }

        // Alt: scan K in [0.15, 0.35, 0.7, 1.0, 1.5, 3.0], then polish with Brent1D
        Scalar best_k = 1.0;
        Scalar alt_ll = null_ll;
        std::array<Scalar, 3> alt_om = ref_om;
        std::array<Scalar, 3> alt_w = ref_w;
        for (Scalar ck : {0.15, 0.30, 0.60, 1.0, 1.6, 3.0}) {
            std::array<Scalar, 3> cw = ref_w;
            Scalar ll = fit_given_k(ck, alt_om, cw);
            if (ll > alt_ll) {
                alt_ll = ll;
                best_k = ck;
                alt_w = cw;
            }
        }
        auto k_brent = Brent1D::minimize([&](Scalar lk) {
            Scalar ck = std::exp(lk);
            std::array<Scalar, 3> cw = alt_w;
            Scalar ll = fit_given_k(ck, alt_om, cw);
            if (ll > alt_ll) {
                alt_ll = ll; best_k = ck; alt_w = cw;
            }
            return -ll;
        }, std::log(0.05), std::log(std::clamp<Scalar>(best_k, 0.06, 15.0)), std::log(15.0), 1e-3, 14);
        (void)k_brent;

        // Alternating H1 refinement of (alt_om, K) so branch-site omegas co-adapt with K != 1
        if (std::abs(best_k - 1.0) > 1e-3) {
            std::array<Scalar, 3> x0_alt = {std::log(alt_om[0]), std::log(alt_om[1]), std::log(alt_om[2])};
            std::array<Scalar, 3> lb_alt = {std::log(1e-3), std::log(0.1), std::log(1.0)};
            std::array<Scalar, 3> ub_alt = {std::log(0.95), std::log(1.0), std::log(25.0)};
            auto nm_alt = NelderMeadND<3>::minimize([&](const std::array<Scalar, 3>& xv) {
                std::array<Scalar, 3> cand_om = {std::exp(xv[0]), std::exp(xv[1]), std::exp(xv[2])};
                std::array<Scalar, 3> cand_w = alt_w;
                Scalar ll = fit_given_k(best_k, cand_om, cand_w);
                if (ll > alt_ll) { alt_ll = ll; alt_om = cand_om; alt_w = cand_w; }
                return -ll;
            }, x0_alt, lb_alt, ub_alt, 1e-3, 14);
            (void)nm_alt;

            auto k_brent2 = Brent1D::minimize([&](Scalar lk) {
                Scalar ck = std::exp(lk);
                std::array<Scalar, 3> cw = alt_w;
                Scalar ll = fit_given_k(ck, alt_om, cw);
                if (ll > alt_ll) {
                    alt_ll = ll; best_k = ck; alt_w = cw;
                }
                return -ll;
            }, std::log(0.05), std::log(std::clamp<Scalar>(best_k, 0.06, 15.0)), std::log(15.0), 1e-3, 10);
            (void)k_brent2;
        }

        if (alt_ll < null_ll) { alt_ll = null_ll; best_k = 1.0; alt_w = ref_w; }

        ESMRelaxResult res;
        res.num_test_branches = n_test;
        res.num_reference_branches = n_ref;
        res.k_relax = best_k;
        res.ref_omegas = alt_om;
        res.weights = alt_w;
        res.null_log_l = null_ll;
        res.alt_log_l = alt_ll;
        res.lrt = std::max<Scalar>(0.0, 2.0 * (alt_ll - null_ll));
        res.p_value = (res.lrt <= 1e-12) ? 1.0 : std::clamp<Scalar>(stats::chi2_p_value(res.lrt, 1.0), 0.0, 1.0);
        if (res.p_value <= settings_.p_value_threshold) {
            res.call = (best_k > 1.0) ? "Intensified" : "Relaxed";
        }
        return res;
    }

    /**
     * ESM-Contrast-FEL: per-site differential excess selection omega_{e,g,r}
     * across G >= 2 branch groups under fixed beta_0 * h_r and shared site SRV alpha_r.
     */
    ESMContrastFelResult run_contrast_fel(const std::map<std::string, std::vector<bool>>& branch_sets) {
        ensure_baseline();
        if (branch_sets.size() < 2) {
            throw std::invalid_argument("ESM-Contrast-FEL requires at least 2 branch sets");
        }
        const size_t L = aln_.num_codons;
        const auto& tree = baseline_.fitted_tree;
        const size_t num_nodes = tree.num_nodes();
        const int N = ExpCMCodeStructure::get(*gcode_).N;

        std::vector<std::string> gnames;
        std::vector<std::vector<bool>> gmasks;
        for (const auto& [nm, mask] : branch_sets) {
            gnames.push_back(nm);
            gmasks.push_back(mask);
        }
        const size_t G = gnames.size();
        std::vector<int> node_group(num_nodes, -1);
        for (const auto& node : tree.nodes) {
            if (node.id == tree.root_id || node.parent_id == INVALID_INDEX) continue;
            for (size_t g = 0; g < G; ++g) {
                if (static_cast<size_t>(node.id) < gmasks[g].size() && gmasks[g][node.id]) {
                    node_group[node.id] = static_cast<int>(g);
                    break;
                }
            }
        }

        ESMContrastFelResult res;
        res.group_names = gnames;
        res.sites.resize(L);

        #ifdef _OPENMP
        #pragma omp parallel if(!omp_in_parallel() && L >= 8)
        #endif
        {
            LikelihoodEngine::ExpCMSiteEvalWorkspace ws;
            ws.init(num_nodes, tree.bridges.size(), N);
            ExpCMSiteEigen eig_bg;
            std::vector<ExpCMSiteEigen> group_eigs(G);
            std::vector<Matrix> P_br(num_nodes, Matrix::Identity(N, N));
            std::vector<std::array<Matrix, 3>> P_bridges(tree.bridges.size());
            Vector pi_dyn(N);

            #ifdef _OPENMP
            #pragma omp for schedule(dynamic, 2)
            #endif
            for (size_t s = 0; s < L; ++s) {
                ESMContrastFelSiteResult cs;
                cs.site_index = s;
                cs.group_omegas.assign(G, 1.0);
                size_t uniq_cod = 0;
                esm_internal::count_site_diversity(aln_, *gcode_, s, uniq_cod, cs.n_unique_aa);
                const Scalar sw = LikelihoodEngine::effective_site_weight(aln_, s, settings_.weight_homology);

                if (sw <= 0.0) {
                    res.sites[s] = std::move(cs);
                    continue;
                }

                const auto& pat = aln_.patterns[aln_.site_to_pattern[s]];
                const auto& split = baseline_splits_[s];

                if (uniq_cod <= 1) {
                    split.decompose_for_omega(1.0, eig_bg, 1.0);
                    Scalar ll_inv = LikelihoodEngine::eval_expcm_pattern_from_eigen(
                        tree, pat, leaf_to_taxon_, eig_bg, N, settings_.srv ? 0.0 : 1.0, ws
                    );
                    cs.alpha = settings_.srv ? 0.0 : 1.0;
                    cs.omega_shared = 1.0;
                    cs.null_log_l = sw * ll_inv;
                    cs.alt_log_l = sw * ll_inv;
                    cs.lrt = 0.0;
                    cs.p_value = 1.0;
                    res.sites[s] = std::move(cs);
                    continue;
                }
                const Scalar bg_omega = std::clamp<Scalar>(baseline_.omega_0, 1e-3, 50.0);
                split.decompose_for_omega(bg_omega, eig_bg, 1.0);

                auto eval_given_eigs = [&](Scalar alpha) -> Scalar {
                    for (const auto& node : tree.nodes) {
                        if (node.id != tree.root_id) {
                            int g = node_group[node.id];
                            P_br[node.id] = (g >= 0)
                                ? group_eigs[static_cast<size_t>(g)].transition_matrix(node.branch_length * alpha)
                                : eig_bg.transition_matrix(node.branch_length * alpha);
                        }
                    }
                    pi_dyn = eig_bg.pi;
                    for (size_t bi = 0; bi < tree.bridges.size(); ++bi) {
                        int32_t bid = esm_internal::bridge_branch_node_id(tree.bridges[bi]);
                        int g = (bid >= 0 && static_cast<size_t>(bid) < node_group.size()) ? node_group[bid] : -1;
                        const ExpCMSiteEigen& br_eig = (g >= 0) ? group_eigs[static_cast<size_t>(g)] : eig_bg;
                        for (int ri = 0; ri < 3; ++ri) {
                            P_bridges[bi][ri] = br_eig.transition_matrix(tree.bridges[bi].branch_lengths[ri] * alpha);
                        }
                    }
                    return esm_internal::eval_pattern_custom_matrices(
                        tree, pat, leaf_to_taxon_, P_br, pi_dyn, N, ws,
                        tree.bridges.empty() ? nullptr : &P_bridges
                    );
                };

                // H0: Shared omega across all G branch groups + optional alpha_r
                auto opt_alpha_h0 = [&](Scalar a_hint) -> std::pair<Scalar, Scalar> {
                    if (!settings_.srv) {
                        return {1.0, eval_given_eigs(1.0)};
                    }
                    auto nll_a = [&](Scalar la) -> Scalar {
                        return -eval_given_eigs(std::exp(la));
                    };
                    Scalar best_a = std::clamp<Scalar>(a_hint, 0.01, 25.0);
                    Scalar best_ll = eval_given_eigs(best_a);
                    for (Scalar cand_a : {0.15, 0.5, 1.0, 2.5, 6.0}) {
                        Scalar ll = eval_given_eigs(cand_a);
                        if (ll > best_ll) {
                            best_ll = ll;
                            best_a = cand_a;
                        }
                    }
                    Scalar lc = std::log(best_a);
                    auto [opt_la, opt_nll] = Brent1D::minimize(
                        nll_a,
                        std::max<Scalar>(std::log(0.005), lc - 2.0),
                        lc,
                        std::min<Scalar>(std::log(30.0), lc + 2.0),
                        1e-4, 16
                    );
                    if (-opt_nll > best_ll) {
                        return {std::exp(opt_la), -opt_nll};
                    }
                    return {best_a, best_ll};
                };

                Scalar best_w0 = 1.0;
                Scalar best_a0 = 1.0;
                Scalar best_ll0 = -std::numeric_limits<Scalar>::infinity();
                Scalar last_a0 = 1.0;
                auto eval_h0_profile = [&](Scalar log_w) -> Scalar {
                    Scalar w = std::exp(log_w);
                    split.decompose_for_omega(w, group_eigs[0], 1.0);
                    for (size_t g = 1; g < G; ++g) {
                        group_eigs[g] = group_eigs[0];
                    }
                    auto [a_hat, ll_hat] = opt_alpha_h0(last_a0);
                    if (ll_hat > best_ll0) {
                        best_ll0 = ll_hat;
                        best_w0 = w;
                        best_a0 = a_hat;
                        last_a0 = a_hat;
                    }
                    return -ll_hat;
                };

                const Scalar h0_grid[] = {0.05, 0.25, 0.75, 1.0, 2.0, 6.0};
                Scalar best_grid_w0 = 1.0;
                Scalar best_grid_ll0 = -std::numeric_limits<Scalar>::infinity();
                for (Scalar gw : h0_grid) {
                    Scalar ll_gw = -eval_h0_profile(std::log(gw));
                    if (ll_gw > best_grid_ll0) {
                        best_grid_ll0 = ll_gw;
                        best_grid_w0 = gw;
                    }
                }
                Scalar lw0_c = std::log(best_grid_w0);
                Brent1D::minimize(
                    eval_h0_profile,
                    std::max<Scalar>(std::log(0.005), lw0_c - 1.8),
                    lw0_c,
                    std::min<Scalar>(std::log(50.0), lw0_c + 1.8),
                    1e-4, 14
                );

                cs.omega_shared = best_w0;
                cs.null_log_l = sw * best_ll0;

                if (cs.n_unique_aa <= 1) {
                    cs.alpha = best_a0;
                    cs.group_omegas.assign(G, cs.omega_shared);
                    cs.alt_log_l = cs.null_log_l;
                    cs.lrt = 0.0;
                    cs.p_value = 1.0;
                    res.sites[s] = std::move(cs);
                    continue;
                }

                // H1: Group-specific omega_{e,g,r} + optional alpha_r via NelderMeadDynamic
                const size_t dim = settings_.srv ? (G + 1) : G;
                std::vector<Scalar> init_x(dim, std::log(std::clamp<Scalar>(best_w0, 0.005, 50.0)));
                std::vector<Scalar> lb(dim, std::log(0.005));
                std::vector<Scalar> ub(dim, std::log(50.0));
                if (settings_.srv) {
                    init_x[G] = std::log(std::clamp<Scalar>(best_a0, 0.005, 30.0));
                    lb[G] = std::log(0.005);
                    ub[G] = std::log(30.0);
                }

                std::vector<std::vector<Scalar>> grid_pts;
                for (size_t g = 0; g < G; ++g) {
                    for (Scalar probe_w : {0.15, 4.0}) {
                        auto pt = init_x;
                        pt[g] = std::log(probe_w);
                        grid_pts.push_back(std::move(pt));
                    }
                }

                auto eval_h1 = [&](const std::vector<Scalar>& x) -> Scalar {
                    for (size_t g = 0; g < G; ++g) {
                        Scalar wg = std::exp(std::clamp(x[g], lb[g], ub[g]));
                        split.decompose_for_omega(wg, group_eigs[g], 1.0);
                    }
                    Scalar a = settings_.srv ? std::exp(std::clamp(x[G], lb[G], ub[G])) : 1.0;
                    return -eval_given_eigs(a);
                };

                auto nm = NelderMeadDynamic::minimize(
                    eval_h1, init_x, lb, ub, 1e-4, static_cast<int>(55 + 20 * dim), grid_pts
                );

                Scalar best_ll1 = -nm.f;
                if (best_ll1 >= best_ll0) {
                    for (size_t g = 0; g < G; ++g) {
                        cs.group_omegas[g] = std::exp(std::clamp(nm.x[g], lb[g], ub[g]));
                    }
                    cs.alpha = settings_.srv ? std::exp(std::clamp(nm.x[G], lb[G], ub[G])) : 1.0;
                } else {
                    best_ll1 = best_ll0;
                    cs.group_omegas.assign(G, cs.omega_shared);
                    cs.alpha = best_a0;
                }

                cs.alt_log_l = sw * std::max(best_ll1, best_ll0);
                cs.lrt = std::max<Scalar>(0.0, 2.0 * (cs.alt_log_l - cs.null_log_l));
                cs.p_value = (cs.lrt <= 1e-12)
                    ? 1.0
                    : std::clamp<Scalar>(stats::chi2_p_value(cs.lrt, static_cast<Scalar>(G - 1)), 0.0, 1.0);
                res.sites[s] = std::move(cs);
            }
        }

        std::vector<Scalar> p_vals(L, 1.0);
        for (size_t s = 0; s < L; ++s) {
            p_vals[s] = res.sites[s].p_value;
        }
        auto q_vals = stats::benjamini_hochberg_fdr(p_vals);
        for (size_t s = 0; s < L; ++s) {
            res.sites[s].bh_q_value = q_vals[s];
            if (res.sites[s].p_value <= settings_.p_value_threshold) {
                res.sites_differential++;
            }
            if (res.sites[s].bh_q_value <= settings_.fdr_threshold) {
                res.sites_differential_fdr++;
            }
        }
        return res;
    }

    /**
     * Emit Modern HyPhy v3.0 JSON conforming to schemas/v3/esm_selection.v3.schema.json.
     */
    static nlohmann::json to_modern_json(
        const std::string& method_id, // "esm_busted", "esm_fel", "esm_meme", "esm_relax", "esm_contrast_fel"
        const Tree& tree,
        const Alignment& aln,
        const ESMBaselineFit& baseline,
        const ESMSelectionSettings& settings,
        const Provenance& prov = Provenance{},
        const std::string& input_filepath = "",
        const ESMBustedResult* busted_res = nullptr,
        const ESMFelResult* fel_res = nullptr,
        const ESMMemeResult* meme_res = nullptr,
        const ESMRelaxResult* relax_res = nullptr,
        const ESMContrastFelResult* cfel_res = nullptr
    ) {
        nlohmann::json j;
        j["$schema"] = std::string(kSchemaBaseURL) + "esm_selection.v3.schema.json";
        j["schema_version"] = kJSONSchemaVersion;

        AnalysisMetadata meta;
        meta.id = method_id;
        meta.version = HYPHY3_VERSION;
        meta.settings = {
            {"p_value_threshold", finite_or_null(settings.p_value_threshold)},
            {"fdr_threshold", finite_or_null(settings.fdr_threshold)},
            {"srv", settings.srv},
            {"error_sink", settings.error_sink},
            {"weight_homology", settings.weight_homology},
            {"test_branches", settings.test_branches}
        };
        if (method_id == "esm_busted") {
            meta.name = "ESM-BUSTED-E";
            meta.category = "gene_selection";
            meta.description = "Gene-wide episodic diversifying & landscape-escape test informed by ESM-2 masked-marginal log-potentials.";
        } else if (method_id == "esm_fel") {
            meta.name = "ESM-FEL";
            meta.category = "site_selection";
            meta.description = "Site-by-site pervasive excess selection test (diversifying & hyper-purifying) relative to ESM-2 priors.";
        } else if (method_id == "esm_meme") {
            meta.name = "Matched-Landscape ESM-MEME";
            meta.category = "site_selection";
            meta.description = "Matched-landscape branch-site episodic diversifying test preserving ESM-2 stationary distributions across classes.";
        } else if (method_id == "esm_relax") {
            meta.name = "ESM-RELAX";
            meta.category = "branch_set_selection";
            meta.description = "Joint landscape-stringency and rate intensity shift test (K*beta_0, omega_e^K) between Test and Reference clades.";
        } else {
            meta.name = "ESM-Contrast-FEL";
            meta.category = "branch_set_selection";
            meta.description = "Differential excess selection omega_{e,g,r} test across branch groups under ESM-2 priors.";
        }
        j["analysis"] = meta.to_json();
        j["software"] = software_block();
        j["provenance"] = provenance_block(prov, input_filepath);
        j["dataset"] = dataset_block(aln);

        auto br_fn = [&](const TreeNode& nd) -> std::map<std::string, Scalar> {
            return {{"esm_neutral_codon", nd.branch_length}};
        };
        j["phylogeny"] = phylogeny_block(tree, "", br_fn);

        j["esm_baseline"] = {
            {"model_name", baseline.model_name},
            {"reference_mode", baseline.reference_mode},
            {"alignment_sha256", baseline.alignment_sha256},
            {"windowed_inference", baseline.windowed_inference},
            {"beta_0", finite_or_null(baseline.beta_0)},
            {"omega_0", finite_or_null(baseline.omega_0)},
            {"expected_omega_esm", finite_or_null(baseline.expected_omega_esm)},
            {"mg94_omega", finite_or_null(baseline.mg94_omega)},
            {"mg94_log_likelihood", finite_or_null(baseline.mg94_log_l)},
            {"esm_log_likelihood", finite_or_null(baseline.esm_log_l)},
            {"delta_log_likelihood", finite_or_null(baseline.delta_log_l)},
            {"delta_aic", finite_or_null(baseline.delta_aic)},
            {"site_expected_omega_esm", sanitized_doubles(baseline.site_expected_omega_esm)}
        };

        nlohmann::json fits = nlohmann::json::object();
        fits["baseline_mg94"] = {{"log_likelihood", finite_or_null(baseline.mg94_log_l)}, {"omega", finite_or_null(baseline.mg94_omega)}};
        fits["baseline_esm"] = {
            {"log_likelihood", finite_or_null(baseline.esm_log_l)},
            {"beta_0", finite_or_null(baseline.beta_0)},
            {"omega_0", finite_or_null(baseline.omega_0)}
        };

        nlohmann::json stats_blk = nlohmann::json::object();
        stats_blk["esm_omega_test"] = {
            {"omega_e_h0", finite_or_null(baseline.omega_test_h0_omega)},
            {"omega_e_h1", finite_or_null(baseline.omega_test_h1_omega)},
            {"null_log_likelihood", finite_or_null(baseline.omega_test_null_log_l)},
            {"alt_log_likelihood", finite_or_null(baseline.omega_test_alt_log_l)},
            {"lrt", finite_or_null(baseline.omega_test_lrt)},
            {"p_value", finite_or_null(baseline.omega_test_p_value)}
        };

        if (busted_res) {
            fits["unconstrained"] = {{"log_likelihood", finite_or_null(busted_res->alt_log_l)},
                                     {"class_omegas", finite_array_json(busted_res->class_omegas)},
                                     {"class_weights", finite_array_json(busted_res->class_weights)},
                                     {"error_sink_weight", finite_or_null(busted_res->error_sink_weight)}};
            fits["constrained"] = {{"log_likelihood", finite_or_null(busted_res->null_log_l)},
                                   {"class_omegas", finite_array_json(busted_res->null_omegas)},
                                   {"class_weights", finite_array_json(busted_res->null_weights)}};
            stats_blk["gene_level"] = {
                {"method", busted_res->escape_mode ? "ESM-BUSTED-E" : "ESM-BUSTED"},
                {"test_statistic", "LRT"},
                {"statistic_value", finite_or_null(busted_res->lrt)},
                {"distribution", "0.5*chi2(0)+0.5*chi2(1)"},
                {"degrees_of_freedom", 1},
                {"null_hypothesis", "No adaptive excess / escape class (omega_+ = 1)"},
                {"alternative_hypothesis", "Adaptive excess / escape present (omega_+ > 1)"},
                {"p_value", finite_or_null(busted_res->p_value)},
                {"decision", busted_res->has_positive_selection ? "positive_selection" : "no_positive_selection"}
            };

            ColumnarResults cols;
            const size_t L = aln.num_codons;
            std::vector<int> site_idx(L);
            std::vector<double> expected_w(L);
            for (size_t i = 0; i < L; ++i) {
                site_idx[i] = static_cast<int>(i + 1);
                expected_w[i] = (i < baseline.site_expected_omega_esm.size()) ? baseline.site_expected_omega_esm[i] : 1.0;
            }
            cols.add_column("site", {"integer", "1-based codon site index"}, site_idx);
            cols.add_column("expected_omega_esm", {"number", "Neutral expected omega under ESM-2 landscape"}, expected_w);
            if (busted_res->site_alt_log_l.size() == L) {
                cols.add_column("unconstrained_log_l", {"number", "Unconstrained site log-likelihood"}, busted_res->site_alt_log_l);
                cols.add_column("constrained_log_l", {"number", "Constrained null site log-likelihood"}, busted_res->site_null_log_l);
                cols.add_column("evidence_ratio", {"number", "Likelihood evidence ratio (unconstrained vs constrained)"}, busted_res->evidence_ratios);
                cols.add_column("posterior_adaptive", {"number", "Posterior probability of Adaptive Escape class"}, busted_res->site_posterior_adaptive);
                cols.add_column("ebf_adaptive", {"number", "Empirical Bayes Factor for Adaptive Escape class"}, busted_res->site_ebf_adaptive);
                cols.add_column("posterior_neutral_escape", {"number", "Posterior probability of Neutral Escape class"}, busted_res->site_posterior_neutral_escape);
                cols.add_column("ebf_neutral_escape", {"number", "Empirical Bayes Factor for Neutral Escape class"}, busted_res->site_ebf_neutral_escape);
            }
            j["site_results"] = cols.to_json();
        } else if (fel_res) {
            fits["fel_sum"] = {{"null_log_likelihood", finite_or_null(fel_res->total_null_log_l)},
                               {"alt_log_likelihood", finite_or_null(fel_res->total_alt_log_l)}};
            stats_blk["summary"] = {
                {"sites_diversifying", fel_res->sites_diversifying},
                {"sites_hyper_purifying", fel_res->sites_hyper_purifying},
                {"sites_diversifying_fdr", fel_res->sites_diversifying_fdr},
                {"sites_invariant", fel_res->sites_invariant}
            };
            ColumnarResults cols;
            const size_t L = fel_res->sites.size();
            std::vector<int> site_idx(L), n_aa(L);
            std::vector<double> exp_w(L), al_v(L), om_v(L), lrt_v(L), p_v(L), pdiv_v(L), q_v(L), qdiv_v(L);
            std::vector<std::string> cls_v(L);
            for (size_t i = 0; i < L; ++i) {
                const auto& r = fel_res->sites[i];
                site_idx[i] = static_cast<int>(i + 1);
                exp_w[i] = (i < baseline.site_expected_omega_esm.size()) ? baseline.site_expected_omega_esm[i] : 1.0;
                al_v[i] = r.alpha;
                om_v[i] = r.omega_e;
                lrt_v[i] = r.lrt;
                p_v[i] = r.p_value;
                pdiv_v[i] = r.p_diversifying;
                q_v[i] = r.bh_q_value;
                qdiv_v[i] = r.bh_q_diversifying;
                n_aa[i] = static_cast<int>(r.n_unique_aa);
                cls_v[i] = r.classification;
            }
            cols.add_column("site", {"integer", "1-based codon site index"}, site_idx);
            cols.add_column("expected_omega_esm", {"number", "Neutral expected omega under ESM-2 landscape"}, exp_w);
            cols.add_column("alpha", {"number", "Site synonymous substitution rate scalar"}, al_v);
            cols.add_column("omega_e", {"number", "Residual excess dN/dS multiplier under ESM-2 priors"}, om_v);
            cols.add_column("lrt", {"number", "Two-sided likelihood ratio test statistic"}, lrt_v);
            cols.add_column("p_value", {"number", "Two-sided p-value for omega_e != 1"}, p_v);
            cols.add_column("p_diversifying", {"number", "One-sided p-value for diversifying omega_e > 1"}, pdiv_v);
            cols.add_column("bh_q_value", {"number", "Benjamini-Hochberg FDR q-value (two-sided)"}, q_v);
            cols.add_column("bh_q_diversifying", {"number", "Benjamini-Hochberg FDR q-value (diversifying)"}, qdiv_v);
            cols.add_column("unique_aa", {"integer", "Observed unique amino acids at site"}, n_aa);
            cols.add_column("classification", {"string", "Per-site ESM-FEL classification"}, cls_v);
            j["site_results"] = cols.to_json();
        } else if (meme_res) {
            stats_blk["summary"] = {
                {"sites_episodic", meme_res->sites_episodic},
                {"sites_episodic_fdr", meme_res->sites_episodic_fdr}
            };
            ColumnarResults cols;
            const size_t L = meme_res->sites.size();
            std::vector<int> site_idx(L), n_br(L);
            std::vector<double> exp_w(L), al_v(L), wm_v(L), wp_v(L), pp_v(L), lrt_v(L), p_v(L), q_v(L), ebf_v(L);
            for (size_t i = 0; i < L; ++i) {
                const auto& r = meme_res->sites[i];
                site_idx[i] = static_cast<int>(i + 1);
                exp_w[i] = (i < baseline.site_expected_omega_esm.size()) ? baseline.site_expected_omega_esm[i] : 1.0;
                al_v[i] = r.alpha;
                wm_v[i] = r.omega_minus;
                wp_v[i] = r.omega_plus;
                pp_v[i] = r.weight_plus;
                lrt_v[i] = r.lrt;
                p_v[i] = r.p_value;
                q_v[i] = r.bh_q_value;
                ebf_v[i] = r.max_branch_ebf;
                n_br[i] = static_cast<int>(r.num_episodic_branches);
            }
            cols.add_column("site", {"integer", "1-based codon site index"}, site_idx);
            cols.add_column("expected_omega_esm", {"number", "Neutral expected omega under ESM-2 landscape"}, exp_w);
            cols.add_column("alpha", {"number", "Site synonymous substitution rate scalar"}, al_v);
            cols.add_column("omega_minus", {"number", "Constrained regime excess omega_e- <= 1"}, wm_v);
            cols.add_column("omega_plus", {"number", "Episodic diversifying excess omega_e+ >= 1"}, wp_v);
            cols.add_column("weight_plus", {"number", "Branch mixture weight on episodic class"}, pp_v);
            cols.add_column("lrt", {"number", "Matched-Landscape ESM-MEME likelihood ratio statistic"}, lrt_v);
            cols.add_column("p_value", {"number", "Mixture chi2 p-value"}, p_v);
            cols.add_column("bh_q_value", {"number", "Benjamini-Hochberg FDR q-value"}, q_v);
            cols.add_column("max_branch_ebf", {"number", "Maximum branch Empirical Bayes Factor (omega_+)"}, ebf_v);
            cols.add_column("num_episodic_branches", {"integer", "Tested branches with EBF >= 10"}, n_br);
            j["site_results"] = cols.to_json();
        } else if (relax_res) {
            fits["null_k1"] = {{"log_likelihood", finite_or_null(relax_res->null_log_l)}, {"k", 1.0}};
            fits["alternative"] = {{"log_likelihood", finite_or_null(relax_res->alt_log_l)},
                                   {"k", finite_or_null(relax_res->k_relax)},
                                   {"ref_omegas", finite_array_json(relax_res->ref_omegas)},
                                   {"weights", finite_array_json(relax_res->weights)}};
            stats_blk["hypothesis_test"] = {
                {"method", "ESM-RELAX"},
                {"test_statistic", "LRT"},
                {"statistic_value", finite_or_null(relax_res->lrt)},
                {"degrees_of_freedom", 1},
                {"p_value", finite_or_null(relax_res->p_value)},
                {"k_parameter", finite_or_null(relax_res->k_relax)},
                {"call", relax_res->call}
            };
        } else if (cfel_res) {
            stats_blk["summary"] = {
                {"group_names", cfel_res->group_names},
                {"sites_differential", cfel_res->sites_differential},
                {"sites_differential_fdr", cfel_res->sites_differential_fdr}
            };
            ColumnarResults cols;
            const size_t L = cfel_res->sites.size();
            const size_t G = cfel_res->group_names.size();
            std::vector<int> site_idx(L);
            std::vector<double> exp_w(L), al_v(L), wsh_v(L), lrt_v(L), p_v(L), q_v(L);
            std::vector<std::vector<double>> grp_v(G, std::vector<double>(L, 1.0));
            for (size_t i = 0; i < L; ++i) {
                const auto& r = cfel_res->sites[i];
                site_idx[i] = static_cast<int>(i + 1);
                exp_w[i] = (i < baseline.site_expected_omega_esm.size()) ? baseline.site_expected_omega_esm[i] : 1.0;
                al_v[i] = r.alpha;
                wsh_v[i] = r.omega_shared;
                lrt_v[i] = r.lrt;
                p_v[i] = r.p_value;
                q_v[i] = r.bh_q_value;
                for (size_t g = 0; g < G && g < r.group_omegas.size(); ++g) {
                    grp_v[g][i] = r.group_omegas[g];
                }
            }
            cols.add_column("site", {"integer", "1-based codon site index"}, site_idx);
            cols.add_column("expected_omega_esm", {"number", "Neutral expected omega under ESM-2 landscape"}, exp_w);
            cols.add_column("alpha", {"number", "Site synonymous substitution rate scalar"}, al_v);
            cols.add_column("omega_shared", {"number", "Null shared excess omega across branch groups"}, wsh_v);
            for (size_t g = 0; g < G; ++g) {
                cols.add_column("omega_" + cfel_res->group_names[g], {"number", "Group excess omega_e for " + cfel_res->group_names[g]}, grp_v[g]);
            }
            cols.add_column("lrt", {"number", "Differential excess omega LRT statistic"}, lrt_v);
            cols.add_column("p_value", {"number", "Chi2 p-value (df = G - 1)"}, p_v);
            cols.add_column("bh_q_value", {"number", "Benjamini-Hochberg FDR q-value"}, q_v);
            j["site_results"] = cols.to_json();
        }

        j["model_fits"] = fits;
        j["statistical_tests"] = stats_blk;
        return j;
    }

private:
    Tree tree_;
    Alignment aln_;
    Preferences prefs_;
    ESMSelectionSettings settings_;
    std::shared_ptr<const GeneticCode> gcode_;
    std::vector<size_t> leaf_to_taxon_;

    std::optional<FitResult> precomputed_mg94_;
    bool baseline_ready_ = false;
    ESMBaselineFit baseline_;
    ExpCMQMatrix q0_baseline_;
    std::vector<esm_internal::SiteLinearSplit> baseline_splits_;
    esm_internal::SiteLinearSplit neutral_split_;

    template <size_t M>
    static nlohmann::json finite_array_json(const std::array<Scalar, M>& arr) {
        nlohmann::json out = nlohmann::json::array();
        for (Scalar v : arr) out.push_back(finite_or_null(v));
        return out;
    }

    void ensure_baseline() {
        if (!baseline_ready_) {
            fit_baseline();
        }
    }

    Scalar compute_site_expected_omega_esm(size_t site, Scalar beta0) const {
        if (std::abs(beta0) < Scalar(1e-15)) return 1.0;
        const auto& topo = ExpCMCodeStructure::get(*gcode_);
        const int N = topo.N;
        const Matrix61Codon& Q = q0_baseline_.Q;
        const Vector61Codon& pi0 = q0_baseline_.pi_0;

        Scalar b_rel[20], dh_eff[20];
        compute_clamped_site_potentials(prefs_, site, beta0, b_rel, dh_eff);

        Vector61Codon pi_r(N);
        Scalar max_lu = -std::numeric_limits<Scalar>::infinity();
        Scalar lu_arr[64];
        for (int x = 0; x < N; ++x) {
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            Scalar bx = (ax >= 0) ? b_rel[ax] : Scalar(0.0);
            Scalar lu = std::log(std::max<Scalar>(pi0(x), Scalar(1e-300))) + bx;
            lu_arr[x] = lu;
            if (lu > max_lu) max_lu = lu;
        }
        Scalar Z = 0.0;
        for (int x = 0; x < N; ++x) {
            pi_r(x) = std::exp(lu_arr[x] - max_lu);
            Z += pi_r(x);
        }
        if (Z > 0.0) pi_r /= Z;

        Scalar num = 0.0;
        Scalar den = 0.0;
        for (const auto& e : topo.edges) {
            if (e.is_syn || e.aa_x < 0 || e.aa_y < 0) continue;
            Scalar q_neutral = pi_r(e.x) * Q(e.x, e.y);
            Scalar phi_val = std::exp(kimura_log_phi(b_rel[e.aa_y] - b_rel[e.aa_x]));
            num += q_neutral * phi_val;
            den += q_neutral;
        }
        if (settings_.delta_2h > 0.0) {
            for (const auto& e2 : topo.edges_2nt) {
                if (e2.is_syn || e2.aa_x < 0 || e2.aa_y < 0) continue;
                Scalar q2 = pi_r(e2.x) * Q(e2.x, e2.y);
                if (q2 <= 0.0) continue;
                Scalar phi_val = std::exp(kimura_log_phi(b_rel[e2.aa_y] - b_rel[e2.aa_x]));
                num += q2 * phi_val;
                den += q2;
            }
        }
        return (den > 1e-18) ? (num / den) : 1.0;
    }

    void run_global_omega_lrt() {
        const auto& topo = ExpCMCodeStructure::get(*gcode_);
        const size_t L = aln_.num_codons;
        const auto& tree = baseline_.fitted_tree;
        const int N = topo.N;

        auto eval_at_omega = [&](Scalar w_e) -> Scalar {
            std::vector<Scalar> site_lls(L, 0.0);
            #ifdef _OPENMP
            #pragma omp parallel if(!omp_in_parallel() && L >= 16)
            #endif
            {
                LikelihoodEngine::ExpCMSiteEvalWorkspace ws;
                ws.init(tree.num_nodes(), tree.bridges.size(), N);
                ExpCMSiteEigen eig;
                #ifdef _OPENMP
                #pragma omp for schedule(dynamic, 4)
                #endif
                for (size_t s = 0; s < L; ++s) {
                    Scalar sw = LikelihoodEngine::effective_site_weight(aln_, s, settings_.weight_homology);
                    if (sw <= 0.0) continue;
                    baseline_splits_[s].decompose_for_omega(w_e, eig, 1.0);
                    site_lls[s] = sw * LikelihoodEngine::eval_expcm_pattern_from_eigen(
                        tree, aln_.patterns[aln_.site_to_pattern[s]], leaf_to_taxon_, eig, N, 1.0, ws
                    );
                }
            }
            return LikelihoodEngine::neumaier_sum(site_lls);
        };

        // Already fitted unconstrained omega_0 in fit_baseline() (also refine 1D along omega_e cleanly)
        auto alt_opt = Brent1D::minimize([&](Scalar lw) {
            return -eval_at_omega(std::exp(lw));
        }, std::log(1e-3), std::log(std::clamp<Scalar>(baseline_.omega_0, 0.01, 20.0)), std::log(30.0), 1e-4, 15);
        Scalar w1 = std::exp(alt_opt.first);
        Scalar ll1 = -alt_opt.second;
        if (baseline_.esm_log_l > ll1) {
            ll1 = baseline_.esm_log_l;
            w1 = baseline_.omega_0;
        }
        baseline_.omega_test_h1_omega = w1;
        baseline_.omega_test_alt_log_l = ll1;

        if (w1 <= 1.0 + 1e-6) {
            baseline_.omega_test_h0_omega = w1;
            baseline_.omega_test_null_log_l = ll1;
            baseline_.omega_test_lrt = 0.0;
            baseline_.omega_test_p_value = 1.0;
        } else {
            Scalar ll_at_1 = eval_at_omega(1.0);
            auto null_opt = Brent1D::minimize([&](Scalar lw) {
                return -eval_at_omega(std::exp(lw));
            }, std::log(1e-3), std::log(0.75), std::log(1.0), 1e-4, 12);
            Scalar w0 = (-null_opt.second >= ll_at_1) ? std::exp(null_opt.first) : 1.0;
            Scalar ll0 = std::max(-null_opt.second, ll_at_1);
            if (ll0 > ll1) ll1 = ll0;
            baseline_.omega_test_h0_omega = w0;
            baseline_.omega_test_null_log_l = ll0;
            baseline_.omega_test_alt_log_l = ll1;
            baseline_.omega_test_lrt = std::max<Scalar>(0.0, 2.0 * (ll1 - ll0));
            baseline_.omega_test_p_value = (baseline_.omega_test_lrt <= 1e-12)
                ? 1.0
                : std::clamp<Scalar>(0.5 * stats::chi2_p_value(baseline_.omega_test_lrt, 1.0), 0.0, 1.0);
        }
    }
};

} // namespace hyphy::analyses
