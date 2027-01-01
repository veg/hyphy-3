#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "hyphy/analyses/prime.hpp"
#include "hyphy/analyses/mss.hpp"
#include "hyphy/core/preferences.hpp"
#include "hyphy/analyses/epistatic_landscape.hpp"
#include "nlohmann/json.hpp"

#include <vector>
#include <string>
#include <array>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <stdexcept>
#include <chrono>
#include <unordered_map>
#include <unordered_set>

#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef __APPLE__
#include <sys/sysctl.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

// ============================================================================
// Mutational Fitness & Evolutionary Trajectory Forecasting Engine
// ============================================================================
// Combines:
//   1. Internal-branch / lineage-partitioned FEL-SRV (alpha_j, beta_j)
//   2. Hierarchical G+S-PRIME Empirical Bayes biophysical exchangeabilities
//      (lambda_{j,k} shrunk toward global G-PRIME prior lambda_k^global)
//   3. Multi-class Synonymous Substitution (MSS / SynREVCodon) symmetric
//      codon-pair exchangeabilities Theta_syn(u, v)
//   4. Exact Inside-Outside marginal internal-node amino-acid posteriors
//      inducing a reversible site-specific stationary preference tilt phi_{j,a}
//
// Produces an exact reversible site-specific S x S codon generator Q_j with
// closed-form stationary distribution pi_j^*(u) proportional to
// pi_F3x4(u) * phi_{j, AA(u)}, enabling exact self-adjoint matrix exponentials
// P_j(Delta_t) = exp(Q_j * tau(Delta_t)), L x 20 DMS fitness matrices, and
// L x S codon rate & multi-step transition log-probability matrices.
// ============================================================================

struct ForecastSettings {
    std::string branches = "Internal";        // "Internal" (trunk default), "All", "Leaves", or tag
    std::string branch_regex = "";
    std::vector<std::string> branch_names = {};

    std::string property_set = "3PROP";       // "3PROP", "5PROP", "LCAP", "Atchley", "4PROP", "2PROP"
    std::string custom_property_file = "";
    Scalar shrinkage_lambda = 0.5;            // Ridge penalty weight gamma on site lambdas
    std::string shrinkage_prior = "global";   // "global" (G-PRIME-centered EB) or "zero"
    Scalar max_bound = 8.0;                   // Soft tanh saturation ceiling M

    std::string syn_model = "None";           // Default "None" ("MG94", 0 df); opt-in: "SynREVCodon", "SynREV", "SynREV2g", "SynREV2", or TSV
    Scalar syn_shrinkage = 0.5;               // Log-normal EB penalty on synonymous codon-pair rates

    std::string ancestral_weighting = "residence_time"; // "residence_time" (default) or "uniform_nodes"
    Scalar ancestral_exponent = 0.5;          // Exponent eta >= 0 for internal-node AA preference tilt (0 disables)
    Scalar ancestral_pseudocount = 0.05;      // Dirichlet smoothing tau toward F3x4 baseline AA frequencies

    Scalar omega_prior_weight = 0.05;         // Empirical Bayes smoothing weight toward global omega for log(omega_eff)
    Scalar rate_prior_weight = 0.02;          // Small baseline rate floor so invariant sites retain finite-horizon dynamics
    Scalar horizon = 0.05;                    // Forecast evolutionary horizon Delta_t (expected codon substitutions/site)

    bool compress_identical_tips = true;      // Lossless contraction of zero-mutation identical tips
    std::string mode = "auto";                // "auto" (<=1500 compressed taxa exact, >1500 fast), "exact", or "fast"

    std::string reference_taxon = "";         // Optional taxon name defining focal codon/AA per site (empty = trunk consensus)
    Scalar p_value_threshold = 0.10;

    // Optional full-sequence coupled HyphAeon-Gen landscape (bypasses SitePattern deduplication)
    std::optional<core::LandscapePriors> landscape_priors;
    std::string landscape_field = "coupled_focal"; // "coupled_focal", "w_eff_medoid", "w_r3", "w_r4_unary"
};

struct ForecastSiteResult {
    size_t site_index = 0;                    // 0-based site index
    int focal_codon_index = 0;                // Sense codon index u_{0,j} in [0, S)
    std::string focal_codon;                  // 3-letter focal/wildtype codon
    char focal_aa = 'A';                      // 1-letter focal/wildtype amino acid
    int root_codon_index = 0;                 // ML marginal root sense codon index
    std::string root_codon;                   // 3-letter ML marginal root codon
    char root_aa = 'A';                       // 1-letter ML marginal root amino acid

    Scalar alpha = 0.0;                       // Site synonymous rate (SRV)
    Scalar beta = 0.0;                        // Site nonsynonymous rate on tested branches
    Scalar beta_background = 0.0;             // Site nonsynonymous rate on background branches
    Scalar effective_omega = 0.0;             // EB-smoothed omega_j^eff > 0
    Scalar omnibus_lrt = 0.0;                 // S-PRIME omnibus LRT
    Scalar omnibus_p_value = 1.0;
    Scalar omnibus_q_value = 1.0;

    Scalar expected_substitutions_horizon = 0.0; // 1 - P_j(Delta_t)[u_{0,j}, u_{0,j}]
    Scalar stationary_aa_entropy = 0.0;          // Shannon entropy (nats) of pi_{j,AA}^*
    Scalar effective_aa_count = 1.0;             // N_eff = exp(H(pi_{j,AA}^*)) in [1, 20]

    std::vector<Scalar> lambdas;              // Length K: hierarchical EB property lambdas
};

struct ForecastResult {
    ForecastSettings settings;
    std::string effective_branches = "Internal";
    std::string effective_syn_model = "MG94";
    std::string effective_ancestral_weighting = "residence_time";
    std::string effective_mode = "exact";
    size_t original_taxa_count = 0;
    size_t compressed_taxa_count = 0;
    std::string resolved_reference_taxon = "";

    std::vector<std::string> aa_alphabet;     // 20 canonical IUPAC amino acids ["A", ..., "Y"]
    std::vector<std::string> sense_codons;    // S sense codons in GeneticCode order
    std::vector<std::string> sense_codon_aa;  // S 1-letter translated AAs for each sense codon
    std::vector<std::string> property_names;  // K biophysical property names
    std::vector<AminoAcidProperty> properties;

    size_t total_sites = 0;
    size_t num_sense_codons = 61;
    size_t num_properties = 0;

    Scalar gtr_log_l = 0.0;
    Scalar prime_global_log_l = 0.0;
    Scalar prime_global_aicc = 0.0;
    Scalar global_omega = 1.0;
    std::vector<Scalar> global_lambdas;       // Length K: G-PRIME global prior center

    Scalar mss_baseline_log_l = 0.0;
    Scalar mss_log_l = 0.0;
    Scalar mss_omnibus_lrt = 0.0;
    Scalar mss_omnibus_p_value = 1.0;
    size_t mss_num_classes = 1;
    std::vector<std::string> mss_class_names;
    std::vector<Scalar> mss_class_rates;
    Matrix syn_pair_matrix;                   // (S x S) symmetric synonymous codon-pair multiplier matrix

    Scalar baseline_scale_factor = 1.0;       // Global codon rate matrix flux scale
    Scalar horizon_tau = 0.05;                // Scaled time parameter tau = horizon / baseline_scale_factor

    // Primary ML / Deep-Learning / DMS Target Tensors (Eigen::MatrixXd -> zero-copy NumPy in Python)
    Matrix aa_dms_matrix;                     // (L x 20) log mutational fitness shift relative to focal_aa (0 at focal_aa)
    Matrix aa_stationary_matrix;              // (L x 20) exact marginal stationary AA distribution pi_{j,AA}^*
    Matrix ancestral_aa_matrix;               // (L x 20) exact internal-node marginal AA posterior distribution
    Matrix site_lambda_matrix;                // (L x K)  hierarchical EB property constraints lambda_{j,k}
    Matrix codon_rate_matrix;                 // (L x S)  instantaneous off-diagonal substitution rates Q_j(u_{0,j}, v)
    Matrix codon_log_prob_matrix;             // (L x S)  finite-horizon log transition probabilities log P_j(Delta_t)_{u_{0,j}, v}

    std::vector<ForecastSiteResult> site_results;
    Scalar runtime_seconds = 0.0;

    // Marginalize finite-horizon codon transition probabilities into an [L x 20] AA distribution
    Matrix aa_horizon_prob_matrix() const {
        const Eigen::Index L = codon_log_prob_matrix.rows();
        const int S = static_cast<int>(codon_log_prob_matrix.cols());
        Matrix out = Matrix::Zero(L, 20);
        if (L == 0 || S == 0) {
            return out;
        }
        std::vector<int> cod_to_aa(static_cast<size_t>(S), -1);
        for (int c = 0; c < S && static_cast<size_t>(c) < sense_codon_aa.size(); ++c) {
            if (!sense_codon_aa[static_cast<size_t>(c)].empty()) {
                cod_to_aa[static_cast<size_t>(c)] = aa_char_to_index(sense_codon_aa[static_cast<size_t>(c)][0]);
            }
        }
        for (Eigen::Index s = 0; s < L; ++s) {
            for (int c = 0; c < S; ++c) {
                const int a = cod_to_aa[static_cast<size_t>(c)];
                if (a >= 0 && a < 20) {
                    out(s, a) += std::exp(codon_log_prob_matrix(s, c));
                }
            }
            const Scalar rsum = out.row(s).sum();
            if (rsum > 0.0) {
                out.row(s) /= rsum;
            }
        }
        return out;
    }

    nlohmann::json to_modern_json(
        const Tree& tree,
        const Alignment& aln,
        const Provenance& prov = {},
        const std::string& input_filepath = ""
    ) const;

    void write_dms_tsv(const std::string& filepath) const;
    void write_codon_tsv(const std::string& filepath) const;
};

class ForecastAnalyzer {
public:
    Tree tree;
    Alignment aln;
    ForecastSettings settings;

    ForecastAnalyzer(Tree t, Alignment a, ForecastSettings s = ForecastSettings{})
        : tree(std::move(t)), aln(std::move(a)), settings(std::move(s)) {}

    static ForecastAnalyzer create(Tree t, Alignment a, ForecastSettings s = ForecastSettings{}) {
        return ForecastAnalyzer(std::move(t), std::move(a), std::move(s));
    }

    struct NsFluxEdge {
        int u = 0;
        int v = 0;
        Scalar weight = 0.0;
    };

    struct NsFluxNormalizer {
        std::vector<NsFluxEdge> edges;
        Scalar total_weight = 0.0;
        size_t K = 0;

        static NsFluxNormalizer build(
            const GeneticCode& code,
            const GTRParameters& gtr_rates,
            const Eigen::Matrix<Scalar, 3, 4>& pos_nuc_freqs,
            const Vector& f3x4_codon_freqs,
            size_t num_props
        ) {
            NsFluxNormalizer norm;
            norm.K = num_props;
            const int S = code.num_sense_codons;
            Vector pi(S);
            Scalar pi_sum = 0.0;
            for (int u = 0; u < S; ++u) {
                pi(u) = std::max<Scalar>(f3x4_codon_freqs(u), 1e-12);
                pi_sum += pi(u);
            }
            if (pi_sum > 0.0) {
                pi /= pi_sum;
            } else {
                pi.setConstant(1.0 / static_cast<Scalar>(S));
            }
            const Scalar r_nuc[4][4] = {
                {0.0, gtr_rates.theta_AC, 1.0, gtr_rates.theta_AT},
                {gtr_rates.theta_AC, 0.0, gtr_rates.theta_CG, gtr_rates.theta_CT},
                {1.0, gtr_rates.theta_CG, 0.0, gtr_rates.theta_GT},
                {gtr_rates.theta_AT, gtr_rates.theta_CT, gtr_rates.theta_GT, 0.0}
            };
            norm.edges.reserve(static_cast<size_t>(S * 9));
            for (int u = 0; u < S; ++u) {
                for (int v = 0; v < S; ++v) {
                    if (u == v) continue;
                    const auto& diff = code.diff_matrix[u][v];
                    if (diff.num_diffs != 1 || diff.synonymous) continue;
                    const Scalar q_uv = r_nuc[diff.diff_from[0]][diff.diff_to[0]] *
                                        pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]);
                    const Scalar w = pi(u) * q_uv;
                    if (w > 0.0) {
                        norm.edges.push_back({u, v, w});
                        norm.total_weight += w;
                    }
                }
            }
            return norm;
        }

        Scalar psi_bar(
            const std::vector<Scalar>& lambdas,
            const std::vector<Matrix>& codon_prop_diffs,
            Scalar max_bound
        ) const {
            if (total_weight <= 1e-15 || K == 0 || lambdas.empty() || codon_prop_diffs.size() < K) {
                return 1.0;
            }
            const Scalar mb = std::max<Scalar>(max_bound, 1e-6);
            const size_t n_lam = std::min(K, lambdas.size());
            bool all_zero = true;
            for (size_t k = 0; k < n_lam; ++k) {
                if (std::abs(lambdas[k]) > 1e-15) {
                    all_zero = false;
                    break;
                }
            }
            if (all_zero) return 1.0;

            Scalar num = 0.0;
            for (const auto& e : edges) {
                Scalar eta = 0.0;
                for (size_t k = 0; k < n_lam; ++k) {
                    eta += lambdas[k] * codon_prop_diffs[k](e.u, e.v);
                }
                const Scalar psi = std::exp(-mb * std::tanh(eta / mb));
                num += e.weight * psi;
            }
            const Scalar val = num / total_weight;
            return (std::isfinite(val) && val > 1e-15) ? val : 1.0;
        }
    };

    // Build exact reversible site-specific S x S codon generator Q_j, stationary distribution pi_star,
    // and finite-horizon transition probability matrix P_horizon = exp(Q_j * tau).
    static void build_reversible_site_codon_model(
        int S,
        const GeneticCode& code,
        const GTRParameters& gtr,
        const Eigen::Matrix<Scalar, 3, 4>& pos_nuc_freqs,
        const Vector& f3x4_codon_freqs,
        const Matrix& syn_pair_matrix,
        const std::vector<Matrix>& codon_prop_diffs,
        Scalar alpha_gen,
        Scalar beta_gen,
        const std::vector<Scalar>& site_lambdas,
        const std::array<Scalar, 20>& phi_aa,
        Scalar max_bound,
        Scalar horizon_tau,
        Matrix& out_Q,
        Vector& out_pi_star,
        Matrix& out_P_horizon
    ) {
        const size_t K = std::min(site_lambdas.size(), codon_prop_diffs.size());
        const Scalar psi_bar = NsFluxNormalizer::build(
            code, gtr, pos_nuc_freqs, f3x4_codon_freqs, K
        ).psi_bar(site_lambdas, codon_prop_diffs, max_bound);

        // 1. Exact closed-form stationary distribution pi_j^*(u) proportional to pi_F3x4(u) * phi_aa[AA(u)]
        out_pi_star.resize(S);
        Scalar z_sum = 0.0;
        for (int u = 0; u < S; ++u) {
            int aa_u = aa_char_to_index(code.sense_codon_aa[u]);
            Scalar phi_u = (aa_u >= 0 && aa_u < 20) ? std::max<Scalar>(phi_aa[aa_u], 1e-12) : 1.0;
            Scalar base_pi = std::max<Scalar>(f3x4_codon_freqs(u), 1e-12);
            out_pi_star(u) = base_pi * phi_u;
            z_sum += out_pi_star(u);
        }
        if (z_sum > 0.0) {
            out_pi_star /= z_sum;
        } else {
            out_pi_star.setConstant(1.0 / static_cast<Scalar>(S));
        }

        Vector sqrt_pi(S), inv_sqrt_pi(S);
        for (int u = 0; u < S; ++u) {
            sqrt_pi(u) = std::sqrt(std::max<Scalar>(out_pi_star(u), 1e-15));
            inv_sqrt_pi(u) = 1.0 / sqrt_pi(u);
        }

        const Scalar r_nuc[4][4] = {
            {0.0, gtr.theta_AC, 1.0, gtr.theta_AT},
            {gtr.theta_AC, 0.0, gtr.theta_CG, gtr.theta_CT},
            {1.0, gtr.theta_CG, 0.0, gtr.theta_GT},
            {gtr.theta_AT, gtr.theta_CT, gtr.theta_GT, 0.0}
        };

        out_Q.resize(S, S);
        out_Q.setZero();

        for (int u = 0; u < S; ++u) {
            int aa_u = aa_char_to_index(code.sense_codon_aa[u]);
            Scalar phi_u = (aa_u >= 0 && aa_u < 20) ? std::max<Scalar>(phi_aa[aa_u], 1e-12) : 1.0;

            for (int v = 0; v < S; ++v) {
                if (u == v) continue;
                const auto& diff = code.diff_matrix[u][v];
                if (diff.num_diffs != 1) continue;

                Scalar nuc_rate = r_nuc[diff.diff_from[0]][diff.diff_to[0]];
                Scalar target_nuc_freq = pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]);

                Scalar rate_mod = 0.0;
                if (diff.synonymous) {
                    Scalar syn_mult = (syn_pair_matrix.rows() == S && syn_pair_matrix.cols() == S)
                        ? syn_pair_matrix(u, v)
                        : 1.0;
                    rate_mod = alpha_gen * syn_mult;
                } else {
                    int aa_v = aa_char_to_index(code.sense_codon_aa[v]);
                    Scalar phi_v = (aa_v >= 0 && aa_v < 20) ? std::max<Scalar>(phi_aa[aa_v], 1e-12) : 1.0;

                    Scalar eta = 0.0;
                    for (size_t k = 0; k < K; ++k) {
                        eta += site_lambdas[k] * codon_prop_diffs[k](u, v);
                    }
                    Scalar eta_eff = max_bound * std::tanh(eta / max_bound);
                    Scalar psi = std::exp(-eta_eff);
                    Scalar psi_tilde = psi / psi_bar;
                    Scalar dir_tilt = std::sqrt(phi_v / phi_u);
                    rate_mod = beta_gen * psi_tilde * dir_tilt;
                }

                out_Q(u, v) = rate_mod * nuc_rate * target_nuc_freq;
            }
        }

        for (int u = 0; u < S; ++u) {
            out_Q(u, u) = -out_Q.row(u).sum();
        }

        // Exact self-adjoint eigendecomposition via detailed balance similarity transform
        Matrix S_mat = sqrt_pi.asDiagonal() * out_Q * inv_sqrt_pi.asDiagonal();
        S_mat = 0.5 * (S_mat + S_mat.transpose());

        Eigen::SelfAdjointEigenSolver<Matrix> solver(S_mat);
        if (solver.info() != Eigen::Success) {
            throw std::runtime_error("ForecastAnalyzer: site codon generator eigendecomposition failed");
        }

        Vector evals = solver.eigenvalues().cwiseMin(0.0);
        const Matrix& evecs = solver.eigenvectors();
        Matrix U_pi = inv_sqrt_pi.asDiagonal() * evecs;
        Matrix V_pi = evecs.transpose() * sqrt_pi.asDiagonal();

        Vector exp_lam = (evals * std::max<Scalar>(horizon_tau, 0.0)).array().exp();
        out_P_horizon = ((U_pi * exp_lam.asDiagonal()) * V_pi).cwiseMax(0.0);

        // Enforce exact row stochasticity
        for (int u = 0; u < S; ++u) {
            Scalar rsum = out_P_horizon.row(u).sum();
            if (rsum > 0.0) {
                out_P_horizon.row(u) /= rsum;
            } else {
                out_P_horizon.row(u).setZero();
                out_P_horizon(u, u) = 1.0;
            }
        }
    }

    struct PatternSiteStats {
        Scalar alpha = 0.0;
        Scalar beta = 0.0;
        Scalar beta_bg = 0.0;
        Scalar omnibus_lrt = 0.0;
        Scalar omnibus_p_value = 1.0;
        bool beta_is_fel_flux = false;
        std::vector<Scalar> lambdas;
    };

    static std::string trim_lower(std::string s) {
        size_t a = 0;
        size_t b = s.size();
        while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
        while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
        s = s.substr(a, b - a);
        std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
            return static_cast<char>(std::tolower(c));
        });
        return s;
    }

    static std::string normalize_ancestral_weighting(const std::string& raw) {
        const std::string low = trim_lower(raw);
        if (low.empty() || low == "residence_time" || low == "residence-time" || low == "res_time") {
            return "residence_time";
        }
        if (low == "uniform_nodes" || low == "uniform-nodes" || low == "node_f3x4" || low == "uniform") {
            return "uniform_nodes";
        }
        throw std::invalid_argument(
            "ForecastAnalyzer: unknown ancestral_weighting '" + raw + "' (expected 'residence_time' or 'uniform_nodes')."
        );
    }

    static std::string normalize_mode(const std::string& raw) {
        const std::string low = trim_lower(raw);
        if (low.empty() || low == "auto") return "auto";
        if (low == "exact") return "exact";
        if (low == "fast") return "fast";
        throw std::invalid_argument(
            "ForecastAnalyzer: unknown mode '" + raw + "' (expected 'auto', 'exact', or 'fast')."
        );
    }

    static std::string resolve_effective_branches(const Tree& t, const ForecastSettings& s) {
        std::string eff_branches = s.branches.empty() ? "Internal" : s.branches;
        if (eff_branches == "Internal" && s.branch_names.empty() && s.branch_regex.empty()) {
            size_t internal_branch_count = 0;
            for (const auto& node : t.nodes) {
                if (node.id != t.root_id && !node.is_leaf) {
                    internal_branch_count++;
                }
            }
            if (internal_branch_count == 0) {
                eff_branches = "All";
            }
        }
        return eff_branches;
    }

    static std::vector<Scalar> compute_node_anc_weights(
        const Tree& wtree,
        const std::vector<bool>& is_test_branch,
        bool has_bg,
        const std::string& eff_anc_weighting
    ) {
        const size_t num_nodes = wtree.num_nodes();
        std::vector<Scalar> weights(num_nodes, 0.0);
        if (eff_anc_weighting == "residence_time") {
            Scalar total_edge_bl = 0.0;
            for (size_t i = 0; i < num_nodes; ++i) {
                const auto& node = wtree.nodes[i];
                if (node.id == wtree.root_id || node.parent_id == INVALID_INDEX) continue;
                if (!has_bg || is_test_branch[i]) {
                    const Scalar bl = std::max<Scalar>(node.branch_length, 0.0);
                    if (bl > 0.0) {
                        weights[i] += 0.5 * bl;
                        weights[static_cast<size_t>(node.parent_id)] += 0.5 * bl;
                        total_edge_bl += bl;
                    }
                }
            }
            if (total_edge_bl > 1e-12) {
                return weights;
            }
            std::fill(weights.begin(), weights.end(), 0.0);
        }

        for (size_t i = 0; i < num_nodes; ++i) {
            const auto& node = wtree.nodes[i];
            if (node.is_leaf) continue;
            if (node.id != wtree.root_id && has_bg && !is_test_branch[i]) continue;
            weights[i] = 1.0;
        }
        return weights;
    }

    static void build_f3x4_aa_freqs(int S, const GeneticCode& code, const Alignment& waln, std::array<Scalar, 20>& out_freqs) {
        out_freqs.fill(0.0);
        for (int u = 0; u < S; ++u) {
            int aa_idx = aa_char_to_index(code.sense_codon_aa[u]);
            if (aa_idx >= 0 && aa_idx < 20) {
                out_freqs[aa_idx] += waln.codon_frequencies_f3x4(u);
            }
        }
        Scalar aa_sum = 0.0;
        for (int a = 0; a < 20; ++a) {
            out_freqs[a] = std::max<Scalar>(out_freqs[a], 1e-8);
            aa_sum += out_freqs[a];
        }
        for (int a = 0; a < 20; ++a) {
            out_freqs[a] /= aa_sum;
        }
    }

    // Bottom-up post-order contraction of zero-mutation identical tips across arbitrary Newick combs
    static bool compress_identical_zero_length_tips(
        const Tree& orig_tree,
        const Alignment& orig_aln,
        const ForecastSettings& s,
        int orig_ref_taxon_idx,
        Tree& out_tree,
        Alignment& out_aln,
        std::vector<int32_t>& out_working_to_orig_stem
    ) {
        const size_t num_orig_nodes = orig_tree.num_nodes();
        if (!s.compress_identical_tips || orig_aln.num_taxa <= 3 || orig_tree.has_wheatstone_bridges() ||
            orig_tree.root_id == INVALID_INDEX) {
            out_tree = orig_tree;
            out_working_to_orig_stem.resize(num_orig_nodes);
            std::iota(out_working_to_orig_stem.begin(), out_working_to_orig_stem.end(), 0);
            return false;
        }

        const size_t L = orig_aln.num_codons;
        const Scalar eps_bl = std::max<Scalar>(2e-6, 0.05 / (3.0 * static_cast<Scalar>(std::max<size_t>(L, 1))));

        auto get_codon_mask = [](const Alignment& a, size_t t, size_t c) -> uint64_t {
            const auto& seq = a.sequences[t];
            if (c < seq.codon_masks.size()) return seq.codon_masks[c];
            if (c < seq.codons.size() && seq.codons[c] >= 0) return (uint64_t(1) << seq.codons[c]);
            if (c < a.site_to_pattern.size()) {
                const size_t pi = a.site_to_pattern[c];
                if (pi < a.patterns.size() && t < a.patterns[pi].ambiguous_masks.size()) {
                    return a.patterns[pi].ambiguous_masks[t];
                }
            }
            return ~0ULL;
        };

        std::vector<bool> surviving_taxon(orig_aln.num_taxa, false);
        bool did_compress = true;

        {
            // Hash sequences into canonical sequence group IDs in O(N * L)
            std::vector<size_t> seq_group_id(orig_aln.num_taxa, 0);
            struct SeqHash {
                const Alignment* aln_ptr;
                const decltype(get_codon_mask)* mask_fn;
                size_t operator()(size_t t) const {
                    const auto& seq = aln_ptr->sequences[t];
                    size_t h = seq.codons.size();
                    for (size_t i = 0; i < seq.codons.size(); ++i) {
                        size_t v;
                        if (seq.codons[i] >= 0) {
                            v = static_cast<size_t>(seq.codons[i] + 2);
                        } else {
                            const uint64_t m = (*mask_fn)(*aln_ptr, t, i);
                            v = static_cast<size_t>(m ^ (m >> 32)) ^ 0x9e3779b9U;
                        }
                        h ^= v + 0x9e3779b9U + (h << 6) + (h >> 2);
                    }
                    return h;
                }
            };
            struct SeqEq {
                const Alignment* aln_ptr;
                const decltype(get_codon_mask)* mask_fn;
                bool operator()(size_t a, size_t b) const {
                    const auto& sa = aln_ptr->sequences[a];
                    const auto& sb = aln_ptr->sequences[b];
                    if (sa.codons != sb.codons) return false;
                    for (size_t i = 0; i < sa.codons.size(); ++i) {
                        if (sa.codons[i] < 0 && (*mask_fn)(*aln_ptr, a, i) != (*mask_fn)(*aln_ptr, b, i)) {
                            return false;
                        }
                    }
                    return true;
                }
            };
            std::unordered_map<size_t, size_t, SeqHash, SeqEq> seq_map(
                orig_aln.num_taxa * 2 + 1, SeqHash{&orig_aln, &get_codon_mask}, SeqEq{&orig_aln, &get_codon_mask}
            );
            for (size_t t = 0; t < orig_aln.num_taxa; ++t) {
                auto [it, inserted] = seq_map.emplace(t, seq_map.size());
                seq_group_id[t] = it->second;
            }

            const std::string branch_spec = s.branches.empty() ? std::string("Internal") : s.branches;
            auto orig_sel = orig_tree.select_branches(branch_spec, s.branch_regex, s.branch_names, true, false);
            const std::vector<size_t> orig_leaf_to_tax = LikelihoodEngine::build_leaf_to_taxon_map(orig_tree, orig_aln);

            Tree tmp_tree = orig_tree;
            std::vector<int32_t> orig_stem_id(num_orig_nodes);
            std::iota(orig_stem_id.begin(), orig_stem_id.end(), 0);
            std::vector<bool> from_collapsed_comb(num_orig_nodes, false);
            std::vector<bool> node_alive(num_orig_nodes, true);

            size_t remaining_leaves = orig_aln.num_taxa;
            for (int32_t pid : orig_tree.post_order) {
                if (!node_alive[pid]) continue;
                auto& pnode = tmp_tree.nodes[pid];
                if (pnode.is_leaf || pnode.children.empty()) continue;

                // Group zero-mutation leaf children by (seq_group_id, model_tag, orig_sel)
                struct GroupKey {
                    size_t seq_grp;
                    std::string tag;
                    bool sel;
                    bool operator==(const GroupKey& o) const {
                        return seq_grp == o.seq_grp && sel == o.sel && tag == o.tag;
                    }
                };
                struct GroupKeyHash {
                    size_t operator()(const GroupKey& k) const {
                        size_t h = std::hash<size_t>{}(k.seq_grp);
                        h ^= std::hash<std::string>{}(k.tag) + 0x9e3779b9 + (h << 6) + (h >> 2);
                        h ^= (k.sel ? 1ULL : 0ULL) + 0x9e3779b9 + (h << 6) + (h >> 2);
                        return h;
                    }
                };

                std::unordered_map<GroupKey, size_t, GroupKeyHash> group_map;
                std::vector<std::vector<int32_t>> groups_vec;
                std::vector<int32_t> surviving_children;
                surviving_children.reserve(pnode.children.size());

                for (int32_t cid : pnode.children) {
                    const auto& cnode = tmp_tree.nodes[cid];
                    const Scalar cbl = std::max<Scalar>(cnode.branch_length, 0.0);
                    if (cnode.is_leaf && cbl <= eps_bl) {
                        const size_t t_idx = orig_leaf_to_tax[cid];
                        GroupKey key{seq_group_id[t_idx], cnode.model_tag, orig_sel.is_selected[cid]};
                        auto [it, inserted] = group_map.emplace(std::move(key), groups_vec.size());
                        if (inserted) {
                            groups_vec.emplace_back();
                        }
                        groups_vec[it->second].push_back(cid);
                    }
                }

                for (const auto& group_cids : groups_vec) {
                    if (group_cids.size() <= 1 || remaining_leaves <= 3) {
                        continue;
                    }

                    // Choose keeper: reference_taxon first, otherwise smallest alignment taxon index
                    size_t keeper_pos = 0;
                    size_t best_tax = orig_leaf_to_tax[group_cids[0]];
                    for (size_t g = 0; g < group_cids.size(); ++g) {
                        const size_t tax = orig_leaf_to_tax[group_cids[g]];
                        if (orig_ref_taxon_idx >= 0 && static_cast<size_t>(orig_ref_taxon_idx) == tax) {
                            keeper_pos = g;
                            break;
                        }
                        if (tax < best_tax) {
                            best_tax = tax;
                            keeper_pos = g;
                        }
                    }

                    const int32_t keeper_cid = group_cids[keeper_pos];
                    Scalar min_group_bl = std::max<Scalar>(tmp_tree.nodes[group_cids[0]].branch_length, 0.0);
                    for (size_t g = 1; g < group_cids.size(); ++g) {
                        min_group_bl = std::min(min_group_bl, std::max<Scalar>(tmp_tree.nodes[group_cids[g]].branch_length, 0.0));
                    }
                    size_t merged_count = 0;
                    for (size_t g = 0; g < group_cids.size(); ++g) {
                        if (g == keeper_pos) continue;
                        if (remaining_leaves <= 3) {
                            continue;
                        }
                        const int32_t drop_cid = group_cids[g];
                        node_alive[drop_cid] = false;
                        tmp_tree.nodes[drop_cid].parent_id = INVALID_INDEX;
                        remaining_leaves--;
                        merged_count++;
                    }

                    if (merged_count > 0) {
                        tmp_tree.nodes[keeper_cid].branch_length = min_group_bl;
                        from_collapsed_comb[keeper_cid] = true;
                    }
                }

                // Preserve original left-to-right pnode.children order for deterministic GTR sweep ordering
                for (int32_t cid : pnode.children) {
                    if (node_alive[cid]) {
                        surviving_children.push_back(cid);
                    }
                }

                pnode.children = std::move(surviving_children);

                // Splice degree-1 internal nodes cleanly upward
                if (pid != tmp_tree.root_id && pnode.children.size() == 1) {
                    const int32_t only_c = pnode.children[0];
                    const int32_t gp = pnode.parent_id;
                    const Scalar p_bl = std::max<Scalar>(pnode.branch_length, 0.0);
                    if (from_collapsed_comb[only_c] && std::max<Scalar>(tmp_tree.nodes[only_c].branch_length, 0.0) <= eps_bl) {
                        tmp_tree.nodes[only_c].branch_length = p_bl;
                    } else {
                        tmp_tree.nodes[only_c].branch_length = std::max<Scalar>(tmp_tree.nodes[only_c].branch_length, 0.0) + p_bl;
                    }
                    from_collapsed_comb[only_c] = (from_collapsed_comb[only_c] || from_collapsed_comb[pid]) && (p_bl <= eps_bl);
                    if (tmp_tree.nodes[only_c].model_tag.empty() && !pnode.model_tag.empty()) {
                        tmp_tree.nodes[only_c].model_tag = pnode.model_tag;
                    }
                    orig_stem_id[only_c] = orig_stem_id[pid];

                    if (gp != INVALID_INDEX) {
                        for (int32_t& ref : tmp_tree.nodes[gp].children) {
                            if (ref == pid) {
                                ref = only_c;
                                break;
                            }
                        }
                    }
                    tmp_tree.nodes[only_c].parent_id = gp;
                    pnode.children.clear();
                    pnode.parent_id = INVALID_INDEX;
                    node_alive[pid] = false;
                }
            }

            // If root collapsed to degree 1, promote its single child
            while (tmp_tree.root_id != INVALID_INDEX &&
                   tmp_tree.nodes[tmp_tree.root_id].children.size() == 1 &&
                   !tmp_tree.nodes[tmp_tree.nodes[tmp_tree.root_id].children[0]].is_leaf) {
                const int32_t old_root = tmp_tree.root_id;
                const int32_t new_root = tmp_tree.nodes[old_root].children[0];
                node_alive[old_root] = false;
                tmp_tree.nodes[old_root].children.clear();
                tmp_tree.root_id = new_root;
                tmp_tree.nodes[new_root].parent_id = INVALID_INDEX;
                tmp_tree.nodes[new_root].branch_length = 0.0;
            }

            if (remaining_leaves == orig_aln.num_taxa) {
                did_compress = false;
            } else {
                // Compact active reachable nodes from tmp_tree.root_id
                std::vector<int32_t> old_to_new(num_orig_nodes, INVALID_INDEX);
                std::vector<TreeNode> compacted;
                compacted.reserve(num_orig_nodes);
                out_working_to_orig_stem.clear();
                out_working_to_orig_stem.reserve(num_orig_nodes);

                std::vector<int32_t> stack{tmp_tree.root_id};
                while (!stack.empty()) {
                    const int32_t oid = stack.back();
                    stack.pop_back();
                    if (oid == INVALID_INDEX || !node_alive[oid] || old_to_new[oid] != INVALID_INDEX) continue;
                    const int32_t nid = static_cast<int32_t>(compacted.size());
                    old_to_new[oid] = nid;
                    TreeNode nd = tmp_tree.nodes[oid];
                    nd.id = nid;
                    if (nd.is_leaf) {
                        surviving_taxon[orig_leaf_to_tax[oid]] = true;
                    }
                    compacted.push_back(std::move(nd));
                    out_working_to_orig_stem.push_back(orig_stem_id[oid]);
                    for (auto it = tmp_tree.nodes[oid].children.rbegin(); it != tmp_tree.nodes[oid].children.rend(); ++it) {
                        stack.push_back(*it);
                    }
                }

                out_tree = Tree{};
                out_tree.root_id = old_to_new[tmp_tree.root_id];
                for (auto& nd : compacted) {
                    if (nd.id == out_tree.root_id) {
                        nd.parent_id = INVALID_INDEX;
                        nd.branch_length = 0.0;
                    } else if (nd.parent_id != INVALID_INDEX) {
                        nd.parent_id = old_to_new[nd.parent_id];
                    }
                    for (auto& cid : nd.children) {
                        cid = old_to_new[cid];
                    }
                }
                out_tree.nodes = std::move(compacted);
                out_tree.leaf_name_to_id.clear();
                for (const auto& nd : out_tree.nodes) {
                    if (nd.is_leaf) {
                        out_tree.leaf_name_to_id[nd.name] = nd.id;
                    }
                }
                out_tree.compute_post_order();
            }
        }

        if (!did_compress) {
            out_tree = orig_tree;
            out_working_to_orig_stem.resize(num_orig_nodes);
            std::iota(out_working_to_orig_stem.begin(), out_working_to_orig_stem.end(), 0);
            return false;
        }

        std::vector<size_t> surv_old_t;
        surv_old_t.reserve(orig_aln.num_taxa);
        for (size_t t = 0; t < orig_aln.num_taxa; ++t) {
            if (surviving_taxon[t]) surv_old_t.push_back(t);
        }
        const size_t M = surv_old_t.size();

        out_aln = Alignment{};
        out_aln.code = orig_aln.code ? orig_aln.code : GeneticCode::universal();
        const auto& code = *out_aln.code;
        const int S = code.num_sense_codons;
        const uint64_t all_cod_mask = (S >= 64) ? ~0ULL : ((1ULL << S) - 1ULL);
        out_aln.num_taxa = M;
        out_aln.num_codons = orig_aln.num_codons;
        out_aln.num_nucleotides = orig_aln.num_nucleotides;
        out_aln.taxon_names.resize(M);
        out_aln.sequences.resize(M);
        out_aln.taxon_to_index.reserve(M * 2 + 1);
        out_aln.lower_taxon_to_index.reserve(M * 2 + 1);

        for (size_t nt = 0; nt < M; ++nt) {
            const size_t ot = surv_old_t[nt];
            out_aln.taxon_names[nt] = orig_aln.sequences[ot].name;
            out_aln.taxon_to_index[out_aln.taxon_names[nt]] = nt;
            std::string low = out_aln.taxon_names[nt];
            std::transform(low.begin(), low.end(), low.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            out_aln.lower_taxon_to_index[std::move(low)] = nt;
            auto& dst_s = out_aln.sequences[nt];
            dst_s.name = out_aln.taxon_names[nt];
            dst_s.raw_seq = orig_aln.sequences[ot].raw_seq;
            dst_s.codons = orig_aln.sequences[ot].codons;
        }

        // Exact nucleotide + CF3x4 frequencies matching Alignment::compute_frequencies without allocating codon_masks
        {
            Vector4 nuc_counts = Vector4::Zero();
            Eigen::Matrix<Scalar, 3, 4> pos_counts = Eigen::Matrix<Scalar, 3, 4>::Zero();
            for (const auto& sq : out_aln.sequences) {
                if (sq.raw_seq.size() < out_aln.num_codons * 3) continue;
                for (size_t c = 0; c < out_aln.num_codons; ++c) {
                    for (int pos = 0; pos < 3; ++pos) {
                        const int8_t n = char_to_nuc(sq.raw_seq[c * 3 + static_cast<size_t>(pos)]);
                        if (n >= 0) {
                            nuc_counts(n) += 1.0;
                            pos_counts(pos, n) += 1.0;
                        }
                    }
                }
            }
            const Scalar total_nucs = nuc_counts.sum();
            if (total_nucs > 0.0) {
                out_aln.nuc_frequencies = nuc_counts / total_nucs;
            } else {
                out_aln.nuc_frequencies.setConstant(0.25);
            }
            bool padded_nuc = false;
            for (int b = 0; b < 4; ++b) {
                if (out_aln.nuc_frequencies(b) < 1e-8) {
                    out_aln.nuc_frequencies(b) = 1e-8;
                    padded_nuc = true;
                }
            }
            if (padded_nuc) out_aln.nuc_frequencies /= out_aln.nuc_frequencies.sum();

            for (int pos = 0; pos < 3; ++pos) {
                const Scalar pos_total = pos_counts.row(pos).sum();
                if (pos_total > 0.0) {
                    out_aln.pos_nuc_frequencies.row(pos) = pos_counts.row(pos) / pos_total;
                } else {
                    out_aln.pos_nuc_frequencies.row(pos).setConstant(0.25);
                }
                bool padded_pos = false;
                for (int b = 0; b < 4; ++b) {
                    if (out_aln.pos_nuc_frequencies(pos, b) < 1e-8) {
                        out_aln.pos_nuc_frequencies(pos, b) = 1e-8;
                        padded_pos = true;
                    }
                }
                if (padded_pos) {
                    out_aln.pos_nuc_frequencies.row(pos) /= out_aln.pos_nuc_frequencies.row(pos).sum();
                }
            }

            out_aln.codon_frequencies_f1x4.resize(S);
            out_aln.codon_frequencies_f3x4.resize(S);
            Scalar sum_f1x4 = 0.0;
            for (int idx = 0; idx < S; ++idx) {
                const auto& codon = code.sense_codons[static_cast<size_t>(idx)];
                const int8_t n1 = char_to_nuc(codon[0]);
                const int8_t n2 = char_to_nuc(codon[1]);
                const int8_t n3 = char_to_nuc(codon[2]);
                out_aln.codon_frequencies_f1x4(idx) =
                    out_aln.nuc_frequencies(n1) * out_aln.nuc_frequencies(n2) * out_aln.nuc_frequencies(n3);
                sum_f1x4 += out_aln.codon_frequencies_f1x4(idx);
            }
            if (sum_f1x4 > 0.0) out_aln.codon_frequencies_f1x4 /= sum_f1x4;

            Eigen::Matrix<Scalar, 3, 4> p_cur = out_aln.pos_nuc_frequencies;
            for (int it = 0; it < 200; ++it) {
                const Eigen::Matrix<Scalar, 3, 4> p_prev = p_cur;
                Scalar sum_cf3x4 = 0.0;
                for (int idx = 0; idx < S; ++idx) {
                    const auto& codon = code.sense_codons[static_cast<size_t>(idx)];
                    const int8_t n1 = char_to_nuc(codon[0]);
                    const int8_t n2 = char_to_nuc(codon[1]);
                    const int8_t n3 = char_to_nuc(codon[2]);
                    out_aln.codon_frequencies_f3x4(idx) = p_cur(0, n1) * p_cur(1, n2) * p_cur(2, n3);
                    sum_cf3x4 += out_aln.codon_frequencies_f3x4(idx);
                }
                if (sum_cf3x4 > 0.0) out_aln.codon_frequencies_f3x4 /= sum_cf3x4;

                Eigen::Matrix<Scalar, 3, 4> q = Eigen::Matrix<Scalar, 3, 4>::Zero();
                for (int idx = 0; idx < S; ++idx) {
                    const auto& codon = code.sense_codons[static_cast<size_t>(idx)];
                    const int8_t n1 = char_to_nuc(codon[0]);
                    const int8_t n2 = char_to_nuc(codon[1]);
                    const int8_t n3 = char_to_nuc(codon[2]);
                    q(0, n1) += out_aln.codon_frequencies_f3x4(idx);
                    q(1, n2) += out_aln.codon_frequencies_f3x4(idx);
                    q(2, n3) += out_aln.codon_frequencies_f3x4(idx);
                }
                for (int pos = 0; pos < 3; ++pos) {
                    for (int b = 0; b < 4; ++b) {
                        p_cur(pos, b) *= (out_aln.pos_nuc_frequencies(pos, b) / std::max(q(pos, b), 1e-12));
                    }
                    const Scalar s_row = p_cur.row(pos).sum();
                    if (s_row > 0.0) p_cur.row(pos) /= s_row;
                }
                if ((p_cur - p_prev).cwiseAbs().maxCoeff() < 1e-14) break;
            }
            Scalar sum_cf3x4 = 0.0;
            for (int idx = 0; idx < S; ++idx) {
                const auto& codon = code.sense_codons[static_cast<size_t>(idx)];
                const int8_t n1 = char_to_nuc(codon[0]);
                const int8_t n2 = char_to_nuc(codon[1]);
                const int8_t n3 = char_to_nuc(codon[2]);
                out_aln.codon_frequencies_f3x4(idx) = p_cur(0, n1) * p_cur(1, n2) * p_cur(2, n3);
                sum_cf3x4 += out_aln.codon_frequencies_f3x4(idx);
            }
            if (sum_cf3x4 > 0.0) out_aln.codon_frequencies_f3x4 /= sum_cf3x4;
            out_aln.pos_nuc_frequencies = p_cur;
        }

        // Hash-bucket pattern deduplication with sparse ambiguous_masks (only allocated for partial IUPAC ambiguities)
        {
            out_aln.patterns.clear();
            out_aln.site_to_pattern.resize(out_aln.num_codons);
            std::vector<int8_t> cur_states(M, -1);
            std::vector<uint64_t> cur_masks(M, 0ULL);
            std::unordered_map<uint64_t, std::vector<size_t>> pat_buckets;
            pat_buckets.reserve(out_aln.num_codons);

            for (size_t c = 0; c < out_aln.num_codons; ++c) {
                bool need_masks = false;
                uint64_t h = 0x9e3779b97f4a7c15ULL ^ static_cast<uint64_t>(M);
                for (size_t nt = 0; nt < M; ++nt) {
                    const size_t ot = surv_old_t[nt];
                    const int8_t st = (c < orig_aln.sequences[ot].codons.size())
                        ? orig_aln.sequences[ot].codons[c]
                        : -1;
                    cur_states[nt] = st;
                    uint64_t key_v = 0ULL;
                    if (st >= 0 && st < S) {
                        cur_masks[nt] = (uint64_t(1) << st);
                        key_v = static_cast<uint64_t>(st + 1);
                    } else {
                        const uint64_t m = get_codon_mask(orig_aln, ot, c);
                        cur_masks[nt] = m;
                        if (m != 0ULL && (m & all_cod_mask) != all_cod_mask) {
                            need_masks = true;
                            key_v = m ^ (m >> 32) ^ 0x80000000ULL;
                        }
                    }
                    h ^= key_v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
                }

                auto& bucket = pat_buckets[h];
                size_t matched_p = static_cast<size_t>(-1);
                for (size_t cand_p : bucket) {
                    const auto& cp = out_aln.patterns[cand_p];
                    if (cp.states == cur_states &&
                        ((!need_masks && cp.ambiguous_masks.empty()) ||
                         (need_masks && cp.ambiguous_masks == cur_masks))) {
                        matched_p = cand_p;
                        break;
                    }
                }
                if (matched_p != static_cast<size_t>(-1)) {
                    out_aln.patterns[matched_p].weight += 1;
                    out_aln.patterns[matched_p].sites.push_back(c);
                    out_aln.site_to_pattern[c] = matched_p;
                } else {
                    const size_t new_idx = out_aln.patterns.size();
                    bucket.push_back(new_idx);
                    SitePattern p;
                    p.states = cur_states;
                    if (need_masks) {
                        p.ambiguous_masks = cur_masks;
                    }
                    p.weight = 1;
                    p.sites.push_back(c);
                    out_aln.patterns.push_back(std::move(p));
                    out_aln.site_to_pattern[c] = new_idx;
                }
            }
        }
        out_aln.site_homology_posteriors = orig_aln.site_homology_posteriors;
        return true;
    }

    // Memory-bounded exact Inside-Outside marginal ancestral posteriors across unique patterns
    static void compute_exact_inside_outside_anc_aa(
        const Tree& wtree,
        const Alignment& waln,
        const GTRParameters& gtr_rates,
        const std::vector<Matrix>& codon_prop_diffs,
        const std::vector<PatternSiteStats>& site_stats,
        const std::vector<bool>& is_test_branch,
        bool has_bg,
        Scalar global_omega,
        Scalar max_bound,
        const std::string& eff_anc_weighting,
        std::vector<Vector>& pat_anc_codon_probs,
        std::vector<std::array<Scalar, 20>>& pat_anc_aa_probs,
        std::vector<int>& pat_root_codon,
        const std::vector<Scalar>* global_lambdas_opt = nullptr
    ) {
        const auto& code = *(waln.code ? waln.code : GeneticCode::universal());
        const int S = code.num_sense_codons;
        const size_t num_patterns = waln.patterns.size();
        const size_t num_nodes = wtree.num_nodes();
        const size_t K = codon_prop_diffs.size();

        std::array<Scalar, 20> f3x4_aa_freqs{};
        build_f3x4_aa_freqs(S, code, waln, f3x4_aa_freqs);
        const std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(wtree, waln);
        const std::vector<Scalar> node_anc_weights = compute_node_anc_weights(
            wtree, is_test_branch, has_bg, eff_anc_weighting
        );
        const NsFluxNormalizer flux_norm = NsFluxNormalizer::build(
            code, gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, K
        );
        const Scalar global_omega_flux = global_omega * (
            (global_lambdas_opt != nullptr)
                ? flux_norm.psi_bar(*global_lambdas_opt, codon_prop_diffs, max_bound)
                : 1.0
        );
        MG94Parameters mg_base_p;
        mg_base_p.alpha = 1.0;
        mg_base_p.beta = global_omega;
        mg_base_p.theta_AC = gtr_rates.theta_AC;
        mg_base_p.theta_AT = gtr_rates.theta_AT;
        mg_base_p.theta_CG = gtr_rates.theta_CG;
        mg_base_p.theta_CT = gtr_rates.theta_CT;
        mg_base_p.theta_GT = gtr_rates.theta_GT;
        MG94Matrix mg_base;
        mg_base.update(mg_base_p, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
        const Scalar g_conv = (mg_base.scale_factor > 1e-12) ? (3.0 / mg_base.scale_factor) : 1.0;

        std::vector<size_t> pattern_rep_site(num_patterns, 0);
        for (size_t p = 0; p < num_patterns; ++p) {
            if (!waln.patterns[p].sites.empty()) {
                pattern_rep_site[p] = waln.patterns[p].sites[0];
            }
        }

        pat_anc_codon_probs.assign(num_patterns, Vector::Zero(S));
        pat_anc_aa_probs.resize(num_patterns);
        pat_root_codon.assign(num_patterns, 0);

        PRIMESparseTemplate prime_tpl;
        prime_tpl.build(gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, codon_prop_diffs, code);
        size_t max_deg = 0;
        for (const auto& node : wtree.nodes) {
            max_deg = std::max(max_deg, node.children.size());
        }

        const bool use_spectral = wtree.bridges.empty();
        bool has_invariant_pat = false;
        for (size_t p = 0; p < num_patterns; ++p) {
            const auto& psr0 = site_stats[pattern_rep_site[p]];
            if (psr0.alpha == 0.0 && psr0.beta == 0.0 && !has_bg) {
                has_invariant_pat = true;
                break;
            }
        }

        PRIMEMatrix pm_inv;
        std::vector<Vector> exp_lam_inv;
        std::vector<Matrix> P_br_invariant;
        Vector pi_invariant;
        if (has_invariant_pat) {
            std::vector<Scalar> z_lams(K, 0.0);
            if (!pm_inv.update_from_template(1e-4, 1e-4 * global_omega_flux, z_lams, prime_tpl, max_bound)) {
                pm_inv.update(
                    1e-4, 1e-4 * global_omega_flux, z_lams, codon_prop_diffs,
                    gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4,
                    code, max_bound
                );
            }
            pi_invariant = pm_inv.pi;
            if (use_spectral) {
                exp_lam_inv.assign(num_nodes, Vector::Ones(S));
                for (size_t i = 0; i < num_nodes; ++i) {
                    if (wtree.nodes[i].id != wtree.root_id && wtree.nodes[i].parent_id != INVALID_INDEX) {
                        const Scalar bl = 1e-4 * g_conv * std::max<Scalar>(wtree.nodes[i].branch_length, 0.0);
                        if (bl > 0.0) {
                            exp_lam_inv[i] = (pm_inv.eigenvalues * bl).array().exp().matrix();
                        }
                    }
                }
            } else {
                P_br_invariant.assign(num_nodes, Matrix::Identity(S, S));
                for (size_t i = 0; i < num_nodes; ++i) {
                    if (wtree.nodes[i].id != wtree.root_id && wtree.nodes[i].parent_id != INVALID_INDEX) {
                        pm_inv.transition_matrix_into(1e-4 * g_conv * wtree.nodes[i].branch_length, P_br_invariant[i]);
                    }
                }
            }
        }

        int n_threads = LikelihoodEngine::optimal_omp_threads(num_patterns, 4, 8);
        if (num_nodes > 8000) n_threads = std::min(n_threads, 4);
        (void)n_threads;

        #pragma omp parallel num_threads(n_threads) if(num_patterns > 1 && n_threads > 1)
        {
            PRIMEMatrix pm_pat;
            PRIMEMatrix pm_bg_pat;
            std::vector<Scalar> lams_pat(K, 0.0);
            std::vector<Scalar> zero_lams(K, 0.0);
            std::vector<Vector> exp_lam_pat(use_spectral ? num_nodes : 0, Vector::Ones(S));
            std::vector<Matrix> P_br(use_spectral ? 0 : num_nodes, use_spectral ? Matrix() : Matrix::Identity(S, S));
            std::vector<Vector> L_in(num_nodes, Vector::Zero(S));
            std::vector<Vector> M_child(num_nodes, Vector::Zero(S));
            std::vector<Vector> L_out(num_nodes, Vector::Zero(S));
            std::vector<Vector> prefix(max_deg + 1, Vector::Ones(S));
            std::vector<Vector> suffix(max_deg + 1, Vector::Ones(S));
            Vector prod(S), cavity(S), root_post(S), anc_codon_accum(S), post(S), tmp_vec(S);

            #pragma omp for schedule(dynamic)
            for (size_t p = 0; p < num_patterns; ++p) {
                const size_t rep_site = pattern_rep_site[p];
                const auto& psr = site_stats[rep_site];
                const bool use_inv_cache = (psr.alpha == 0.0 && psr.beta == 0.0 && !has_bg && has_invariant_pat);

                const Vector* root_pi_ptr = nullptr;
                const std::vector<Vector>* exp_ptr = &exp_lam_pat;
                const PRIMEMatrix* test_pm_ptr = &pm_pat;

                if (use_inv_cache) {
                    exp_ptr = &exp_lam_inv;
                    test_pm_ptr = &pm_inv;
                    root_pi_ptr = &pi_invariant;
                } else {
                    std::fill(lams_pat.begin(), lams_pat.end(), 0.0);
                    for (size_t k = 0; k < K && k < psr.lambdas.size(); ++k) {
                        lams_pat[k] = psr.lambdas[k];
                    }
                    const Scalar psi_bar_pat = flux_norm.psi_bar(lams_pat, codon_prop_diffs, max_bound);
                    const Scalar beta_flux_pat = psr.beta_is_fel_flux ? psr.beta : (psr.beta * psi_bar_pat);
                    const Scalar a_pat = std::max<Scalar>(psr.alpha, 1e-4);
                    const Scalar b_pat = std::max<Scalar>(beta_flux_pat, 1e-4 * global_omega_flux) / psi_bar_pat;
                    const Scalar b_bg_pat = std::max<Scalar>(psr.beta_bg, 1e-4 * global_omega_flux);

                    if (!pm_pat.update_from_template(a_pat, b_pat, lams_pat, prime_tpl, max_bound)) {
                        pm_pat.update(
                            a_pat, b_pat, lams_pat, codon_prop_diffs,
                            gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4,
                            code, max_bound
                        );
                    }
                    if (has_bg) {
                        if (!pm_bg_pat.update_from_template(a_pat, b_bg_pat, zero_lams, prime_tpl, max_bound)) {
                            pm_bg_pat.update(
                                a_pat, b_bg_pat, zero_lams, codon_prop_diffs,
                                gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4,
                                code, max_bound
                            );
                        }
                    }

                    const bool is_inv = (psr.alpha == 0.0 && psr.beta == 0.0);
                    for (size_t i = 0; i < num_nodes; ++i) {
                        if (wtree.nodes[i].id != wtree.root_id && wtree.nodes[i].parent_id != INVALID_INDEX) {
                            const Scalar bl = std::max<Scalar>(
                                is_inv ? (1e-4 * wtree.nodes[i].branch_length) : wtree.nodes[i].branch_length, 0.0
                            ) * g_conv;
                            const PRIMEMatrix& br_m = (!has_bg || is_test_branch[i]) ? pm_pat : pm_bg_pat;
                            if (use_spectral) {
                                if (bl > 0.0) {
                                    exp_lam_pat[i] = (br_m.eigenvalues * bl).array().exp().matrix();
                                } else {
                                    exp_lam_pat[i].setOnes(S);
                                }
                            } else {
                                br_m.transition_matrix_into(bl, P_br[i]);
                            }
                        }
                    }
                    root_pi_ptr = &pm_pat.pi;
                }

                // Inside pass
                for (int32_t nid : wtree.post_order) {
                    const auto& node = wtree.nodes[nid];
                    if (node.is_leaf) {
                        const size_t t_idx = leaf_to_taxon[nid];
                        LikelihoodEngine::init_leaf_likelihood(waln.patterns[p], t_idx, S, L_in[nid]);
                    } else {
                        prod.setOnes();
                        for (int32_t cid : node.children) {
                            prod.array() *= M_child[cid].array();
                            const Scalar mx = prod.maxCoeff();
                            if (mx > 0.0 && mx < 1e-100) prod /= mx;
                        }
                        const Scalar mx = prod.maxCoeff();
                        if (mx > 0.0) prod /= mx;
                        L_in[nid] = prod;
                    }

                    if (nid != wtree.root_id) {
                        if (use_spectral) {
                            if (std::max<Scalar>(node.branch_length, 0.0) <= 0.0) {
                                M_child[nid] = L_in[nid];
                            } else {
                                const PRIMEMatrix& br_m = (use_inv_cache || !has_bg || is_test_branch[nid]) ? *test_pm_ptr : pm_bg_pat;
                                tmp_vec.noalias() = br_m.V_pi * L_in[nid];
                                tmp_vec.array() *= (*exp_ptr)[nid].array();
                                M_child[nid].noalias() = (br_m.U_pi * tmp_vec).cwiseMax(0.0);
                            }
                        } else {
                            const auto& P_mat = use_inv_cache ? P_br_invariant[nid] : P_br[nid];
                            M_child[nid].noalias() = P_mat * L_in[nid];
                        }
                        const Scalar mx = M_child[nid].maxCoeff();
                        if (mx > 0.0) M_child[nid] /= mx;
                    }
                }

                // Division-free Outside pass
                L_out[wtree.root_id] = *root_pi_ptr;
                for (auto it = wtree.post_order.rbegin(); it != wtree.post_order.rend(); ++it) {
                    const int32_t nid = *it;
                    const auto& node = wtree.nodes[nid];
                    if (node.is_leaf || node.children.empty()) continue;

                    const size_t deg = node.children.size();
                    prefix[0].setOnes();
                    suffix[deg].setOnes();
                    for (size_t r = 0; r < deg; ++r) {
                        prefix[r + 1].array() = prefix[r].array() * M_child[node.children[r]].array();
                        const Scalar mx = prefix[r + 1].maxCoeff();
                        if (mx > 0.0) prefix[r + 1] /= mx;
                    }
                    for (size_t r = deg; r > 0; --r) {
                        suffix[r - 1].array() = suffix[r].array() * M_child[node.children[r - 1]].array();
                        const Scalar mx = suffix[r - 1].maxCoeff();
                        if (mx > 0.0) suffix[r - 1] /= mx;
                    }

                    for (size_t r = 0; r < deg; ++r) {
                        const int32_t cid = node.children[r];
                        cavity.array() = L_out[nid].array() * prefix[r].array() * suffix[r + 1].array();
                        const Scalar mx_c = cavity.maxCoeff();
                        if (mx_c > 0.0) cavity /= mx_c;

                        if (use_spectral) {
                            if (std::max<Scalar>(wtree.nodes[cid].branch_length, 0.0) <= 0.0) {
                                L_out[cid] = cavity;
                            } else {
                                const PRIMEMatrix& br_m = (use_inv_cache || !has_bg || is_test_branch[cid]) ? *test_pm_ptr : pm_bg_pat;
                                tmp_vec.noalias() = br_m.U_pi.transpose() * cavity;
                                tmp_vec.array() *= (*exp_ptr)[cid].array();
                                L_out[cid].noalias() = (br_m.V_pi.transpose() * tmp_vec).cwiseMax(0.0);
                            }
                        } else {
                            const auto& P_mat = use_inv_cache ? P_br_invariant[cid] : P_br[cid];
                            L_out[cid].noalias() = P_mat.transpose() * cavity;
                        }
                        const Scalar mx_o = L_out[cid].maxCoeff();
                        if (mx_o > 0.0) L_out[cid] /= mx_o;
                    }
                }

                // Root posterior & residence-time / node-weighted ancestral accumulation
                root_post.array() = L_out[wtree.root_id].array() * L_in[wtree.root_id].array();
                const Scalar r_sum = root_post.sum();
                if (r_sum > 0.0) {
                    root_post /= r_sum;
                } else {
                    root_post = waln.codon_frequencies_f3x4;
                }
                Eigen::Index best_root_idx = 0;
                root_post.maxCoeff(&best_root_idx);
                pat_root_codon[p] = static_cast<int>(best_root_idx);

                anc_codon_accum.setZero();
                Scalar w_sum = 0.0;
                for (size_t nid = 0; nid < num_nodes; ++nid) {
                    const Scalar w = node_anc_weights[nid];
                    if (w <= 0.0) continue;
                    post.array() = L_out[nid].array() * L_in[nid].array();
                    const Scalar psum = post.sum();
                    if (psum > 0.0) {
                        anc_codon_accum.noalias() += (w / psum) * post;
                        w_sum += w;
                    }
                }
                if (w_sum > 0.0) {
                    anc_codon_accum /= w_sum;
                } else {
                    anc_codon_accum = root_post;
                }
                pat_anc_codon_probs[p] = anc_codon_accum;

                std::array<Scalar, 20> aa_p{};
                aa_p.fill(0.0);
                for (int u = 0; u < S; ++u) {
                    const int aa_idx = aa_char_to_index(code.sense_codon_aa[u]);
                    if (aa_idx >= 0 && aa_idx < 20) {
                        aa_p[aa_idx] += anc_codon_accum(u);
                    }
                }
                Scalar aa_tot = 0.0;
                for (int a = 0; a < 20; ++a) aa_tot += aa_p[a];
                if (aa_tot > 0.0) {
                    for (int a = 0; a < 20; ++a) aa_p[a] /= aa_tot;
                } else {
                    aa_p = f3x4_aa_freqs;
                }
                pat_anc_aa_probs[p] = aa_p;
            }
        }
    }

    // Subtraction-free uniformization for row u0 of exp(h_tau * Q) when rho = max_diag * h_tau <= 12.0.
    // Returns false when rho > 12.0 so caller falls back to eigendecomposition.
    static bool compute_generator_exp_row_uniformized(
        const Matrix& Q,
        int u0,
        Scalar h_tau,
        Vector& out_row
    ) {
        const int S = static_cast<int>(Q.rows());
        if (S <= 0 || u0 < 0 || u0 >= S) {
            return false;
        }
        Scalar mu = 0.0;
        for (int u = 0; u < S; ++u) {
            mu = std::max<Scalar>(mu, -Q(u, u));
        }
        const Scalar rho = mu * std::max<Scalar>(h_tau, 0.0);
        if (rho <= 1e-18) {
            out_row.setZero(S);
            out_row(u0) = 1.0;
            return true;
        }
        if (rho > 12.0) {
            return false;
        }

        const Scalar inv_mu = 1.0 / mu;
        Matrix R_T(S, S);
        for (int v = 0; v < S; ++v) {
            for (int u = 0; u < S; ++u) {
                R_T(v, u) = (u == v)
                    ? std::max<Scalar>(0.0, 1.0 + Q(v, v) * inv_mu)
                    : std::max<Scalar>(0.0, Q(u, v) * inv_mu);
            }
        }

        const int M_steps = std::max(24, static_cast<int>(std::ceil(rho + 10.0 * std::sqrt(rho) + 24.0)));
        Vector cur = Vector::Zero(S);
        Vector next = Vector::Zero(S);
        cur(u0) = 1.0;
        Scalar weight = std::exp(-rho);
        out_row.noalias() = weight * cur;

        for (int m = 1; m <= M_steps; ++m) {
            next.noalias() = R_T * cur;
            weight *= rho / static_cast<Scalar>(m);
            out_row.noalias() += weight * next;
            cur.swap(next);
            if (m > static_cast<int>(rho) + 6 && weight < 1e-18) {
                break;
            }
        }

        out_row = out_row.cwiseMax(0.0);
        const Scalar rsum = out_row.sum();
        if (rsum > 0.0) {
            out_row /= rsum;
        } else {
            out_row.setZero(S);
            out_row(u0) = 1.0;
        }
        return true;
    }

    // Build shared Stage 6 reversible S x S codon generator and readout tensors
    static ForecastResult assemble_forecast_outputs(
        const Tree& wtree,
        const Alignment& waln,
        const ForecastSettings& settings,
        const std::string& eff_branches,
        const std::string& eff_syn_model,
        const std::string& eff_anc_weighting,
        const std::string& eff_mode,
        size_t original_taxa_count,
        size_t compressed_taxa_count,
        int working_ref_taxon_idx,
        const std::string& resolved_ref_name,
        const GTRParameters& gtr_rates,
        Scalar gtr_log_l,
        Scalar prime_global_log_l,
        Scalar prime_global_aicc,
        Scalar global_omega,
        const std::vector<Scalar>& global_lambdas,
        const std::vector<AminoAcidProperty>& properties,
        const std::vector<Matrix>& codon_prop_diffs,
        const Matrix& syn_pair_mat,
        Scalar mss_base_ll,
        Scalar mss_ll,
        Scalar mss_lrt,
        Scalar mss_pval,
        size_t mss_nclasses,
        std::vector<std::string> mss_cnames,
        std::vector<Scalar> mss_crates,
        const std::vector<PatternSiteStats>& site_stats,
        const std::vector<Scalar>& omnibus_q_vals,
        const std::vector<Vector>& pat_anc_codon_probs,
        const std::vector<std::array<Scalar, 20>>& pat_anc_aa_probs,
        const std::vector<int>& pat_root_codon
    ) {
        const auto& code = *(waln.code ? waln.code : GeneticCode::universal());
        const int S = code.num_sense_codons;
        const size_t L = waln.num_codons;
        const size_t num_patterns = waln.patterns.size();
        const size_t K = properties.size();

        PRIMEMatrix pm_global;
        pm_global.update(
            1.0, global_omega, global_lambdas, codon_prop_diffs,
            gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4,
            code, settings.max_bound
        );
        const Scalar base_scale = std::max<Scalar>(pm_global.scale_factor, 1e-6);
        const Scalar horizon_tau = std::max<Scalar>(settings.horizon, 0.0) / base_scale;

        const NsFluxNormalizer flux_norm = NsFluxNormalizer::build(
            code, gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, K
        );
        const Scalar psi_bar_global = flux_norm.psi_bar(global_lambdas, codon_prop_diffs, settings.max_bound);
        const Scalar global_omega_flux = global_omega * psi_bar_global;

        std::array<Scalar, 20> f3x4_aa_freqs{};
        build_f3x4_aa_freqs(S, code, waln, f3x4_aa_freqs);

        std::vector<size_t> pattern_rep_site(num_patterns, 0);
        for (size_t p = 0; p < num_patterns; ++p) {
            if (!waln.patterns[p].sites.empty()) {
                pattern_rep_site[p] = waln.patterns[p].sites[0];
            }
        }

        ForecastResult out;
        out.settings = settings;
        out.effective_branches = eff_branches;
        out.effective_syn_model = eff_syn_model;
        out.effective_ancestral_weighting = eff_anc_weighting;
        out.effective_mode = eff_mode;
        out.original_taxa_count = original_taxa_count;
        out.compressed_taxa_count = compressed_taxa_count;
        out.resolved_reference_taxon = resolved_ref_name;

        out.aa_alphabet.resize(20);
        for (int a = 0; a < 20; ++a) out.aa_alphabet[a] = std::string(1, aa_index_to_char(a));
        out.sense_codons = code.sense_codons;
        out.sense_codon_aa.resize(S);
        for (int u = 0; u < S; ++u) out.sense_codon_aa[u] = std::string(1, code.sense_codon_aa[u]);

        out.properties = properties;
        out.property_names.resize(K);
        for (size_t k = 0; k < K; ++k) out.property_names[k] = properties[k].name;

        out.total_sites = L;
        out.num_sense_codons = static_cast<size_t>(S);
        out.num_properties = K;

        out.gtr_log_l = gtr_log_l;
        out.prime_global_log_l = prime_global_log_l;
        out.prime_global_aicc = prime_global_aicc;
        out.global_omega = global_omega_flux;
        out.global_lambdas = global_lambdas;

        out.mss_baseline_log_l = mss_base_ll;
        out.mss_log_l = mss_ll;
        out.mss_omnibus_lrt = mss_lrt;
        out.mss_omnibus_p_value = mss_pval;
        out.mss_num_classes = mss_nclasses;
        out.mss_class_names = std::move(mss_cnames);
        out.mss_class_rates = std::move(mss_crates);
        out.syn_pair_matrix = syn_pair_mat;

        out.baseline_scale_factor = base_scale;
        out.horizon_tau = horizon_tau;

        out.aa_dms_matrix = Matrix::Zero(L, 20);
        out.aa_stationary_matrix = Matrix::Zero(L, 20);
        out.ancestral_aa_matrix = Matrix::Zero(L, 20);
        out.site_lambda_matrix = Matrix::Zero(L, K);
        out.codon_rate_matrix = Matrix::Zero(L, S);
        out.codon_log_prob_matrix = Matrix::Zero(L, S);
        out.site_results.resize(L);

        const Scalar eps_omega = std::max<Scalar>(settings.omega_prior_weight, 0.0);
        const Scalar eps_rate = std::max<Scalar>(settings.rate_prior_weight, 0.0);
        const Scalar tau_pseudo = std::max<Scalar>(settings.ancestral_pseudocount, 1e-6);
        const Scalar eta_exp = std::max<Scalar>(settings.ancestral_exponent, 0.0);
        const Scalar h_tau = std::max<Scalar>(horizon_tau, 0.0);

        struct ForecastSynEdge {
            int u, v;
            Scalar base_rate;
        };
        struct ForecastNonSynEdge {
            int u, v;
            int aa_u, aa_v;
            Scalar base_rate;
        };
        std::vector<int> cod_aa_idx(static_cast<size_t>(S), -1);
        for (int u = 0; u < S; ++u) {
            cod_aa_idx[static_cast<size_t>(u)] = aa_char_to_index(code.sense_codon_aa[u]);
        }
        const Scalar r_nuc_6[4][4] = {
            {0.0, gtr_rates.theta_AC, 1.0, gtr_rates.theta_AT},
            {gtr_rates.theta_AC, 0.0, gtr_rates.theta_CG, gtr_rates.theta_CT},
            {1.0, gtr_rates.theta_CG, 0.0, gtr_rates.theta_GT},
            {gtr_rates.theta_AT, gtr_rates.theta_CT, gtr_rates.theta_GT, 0.0}
        };
        std::vector<ForecastSynEdge> f_syn_edges;
        std::vector<ForecastNonSynEdge> f_ns_edges;
        for (int u = 0; u < S; ++u) {
            for (int v = 0; v < S; ++v) {
                if (u == v) continue;
                const auto& diff = code.diff_matrix[u][v];
                if (diff.num_diffs != 1) continue;
                const Scalar nuc_r = r_nuc_6[diff.diff_from[0]][diff.diff_to[0]] *
                                     waln.pos_nuc_frequencies(diff.diff_pos[0], diff.diff_to[0]);
                if (diff.synonymous) {
                    const Scalar syn_mult = (syn_pair_mat.rows() == S && syn_pair_mat.cols() == S)
                        ? syn_pair_mat(u, v)
                        : 1.0;
                    f_syn_edges.push_back({u, v, nuc_r * syn_mult});
                } else {
                    f_ns_edges.push_back({
                        u, v,
                        cod_aa_idx[static_cast<size_t>(u)],
                        cod_aa_idx[static_cast<size_t>(v)],
                        nuc_r
                    });
                }
            }
        }

        struct PatternForecastModel {
            Matrix Q_pat;
            Matrix U_pi_scaled;
            Matrix V_pi;
            bool used_spectral = false;
            std::array<Scalar, 20> phi_aa{};
            std::array<Scalar, 20> pi_aa_star{};
            Scalar H_aa = 0.0;
            Scalar N_eff = 1.0;
            Scalar psi_bar = 1.0;
            int default_focal_cod = 0;
            Vector default_P_row;
        };
        std::vector<PatternForecastModel> pat_models(num_patterns);

        int n_threads_pat = LikelihoodEngine::optimal_omp_threads(num_patterns, 4, 8);
        (void)n_threads_pat;
        #pragma omp parallel num_threads(n_threads_pat) if(num_patterns > 1 && n_threads_pat > 1)
        {
            Vector pi_star(S), sqrt_pi(S), inv_sqrt_pi(S), exp_lam(S), row_tmp(S);
            Matrix S_mat(S, S), U_pi(S, S);
            Eigen::SelfAdjointEigenSolver<Matrix> solver(S);
            std::vector<Scalar> lams_p(K, 0.0);

            #pragma omp for schedule(dynamic)
            for (size_t p = 0; p < num_patterns; ++p) {
                const auto& psr = site_stats[pattern_rep_site[p]];
                auto& pm = pat_models[p];

                const auto& anc_aa = pat_anc_aa_probs[p];
                for (int a = 0; a < 20; ++a) {
                    if (eta_exp > 0.0) {
                        const Scalar smoothed = (anc_aa[a] + tau_pseudo * f3x4_aa_freqs[a]) / (1.0 + tau_pseudo);
                        const Scalar ratio = smoothed / std::max<Scalar>(f3x4_aa_freqs[a], 1e-8);
                        pm.phi_aa[a] = std::pow(std::clamp<Scalar>(ratio, 1e-6, 1e6), eta_exp);
                    } else {
                        pm.phi_aa[a] = 1.0;
                    }
                }

                Scalar z_sum = 0.0;
                for (int u = 0; u < S; ++u) {
                    const int aa_u = cod_aa_idx[static_cast<size_t>(u)];
                    const Scalar phi_u = (aa_u >= 0 && aa_u < 20) ? std::max<Scalar>(pm.phi_aa[aa_u], 1e-12) : 1.0;
                    const Scalar base_pi = std::max<Scalar>(waln.codon_frequencies_f3x4(u), 1e-12);
                    pi_star(u) = base_pi * phi_u;
                    z_sum += pi_star(u);
                }
                if (z_sum > 0.0) {
                    pi_star /= z_sum;
                } else {
                    pi_star.setConstant(1.0 / static_cast<Scalar>(S));
                }

                for (int u = 0; u < S; ++u) {
                    sqrt_pi(u) = std::sqrt(std::max<Scalar>(pi_star(u), 1e-15));
                    inv_sqrt_pi(u) = 1.0 / sqrt_pi(u);
                }

                std::fill(lams_p.begin(), lams_p.end(), 0.0);
                for (size_t k = 0; k < K && k < psr.lambdas.size(); ++k) {
                    lams_p[k] = psr.lambdas[k];
                }
                const Scalar psi_bar = flux_norm.psi_bar(lams_p, codon_prop_diffs, settings.max_bound);
                pm.psi_bar = psi_bar;
                const Scalar beta_flux_p = psr.beta_is_fel_flux ? psr.beta : (psr.beta * psi_bar);
                const Scalar alpha_gen = psr.alpha + eps_rate;
                const Scalar beta_gen = beta_flux_p + eps_rate * global_omega_flux;

                pm.Q_pat.setZero(S, S);
                for (const auto& e : f_syn_edges) {
                    const Scalar qval = alpha_gen * e.base_rate;
                    pm.Q_pat(e.u, e.v) = qval;
                    pm.Q_pat(e.u, e.u) -= qval;
                }
                for (const auto& e : f_ns_edges) {
                    const Scalar phi_u = (e.aa_u >= 0 && e.aa_u < 20) ? std::max<Scalar>(pm.phi_aa[e.aa_u], 1e-12) : 1.0;
                    const Scalar phi_v = (e.aa_v >= 0 && e.aa_v < 20) ? std::max<Scalar>(pm.phi_aa[e.aa_v], 1e-12) : 1.0;
                    Scalar eta = 0.0;
                    for (size_t k = 0; k < K; ++k) {
                        eta += lams_p[k] * codon_prop_diffs[k](e.u, e.v);
                    }
                    const Scalar eta_eff = settings.max_bound * std::tanh(eta / settings.max_bound);
                    const Scalar psi = std::exp(-eta_eff);
                    const Scalar psi_tilde = psi / psi_bar;
                    const Scalar dir_tilt = std::sqrt(phi_v / phi_u);
                    const Scalar qval = beta_gen * psi_tilde * dir_tilt * e.base_rate;
                    pm.Q_pat(e.u, e.v) = qval;
                    pm.Q_pat(e.u, e.u) -= qval;
                }

                pm.pi_aa_star.fill(0.0);
                for (int u = 0; u < S; ++u) {
                    const int a_idx = cod_aa_idx[static_cast<size_t>(u)];
                    if (a_idx >= 0 && a_idx < 20) {
                        pm.pi_aa_star[a_idx] += pi_star(u);
                    }
                }
                Scalar H_aa = 0.0;
                for (int a = 0; a < 20; ++a) {
                    if (pm.pi_aa_star[a] > 1e-15) {
                        H_aa -= pm.pi_aa_star[a] * std::log(pm.pi_aa_star[a]);
                    }
                }
                pm.H_aa = H_aa;
                pm.N_eff = std::exp(H_aa);

                Eigen::Index best_anc = 0;
                pat_anc_codon_probs[p].maxCoeff(&best_anc);
                pm.default_focal_cod = static_cast<int>(best_anc);

                pm.used_spectral = false;
                if (!compute_generator_exp_row_uniformized(pm.Q_pat, pm.default_focal_cod, h_tau, row_tmp)) {
                    S_mat.noalias() = sqrt_pi.asDiagonal() * pm.Q_pat * inv_sqrt_pi.asDiagonal();
                    S_mat = 0.5 * (S_mat + S_mat.transpose());
                    solver.compute(S_mat, Eigen::ComputeEigenvectors);
                    if (solver.info() != Eigen::Success) {
                        throw std::runtime_error("ForecastAnalyzer: site codon generator eigendecomposition failed");
                    }

                    const Matrix& evecs = solver.eigenvectors();
                    U_pi.noalias() = inv_sqrt_pi.asDiagonal() * evecs;
                    pm.V_pi.resize(S, S);
                    pm.V_pi.noalias() = evecs.transpose() * sqrt_pi.asDiagonal();
                    exp_lam = (solver.eigenvalues().cwiseMin(0.0) * h_tau).array().exp().matrix();
                    pm.U_pi_scaled.resize(S, S);
                    pm.U_pi_scaled.noalias() = U_pi * exp_lam.asDiagonal();
                    pm.used_spectral = true;

                    row_tmp.noalias() = (pm.U_pi_scaled.row(pm.default_focal_cod) * pm.V_pi).transpose();
                    for (int v = 0; v < S; ++v) {
                        if (row_tmp(v) < 1e-15) row_tmp(v) = 0.0;
                    }
                    const Scalar rsum = row_tmp.sum();
                    if (rsum > 0.0) {
                        row_tmp /= rsum;
                    } else {
                        row_tmp.setZero();
                        row_tmp(pm.default_focal_cod) = 1.0;
                    }
                }
                pm.default_P_row = row_tmp;
            }
        }

        int n_threads_6 = LikelihoodEngine::optimal_omp_threads(L, 16, 8);
        (void)n_threads_6;
        #pragma omp parallel num_threads(n_threads_6) if(L > 1 && n_threads_6 > 1)
        {
            Vector custom_P_row(S);

            #pragma omp for schedule(static)
            for (size_t site = 0; site < L; ++site) {
                const size_t p_idx = waln.site_to_pattern[site];
                const auto& psr = site_stats[site];
                const auto& pm = pat_models[p_idx];

                const Scalar beta_flux = psr.beta_is_fel_flux ? psr.beta : (psr.beta * pm.psi_bar);

                ForecastSiteResult fsr;
                fsr.site_index = site;
                fsr.alpha = psr.alpha;
                fsr.beta = beta_flux;
                fsr.beta_background = psr.beta_bg;
                fsr.omnibus_lrt = psr.omnibus_lrt;
                fsr.omnibus_p_value = psr.omnibus_p_value;
                fsr.omnibus_q_value = (site < omnibus_q_vals.size()) ? omnibus_q_vals[site] : 1.0;

                const Scalar eff_denom = psr.alpha + eps_omega;
                fsr.effective_omega = (eff_denom > 0.0)
                    ? ((beta_flux + eps_omega * global_omega_flux) / eff_denom)
                    : 0.0;

                fsr.lambdas.resize(K, 0.0);
                for (size_t k = 0; k < K && k < psr.lambdas.size(); ++k) {
                    fsr.lambdas[k] = psr.lambdas[k];
                    out.site_lambda_matrix(site, k) = fsr.lambdas[k];
                }

                const int root_cod = pat_root_codon[p_idx];
                fsr.root_codon_index = root_cod;
                fsr.root_codon = code.sense_codons[root_cod];
                fsr.root_aa = code.sense_codon_aa[root_cod];

                int focal_cod = -1;
                if (working_ref_taxon_idx >= 0 && static_cast<size_t>(working_ref_taxon_idx) < waln.sequences.size()) {
                    const int8_t obs = waln.sequences[working_ref_taxon_idx].codons[site];
                    if (obs >= 0 && obs < S) {
                        focal_cod = static_cast<int>(obs);
                    }
                }
                if (focal_cod < 0) {
                    focal_cod = pm.default_focal_cod;
                }
                fsr.focal_codon_index = focal_cod;
                fsr.focal_codon = code.sense_codons[focal_cod];
                fsr.focal_aa = code.sense_codon_aa[focal_cod];
                const int focal_aa_idx = std::max(0, cod_aa_idx[static_cast<size_t>(focal_cod)]);

                const auto& anc_aa = pat_anc_aa_probs[p_idx];
                for (int a = 0; a < 20; ++a) {
                    out.ancestral_aa_matrix(site, a) = anc_aa[a];
                    out.aa_stationary_matrix(site, a) = pm.pi_aa_star[a];
                }
                fsr.stationary_aa_entropy = pm.H_aa;
                fsr.effective_aa_count = pm.N_eff;

                const Scalar log_omega_eff = std::log(std::max<Scalar>(fsr.effective_omega, 1e-12));
                const Scalar log_psi_bar = std::log(std::max<Scalar>(pm.psi_bar, 1e-30));
                const Scalar phi_focal = std::max<Scalar>(pm.phi_aa[focal_aa_idx], 1e-12);

                for (int b = 0; b < 20; ++b) {
                    if (b == focal_aa_idx) {
                        out.aa_dms_matrix(site, b) = 0.0;
                        continue;
                    }
                    Scalar eta = 0.0;
                    for (size_t k = 0; k < K; ++k) {
                        const Scalar dz = std::abs(properties[k].z_scores[focal_aa_idx] - properties[k].z_scores[b]);
                        eta += fsr.lambdas[k] * dz;
                    }
                    const Scalar log_psi = -settings.max_bound * std::tanh(eta / settings.max_bound);
                    const Scalar log_psi_tilde = log_psi - log_psi_bar;
                    const Scalar log_dir = 0.5 * std::log(std::max<Scalar>(pm.phi_aa[b], 1e-12) / phi_focal);
                    out.aa_dms_matrix(site, b) = log_omega_eff + log_psi_tilde + log_dir;
                }

                const Vector* p_row_ptr = &pm.default_P_row;
                if (focal_cod != pm.default_focal_cod) {
                    if (pm.used_spectral) {
                        custom_P_row.noalias() = (pm.U_pi_scaled.row(focal_cod) * pm.V_pi).transpose();
                        for (int v = 0; v < S; ++v) {
                            if (custom_P_row(v) < 1e-15) custom_P_row(v) = 0.0;
                        }
                        const Scalar rsum = custom_P_row.sum();
                        if (rsum > 0.0) {
                            custom_P_row /= rsum;
                        } else {
                            custom_P_row.setZero();
                            custom_P_row(focal_cod) = 1.0;
                        }
                    } else if (!compute_generator_exp_row_uniformized(pm.Q_pat, focal_cod, h_tau, custom_P_row)) {
                        custom_P_row.setZero(S);
                        custom_P_row(focal_cod) = 1.0;
                    }
                    p_row_ptr = &custom_P_row;
                }

                for (int v = 0; v < S; ++v) {
                    out.codon_rate_matrix(site, v) = (v == focal_cod) ? 0.0 : std::max<Scalar>(0.0, pm.Q_pat(focal_cod, v));
                    const Scalar pv = std::max<Scalar>((*p_row_ptr)(v), 1e-30);
                    out.codon_log_prob_matrix(site, v) = std::log(pv);
                }
                fsr.expected_substitutions_horizon = std::clamp<Scalar>(1.0 - (*p_row_ptr)(focal_cod), 0.0, 1.0);

                out.site_results[site] = std::move(fsr);
            }
        }
        if (settings.landscape_priors.has_value()) {
            apply_landscape_priors_per_site(out, settings, code, waln, cod_aa_idx, h_tau);
        }
        (void)wtree;
        return out;
    }

private:
    static constexpr size_t kNumUnorderedAAPairs = 190; // 20 * 19 / 2

    static void apply_landscape_priors_per_site(
        ForecastResult& out,
        const ForecastSettings& settings,
        const GeneticCode& code,
        const Alignment& waln,
        const std::vector<int>& cod_aa_idx,
        Scalar h_tau
    ) {
        const size_t L = out.total_sites;
        const int S = static_cast<int>(out.num_sense_codons);
        core::LandscapePriors land = settings.landscape_priors->slice_for_alignment(waln);
        if (land.num_sites != L) {
            throw std::runtime_error(
                "ForecastAnalyzer: landscape site count (" + std::to_string(land.num_sites) +
                ") does not match alignment codons (" + std::to_string(L) + ")"
            );
        }
        const EpistaticAdjacency adj = build_epistatic_adjacency(land);
        const core::ExpCMCodeStructure& code_struct = core::ExpCMCodeStructure::get(code);
        const core::HyphAeonEmpiricalCF3x4 cf = core::compute_hyphaeon_empirical_cf3x4_from_pos(
            waln.pos_nuc_frequencies, code
        );
        const core::HyphAeonMultiHitQMut qmut = core::build_hyphaeon_multihit_qmut(
            code_struct, cf.pi_pos_acgt, cf.pi_cf,
            land.calib.kappa_0, land.calib.delta_2h, land.calib.delta_3h
        );

        std::vector<int> focal_aa_vec(L, 0);
        for (size_t s = 0; s < L; ++s) {
            int fa = aa_char_to_index(out.site_results[s].focal_aa);
            focal_aa_vec[s] = std::max(0, fa);
        }

        const bool use_r3 = (settings.landscape_field == "w_r3");
        const bool use_r4u = (settings.landscape_field == "w_r4_unary");
        const bool use_med = (settings.landscape_field == "w_eff_medoid" || settings.landscape_field == "medoid");

        int n_threads_l = LikelihoodEngine::optimal_omp_threads(L, 8, 8);
        (void)n_threads_l;
        #pragma omp parallel num_threads(n_threads_l) if(L > 1 && n_threads_l > 1)
        {
            core::HyphAeonSiteEigen site_eig;
            #pragma omp for schedule(dynamic)
            for (size_t site = 0; site < L; ++site) {
                Eigen::Matrix<Scalar, 20, 1> w_site;
                if (use_r3) {
                    w_site = land.w_r3.row(static_cast<Eigen::Index>(site)).transpose();
                } else if (use_r4u) {
                    w_site = land.w_r4_unary.row(static_cast<Eigen::Index>(site)).transpose();
                } else if (use_med) {
                    w_site = land.w_eff_medoid.row(static_cast<Eigen::Index>(site)).transpose();
                } else {
                    w_site = land.w_r4_unary.row(static_cast<Eigen::Index>(site)).transpose();
                    for (const auto& nb : adj[site]) {
                        w_site.noalias() += nb.J_self_nbr.col(focal_aa_vec[static_cast<size_t>(nb.nbr)]);
                    }
                }

                const Scalar alpha_s = (site < land.alpha_r3.size()) ? land.alpha_r3[site] : 1.0;
                const Scalar omega_s = (site < land.omega_r3.size()) ? land.omega_r3[site] : 1.0;
                core::build_hyphaeon_site_eigen(
                    code_struct, qmut, w_site, alpha_s, omega_s, land.m_max, site_eig
                );

                // Shifted log-fitness matching build_hyphaeon_site_eigen for instantaneous Q row
                Scalar max_w = -std::numeric_limits<Scalar>::infinity();
                for (int u = 0; u < S; ++u) {
                    int a = code_struct.codon_aa_idx[static_cast<size_t>(u)];
                    if (a >= 0 && a < 20 && w_site(a) > max_w) max_w = w_site(a);
                }
                std::vector<Scalar> w_shift(static_cast<size_t>(S), 0.0);
                for (int u = 0; u < S; ++u) {
                    int a = code_struct.codon_aa_idx[static_cast<size_t>(u)];
                    Scalar wa = (a >= 0 && a < 20) ? w_site(a) : 0.0;
                    w_shift[static_cast<size_t>(u)] = std::max<Scalar>(wa - max_w, core::HYPHAEON_MIN_REL_LOG_FITNESS);
                }

                const int focal_cod = out.site_results[site].focal_codon_index;
                const int focal_aa = focal_aa_vec[site];
                const core::Matrix61Codon P_mat = site_eig.transition_matrix(h_tau);

                for (int v = 0; v < S; ++v) {
                    if (v == focal_cod) {
                        out.codon_rate_matrix(site, v) = 0.0;
                    } else if (qmut.Q_syn(focal_cod, v) > 0.0) {
                        out.codon_rate_matrix(site, v) = alpha_s * qmut.Q_syn(focal_cod, v);
                    } else if (qmut.Q_nsyn(focal_cod, v) > 0.0 && omega_s > 0.0) {
                        Scalar dw = w_shift[static_cast<size_t>(v)] - w_shift[static_cast<size_t>(focal_cod)];
                        out.codon_rate_matrix(site, v) = alpha_s * omega_s * qmut.Q_nsyn(focal_cod, v) * core::phi_cap(dw, land.m_max);
                    } else {
                        out.codon_rate_matrix(site, v) = 0.0;
                    }
                    Scalar pv = (focal_cod >= 0 && focal_cod < P_mat.rows() && v < P_mat.cols())
                        ? std::max<Scalar>(P_mat(focal_cod, v), 1e-30) : 1e-30;
                    out.codon_log_prob_matrix(site, v) = std::log(pv);
                }

                std::array<Scalar, 20> pi_aa{};
                pi_aa.fill(0.0);
                for (int u = 0; u < S; ++u) {
                    int a = cod_aa_idx[static_cast<size_t>(u)];
                    if (a >= 0 && a < 20) pi_aa[static_cast<size_t>(a)] += site_eig.pi(u);
                }
                Scalar H_aa = 0.0;
                for (int a = 0; a < 20; ++a) {
                    out.aa_stationary_matrix(site, a) = pi_aa[static_cast<size_t>(a)];
                    if (pi_aa[static_cast<size_t>(a)] > 1e-15) {
                        H_aa -= pi_aa[static_cast<size_t>(a)] * std::log(pi_aa[static_cast<size_t>(a)]);
                    }
                    out.aa_dms_matrix(site, a) = (a == focal_aa) ? 0.0 : (w_site(a) - w_site(focal_aa));
                }

                auto& fsr = out.site_results[site];
                fsr.alpha = alpha_s;
                fsr.effective_omega = omega_s;
                fsr.stationary_aa_entropy = H_aa;
                fsr.effective_aa_count = std::exp(H_aa);
                if (focal_cod >= 0 && focal_cod < P_mat.rows() && focal_cod < P_mat.cols()) {
                    fsr.expected_substitutions_horizon = std::clamp<Scalar>(1.0 - P_mat(focal_cod, focal_cod), 0.0, 1.0);
                }
            }
        }
    }

    static int forecast_omp_threads(size_t num_items, size_t min_per_thread = 4, int default_cap = 8) {
        int cap = default_cap;
#ifdef __APPLE__
        if (LikelihoodEngine::get_user_requested_threads() <= 0) {
            int pcores = 0;
            size_t len = sizeof(pcores);
            if (sysctlbyname("hw.perflevel0.physicalcpu", &pcores, &len, nullptr, 0) == 0 && pcores >= 2) {
                cap = std::min(cap, pcores);
            }
        }
#endif
        return LikelihoodEngine::optimal_omp_threads(num_items, min_per_thread, cap);
    }

    struct CodonCSCEdge {
        int32_t row_u = 0;
        Scalar q0_ux = 0.0;
        uint8_t is_syn = 0;
        int32_t diff_offset = 0;
    };

    struct CodonCSCGraph {
        std::array<int32_t, 65> col_ptr{};
        std::vector<CodonCSCEdge> edges;
        std::vector<int32_t> rev_edge_idx;
        std::vector<Scalar> nonsyn_diffs_flat;
    };

    struct SparseCodonGen {
        std::array<int32_t, 65> col_ptr{};
        std::vector<int32_t> row_idx;
        std::vector<Scalar> col_val;
        Vector diag;
        Vector diag2;
        Scalar r_max = 0.0;

        void update(
            int S,
            size_t K,
            Scalar omega,
            const std::vector<Scalar>* lams,
            Scalar max_bound,
            const CodonCSCGraph& g
        ) {
            col_ptr = g.col_ptr;
            const size_t n_edges = g.edges.size();
            row_idx.resize(n_edges);
            col_val.resize(n_edges);
            diag.setZero(S);

            for (size_t idx = 0; idx < n_edges; ++idx) {
                const auto& e = g.edges[idx];
                row_idx[idx] = e.row_u;
                Scalar val = e.q0_ux;
                if (!e.is_syn) {
                    if (lams == nullptr) {
                        val *= omega;
                    } else {
                        Scalar eta = 0.0;
                        const Scalar* dptr = g.nonsyn_diffs_flat.data() + e.diff_offset;
                        for (size_t k = 0; k < K; ++k) {
                            eta += (*lams)[k] * dptr[k];
                        }
                        const Scalar psi = std::exp(-max_bound * std::tanh(eta / max_bound));
                        val *= omega * psi;
                    }
                }
                col_val[idx] = val;
                diag(e.row_u) -= val;
            }
            r_max = (S > 0) ? (-diag).maxCoeff() : 0.0;

            diag2.noalias() = diag.array().square().matrix();
            for (size_t idx = 0; idx < n_edges; ++idx) {
                const int32_t ridx = g.rev_edge_idx[idx];
                if (ridx >= 0) {
                    diag2(g.edges[idx].row_u) += col_val[idx] * col_val[static_cast<size_t>(ridx)];
                }
            }
        }
    };

    static CodonCSCGraph build_codon_csc_graph(
        int S,
        size_t K,
        const GTRParameters& gtr,
        const Eigen::Matrix<Scalar, 3, 4>& pos_nuc_freqs,
        const std::vector<Matrix>& codon_prop_diffs,
        const GeneticCode& code
    ) {
        CodonCSCGraph g;
        if (S > 64) {
            return g;
        }
        const Scalar r_nuc[4][4] = {
            {0.0, gtr.theta_AC, 1.0, gtr.theta_AT},
            {gtr.theta_AC, 0.0, gtr.theta_CG, gtr.theta_CT},
            {1.0, gtr.theta_CG, 0.0, gtr.theta_GT},
            {gtr.theta_AT, gtr.theta_CT, gtr.theta_GT, 0.0}
        };
        std::vector<int32_t> edge_lookup(static_cast<size_t>(S * S), -1);
        g.edges.reserve(static_cast<size_t>(S) * 9);
        g.nonsyn_diffs_flat.reserve(static_cast<size_t>(S) * 7 * std::max<size_t>(K, 1));

        g.col_ptr[0] = 0;
        for (int x = 0; x < S; ++x) {
            for (int row_u = 0; row_u < S; ++row_u) {
                if (row_u == x) continue;
                const auto& diff = code.diff_matrix[row_u][x];
                if (diff.num_diffs != 1) continue;
                const Scalar q0_ux = r_nuc[diff.diff_from[0]][diff.diff_to[0]] *
                                     pos_nuc_freqs(diff.diff_pos[0], diff.diff_to[0]);
                CodonCSCEdge e;
                e.row_u = row_u;
                e.q0_ux = q0_ux;
                e.is_syn = diff.synonymous ? 1u : 0u;
                e.diff_offset = 0;
                if (!diff.synonymous) {
                    e.diff_offset = static_cast<int32_t>(g.nonsyn_diffs_flat.size());
                    for (size_t k = 0; k < K; ++k) {
                        g.nonsyn_diffs_flat.push_back(codon_prop_diffs[k](row_u, x));
                    }
                }
                const int32_t eid = static_cast<int32_t>(g.edges.size());
                g.edges.push_back(e);
                edge_lookup[static_cast<size_t>(row_u * S + x)] = eid;
            }
            g.col_ptr[static_cast<size_t>(x + 1)] = static_cast<int32_t>(g.edges.size());
        }
        g.rev_edge_idx.resize(g.edges.size(), -1);
        for (int x = 0; x < S; ++x) {
            for (int32_t idx = g.col_ptr[x]; idx < g.col_ptr[x + 1]; ++idx) {
                const int row_u = g.edges[static_cast<size_t>(idx)].row_u;
                g.rev_edge_idx[static_cast<size_t>(idx)] = edge_lookup[static_cast<size_t>(x * S + row_u)];
            }
        }
        return g;
    }

    struct CollapsedCladeInfo {
        Scalar sub_gtr_test = 0.0;
        Scalar sub_gtr_bg = 0.0;
        Scalar collapsed_interior_anc_weight = 0.0;
        int32_t n_sub_test = 0;
        int32_t n_sub_bg = 0;
    };

    struct FlatSkelNode {
        Scalar gtr_bl = 0.0;
        Scalar anc_weight = 0.0;
        int32_t parent = -1;
        int32_t aux_id = -1; // internal: child_offset; leaf exact_st>=0: collapsed_clades idx (-1 if none); leaf exact_st<0: orig_taxon (-1 if unmatched)
        int32_t num_children = 0;
        int8_t exact_st = -1;
        uint8_t flags = 0;   // bit 0: is_leaf, bit 1: is_test
    };
    static_assert(sizeof(FlatSkelNode) == 32, "FlatSkelNode must be 32 bytes");

    struct PatternSkeleton {
        std::vector<FlatSkelNode> nodes;
        std::vector<int32_t> child_ids;
        std::vector<CollapsedCladeInfo> collapsed_clades;
        size_t max_deg = 1;
        bool is_invariant = false;
        bool all_missing = false;
        int inv_cod = 0;

        void release() {
            std::vector<FlatSkelNode>{}.swap(nodes);
            std::vector<int32_t>{}.swap(child_ids);
            std::vector<CollapsedCladeInfo>{}.swap(collapsed_clades);
        }
    };

    struct SkelEvalWorkspace {
        Matrix L_in;
        Matrix M_child;
        std::vector<double> node_scale;
        std::vector<int8_t> exact_st;
        Vector spec_tmp;
        Vector w1;
        Vector w2;
        Vector w3;

        void ensure_size(size_t n, int S) {
            if (L_in.rows() != S || L_in.cols() < static_cast<Eigen::Index>(n)) {
                const Eigen::Index cap = static_cast<Eigen::Index>(std::max<size_t>(n, 64));
                L_in.resize(S, cap);
                M_child.resize(S, cap);
                node_scale.resize(static_cast<size_t>(cap), 0.0);
                exact_st.resize(static_cast<size_t>(cap), -1);
            }
            if (spec_tmp.size() != S) {
                spec_tmp.resize(S);
                w1.resize(S);
                w2.resize(S);
                w3.resize(S);
            }
        }
    };

    static Scalar eval_pattern_skel_lnl(
        const PatternSkeleton& skel,
        const SitePattern& pat,
        int S,
        const MG94Matrix& m_test,
        const MG94Matrix& m_bg,
        const Matrix& V_sq_t,
        const Matrix& V_sq_b,
        const SparseCodonGen& sp_t,
        const SparseCodonGen& sp_b,
        Scalar bl_scale,
        bool has_bg,
        SkelEvalWorkspace& ws,
        int fallback_level = 0
    ) {
        if (skel.all_missing || skel.nodes.empty()) {
            return 0.0;
        }
        const int N_skel = static_cast<int>(skel.nodes.size());
        ws.ensure_size(static_cast<size_t>(N_skel), S);
        const bool can_sparse = (fallback_level == 0 && S <= 64 && !sp_t.col_val.empty());

        for (int i = N_skel - 1; i >= 0; --i) {
            const auto& sk = skel.nodes[static_cast<size_t>(i)];
            const bool is_leaf = (sk.flags & 1u) != 0;
            const bool is_test = (sk.flags & 2u) != 0;
            if (is_leaf) {
                if (sk.exact_st >= 0) {
                    ws.exact_st[i] = sk.exact_st;
                    if (i == 0) {
                        ws.L_in.col(0).setZero();
                        ws.L_in(sk.exact_st, 0) = 1.0;
                    }
                } else {
                    ws.exact_st[i] = -1;
                    const size_t t_idx = (sk.aux_id >= 0 && static_cast<size_t>(sk.aux_id) < pat.states.size())
                        ? static_cast<size_t>(sk.aux_id)
                        : static_cast<size_t>(-1);
                    LikelihoodEngine::init_leaf_likelihood(pat, t_idx, S, ws.w1);
                    ws.L_in.col(i) = ws.w1;
                }
                ws.node_scale[i] = 0.0;
            } else {
                ws.exact_st[i] = -1;
                auto lin_col = ws.L_in.col(i);
                lin_col.setOnes();
                double sum_sc = 0.0;
                for (int32_t k = 0; k < sk.num_children; ++k) {
                    const int32_t cid = skel.child_ids[static_cast<size_t>(sk.aux_id + k)];
                    lin_col.array() *= ws.M_child.col(cid).array();
                    sum_sc += ws.node_scale[cid];
                    const Scalar mx = lin_col.maxCoeff();
                    if (mx > 0.0 && mx < 1e-100) {
                        lin_col /= mx;
                        sum_sc += std::log(mx);
                    }
                }
                const Scalar mx = lin_col.maxCoeff();
                if (mx <= 0.0 && fallback_level < 2) {
                    return eval_pattern_skel_lnl(
                        skel, pat, S, m_test, m_bg, V_sq_t, V_sq_b, sp_t, sp_b,
                        bl_scale, has_bg, ws, fallback_level + 1
                    );
                }
                if (mx > 0.0) {
                    lin_col /= mx;
                    sum_sc += std::log(mx);
                }
                ws.node_scale[i] = sum_sc;
            }
            if (i > 0) {
                Scalar bl = bl_scale * sk.gtr_bl;
                if (fallback_level >= 2) {
                    bl = std::max<Scalar>(bl, 1e-8);
                }
                if (bl <= 0.0) {
                    if (ws.exact_st[i] >= 0) {
                        ws.M_child.col(i).setZero();
                        ws.M_child(ws.exact_st[i], i) = 1.0;
                    } else {
                        ws.M_child.col(i) = ws.L_in.col(i);
                    }
                } else {
                    const bool use_test = (!has_bg || is_test);
                    const MG94Matrix& m = use_test ? m_test : m_bg;
                    const SparseCodonGen& sp = use_test ? sp_t : sp_b;
                    const Scalar rho = (S <= 64 && !sp.col_val.empty()) ? (bl * sp.r_max) : 1e9;
                    if (fallback_level == 0 && rho <= 0.04) {
                        const Scalar half_bl2 = 0.5 * bl * bl;
                        if (ws.exact_st[i] >= 0) {
                            const int c = ws.exact_st[i];
                            auto out = ws.M_child.col(i);
                            out.setZero();
                            const Scalar dc = sp.diag(c);
                            out(c) = 1.0 + bl * dc + half_bl2 * dc * dc;
                            for (int32_t idx1 = sp.col_ptr[c]; idx1 < sp.col_ptr[c + 1]; ++idx1) {
                                const int32_t x = sp.row_idx[static_cast<size_t>(idx1)];
                                const Scalar h1_x = sp.col_val[static_cast<size_t>(idx1)];
                                out(x) += bl * h1_x + half_bl2 * (dc + sp.diag(x)) * h1_x;
                                for (int32_t idx2 = sp.col_ptr[x]; idx2 < sp.col_ptr[x + 1]; ++idx2) {
                                    out(sp.row_idx[static_cast<size_t>(idx2)]) +=
                                        half_bl2 * sp.col_val[static_cast<size_t>(idx2)] * h1_x;
                                }
                            }
                            for (int u = 0; u < S; ++u) {
                                if (out(u) < 0.0) out(u) = 0.0;
                            }
                        } else {
                            const auto vin = ws.L_in.col(i);
                            ws.w1.noalias() = sp.diag.cwiseProduct(vin);
                            for (int x = 0; x < S; ++x) {
                                const Scalar vx = vin(x);
                                if (vx == 0.0) continue;
                                for (int32_t idx = sp.col_ptr[x]; idx < sp.col_ptr[x + 1]; ++idx) {
                                    ws.w1(sp.row_idx[static_cast<size_t>(idx)]) += sp.col_val[static_cast<size_t>(idx)] * vx;
                                }
                            }
                            ws.w2.noalias() = sp.diag.cwiseProduct(ws.w1);
                            for (int x = 0; x < S; ++x) {
                                const Scalar wx = ws.w1(x);
                                if (wx == 0.0) continue;
                                for (int32_t idx = sp.col_ptr[x]; idx < sp.col_ptr[x + 1]; ++idx) {
                                    ws.w2(sp.row_idx[static_cast<size_t>(idx)]) += sp.col_val[static_cast<size_t>(idx)] * wx;
                                }
                            }
                            ws.M_child.col(i).noalias() = (vin + bl * ws.w1 + half_bl2 * ws.w2).cwiseMax(0.0);
                        }
                    } else if (fallback_level >= 1 && S <= 64 && !sp.col_val.empty() && sp.r_max > 0.0 && rho <= 0.05) {
                        // Exact subtraction-free 4th-order sparse Poisson uniformization supporting 1-, 2-, and 3-nt jumps
                        const Scalar mu = sp.r_max;
                        const Scalar inv_mu = 1.0 / mu;
                        const Scalar theta = bl * mu;
                        auto step_A = [&](const Vector& xin, Vector& xout) {
                            for (int u = 0; u < S; ++u) {
                                xout(u) = std::max<Scalar>(0.0, 1.0 + sp.diag(u) * inv_mu) * xin(u);
                            }
                            for (int x = 0; x < S; ++x) {
                                const Scalar xx = xin(x);
                                if (xx <= 0.0) continue;
                                for (int32_t idx = sp.col_ptr[x]; idx < sp.col_ptr[x + 1]; ++idx) {
                                    xout(sp.row_idx[static_cast<size_t>(idx)]) += (sp.col_val[static_cast<size_t>(idx)] * inv_mu) * xx;
                                }
                            }
                        };
                        if (ws.exact_st[i] >= 0) {
                            ws.w3.setZero(S);
                            ws.w3(ws.exact_st[i]) = 1.0;
                        } else {
                            ws.w3 = ws.L_in.col(i);
                        }
                        ws.w2 = ws.w3;
                        Scalar coef = 1.0;
                        for (int step = 1; step <= 4; ++step) {
                            step_A(ws.w3, ws.w1);
                            ws.w3.swap(ws.w1);
                            coef *= theta / static_cast<Scalar>(step);
                            ws.w2.noalias() += coef * ws.w3;
                        }
                        ws.M_child.col(i).noalias() = std::exp(-theta) * ws.w2;
                    } else {
                        if (ws.exact_st[i] >= 0 && ws.exact_st[i] < m.V_pi.cols()) {
                            ws.spec_tmp = m.V_pi.col(ws.exact_st[i]);
                        } else {
                            ws.spec_tmp.noalias() = m.V_pi * ws.L_in.col(i);
                        }
                        ws.spec_tmp.array() *= (m.eigenvalues * bl).array().exp();
                        ws.M_child.col(i).noalias() = (m.U_pi * ws.spec_tmp).cwiseMax(0.0);
                    }
                }
            }
        }

        const Scalar root_l = m_test.pi.dot(ws.L_in.col(0));
        if (root_l <= 0.0 || !std::isfinite(root_l)) {
            if (fallback_level < 2) {
                return eval_pattern_skel_lnl(
                    skel, pat, S, m_test, m_bg, V_sq_t, V_sq_b, sp_t, sp_b,
                    bl_scale, has_bg, ws, fallback_level + 1
                );
            }
            return -1e20;
        }
        Scalar ll = std::log(root_l) + ws.node_scale[0];

        for (int i = 0; i < N_skel; ++i) {
            const auto& sk = skel.nodes[static_cast<size_t>(i)];
            const bool is_leaf = (sk.flags & 1u) != 0;
            if (!is_leaf || sk.exact_st < 0 || sk.aux_id < 0) continue;
            const auto& cc = skel.collapsed_clades[static_cast<size_t>(sk.aux_id)];
            if (cc.n_sub_test == 0 && cc.n_sub_bg == 0) continue;
            const int c = sk.exact_st;
            if (cc.n_sub_test > 0) {
                Scalar t_bar = (bl_scale * cc.sub_gtr_test) / static_cast<Scalar>(cc.n_sub_test);
                if (fallback_level >= 2) t_bar = std::max<Scalar>(t_bar, 1e-8);
                Scalar p_cc;
                if (can_sparse && (t_bar * sp_t.r_max) <= 0.04) {
                    p_cc = 1.0 + t_bar * sp_t.diag(c) + 0.5 * t_bar * t_bar * sp_t.diag2(c);
                } else {
                    ws.spec_tmp = (m_test.eigenvalues * t_bar).array().exp().matrix();
                    p_cc = V_sq_t.row(c).dot(ws.spec_tmp);
                }
                ll += static_cast<Scalar>(cc.n_sub_test) * std::log(std::max<Scalar>(1e-30, p_cc));
            }
            if (cc.n_sub_bg > 0) {
                Scalar t_bar = (bl_scale * cc.sub_gtr_bg) / static_cast<Scalar>(cc.n_sub_bg);
                if (fallback_level >= 2) t_bar = std::max<Scalar>(t_bar, 1e-8);
                Scalar p_cc;
                if (can_sparse && (t_bar * sp_b.r_max) <= 0.04) {
                    p_cc = 1.0 + t_bar * sp_b.diag(c) + 0.5 * t_bar * t_bar * sp_b.diag2(c);
                } else {
                    ws.spec_tmp = (m_bg.eigenvalues * t_bar).array().exp().matrix();
                    p_cc = V_sq_b.row(c).dot(ws.spec_tmp);
                }
                ll += static_cast<Scalar>(cc.n_sub_bg) * std::log(std::max<Scalar>(1e-30, p_cc));
            }
        }
        return std::isfinite(ll) ? ll : -1e20;
    }

    static std::vector<PatternSkeleton> build_pattern_skeletons(
        const Tree& wtree,
        const Alignment& waln,
        const std::vector<size_t>& leaf_to_taxon,
        const std::vector<bool>& is_test_branch,
        bool has_bg,
        const std::vector<Scalar>& gtr_bl,
        const std::vector<Scalar>& node_anc_weights,
        int S
    ) {
        const size_t num_nodes = wtree.num_nodes();
        const size_t num_patterns = waln.patterns.size();
        const uint64_t all_cod_mask = (S >= 64) ? ~0ULL : ((1ULL << S) - 1ULL);
        const Scalar bl_cap = (num_nodes > 1500) ? 0.015 : 0.008;
        const Scalar d_cap = (num_nodes > 1500) ? 0.030 : 0.012;
        std::vector<PatternSkeleton> pat_skels(num_patterns);

        int n_threads = forecast_omp_threads(num_patterns, 4, 8);
        if (num_nodes > 40000) n_threads = std::min(n_threads, 6);
        (void)n_threads;

        #pragma omp parallel num_threads(n_threads) if(num_patterns > 1 && n_threads > 1)
        {
            std::vector<int8_t> mono_cod(num_nodes, -1);
            std::vector<Scalar> sub_gtr_test(num_nodes, 0.0);
            std::vector<Scalar> sub_gtr_bg(num_nodes, 0.0);
            std::vector<Scalar> sub_max_depth(num_nodes, 0.0);
            std::vector<Scalar> sub_anc_w(num_nodes, 0.0);
            std::vector<int32_t> n_sub_test(num_nodes, 0);
            std::vector<int32_t> n_sub_bg(num_nodes, 0);
            std::vector<int32_t> q_orig;
            q_orig.reserve(std::min<size_t>(num_nodes, 2048));

            #pragma omp for schedule(dynamic)
            for (size_t p = 0; p < num_patterns; ++p) {
                const auto& pat = waln.patterns[p];
                auto& skp = pat_skels[p];

                // Exact codon/mask invariance check matching FELAnalyzer
                bool is_invariant = true;
                int8_t first_cod = -1;
                uint64_t common_mask = all_cod_mask;
                bool any_valid = false;
                for (size_t t = 0; t < pat.states.size(); ++t) {
                    const int8_t st = pat.states[t];
                    if (st >= 0 && st < S) {
                        any_valid = true;
                        if (first_cod < 0) first_cod = st;
                        else if (st != first_cod) is_invariant = false;
                        common_mask &= (uint64_t(1) << st);
                    } else if (t < pat.ambiguous_masks.size() && pat.ambiguous_masks[t] != 0ULL) {
                        any_valid = true;
                        common_mask &= pat.ambiguous_masks[t];
                    }
                    if (common_mask == 0ULL) {
                        is_invariant = false;
                        break;
                    }
                }
                if (!any_valid) is_invariant = true;
                skp.is_invariant = is_invariant;
                if (is_invariant && (first_cod >= 0 || common_mask != 0ULL)) {
                    int inv_cod = static_cast<int>(first_cod);
                    if (inv_cod < 0 || inv_cod >= S) {
                        inv_cod = 0;
                        Scalar best_f = -1.0;
                        for (int c = 0; c < S; ++c) {
                            if (((common_mask >> c) & 1ULL) && waln.codon_frequencies_f3x4(c) > best_f) {
                                best_f = waln.codon_frequencies_f3x4(c);
                                inv_cod = c;
                            }
                        }
                    }
                    skp.inv_cod = inv_cod;
                }

                // Bottom-up classification: >=0 monomorphic sense codon, -1 informative ambiguous/polymorphic, -2 all-ones missing
                for (int32_t uid : wtree.post_order) {
                    const auto& nd = wtree.nodes[uid];
                    if (nd.is_leaf) {
                        const size_t t_idx = leaf_to_taxon[uid];
                        int8_t cls = -2;
                        if (t_idx < pat.states.size()) {
                            const int8_t st = pat.states[t_idx];
                            if (st >= 0 && st < S) {
                                cls = st;
                            } else if (t_idx < pat.ambiguous_masks.size() && pat.ambiguous_masks[t_idx] != 0ULL &&
                                       (pat.ambiguous_masks[t_idx] & all_cod_mask) != all_cod_mask) {
                                cls = -1;
                            }
                        }
                        mono_cod[uid] = cls;
                        sub_gtr_test[uid] = 0.0;
                        sub_gtr_bg[uid] = 0.0;
                        sub_max_depth[uid] = 0.0;
                        sub_anc_w[uid] = 0.0;
                        n_sub_test[uid] = 0;
                        n_sub_bg[uid] = 0;
                    } else {
                        mono_cod[uid] = -1;
                        sub_anc_w[uid] = 0.0;
                        if (!nd.children.empty()) {
                            bool all_missing_ch = true;
                            Scalar miss_aw = 0.0;
                            for (int32_t cid : nd.children) {
                                if (mono_cod[cid] != -2) {
                                    all_missing_ch = false;
                                    break;
                                }
                                miss_aw += sub_anc_w[cid] + node_anc_weights[cid];
                            }
                            if (all_missing_ch) {
                                mono_cod[uid] = -2;
                                sub_anc_w[uid] = miss_aw;
                            } else if (num_nodes > 200 && uid != wtree.root_id) {
                                int8_t common_c = -1;
                                bool all_ok = true;
                                Scalar sg_t = 0.0, sg_b = 0.0, max_d = 0.0, saw = 0.0;
                                int32_t nt = 0, nb = 0;
                                for (int32_t cid : nd.children) {
                                    const int8_t mc = mono_cod[cid];
                                    if (mc == -2) {
                                        saw += sub_anc_w[cid] + node_anc_weights[cid];
                                        continue;
                                    }
                                    if (mc < 0 || gtr_bl[cid] > bl_cap) {
                                        all_ok = false;
                                        break;
                                    }
                                    if (common_c < 0) common_c = mc;
                                    else if (mc != common_c) {
                                        all_ok = false;
                                        break;
                                    }
                                    const Scalar c_d = sub_max_depth[cid] + gtr_bl[cid];
                                    if (c_d > max_d) max_d = c_d;
                                    if (max_d > d_cap) {
                                        all_ok = false;
                                        break;
                                    }
                                    sg_t += sub_gtr_test[cid];
                                    sg_b += sub_gtr_bg[cid];
                                    nt += n_sub_test[cid];
                                    nb += n_sub_bg[cid];
                                    saw += sub_anc_w[cid] + node_anc_weights[cid];
                                    const Scalar c_g = gtr_bl[cid];
                                    if (!has_bg || is_test_branch[cid]) {
                                        sg_t += c_g;
                                        nt += 1;
                                    } else {
                                        sg_b += c_g;
                                        nb += 1;
                                    }
                                }
                                if (all_ok && common_c >= 0 && max_d <= d_cap) {
                                    mono_cod[uid] = common_c;
                                    sub_gtr_test[uid] = sg_t;
                                    sub_gtr_bg[uid] = sg_b;
                                    sub_max_depth[uid] = max_d;
                                    n_sub_test[uid] = nt;
                                    n_sub_bg[uid] = nb;
                                    sub_anc_w[uid] = saw;
                                }
                            }
                        }
                    }
                }

                if (mono_cod[wtree.root_id] == -2) {
                    skp.all_missing = true;
                    skp.is_invariant = true;
                    continue;
                }

                // BFS emission -> guarantees skel.nodes[parent] < child, root at 0, reverse iteration is post-order
                skp.nodes.reserve(std::min<size_t>(num_nodes, 512));
                q_orig.clear();
                auto push_skel = [&](int32_t orig_nid, int32_t sk_parent, Scalar extra_bl, Scalar extra_aw) -> int32_t {
                    const int32_t sk_id = static_cast<int32_t>(skp.nodes.size());
                    const auto& ond = wtree.nodes[orig_nid];
                    FlatSkelNode sn;
                    sn.parent = sk_parent;
                    const bool test_flag = (!has_bg || is_test_branch[orig_nid]);
                    sn.gtr_bl = (orig_nid == wtree.root_id) ? 0.0 : (gtr_bl[orig_nid] + extra_bl);
                    sn.anc_weight = node_anc_weights[orig_nid] + extra_aw;
                    if (ond.is_leaf) {
                        sn.flags = static_cast<uint8_t>(1u | (test_flag ? 2u : 0u));
                        sn.exact_st = (mono_cod[orig_nid] >= 0) ? mono_cod[orig_nid] : -1;
                        if (sn.exact_st >= 0) {
                            sn.aux_id = -1;
                        } else {
                            const size_t t_raw = leaf_to_taxon[orig_nid];
                            sn.aux_id = (t_raw < waln.num_taxa)
                                ? static_cast<int32_t>(t_raw)
                                : -1;
                        }
                    } else if (num_nodes > 200 && orig_nid != wtree.root_id && mono_cod[orig_nid] >= 0) {
                        sn.flags = static_cast<uint8_t>(1u | (test_flag ? 2u : 0u));
                        sn.exact_st = mono_cod[orig_nid];
                        if (n_sub_test[orig_nid] > 0 || n_sub_bg[orig_nid] > 0 || sub_anc_w[orig_nid] > 0.0) {
                            skp.collapsed_clades.push_back(CollapsedCladeInfo{
                                sub_gtr_test[orig_nid],
                                sub_gtr_bg[orig_nid],
                                sub_anc_w[orig_nid],
                                n_sub_test[orig_nid],
                                n_sub_bg[orig_nid]
                            });
                            sn.aux_id = static_cast<int32_t>(skp.collapsed_clades.size() - 1);
                        } else {
                            sn.aux_id = -1;
                        }
                    } else {
                        sn.flags = static_cast<uint8_t>(test_flag ? 2u : 0u);
                        sn.exact_st = -1;
                    }
                    skp.nodes.push_back(sn);
                    q_orig.push_back(orig_nid);
                    return sk_id;
                };

                push_skel(wtree.root_id, -1, 0.0, 0.0);
                size_t sk_max_deg = 1;
                for (size_t si = 0; si < skp.nodes.size(); ++si) {
                    if ((skp.nodes[si].flags & 1u) != 0) continue;
                    const int32_t onid = q_orig[si];
                    const auto& ch = wtree.nodes[onid].children;
                    const int32_t c_offset = static_cast<int32_t>(skp.child_ids.size());
                    int32_t c_count = 0;
                    Scalar parent_extra_aw = 0.0;

                    for (int32_t raw_cid : ch) {
                        if (num_nodes > 200 && mono_cod[raw_cid] == -2) {
                            parent_extra_aw += sub_anc_w[raw_cid] + node_anc_weights[raw_cid];
                            continue;
                        }
                        int32_t cur = raw_cid;
                        Scalar acc_bl = 0.0;
                        Scalar acc_aw = 0.0;
                        while (num_nodes > 200 && !wtree.nodes[cur].is_leaf && mono_cod[cur] < 0) {
                            int active_cnt = 0;
                            int32_t only_gc = -1;
                            Scalar dead_aw = 0.0;
                            for (int32_t gc : wtree.nodes[cur].children) {
                                if (mono_cod[gc] == -2) {
                                    dead_aw += sub_anc_w[gc] + node_anc_weights[gc];
                                } else {
                                    only_gc = gc;
                                    active_cnt++;
                                }
                            }
                            if (active_cnt != 1 || only_gc < 0) break;
                            if (has_bg && is_test_branch[cur] != is_test_branch[only_gc]) break;
                            acc_bl += gtr_bl[cur];
                            acc_aw += node_anc_weights[cur] + dead_aw;
                            cur = only_gc;
                        }
                        parent_extra_aw += 0.5 * acc_aw;
                        const int32_t c_sk = push_skel(cur, static_cast<int32_t>(si), acc_bl, 0.5 * acc_aw);
                        skp.child_ids.push_back(c_sk);
                        c_count++;
                    }
                    skp.nodes[si].anc_weight += parent_extra_aw;
                    skp.nodes[si].aux_id = c_offset;
                    skp.nodes[si].num_children = c_count;
                    sk_max_deg = std::max(sk_max_deg, static_cast<size_t>(c_count));
                }
                skp.max_deg = sk_max_deg;
                skp.nodes.shrink_to_fit();
                skp.child_ids.shrink_to_fit();
                skp.collapsed_clades.shrink_to_fit();
            }
        }
        return pat_skels;
    }

    static ForecastResult run_fast_sufficient_stats_pipeline(
        Tree& wtree,
        const Alignment& waln,
        const ForecastSettings& settings,
        const std::string& eff_branches,
        size_t original_taxa_count,
        size_t compressed_taxa_count,
        int working_ref_taxon_idx,
        const std::string& resolved_ref_name,
        const std::string& eff_anc_weighting,
        Alignment* disposable_compressed_aln = nullptr
    ) {
        const auto& code = *(waln.code ? waln.code : GeneticCode::universal());
        const int S = code.num_sense_codons;
        const size_t L = waln.num_codons;
        const size_t num_patterns = waln.patterns.size();
        const size_t num_nodes = wtree.num_nodes();
        const std::vector<size_t> leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(wtree, waln);

        // 1. Property definitions & unordered AA-pair matrix
        std::vector<AminoAcidProperty> properties = !settings.custom_property_file.empty()
            ? PropertyDatabase::from_json_file(settings.custom_property_file)
            : PropertyDatabase::get_predefined_properties(settings.property_set);
        const size_t K = properties.size();

        std::vector<Matrix> codon_prop_diffs(K, Matrix::Zero(S, S));
        for (size_t k = 0; k < K; ++k) {
            for (int u = 0; u < S; ++u) {
                const int au = aa_char_to_index(code.sense_codon_aa[u]);
                for (int v = 0; v < S; ++v) {
                    const int av = aa_char_to_index(code.sense_codon_aa[v]);
                    if (au >= 0 && av >= 0) {
                        codon_prop_diffs[k](u, v) = std::abs(properties[k].z_scores[au] - properties[k].z_scores[av]);
                    }
                }
            }
        }

        // 2. Branch partition on compressed tree
        auto sel = wtree.select_branches(eff_branches, settings.branch_regex, settings.branch_names, true, false);
        std::vector<bool> is_test_branch = std::move(sel.is_selected);
        size_t num_tested = sel.num_selected;
        size_t num_background = sel.num_unselected;
        if (num_tested == 0) {
            is_test_branch.assign(num_nodes, false);
            for (const auto& nd : wtree.nodes) {
                if (nd.id != wtree.root_id) {
                    is_test_branch[nd.id] = true;
                    num_tested++;
                }
            }
            num_background = 0;
        }
        const bool has_bg = (num_background > 0 && num_tested > 0);

        // 3. Scoped GTR + 2D MG94 Calibration (matching PRIMEAnalyzer pre-(3/Q_scale) branch units)
        Scalar sum_bl = 0.0;
        for (const auto& nd : wtree.nodes) {
            if (nd.id != wtree.root_id && nd.parent_id != INVALID_INDEX) {
                sum_bl += std::max<Scalar>(nd.branch_length, 0.0);
            }
        }

        GTRParameters gtr_rates;
        Scalar gtr_log_l = 0.0;
        if (sum_bl <= 1e-8) {
            GTRFitter gtr_fitter(wtree, waln);
            auto gtr_res = gtr_fitter.fit();
            gtr_rates = gtr_res.params;
            gtr_log_l = gtr_res.log_likelihood;
            wtree = std::move(gtr_res.tree);
        } else {
            for (auto& nd : wtree.nodes) {
                nd.branch_length = (nd.id == wtree.root_id) ? 0.0 : std::max<Scalar>(nd.branch_length, 0.0);
            }
            gtr_rates.theta_AC = 0.5;
            gtr_rates.theta_AT = 0.3;
            gtr_rates.theta_CG = 0.5;
            gtr_rates.theta_CT = 1.0;
            gtr_rates.theta_GT = 0.3;

            struct CompactNucPatterns {
                size_t num_taxa = 0;
                size_t num_patterns = 0;
                std::vector<uint8_t> masks;
                std::vector<Scalar> weights;
            } nuc;
            {
                const size_t n_tax = waln.num_taxa;
                const size_t n_nt = waln.num_nucleotides;
                nuc.num_taxa = n_tax;
                nuc.masks.reserve(std::min<size_t>(n_nt, 512) * n_tax);
                std::vector<uint8_t> cur_col(n_tax, 0x0Fu);
                std::unordered_map<uint64_t, std::vector<size_t>> pat_buckets;
                pat_buckets.reserve(n_nt);

                for (size_t site = 0; site < n_nt; ++site) {
                    uint64_t h = 0x9e3779b97f4a7c15ULL ^ static_cast<uint64_t>(n_tax);
                    for (size_t t = 0; t < n_tax; ++t) {
                        const uint8_t m = char_to_iupac_mask(waln.sequences[t].raw_seq[site]);
                        cur_col[t] = m;
                        h ^= static_cast<uint64_t>(m) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
                    }
                    auto& bucket = pat_buckets[h];
                    size_t matched_p = static_cast<size_t>(-1);
                    for (size_t cand_p : bucket) {
                        const uint8_t* ptr = nuc.masks.data() + cand_p * n_tax;
                        if (std::equal(cur_col.begin(), cur_col.end(), ptr)) {
                            matched_p = cand_p;
                            break;
                        }
                    }
                    if (matched_p != static_cast<size_t>(-1)) {
                        nuc.weights[matched_p] += 1.0;
                    } else {
                        const size_t p_idx = nuc.weights.size();
                        bucket.push_back(p_idx);
                        nuc.masks.insert(nuc.masks.end(), cur_col.begin(), cur_col.end());
                        nuc.weights.push_back(1.0);
                    }
                }
                nuc.num_patterns = nuc.weights.size();
            }

            std::array<Vector4, 16> mask_lut;
            mask_lut[0] = Vector4::Ones();
            for (uint8_t m = 1; m < 16; ++m) {
                mask_lut[m] = Vector4(
                    (m & 1u) ? 1.0 : 0.0,
                    (m & 2u) ? 1.0 : 0.0,
                    (m & 4u) ? 1.0 : 0.0,
                    (m & 8u) ? 1.0 : 0.0
                );
            }

            auto eval_gtr_at = [&](const GTRParameters& gp, Scalar scale) -> Scalar {
                if (nuc.num_patterns == 0) return 0.0;
                GTRMatrix gm;
                gm.update(gp, waln.nuc_frequencies);
                std::vector<Matrix4> P_branches(num_nodes, Matrix4::Identity());
                for (const auto& node : wtree.nodes) {
                    if (node.id != wtree.root_id) {
                        P_branches[node.id] = gm.transition_matrix(node.branch_length * scale);
                    }
                }
                std::vector<std::array<Matrix4, 3>> P_bridges;
                const std::vector<std::array<Matrix4, 3>>* p_bridges_ptr = nullptr;
                if (!wtree.bridges.empty()) {
                    P_bridges.resize(wtree.bridges.size());
                    for (size_t k = 0; k < wtree.bridges.size(); ++k) {
                        for (int r = 0; r < 3; ++r) {
                            if (wtree.bridges[k].weights[r] > 0.0 || r == 0) {
                                P_bridges[k][r] = gm.transition_matrix(wtree.bridges[k].branch_lengths[r] * scale);
                            } else {
                                P_bridges[k][r] = Matrix4::Identity();
                            }
                        }
                    }
                    p_bridges_ptr = &P_bridges;
                }

                [[maybe_unused]] const int gtr_threads = forecast_omp_threads(nuc.num_patterns, 32, 8);
                std::vector<Scalar> pattern_ll(nuc.num_patterns, 0.0);
                #pragma omp parallel num_threads(gtr_threads) if(nuc.num_patterns > 1 && gtr_threads > 1)
                {
                    std::vector<Vector4> node_L(num_nodes);
                    std::vector<double> node_log_scale(num_nodes, 0.0);
                    #pragma omp for schedule(static)
                    for (size_t p = 0; p < nuc.num_patterns; ++p) {
                        const uint8_t* p_masks = nuc.masks.data() + p * nuc.num_taxa;
                        for (int32_t node_id : wtree.post_order) {
                            const auto& node = wtree.nodes[node_id];
                            if (node.is_leaf) {
                                const size_t t_idx = leaf_to_taxon[node_id];
                                node_L[node_id] = (t_idx < nuc.num_taxa)
                                    ? mask_lut[p_masks[t_idx] & 0x0Fu]
                                    : Vector4::Ones();
                                node_log_scale[node_id] = 0.0;
                            } else {
                                double child_scale_sum = 0.0;
                                wtree.eval_internal_node(
                                    node_id, P_branches, node_L, node_log_scale,
                                    node_L[node_id], child_scale_sum, p_bridges_ptr
                                );
                                node_log_scale[node_id] = child_scale_sum;
                            }
                        }
                        const Scalar pat_l = gm.pi.dot(node_L[wtree.root_id]);
                        pattern_ll[p] = (pat_l > 0.0)
                            ? (nuc.weights[p] * (std::log(pat_l) + node_log_scale[wtree.root_id]))
                            : (nuc.weights[p] * (-1e20));
                    }
                }
                return LikelihoodEngine::neumaier_sum(pattern_ll);
            };

            for (int pass = 0; pass < 2; ++pass) {
                auto [opt_s, _s] = Brent1D::minimize(
                    [&](Scalar s) { return -eval_gtr_at(gtr_rates, s); }, 0.01, 1.0, 50.0, 1e-4, 16
                );
                (void)_s;
                for (auto& nd : wtree.nodes) {
                    if (nd.id != wtree.root_id) nd.branch_length *= opt_s;
                }
                auto opt_theta = [&](Scalar& ref) {
                    auto obj = [&](Scalar v) -> Scalar {
                        const Scalar old = ref;
                        ref = v;
                        const Scalar lnl = eval_gtr_at(gtr_rates, 1.0);
                        ref = old;
                        return -lnl;
                    };
                    auto [best_r, _r] = Brent1D::minimize(obj, 1e-4, ref, 100.0, 1e-4, 16);
                    (void)_r;
                    ref = best_r;
                };
                opt_theta(gtr_rates.theta_AC);
                opt_theta(gtr_rates.theta_AT);
                opt_theta(gtr_rates.theta_CG);
                opt_theta(gtr_rates.theta_CT);
                opt_theta(gtr_rates.theta_GT);
            }

            auto [opt_s_fin, nll_gtr] = Brent1D::minimize(
                [&](Scalar s) { return -eval_gtr_at(gtr_rates, s); }, 0.5, 1.0, 2.0, 1e-4, 16
            );
            for (auto& nd : wtree.nodes) {
                if (nd.id != wtree.root_id) nd.branch_length *= opt_s_fin;
            }
            gtr_log_l = -nll_gtr;
        }

        if (disposable_compressed_aln != nullptr) {
            for (auto& sq : disposable_compressed_aln->sequences) {
                std::string{}.swap(sq.raw_seq);
            }
        }

        std::vector<Scalar> gtr_bl(num_nodes, 0.0);
        Scalar total_gtr_bl = 0.0;
        for (size_t i = 0; i < num_nodes; ++i) {
            if (wtree.nodes[i].id != wtree.root_id && wtree.nodes[i].parent_id != INVALID_INDEX) {
                gtr_bl[i] = std::max<Scalar>(wtree.nodes[i].branch_length, 0.0);
                total_gtr_bl += gtr_bl[i];
            }
        }
        const std::vector<Scalar> node_anc_weights = compute_node_anc_weights(
            wtree, is_test_branch, has_bg, eff_anc_weighting
        );

        // Precompute per-pattern compact skeletons and CSC codon graph once across 2D MG94, G-PRIME, FEL, S-PRIME, and AncAA
        std::vector<PatternSkeleton> pat_skels = build_pattern_skeletons(
            wtree, waln, leaf_to_taxon, is_test_branch, has_bg, gtr_bl, node_anc_weights, S
        );
        const CodonCSCGraph csc_graph = build_codon_csc_graph(
            S, K, gtr_rates, waln.pos_nuc_frequencies, codon_prop_diffs, code
        );

        // 2D Global MG94 (omega, s_codon) + Stage 4 G-PRIME with scoped SkelEvalWorkspace pool
        Scalar base_omega = 1.0;
        Scalar s_codon = 1.0;
        MG94Parameters mg_base_p;
        Scalar fel_to_prime_scale = 1.0;
        PRIMESparseTemplate prime_tpl;
        prime_tpl.build(gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, codon_prop_diffs, code);

        std::vector<Scalar> global_lambdas(K, 0.0);
        Scalar global_omega = 1.0;
        Scalar prime_global_log_l = gtr_log_l;
        Scalar prime_global_aicc = 0.0;
        {
            int n_global_threads = forecast_omp_threads(num_patterns, 4, 8);
            if (num_nodes > 40000) n_global_threads = std::min(n_global_threads, 6);
            std::vector<SkelEvalWorkspace> global_ws_pool(static_cast<size_t>(std::max(n_global_threads, 1)));

            auto eval_mg94_skel_global = [&](Scalar w, Scalar s) -> Scalar {
                MG94Parameters p;
                p.alpha = 1.0;
                p.beta = w;
                p.theta_AC = gtr_rates.theta_AC;
                p.theta_AT = gtr_rates.theta_AT;
                p.theta_CG = gtr_rates.theta_CG;
                p.theta_CT = gtr_rates.theta_CT;
                p.theta_GT = gtr_rates.theta_GT;

                MG94Matrix mg;
                mg.update(p, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
                const Matrix V_sq = mg.eigenvectors.array().square().matrix();
                SparseCodonGen sp_mg;
                sp_mg.update(S, K, w, nullptr, settings.max_bound, csc_graph);
                const Scalar conv = (mg.scale_factor > 1e-12) ? (3.0 / mg.scale_factor) : 1.0;
                const Scalar total_scale = s * conv;

                std::vector<Scalar> pat_ll(num_patterns, 0.0);
                #pragma omp parallel num_threads(n_global_threads) if(num_patterns > 1 && n_global_threads > 1)
                {
#ifdef _OPENMP
                    const int tid = (n_global_threads > 1 && num_patterns > 1) ? omp_get_thread_num() : 0;
#else
                    const int tid = 0;
#endif
                    SkelEvalWorkspace& ws = global_ws_pool[static_cast<size_t>(tid)];
                    #pragma omp for schedule(dynamic)
                    for (size_t p = 0; p < num_patterns; ++p) {
                        pat_ll[p] = static_cast<Scalar>(waln.patterns[p].weight) *
                            eval_pattern_skel_lnl(
                                pat_skels[p], waln.patterns[p], S,
                                mg, mg, V_sq, V_sq, sp_mg, sp_mg, total_scale, false, ws
                            );
                    }
                }
                return LikelihoodEngine::neumaier_sum(pat_ll);
            };

            auto mg_opt = NelderMead2D::minimize(
                [&](Scalar w, Scalar s) { return -eval_mg94_skel_global(w, s); },
                1.0, 1.0, 1e-4, 50.0, (num_nodes > 1500 ? 5e-4 : 1e-4), (num_nodes > 1500 ? 45 : 80)
            );
            base_omega = mg_opt.a;
            s_codon = mg_opt.b;
            for (size_t i = 0; i < num_nodes; ++i) {
                if (wtree.nodes[i].id != wtree.root_id && wtree.nodes[i].parent_id != INVALID_INDEX) {
                    wtree.nodes[i].branch_length = gtr_bl[i] * s_codon;
                }
            }

            mg_base_p.alpha = 1.0;
            mg_base_p.beta = base_omega;
            mg_base_p.theta_AC = gtr_rates.theta_AC;
            mg_base_p.theta_AT = gtr_rates.theta_AT;
            mg_base_p.theta_CG = gtr_rates.theta_CG;
            mg_base_p.theta_CT = gtr_rates.theta_CT;
            mg_base_p.theta_GT = gtr_rates.theta_GT;

            MG94Matrix mg_base;
            mg_base.update(mg_base_p, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
            fel_to_prime_scale = (mg_base.scale_factor > 1e-12) ? (3.0 / mg_base.scale_factor) : 1.0;

            global_omega = std::clamp<Scalar>(base_omega, 0.01, 20.0);
            {
                const size_t lam_offset = has_bg ? 2 : 1;
                const size_t dim = lam_offset + K;
                std::vector<Scalar> init_x(dim, 0.0);
                init_x[0] = std::clamp<Scalar>(base_omega, 0.05, 5.0);
                if (has_bg) init_x[1] = init_x[0];
                std::vector<Scalar> lb(dim, -5.0), ub(dim, 5.0);
                lb[0] = 0.01; ub[0] = 20.0;
                if (has_bg) { lb[1] = 0.01; ub[1] = 20.0; }

                PRIMEMatrix pm_test;
                MG94Matrix pm_bg;
                Matrix V_sq_t(S, S), V_sq_b(S, S);
                SparseCodonGen sp_t, sp_b;
                std::vector<Scalar> lams_buf(K, 0.0);

                auto eval_gprime_lnl = [&](const std::vector<Scalar>& x) -> Scalar {
                    const Scalar w_test = x[0];
                    const Scalar w_bg = has_bg ? x[1] : w_test;
                    for (size_t k = 0; k < K; ++k) lams_buf[k] = x[lam_offset + k];

                    if (!pm_test.update_from_template(1.0, w_test, lams_buf, prime_tpl, settings.max_bound)) {
                        pm_test.update(1.0, w_test, lams_buf, codon_prop_diffs, gtr_rates,
                                       waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code, settings.max_bound);
                    }
                    V_sq_t.noalias() = pm_test.eigenvectors.array().square().matrix();
                    sp_t.update(S, K, w_test, &lams_buf, settings.max_bound, csc_graph);
                    if (has_bg) {
                        MG94Parameters pb = mg_base_p;
                        pb.beta = w_bg;
                        pm_bg.update(pb, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
                        V_sq_b.noalias() = pm_bg.eigenvectors.array().square().matrix();
                        sp_b.update(S, K, w_bg, nullptr, settings.max_bound, csc_graph);
                    }

                    std::vector<Scalar> pat_ll(num_patterns, 0.0);
                    #pragma omp parallel num_threads(n_global_threads) if(num_patterns > 1 && n_global_threads > 1)
                    {
#ifdef _OPENMP
                        const int tid = (n_global_threads > 1 && num_patterns > 1) ? omp_get_thread_num() : 0;
#else
                        const int tid = 0;
#endif
                        SkelEvalWorkspace& ws = global_ws_pool[static_cast<size_t>(tid)];
                        #pragma omp for schedule(dynamic)
                        for (size_t p = 0; p < num_patterns; ++p) {
                            pat_ll[p] = static_cast<Scalar>(waln.patterns[p].weight) *
                                eval_pattern_skel_lnl(
                                    pat_skels[p], waln.patterns[p], S,
                                    pm_test, has_bg ? pm_bg : static_cast<const MG94Matrix&>(pm_test),
                                    V_sq_t, has_bg ? V_sq_b : V_sq_t,
                                    sp_t, has_bg ? sp_b : sp_t,
                                    s_codon * fel_to_prime_scale, has_bg, ws
                                );
                        }
                    }
                    return LikelihoodEngine::neumaier_sum(pat_ll);
                };

                auto g_pt = NelderMeadDynamic::minimize(
                    [&](const std::vector<Scalar>& x) { return -eval_gprime_lnl(x); },
                    init_x, lb, ub, 1e-3, (num_nodes > 1500 ? 45 : 60)
                );
                global_omega = std::clamp<Scalar>(g_pt.x[0], 0.01, 20.0);
                for (size_t k = 0; k < K; ++k) global_lambdas[k] = g_pt.x[lam_offset + k];
                prime_global_log_l = -g_pt.f;
                prime_global_aicc = stats::compute_aicc(
                    prime_global_log_l, 5 + (num_nodes - 1) + dim, L * waln.num_taxa
                );
            }
        }

        // 5. Precompute AA index, optional MSS shortest-path tables, FEL branch lengths, and AncAA weights
        std::vector<int> cod_aa_idx(static_cast<size_t>(S), -1);
        for (int u = 0; u < S; ++u) {
            cod_aa_idx[static_cast<size_t>(u)] = aa_char_to_index(code.sense_codon_aa[u]);
        }
        const Scalar r_nuc_0[4][4] = {
            {0.0, gtr_rates.theta_AC, 1.0, gtr_rates.theta_AT},
            {gtr_rates.theta_AC, 0.0, gtr_rates.theta_CG, gtr_rates.theta_CT},
            {1.0, gtr_rates.theta_CG, 0.0, gtr_rates.theta_GT},
            {gtr_rates.theta_AT, gtr_rates.theta_CT, gtr_rates.theta_GT, 0.0}
        };

        const std::string syn_up = MSSPartition::to_upper(MSSPartition::trim(settings.syn_model));
        const bool use_mss = (!syn_up.empty() && syn_up != "NONE" && syn_up != "MG94" && syn_up != "UNIFORM");
        MSSPartition mss_part;
        size_t mss_nclasses = 1;
        std::string eff_syn_model = "MG94";
        std::vector<std::string> mss_cnames = {"NEUTRAL"};
        if (use_mss) {
            mss_part = MSSPartition::build(settings.syn_model, code);
            eff_syn_model = mss_part.name;
            mss_nclasses = mss_part.num_classes();
            mss_cnames = mss_part.class_names;
        }
        const size_t n_syn_pairs = use_mss ? mss_part.num_pairs() : 0;

        struct DirectedStep {
            int u, v;
            bool is_syn;
            int syn_pair_idx;
            Scalar q0_rate;
        };
        struct AttributedStep {
            int step_id;
            Scalar weight;
        };
        std::vector<DirectedStep> all_steps;
        std::vector<std::vector<AttributedStep>> shortest_paths;
        Matrix q0_syn_pair_out;

        if (use_mss) {
            std::vector<int> step_lookup(static_cast<size_t>(S * S), -1);
            std::vector<std::vector<int>> outgoing_steps(static_cast<size_t>(S));
            q0_syn_pair_out = Matrix::Zero(S, static_cast<Eigen::Index>(n_syn_pairs));

            for (int u = 0; u < S; ++u) {
                for (int v = 0; v < S; ++v) {
                    if (u == v) continue;
                    const auto& diff = code.diff_matrix[u][v];
                    if (diff.num_diffs != 1) continue;
                    const Scalar r = r_nuc_0[diff.diff_from[0]][diff.diff_to[0]] *
                                     waln.pos_nuc_frequencies(diff.diff_pos[0], diff.diff_to[0]);
                    const int sp_idx = diff.synonymous ? mss_part.pair_lookup[u * S + v] : -1;
                    const int s_id = static_cast<int>(all_steps.size());
                    all_steps.push_back({u, v, diff.synonymous, sp_idx, r});
                    step_lookup[u * S + v] = s_id;
                    outgoing_steps[static_cast<size_t>(u)].push_back(s_id);
                    if (diff.synonymous && sp_idx >= 0) {
                        q0_syn_pair_out(u, sp_idx) += r;
                    }
                }
            }

            shortest_paths.resize(static_cast<size_t>(S * S));
            for (int x = 0; x < S; ++x) {
                for (int y = 0; y < S; ++y) {
                    if (x == y) continue;
                    const int d = code.diff_matrix[x][y].num_diffs;
                    auto& dst = shortest_paths[x * S + y];
                    if (d == 1) {
                        const int sid = step_lookup[x * S + y];
                        if (sid >= 0) dst.push_back({sid, 1.0});
                        continue;
                    }
                    std::vector<std::pair<std::vector<int>, Scalar>> paths;
                    if (d == 2) {
                        for (int s1 : outgoing_steps[static_cast<size_t>(x)]) {
                            const int w = all_steps[s1].v;
                            const int s2 = step_lookup[w * S + y];
                            if (s2 >= 0) paths.push_back({{s1, s2}, all_steps[s1].q0_rate * all_steps[s2].q0_rate});
                        }
                    } else if (d == 3) {
                        for (int s1 : outgoing_steps[static_cast<size_t>(x)]) {
                            const int w1 = all_steps[s1].v;
                            for (int s2 : outgoing_steps[static_cast<size_t>(w1)]) {
                                const int w2 = all_steps[s2].v;
                                if (w2 == x) continue;
                                const int s3 = step_lookup[w2 * S + y];
                                if (s3 >= 0) {
                                    paths.push_back({{s1, s2, s3}, all_steps[s1].q0_rate * all_steps[s2].q0_rate * all_steps[s3].q0_rate});
                                }
                            }
                        }
                    }
                    if (paths.empty()) continue;
                    Scalar tot_w = 0.0;
                    for (const auto& pw : paths) tot_w += pw.second;
                    std::unordered_map<int, Scalar> step_acc;
                    for (const auto& pw : paths) {
                        const Scalar w_norm = (tot_w > 0.0) ? (pw.second / tot_w) : (1.0 / static_cast<Scalar>(paths.size()));
                        for (int sid : pw.first) step_acc[sid] += w_norm;
                    }
                    for (const auto& [sid, w_val] : step_acc) {
                        dst.push_back({sid, w_val});
                    }
                }
            }
        }

        std::array<Scalar, 20> f3x4_aa_freqs{};
        build_f3x4_aa_freqs(S, code, waln, f3x4_aa_freqs);
        const Scalar total_fel_bl = total_gtr_bl * s_codon * fel_to_prime_scale;

        std::vector<PatternSiteStats> pat_stats(num_patterns);
        Matrix O_syn_pair_pat = use_mss ? Matrix::Zero(static_cast<Eigen::Index>(num_patterns), static_cast<Eigen::Index>(n_syn_pairs)) : Matrix();
        Matrix E_syn_pair_pat = use_mss ? Matrix::Zero(static_cast<Eigen::Index>(num_patterns), static_cast<Eigen::Index>(n_syn_pairs)) : Matrix();

        std::vector<Vector> pat_anc_codon_probs(num_patterns, Vector::Zero(S));
        std::vector<std::array<Scalar, 20>> pat_anc_aa_probs(num_patterns);
        std::vector<int> pat_root_codon(num_patterns, 0);

        // 6. Per-Pattern Compact Monomorphic-Clade Skeleton (FEL + S-PRIME + AncAA + Optional MSS)
        std::string low_prior = trim_lower(settings.shrinkage_prior);
        const bool use_global_prior = (low_prior == "global" || low_prior == "g-prime" || low_prior == "gprime");
        const Scalar gamma_eb = std::max<Scalar>(settings.shrinkage_lambda, 0.0);
        std::vector<Scalar> mu_site(K, 0.0);
        if (use_global_prior) {
            for (size_t k = 0; k < K; ++k) mu_site[k] = global_lambdas[k];
        }

        const Scalar nm_tol = (num_nodes > 1500) ? 1e-3 : 1e-4;
        const int fel_max_iter = (num_nodes > 1500) ? 40 : 100;
        const int prime_max_iter = (num_nodes > 1500) ? 50 : 120;
        const NsFluxNormalizer flux_norm = NsFluxNormalizer::build(
            code, gtr_rates, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, K
        );
        const Scalar global_omega_flux = global_omega * flux_norm.psi_bar(global_lambdas, codon_prop_diffs, settings.max_bound);

        int n_threads_pat = forecast_omp_threads(num_patterns, 4, 8);
        if (num_nodes > 40000) n_threads_pat = std::min(n_threads_pat, 6);
        (void)n_threads_pat;

        #pragma omp parallel num_threads(n_threads_pat) if(num_patterns > 1 && n_threads_pat > 1)
        {
            SkelEvalWorkspace sk_ws;
            Matrix L_out;
            Matrix q_skel;
            Matrix prefix = Matrix::Ones(S, 17);
            Matrix suffix = Matrix::Ones(S, 17);
            Vector prod(S), cavity(S), spec_tmp(S), tmp_vec(S), col_y(S), T_all(S), q_node(S), q_root(S);
            std::vector<int> active_y;
            active_y.reserve(S);

            MG94Matrix mg_fel_t, mg_fel_b, mg_pr_bg, pm_io_bg;
            PRIMEMatrix pm_pr, pm_io_test;
            Matrix V_sq_fel_t(S, S), V_sq_fel_b(S, S), V_sq_pr_t(S, S), V_sq_pr_b(S, S);
            SparseCodonGen sp_fel_t, sp_fel_b, sp_pr_t, sp_pr_b;
            std::vector<Scalar> pr_cached_lams(K, 0.0), lams_buf(K, 0.0);
            std::vector<Scalar> lams_io(K, 0.0);

            #pragma omp for schedule(dynamic)
            for (size_t p = 0; p < num_patterns; ++p) {
                const auto& pat = waln.patterns[p];
                const auto& skp = pat_skels[p];
                auto& ps = pat_stats[p];

                if (skp.is_invariant) {
                    const int inv_cod = skp.inv_cod;
                    ps.alpha = 0.0;
                    ps.beta = 0.0;
                    ps.beta_bg = 0.0;
                    ps.beta_is_fel_flux = true;
                    ps.omnibus_lrt = 0.0;
                    ps.omnibus_p_value = 1.0;
                    ps.lambdas = mu_site;
                    pat_root_codon[p] = inv_cod;
                    pat_anc_codon_probs[p].setZero(S);
                    pat_anc_codon_probs[p](inv_cod) = 1.0;
                    pat_anc_aa_probs[p].fill(0.0);
                    const int aa_i = cod_aa_idx[static_cast<size_t>(inv_cod)];
                    if (aa_i >= 0 && aa_i < 20) pat_anc_aa_probs[p][aa_i] = 1.0;
                    if (use_mss) {
                        for (size_t sp = 0; sp < n_syn_pairs; ++sp) {
                            E_syn_pair_pat(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(sp)) =
                                total_fel_bl * q0_syn_pair_out(inv_cod, static_cast<Eigen::Index>(sp));
                        }
                    }
                    pat_skels[p].release();
                    continue;
                }

                const auto& skel = skp.nodes;
                const int N_skel = static_cast<int>(skel.size());

                // Stage 6A: Skeleton FEL fit (2D or 3D)
                Scalar fel_cached_wt = -1.0, fel_cached_wb = -1.0;
                bool has_fel_t = false, has_fel_b = false;
                auto eval_fel_skel = [&](Scalar a, Scalar b_t, Scalar b_b) -> Scalar {
                    const Scalar a_safe = std::max<Scalar>(a, 1e-12);
                    const Scalar w_t = b_t / a_safe;
                    const Scalar w_b = b_b / a_safe;
                    if (!has_fel_t || std::abs(w_t - fel_cached_wt) > 1e-12) {
                        MG94Parameters pt = mg_base_p;
                        pt.alpha = 1.0;
                        pt.beta = w_t;
                        mg_fel_t.update(pt, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
                        V_sq_fel_t.noalias() = mg_fel_t.eigenvectors.array().square().matrix();
                        sp_fel_t.update(S, K, w_t, nullptr, settings.max_bound, csc_graph);
                        fel_cached_wt = w_t;
                        has_fel_t = true;
                    }
                    if (has_bg && (!has_fel_b || std::abs(w_b - fel_cached_wb) > 1e-12)) {
                        MG94Parameters pb = mg_base_p;
                        pb.alpha = 1.0;
                        pb.beta = w_b;
                        mg_fel_b.update(pb, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
                        V_sq_fel_b.noalias() = mg_fel_b.eigenvectors.array().square().matrix();
                        sp_fel_b.update(S, K, w_b, nullptr, settings.max_bound, csc_graph);
                        fel_cached_wb = w_b;
                        has_fel_b = true;
                    }
                    return eval_pattern_skel_lnl(
                        skp, pat, S,
                        mg_fel_t, has_bg ? mg_fel_b : mg_fel_t,
                        V_sq_fel_t, has_bg ? V_sq_fel_b : V_sq_fel_t,
                        sp_fel_t, has_bg ? sp_fel_b : sp_fel_t,
                        a_safe * s_codon * fel_to_prime_scale, has_bg, sk_ws
                    );
                };

                Scalar alpha_fel = 1.0, beta_fel = 1.0, beta_bg_fel = 0.0, fel_log_l_alt = -1e20;
                if (!has_bg) {
                    Scalar best_g = -1e20, ba = 1.0, bb = 1.0;
                    if (num_nodes > 1500) {
                        static constexpr std::array<std::pair<Scalar, Scalar>, 6> compact_grid = {{
                            {0.1, 0.1}, {1.0, 0.2}, {1.0, 1.0}, {1.0, 5.0}, {4.0, 0.5}, {10.0, 2.0}
                        }};
                        for (const auto& pt : compact_grid) {
                            const Scalar lnl = eval_fel_skel(pt.first, pt.second, pt.second);
                            if (lnl > best_g) {
                                best_g = lnl;
                                ba = pt.first;
                                bb = pt.second;
                            }
                        }
                        if (ba >= 4.0) {
                            const Scalar lnl_hi = eval_fel_skel(50.0, 0.5, 0.5);
                            if (lnl_hi > best_g) {
                                best_g = lnl_hi;
                                ba = 50.0;
                                bb = 0.5;
                            }
                        }
                    } else {
                        static constexpr std::array<std::pair<Scalar, Scalar>, 12> start_grid = {{
                            {0.01, 0.1}, {1.0, 0.1}, {1.0, 0.5}, {1.0, 1.0},
                            {1.0, 5.0}, {10.0, 0.1}, {0.01, 0.5}, {0.01, 5.0},
                            {10.0, 0.5}, {10.0, 1.0}, {10.0, 50.0}, {100.0, 1.0}
                        }};
                        for (const auto& pt : start_grid) {
                            const Scalar lnl = eval_fel_skel(pt.first, pt.second, pt.second);
                            if (lnl > best_g) {
                                best_g = lnl;
                                ba = pt.first;
                                bb = pt.second;
                            }
                        }
                    }
                    auto pt_f = NelderMead2D::minimize(
                        [&](Scalar a, Scalar b) { return -eval_fel_skel(a, b, b); },
                        ba, bb, 1e-4, 1000.0, nm_tol, fel_max_iter
                    );
                    alpha_fel = pt_f.a;
                    beta_fel = pt_f.b;
                    fel_log_l_alt = -pt_f.f;
                } else {
                    Scalar best_g = -1e20, ba = 1.0, bbt = 1.0, bbb = 1.0;
                    if (num_nodes > 1500) {
                        static constexpr std::array<std::array<Scalar, 3>, 6> compact_grid_3d = {{
                            {0.1, 0.1, 0.1}, {1.0, 0.2, 0.2}, {1.0, 1.0, 1.0},
                            {1.0, 5.0, 5.0}, {4.0, 0.5, 0.5}, {10.0, 2.0, 2.0}
                        }};
                        for (const auto& pt : compact_grid_3d) {
                            const Scalar lnl = eval_fel_skel(pt[0], pt[1], pt[2]);
                            if (lnl > best_g) {
                                best_g = lnl;
                                ba = pt[0];
                                bbt = pt[1];
                                bbb = pt[2];
                            }
                        }
                        if (ba >= 4.0) {
                            const Scalar lnl_hi = eval_fel_skel(50.0, 0.5, 0.5);
                            if (lnl_hi > best_g) {
                                best_g = lnl_hi;
                                ba = 50.0;
                                bbt = 0.5;
                                bbb = 0.5;
                            }
                        }
                    } else {
                        static constexpr std::array<std::array<Scalar, 3>, 12> start_grid_3d = {{
                            {0.01, 0.1, 0.1}, {1.0, 0.1, 0.1}, {1.0, 0.5, 0.5}, {1.0, 1.0, 1.0},
                            {1.0, 5.0, 5.0}, {10.0, 0.1, 0.1}, {0.01, 0.5, 0.5}, {0.01, 5.0, 5.0},
                            {10.0, 0.5, 0.5}, {10.0, 1.0, 1.0}, {10.0, 50.0, 50.0}, {100.0, 1.0, 1.0}
                        }};
                        for (const auto& pt : start_grid_3d) {
                            const Scalar lnl = eval_fel_skel(pt[0], pt[1], pt[2]);
                            if (lnl > best_g) {
                                best_g = lnl;
                                ba = pt[0];
                                bbt = pt[1];
                                bbb = pt[2];
                            }
                        }
                    }
                    std::array<Scalar, 3> init_alt = {ba, bbt, bbb};
                    std::array<Scalar, 3> lb_alt = {1e-4, 1e-4, 1e-4};
                    std::array<Scalar, 3> ub_alt = {1000.0, 1000.0, 1000.0};
                    auto pt_f = NelderMeadND<3>::minimize(
                        [&](const std::array<Scalar, 3>& x) { return -eval_fel_skel(x[0], x[1], x[2]); },
                        init_alt, lb_alt, ub_alt, nm_tol, fel_max_iter
                    );
                    alpha_fel = pt_f.x[0];
                    beta_fel = pt_f.x[1];
                    beta_bg_fel = pt_f.x[2];
                    fel_log_l_alt = -pt_f.f;
                }

                // Stage 6B: Skeleton Empirical Bayes S-PRIME fit
                if (beta_fel <= 1e-4) {
                    ps.alpha = alpha_fel;
                    ps.beta = beta_fel;
                    ps.beta_bg = beta_bg_fel;
                    ps.beta_is_fel_flux = true;
                    ps.omnibus_lrt = 0.0;
                    ps.omnibus_p_value = 1.0;
                    ps.lambdas.assign(K, 0.0);
                    if (use_global_prior && gamma_eb > 0.0) {
                        ps.lambdas = mu_site;
                    }
                } else {
                    Scalar pr_cached_wt = -1.0, pr_cached_wb = -1.0;
                    bool has_pr_t = false, has_pr_b = false;
                    std::fill(pr_cached_lams.begin(), pr_cached_lams.end(), 0.0);

                    auto eval_prime_skel = [&](Scalar a, Scalar b_t, Scalar b_b, const std::vector<Scalar>& lams) -> Scalar {
                        const Scalar a_safe = std::max<Scalar>(a, 1e-12);
                        const Scalar w_t = b_t / a_safe;
                        const Scalar w_b = b_b / a_safe;
                        bool lams_changed = !has_pr_t || (std::abs(w_t - pr_cached_wt) > 1e-12);
                        if (!lams_changed) {
                            for (size_t k = 0; k < K; ++k) {
                                if (std::abs(lams[k] - pr_cached_lams[k]) > 1e-12) {
                                    lams_changed = true;
                                    break;
                                }
                            }
                        }
                        if (lams_changed) {
                            if (!pm_pr.update_from_template(1.0, w_t, lams, prime_tpl, settings.max_bound)) {
                                pm_pr.update(1.0, w_t, lams, codon_prop_diffs, gtr_rates,
                                             waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code, settings.max_bound);
                            }
                            V_sq_pr_t.noalias() = pm_pr.eigenvectors.array().square().matrix();
                            sp_pr_t.update(S, K, w_t, &lams, settings.max_bound, csc_graph);
                            pr_cached_wt = w_t;
                            for (size_t k = 0; k < K; ++k) pr_cached_lams[k] = lams[k];
                            has_pr_t = true;
                        }
                        if (has_bg && (!has_pr_b || std::abs(w_b - pr_cached_wb) > 1e-12)) {
                            MG94Parameters pb = mg_base_p;
                            pb.alpha = 1.0;
                            pb.beta = w_b;
                            mg_pr_bg.update(pb, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
                            V_sq_pr_b.noalias() = mg_pr_bg.eigenvectors.array().square().matrix();
                            sp_pr_b.update(S, K, w_b, nullptr, settings.max_bound, csc_graph);
                            pr_cached_wb = w_b;
                            has_pr_b = true;
                        }
                        return eval_pattern_skel_lnl(
                            skp, pat, S,
                            pm_pr, has_bg ? mg_pr_bg : static_cast<const MG94Matrix&>(pm_pr),
                            V_sq_pr_t, has_bg ? V_sq_pr_b : V_sq_pr_t,
                            sp_pr_t, has_bg ? sp_pr_b : sp_pr_t,
                            a_safe * s_codon * fel_to_prime_scale, has_bg, sk_ws
                        );
                    };

                    auto calc_penalty = [&](const std::vector<Scalar>& lams) -> Scalar {
                        if (gamma_eb <= 0.0) return 0.0;
                        Scalar sum_sq = 0.0;
                        for (size_t k = 0; k < K; ++k) {
                            const Scalar d = lams[k] - mu_site[k];
                            sum_sq += d * d;
                        }
                        return 0.5 * gamma_eb * sum_sq;
                    };

                    const size_t ls = 2 + (has_bg ? 1 : 0);
                    const size_t alt_dim = ls + K;
                    std::vector<Scalar> lb_alt(alt_dim, -10.0), ub_alt(alt_dim, 10.0);
                    lb_alt[0] = 1e-4; ub_alt[0] = 1000.0;
                    lb_alt[1] = 1e-4; ub_alt[1] = 1000.0;
                    if (has_bg) {
                        lb_alt[2] = 1e-4; ub_alt[2] = 1000.0;
                    }

                    std::vector<std::vector<Scalar>> grid_pts;
                    std::vector<Scalar> pt_fel(alt_dim, 0.0);
                    pt_fel[0] = std::clamp<Scalar>(alpha_fel, 1e-4, 1000.0);
                    pt_fel[1] = std::clamp<Scalar>(beta_fel, 1e-4, 1000.0);
                    if (has_bg) pt_fel[2] = std::clamp<Scalar>(beta_bg_fel, 1e-4, 1000.0);
                    grid_pts.push_back(pt_fel);

                    if (global_lambdas.size() == K) {
                        std::vector<Scalar> pt_glob = pt_fel;
                        for (size_t k = 0; k < K; ++k) pt_glob[ls + k] = global_lambdas[k];
                        grid_pts.push_back(std::move(pt_glob));
                    }
                    for (size_t k = 0; k < K; ++k) {
                        const Scalar center_k = use_global_prior ? mu_site[k] : 0.0;
                        std::vector<Scalar> p_pos = pt_fel;
                        if (use_global_prior) {
                            for (size_t j = 0; j < K; ++j) p_pos[ls + j] = mu_site[j];
                        }
                        p_pos[ls + k] = std::clamp<Scalar>(center_k + 1.0, -10.0, 10.0);
                        grid_pts.push_back(std::move(p_pos));

                        std::vector<Scalar> p_neg = pt_fel;
                        if (use_global_prior) {
                            for (size_t j = 0; j < K; ++j) p_neg[ls + j] = mu_site[j];
                        }
                        p_neg[ls + k] = std::clamp<Scalar>(center_k - 1.0, -10.0, 10.0);
                        grid_pts.push_back(std::move(p_neg));
                    }

                    auto obj_alt = [&](const std::vector<Scalar>& x) -> Scalar {
                        for (size_t k = 0; k < K; ++k) lams_buf[k] = x[ls + k];
                        const Scalar lnl = eval_prime_skel(x[0], x[1], has_bg ? x[2] : 1.0, lams_buf);
                        return -(lnl - calc_penalty(lams_buf));
                    };

                    std::vector<std::vector<Scalar>> extra_pts(grid_pts.begin() + 1, grid_pts.end());
                    auto pt_alt = NelderMeadDynamic::minimize(
                        obj_alt, grid_pts[0], lb_alt, ub_alt, nm_tol, prime_max_iter, extra_pts
                    );

                    ps.alpha = pt_alt.x[0];
                    ps.beta = pt_alt.x[1];
                    ps.beta_bg = has_bg ? pt_alt.x[2] : 0.0;
                    ps.lambdas.resize(K);
                    for (size_t k = 0; k < K; ++k) ps.lambdas[k] = pt_alt.x[ls + k];

                    Scalar raw_alt_lnl = (-pt_alt.f) + calc_penalty(ps.lambdas);
                    if (raw_alt_lnl < fel_log_l_alt && !use_global_prior) {
                        raw_alt_lnl = fel_log_l_alt;
                        ps.alpha = pt_fel[0];
                        ps.beta = pt_fel[1];
                        if (has_bg) ps.beta_bg = pt_fel[2];
                        std::fill(ps.lambdas.begin(), ps.lambdas.end(), 0.0);
                    }

                    const bool valid_lrt = (raw_alt_lnl > -1e10 && fel_log_l_alt > -1e10 &&
                                            std::isfinite(raw_alt_lnl) && std::isfinite(fel_log_l_alt));
                    ps.omnibus_lrt = valid_lrt ? std::max<Scalar>(0.0, 2.0 * (raw_alt_lnl - fel_log_l_alt)) : 0.0;
                    ps.omnibus_p_value = (valid_lrt && K > 0)
                        ? stats::chi2_p_value(ps.omnibus_lrt, static_cast<Scalar>(K))
                        : 1.0;
                }

                // Stage 6C: Skeleton Inside-Outside (AncAA + Optional MSS joint edge counts)
                sk_ws.ensure_size(skel.size(), S);
                if (L_out.rows() != S || L_out.cols() < static_cast<Eigen::Index>(skel.size())) {
                    const Eigen::Index cap = std::max<Eigen::Index>(static_cast<Eigen::Index>(skel.size()), 64);
                    L_out.resize(S, cap);
                    if (use_mss) {
                        q_skel.resize(S, cap);
                    }
                } else if (use_mss && (q_skel.rows() != S || q_skel.cols() < static_cast<Eigen::Index>(skel.size()))) {
                    q_skel.resize(S, std::max<Eigen::Index>(static_cast<Eigen::Index>(skel.size()), 64));
                }
                if (prefix.cols() <= static_cast<Eigen::Index>(skp.max_deg)) {
                    const Eigen::Index dcap = static_cast<Eigen::Index>(skp.max_deg) + 1;
                    prefix.resize(S, dcap);
                    suffix.resize(S, dcap);
                }
                auto& L_in = sk_ws.L_in;
                auto& M_child = sk_ws.M_child;

                const Scalar edge_scale = fel_to_prime_scale * s_codon;
                std::fill(lams_io.begin(), lams_io.end(), 0.0);
                for (size_t k = 0; k < K && k < ps.lambdas.size(); ++k) lams_io[k] = ps.lambdas[k];
                const Scalar psi_bar_io = flux_norm.psi_bar(lams_io, codon_prop_diffs, settings.max_bound);
                const Scalar beta_flux_io = ps.beta_is_fel_flux ? ps.beta : (ps.beta * psi_bar_io);
                const Scalar a_pat = std::max<Scalar>(ps.alpha, 1e-4);
                const Scalar b_pat = std::max<Scalar>(beta_flux_io, 1e-4 * global_omega_flux) / psi_bar_io;
                const Scalar b_bg_pat = std::max<Scalar>(ps.beta_bg, 1e-4 * global_omega_flux);

                if (!pm_io_test.update_from_template(a_pat, b_pat, lams_io, prime_tpl, settings.max_bound)) {
                    pm_io_test.update(a_pat, b_pat, lams_io, codon_prop_diffs, gtr_rates,
                                      waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code, settings.max_bound);
                }
                if (has_bg) {
                    MG94Parameters pb_io = mg_base_p;
                    pb_io.alpha = a_pat;
                    pb_io.beta = b_bg_pat;
                    pm_io_bg.update(pb_io, waln.pos_nuc_frequencies, waln.codon_frequencies_f3x4, code);
                }

                for (int i = N_skel - 1; i >= 0; --i) {
                    const auto& sk = skel[static_cast<size_t>(i)];
                    const bool is_leaf = (sk.flags & 1u) != 0;
                    const bool is_test = (sk.flags & 2u) != 0;
                    if (is_leaf) {
                        if (sk.exact_st >= 0) {
                            L_in.col(i).setZero();
                            L_in(sk.exact_st, i) = 1.0;
                        } else {
                            const size_t t_idx = (sk.aux_id >= 0 && static_cast<size_t>(sk.aux_id) < pat.states.size())
                                ? static_cast<size_t>(sk.aux_id)
                                : static_cast<size_t>(-1);
                            LikelihoodEngine::init_leaf_likelihood(pat, t_idx, S, tmp_vec);
                            L_in.col(i) = tmp_vec;
                        }
                    } else {
                        prod.setOnes(S);
                        for (int32_t k = 0; k < sk.num_children; ++k) {
                            const int32_t cid = skp.child_ids[static_cast<size_t>(sk.aux_id + k)];
                            prod.array() *= M_child.col(cid).array();
                            const Scalar mx = prod.maxCoeff();
                            if (mx > 0.0 && mx < 1e-100) prod /= mx;
                        }
                        const Scalar mx = prod.maxCoeff();
                        if (mx > 0.0) prod /= mx;
                        L_in.col(i) = prod;
                    }
                    if (i > 0) {
                        const Scalar edge_bl = edge_scale * sk.gtr_bl;
                        if (edge_bl <= 0.0) {
                            M_child.col(i) = L_in.col(i);
                        } else {
                            const MG94Matrix& m = (!has_bg || is_test)
                                ? static_cast<const MG94Matrix&>(pm_io_test)
                                : pm_io_bg;
                            if (sk.exact_st >= 0 && sk.exact_st < m.V_pi.cols()) {
                                spec_tmp = m.V_pi.col(sk.exact_st);
                                spec_tmp.array() *= (m.eigenvalues * edge_bl).array().exp();
                                M_child.col(i).noalias() = (m.U_pi * spec_tmp).cwiseMax(0.0);
                            } else {
                                spec_tmp.noalias() = m.V_pi * L_in.col(i);
                                spec_tmp.array() *= (m.eigenvalues * edge_bl).array().exp();
                                M_child.col(i).noalias() = (m.U_pi * spec_tmp).cwiseMax(0.0);
                            }
                        }
                        const Scalar mx = M_child.col(i).maxCoeff();
                        if (mx > 0.0) M_child.col(i) /= mx;
                    }
                }

                L_out.col(0) = pm_io_test.pi;
                T_all.setZero(S);
                for (int i = 0; i < N_skel; ++i) {
                    const auto& sk = skel[static_cast<size_t>(i)];
                    const bool is_leaf = (sk.flags & 1u) != 0;
                    if (is_leaf || sk.num_children == 0) continue;
                    const size_t deg = static_cast<size_t>(sk.num_children);
                    prefix.col(0).setOnes();
                    suffix.col(static_cast<Eigen::Index>(deg)).setOnes();
                    for (size_t r = 0; r < deg; ++r) {
                        const int32_t cid = skp.child_ids[static_cast<size_t>(sk.aux_id) + r];
                        prefix.col(static_cast<Eigen::Index>(r + 1)).array() =
                            prefix.col(static_cast<Eigen::Index>(r)).array() * M_child.col(cid).array();
                        const Scalar mx = prefix.col(static_cast<Eigen::Index>(r + 1)).maxCoeff();
                        if (mx > 0.0) prefix.col(static_cast<Eigen::Index>(r + 1)) /= mx;
                    }
                    for (size_t r = deg; r > 0; --r) {
                        const int32_t cid = skp.child_ids[static_cast<size_t>(sk.aux_id) + (r - 1)];
                        suffix.col(static_cast<Eigen::Index>(r - 1)).array() =
                            suffix.col(static_cast<Eigen::Index>(r)).array() * M_child.col(cid).array();
                        const Scalar mx = suffix.col(static_cast<Eigen::Index>(r - 1)).maxCoeff();
                        if (mx > 0.0) suffix.col(static_cast<Eigen::Index>(r - 1)) /= mx;
                    }

                    for (size_t r = 0; r < deg; ++r) {
                        const int32_t cid = skp.child_ids[static_cast<size_t>(sk.aux_id) + r];
                        const auto& csk = skel[static_cast<size_t>(cid)];
                        cavity.array() = L_out.col(i).array() *
                                         prefix.col(static_cast<Eigen::Index>(r)).array() *
                                         suffix.col(static_cast<Eigen::Index>(r + 1)).array();
                        const Scalar mx_c = cavity.maxCoeff();
                        if (mx_c > 0.0) cavity /= mx_c;

                        const Scalar edge_bl = edge_scale * csk.gtr_bl;
                        const bool c_is_test = (csk.flags & 2u) != 0;
                        const MG94Matrix& br_m = (!has_bg || c_is_test)
                            ? static_cast<const MG94Matrix&>(pm_io_test)
                            : pm_io_bg;
                        if (edge_bl <= 0.0) {
                            L_out.col(cid) = cavity;
                        } else {
                            tmp_vec.noalias() = br_m.U_pi.transpose() * cavity;
                            tmp_vec.array() *= (br_m.eigenvalues * edge_bl).array().exp();
                            L_out.col(cid).noalias() = (br_m.V_pi.transpose() * tmp_vec).cwiseMax(0.0);
                        }
                        const Scalar mx_o = L_out.col(cid).maxCoeff();
                        if (mx_o > 0.0) L_out.col(cid) /= mx_o;

                        if (use_mss && edge_bl > 0.0) {
                            spec_tmp.noalias() = (br_m.eigenvalues * edge_bl).array().exp().matrix();
                            if (csk.exact_st >= 0) {
                                const int y = csk.exact_st;
                                const Scalar z_edge = cavity.dot(M_child.col(cid));
                                if (z_edge > 0.0) {
                                    for (int x = 0; x < S; ++x) {
                                        if (x == y) continue;
                                        const Scalar j_xy = cavity(x) * M_child(x, cid) / z_edge;
                                        if (j_xy <= 1e-12) continue;
                                        for (const auto& ast : shortest_paths[x * S + y]) {
                                            const auto& dstep = all_steps[ast.step_id];
                                            if (dstep.is_syn && dstep.syn_pair_idx >= 0) {
                                                O_syn_pair_pat(static_cast<Eigen::Index>(p), dstep.syn_pair_idx) += j_xy * ast.weight;
                                            }
                                        }
                                    }
                                }
                            } else {
                                active_y.clear();
                                for (int y = 0; y < S; ++y) {
                                    if (L_in(y, cid) > 1e-8) active_y.push_back(y);
                                }
                                if (!active_y.empty()) {
                                    Scalar denom = 0.0;
                                    std::vector<Scalar> cached_cols(active_y.size() * static_cast<size_t>(S), 0.0);
                                    for (size_t idx_y = 0; idx_y < active_y.size(); ++idx_y) {
                                        const int y = active_y[idx_y];
                                        tmp_vec = br_m.V_pi.col(y);
                                        tmp_vec.array() *= spec_tmp.array();
                                        col_y.noalias() = (br_m.U_pi * tmp_vec).cwiseMax(0.0);
                                        const Scalar liny = L_in(y, cid);
                                        for (int x = 0; x < S; ++x) {
                                            const Scalar val = col_y(x);
                                            cached_cols[idx_y * static_cast<size_t>(S) + static_cast<size_t>(x)] = val;
                                            denom += cavity(x) * val * liny;
                                        }
                                    }
                                    if (denom > 0.0) {
                                        for (size_t idx_y = 0; idx_y < active_y.size(); ++idx_y) {
                                            const int y = active_y[idx_y];
                                            const Scalar liny_inv_d = L_in(y, cid) / denom;
                                            const Scalar* cptr = cached_cols.data() + idx_y * static_cast<size_t>(S);
                                            for (int x = 0; x < S; ++x) {
                                                if (x == y) continue;
                                                const Scalar j_xy = cavity(x) * cptr[x] * liny_inv_d;
                                                if (j_xy <= 1e-12) continue;
                                                for (const auto& ast : shortest_paths[x * S + y]) {
                                                    const auto& dstep = all_steps[ast.step_id];
                                                    if (dstep.is_syn && dstep.syn_pair_idx >= 0) {
                                                        O_syn_pair_pat(static_cast<Eigen::Index>(p), dstep.syn_pair_idx) += j_xy * ast.weight;
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                // Normalized marginal node posteriors -> AncAA + optional MSS dwell times
                Vector anc_codon_accum = Vector::Zero(S);
                Scalar w_sum = 0.0;
                q_root.setZero(S);
                for (int i = 0; i < N_skel; ++i) {
                    const auto& sk = skel[static_cast<size_t>(i)];
                    const bool is_leaf = (sk.flags & 1u) != 0;
                    q_node.array() = L_out.col(i).array() * L_in.col(i).array();
                    const Scalar psum = q_node.sum();
                    if (psum > 0.0) q_node /= psum;
                    else q_node = waln.codon_frequencies_f3x4;
                    if (i == 0) q_root = q_node;
                    if (use_mss) q_skel.col(i) = q_node;

                    if (sk.anc_weight > 0.0) {
                        anc_codon_accum.noalias() += sk.anc_weight * q_node;
                        w_sum += sk.anc_weight;
                    }
                    if (is_leaf && sk.exact_st >= 0 && sk.aux_id >= 0) {
                        const auto& cc = skp.collapsed_clades[static_cast<size_t>(sk.aux_id)];
                        if (cc.collapsed_interior_anc_weight > 0.0) {
                            anc_codon_accum(sk.exact_st) += cc.collapsed_interior_anc_weight;
                            w_sum += cc.collapsed_interior_anc_weight;
                        }
                        if (use_mss) {
                            T_all(sk.exact_st) += edge_scale * (cc.sub_gtr_test + cc.sub_gtr_bg);
                        }
                    }
                    if (use_mss && i > 0) {
                        const Scalar edge_bl = edge_scale * sk.gtr_bl;
                        if (edge_bl > 0.0) {
                            T_all.noalias() += (0.5 * edge_bl) * (q_skel.col(sk.parent) + q_node);
                        }
                    }
                }

                Eigen::Index best_root_idx = 0;
                q_root.maxCoeff(&best_root_idx);
                pat_root_codon[p] = static_cast<int>(best_root_idx);

                if (w_sum > 0.0) anc_codon_accum /= w_sum;
                else anc_codon_accum = q_root;
                pat_anc_codon_probs[p] = anc_codon_accum;

                std::array<Scalar, 20> aa_p{};
                aa_p.fill(0.0);
                for (int u = 0; u < S; ++u) {
                    const int aa_idx = cod_aa_idx[static_cast<size_t>(u)];
                    if (aa_idx >= 0 && aa_idx < 20) aa_p[aa_idx] += anc_codon_accum(u);
                }
                Scalar aa_tot = 0.0;
                for (int a = 0; a < 20; ++a) aa_tot += aa_p[a];
                if (aa_tot > 0.0) {
                    for (int a = 0; a < 20; ++a) aa_p[a] /= aa_tot;
                } else {
                    aa_p = f3x4_aa_freqs;
                }
                pat_anc_aa_probs[p] = aa_p;

                if (use_mss) {
                    for (size_t sp = 0; sp < n_syn_pairs; ++sp) {
                        E_syn_pair_pat(static_cast<Eigen::Index>(p), static_cast<Eigen::Index>(sp)) =
                            a_pat * T_all.dot(q0_syn_pair_out.col(static_cast<Eigen::Index>(sp)));
                    }
                }
                pat_skels[p].release();
            }
        }

        std::vector<PatternSiteStats> site_stats(L);
        std::vector<Scalar> omnibus_p_vals(L, 1.0);
        for (size_t site = 0; site < L; ++site) {
            site_stats[site] = pat_stats[waln.site_to_pattern[site]];
            omnibus_p_vals[site] = site_stats[site].omnibus_p_value;
        }
        const std::vector<Scalar> omnibus_q_vals = stats::benjamini_hochberg_fdr(omnibus_p_vals);

        // 7. Optional Fast Pooled-Statistic MSS (only when syn_model != "None")
        Matrix syn_pair_mat = Matrix::Ones(S, S);
        Scalar mss_base_ll = 0.0, mss_ll = 0.0, mss_lrt = 0.0, mss_pval = 1.0;
        std::vector<Scalar> mss_crates(mss_nclasses, 1.0);
        if (use_mss) {
            if (mss_part.is_empirical_fixed) {
                const std::vector<Scalar> flat = mss_part.expand_to_matrix(S, mss_crates);
                for (int u = 0; u < S; ++u) {
                    for (int v = 0; v < S; ++v) syn_pair_mat(u, v) = flat[u * S + v];
                }
            } else if (mss_nclasses > 1) {
                std::vector<Scalar> pair_flux(n_syn_pairs, 0.0);
                Scalar sum_flux = 0.0;
                for (size_t p = 0; p < n_syn_pairs; ++p) {
                    const auto& sp = mss_part.pairs[p];
                    const Scalar th = r_nuc_0[sp.nuc_from][sp.nuc_to];
                    const Scalar f_uv = waln.codon_frequencies_f3x4(sp.u) * th * waln.pos_nuc_frequencies(sp.pos, sp.nuc_to);
                    const Scalar f_vu = waln.codon_frequencies_f3x4(sp.v) * th * waln.pos_nuc_frequencies(sp.pos, sp.nuc_from);
                    pair_flux[p] = f_uv + f_vu;
                    sum_flux += pair_flux[p];
                }
                if (sum_flux > 0.0) {
                    for (auto& f : pair_flux) f /= sum_flux;
                }
                std::vector<Scalar> W_k(mss_nclasses, 0.0);
                std::vector<Scalar> O_cls(mss_nclasses, 0.0);
                std::vector<Scalar> E_cls(mss_nclasses, 0.0);
                for (size_t sp = 0; sp < n_syn_pairs; ++sp) {
                    const int cid = mss_part.pairs[sp].class_id;
                    if (cid < 0 || static_cast<size_t>(cid) >= mss_nclasses) continue;
                    W_k[cid] += pair_flux[sp];
                    for (size_t pat = 0; pat < num_patterns; ++pat) {
                        const Scalar w_pat = static_cast<Scalar>(waln.patterns[pat].weight);
                        O_cls[cid] += w_pat * O_syn_pair_pat(static_cast<Eigen::Index>(pat), static_cast<Eigen::Index>(sp));
                        E_cls[cid] += w_pat * E_syn_pair_pat(static_cast<Eigen::Index>(pat), static_cast<Eigen::Index>(sp));
                    }
                }

                for (size_t k = 0; k < mss_nclasses; ++k) {
                    mss_base_ll += -E_cls[k];
                }

                const Scalar lam_syn = std::max<Scalar>(settings.syn_shrinkage, 0.0);
                struct FastMSSObj {
                    const std::vector<Scalar>& O;
                    const std::vector<Scalar>& E;
                    const std::vector<Scalar>& W;
                    Scalar lam_syn;
                    size_t K;
                    Vector best_x;
                    Scalar best_f = 1e30;

                    void decode(const Vector& x, std::vector<Scalar>& th) const {
                        th.resize(K);
                        Scalar max_x = x.maxCoeff();
                        Scalar denom = 0.0;
                        for (size_t k = 0; k < K; ++k) {
                            th[k] = std::exp(x(static_cast<Eigen::Index>(k)) - max_x);
                            denom += W[k] * th[k];
                        }
                        denom = std::max<Scalar>(denom, 1e-30);
                        for (size_t k = 0; k < K; ++k) th[k] = std::clamp<Scalar>(th[k] / denom, 1e-5, 100.0);
                    }

                    Scalar operator()(const Vector& x, Vector& grad) {
                        std::vector<Scalar> th;
                        decode(x, th);
                        Scalar nll = 0.0;
                        Scalar pen = 0.0;
                        std::vector<Scalar> g_th(K, 0.0);
                        Scalar sum_w_g = 0.0;
                        for (size_t k = 0; k < K; ++k) {
                            const Scalar lth = std::log(th[k]);
                            nll += -O[k] * lth + th[k] * E[k];
                            pen += 0.5 * lam_syn * lth * lth;
                            const Scalar gk = -O[k] + th[k] * E[k] + lam_syn * lth;
                            g_th[k] = gk;
                            sum_w_g += W[k] * th[k] * gk;
                        }
                        grad.resize(static_cast<Eigen::Index>(K));
                        for (size_t k = 0; k < K; ++k) {
                            grad(static_cast<Eigen::Index>(k)) = g_th[k] - W[k] * th[k] * sum_w_g;
                        }
                        const Scalar f_val = nll + pen;
                        if (std::isfinite(f_val) && f_val < best_f) {
                            best_f = f_val;
                            best_x = x;
                        }
                        return f_val;
                    }
                } mss_obj{O_cls, E_cls, W_k, lam_syn, mss_nclasses, Vector::Zero(static_cast<Eigen::Index>(mss_nclasses)), 1e30};

                Vector x_m = Vector::Zero(static_cast<Eigen::Index>(mss_nclasses));
                Vector lb_m = Vector::Constant(static_cast<Eigen::Index>(mss_nclasses), -8.0);
                Vector ub_m = Vector::Constant(static_cast<Eigen::Index>(mss_nclasses), 8.0);
                Vector gm(static_cast<Eigen::Index>(mss_nclasses));
                Scalar fx_m = mss_obj(x_m, gm);

                LBFGSpp::LBFGSBParam<Scalar> mp;
                mp.m = 5;
                mp.epsilon = 1e-5;
                mp.max_iterations = 80;
                LBFGSpp::LBFGSBSolver<Scalar> ms(mp);
                try {
                    ms.minimize(mss_obj, x_m, fx_m, lb_m, ub_m);
                } catch (...) {}

                mss_obj.decode(mss_obj.best_x, mss_crates);
                for (size_t k = 0; k < mss_nclasses; ++k) {
                    mss_ll += O_cls[k] * std::log(mss_crates[k]) - mss_crates[k] * E_cls[k];
                }
                mss_lrt = std::max<Scalar>(0.0, 2.0 * (mss_ll - mss_base_ll));
                mss_pval = stats::chi2_p_value(mss_lrt, static_cast<Scalar>(mss_nclasses - 1));
                const std::vector<Scalar> flat = mss_part.expand_to_matrix(S, mss_crates);
                for (int u = 0; u < S; ++u) {
                    for (int v = 0; v < S; ++v) syn_pair_mat(u, v) = flat[u * S + v];
                }
            }
        }

        return assemble_forecast_outputs(
            wtree, waln, settings, eff_branches, eff_syn_model, eff_anc_weighting, "fast",
            original_taxa_count, compressed_taxa_count, working_ref_taxon_idx, resolved_ref_name,
            gtr_rates, gtr_log_l, prime_global_log_l, prime_global_aicc, global_omega, global_lambdas,
            properties, codon_prop_diffs, syn_pair_mat,
            mss_base_ll, mss_ll, mss_lrt, mss_pval, mss_nclasses, std::move(mss_cnames), std::move(mss_crates),
            site_stats, omnibus_q_vals, pat_anc_codon_probs, pat_anc_aa_probs, pat_root_codon
        );
    }

public:
    ForecastResult run(bool show_progress = false, bool force_progress = false) {
        auto t_start = std::chrono::high_resolution_clock::now();
        const size_t L = aln.num_codons;

        if (L == 0 || aln.num_taxa < 3) {
            throw std::runtime_error("ForecastAnalyzer requires a non-empty codon alignment with at least 3 taxa.");
        }

        const std::string eff_anc_weighting = normalize_ancestral_weighting(settings.ancestral_weighting);
        const std::string requested_mode = normalize_mode(settings.mode);
        const size_t original_taxa_count = aln.num_taxa;

        LikelihoodEngine::reconcile_tree_leaf_names(tree, aln);

        // Resolve optional focal reference taxon on original alignment first so tip compression preserves it
        int orig_ref_taxon_idx = -1;
        std::string resolved_ref_name;
        if (!settings.reference_taxon.empty()) {
            auto it = aln.taxon_to_index.find(settings.reference_taxon);
            if (it != aln.taxon_to_index.end()) {
                orig_ref_taxon_idx = static_cast<int>(it->second);
                resolved_ref_name = aln.taxon_names[orig_ref_taxon_idx];
            } else {
                std::string low = settings.reference_taxon;
                std::transform(low.begin(), low.end(), low.begin(), [](unsigned char c) {
                    return static_cast<char>(std::tolower(c));
                });
                auto it_low = aln.lower_taxon_to_index.find(low);
                if (it_low != aln.lower_taxon_to_index.end()) {
                    orig_ref_taxon_idx = static_cast<int>(it_low->second);
                    resolved_ref_name = aln.taxon_names[orig_ref_taxon_idx];
                } else {
                    throw std::runtime_error("ForecastAnalyzer: reference taxon '" + settings.reference_taxon + "' not found in alignment.");
                }
            }
        }

        // Lossless bottom-up zero-mutation identical-tip contraction
        Tree working_tree;
        Alignment compressed_aln_storage;
        std::vector<int32_t> working_to_orig_stem;
        const bool did_compress = compress_identical_zero_length_tips(
            tree, aln, settings, orig_ref_taxon_idx,
            working_tree, compressed_aln_storage, working_to_orig_stem
        );
        // Per-sequence codon_masks are already stored in aln.patterns[p].ambiguous_masks; free duplicate masks
        for (auto& sq : aln.sequences) {
            std::vector<uint64_t>{}.swap(sq.codon_masks);
        }
        const Alignment& working_aln = did_compress ? compressed_aln_storage : aln;
        const size_t compressed_taxa_count = working_aln.num_taxa;

        int working_ref_taxon_idx = -1;
        if (!resolved_ref_name.empty()) {
            auto it_w = working_aln.taxon_to_index.find(resolved_ref_name);
            if (it_w != working_aln.taxon_to_index.end()) {
                working_ref_taxon_idx = static_cast<int>(it_w->second);
            }
        }

        const std::string eff_branches = resolve_effective_branches(working_tree, settings);
        const std::string eff_mode = (requested_mode == "auto")
            ? ((working_aln.num_taxa <= 1500) ? "exact" : "fast")
            : requested_mode;

        ForecastResult out;
        if (eff_mode == "fast") {
            out = run_fast_sufficient_stats_pipeline(
                working_tree, working_aln, settings, eff_branches,
                original_taxa_count, compressed_taxa_count, working_ref_taxon_idx, resolved_ref_name,
                eff_anc_weighting, did_compress ? &compressed_aln_storage : nullptr
            );
        } else {
            const auto& code = *(working_aln.code ? working_aln.code : GeneticCode::universal());
            const int S = code.num_sense_codons;

            // 2. Fit Hierarchical G+S-PRIME (GTR + MG94 + G-PRIME + FEL-SRV + EB S-PRIME)
            PRIMESettings p_settings;
            p_settings.p_value_threshold = settings.p_value_threshold;
            p_settings.stage2_p_value = settings.p_value_threshold;
            p_settings.property_set = settings.property_set;
            p_settings.custom_property_file = settings.custom_property_file;
            p_settings.shrinkage_lambda = settings.shrinkage_lambda;
            p_settings.shrinkage_prior = settings.shrinkage_prior;
            p_settings.max_bound = settings.max_bound;
            p_settings.fit_global = true;
            p_settings.compute_property_lrts = false;
            p_settings.reconstruct_ancestors = false;
            p_settings.test_branches = eff_branches;
            p_settings.test_branch_regex = settings.branch_regex;
            p_settings.test_branch_names = settings.branch_names;

            PRIMEAnalyzer prime = PRIMEAnalyzer::create_and_fit(working_tree, working_aln, p_settings);
            PRIMEResult prime_res = prime.run(nullptr, show_progress, force_progress);
            working_tree = prime.tree;

            const size_t K = prime.K;
            const Scalar global_omega = (prime.global_fit.alpha > 1e-12)
                ? (prime.global_fit.beta / prime.global_fit.alpha)
                : std::max<Scalar>(prime.base_params.beta, 0.05);
            const std::vector<Scalar> global_lambdas = (prime.global_fit.lambdas.size() == K)
                ? prime.global_fit.lambdas
                : std::vector<Scalar>(K, 0.0);

            // 3. Optional Multi-class Synonymous Substitution (MSS / SynREVCodon) symmetric codon-pair matrix
            Matrix syn_pair_mat = Matrix::Ones(S, S);
            const std::string syn_up = MSSPartition::to_upper(MSSPartition::trim(settings.syn_model));
            std::string eff_syn_model = "MG94";
            Scalar mss_base_ll = 0.0;
            Scalar mss_ll = 0.0;
            Scalar mss_lrt = 0.0;
            Scalar mss_pval = 1.0;
            size_t mss_nclasses = 1;
            std::vector<std::string> mss_cnames = {"NEUTRAL"};
            std::vector<Scalar> mss_crates = {1.0};

            if (!syn_up.empty() && syn_up != "NONE" && syn_up != "MG94" && syn_up != "UNIFORM") {
                MSSPartition part = MSSPartition::build(settings.syn_model, code);
                eff_syn_model = part.name;
                mss_nclasses = part.num_classes();
                mss_cnames = part.class_names;

                MSSAnalyzer mss(working_aln.code ? working_aln.code : GeneticCode::universal());
                MSSAnalyzer::GeneContext gctx;
                gctx.filepath = "";
                gctx.aln = working_aln;
                gctx.tree = working_tree;
                gctx.leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(gctx.tree, gctx.aln);
                gctx.gtr_params = prime.gtr_rates;
                gctx.gtr_log_l = prime.gtr_log_l;
                gctx.mg94_params = prime.base_params;
                gctx.mg94_omega = prime.base_params.beta;
                gctx.omega = prime.base_params.beta;
                gctx.tree_scaler = 1.0;

                MG94Matrix mg_base;
                mg_base.update(gctx.mg94_params, working_aln.pos_nuc_frequencies, working_aln.codon_frequencies_f3x4, code);
                gctx.mg94_scale_factor = mg_base.scale_factor;
                const Scalar mss_conv = (mg_base.scale_factor > 1e-12) ? (3.0 / mg_base.scale_factor) : 1.0;
                gctx.branch_tau.assign(gctx.tree.num_nodes(), 0.0);
                for (const auto& node : gctx.tree.nodes) {
                    if (node.id != gctx.tree.root_id) {
                        gctx.branch_tau[node.id] = node.branch_length * mss_conv;
                    }
                }
                mss.genes.push_back(std::move(gctx));

                std::vector<Scalar> init_ones(mss_nclasses, 1.0);
                std::vector<Scalar> g_scalers = {1.0};
                std::vector<Scalar> g_omegas = {prime.base_params.beta};
                mss_base_ll = mss.evaluate_composite_log_l(part, init_ones, &g_scalers, &g_omegas);

                if (part.is_empirical_fixed) {
                    mss_crates.assign(mss_nclasses, 1.0);
                    const std::vector<Scalar> flat = part.expand_to_matrix(S, mss_crates);
                    for (int u = 0; u < S; ++u) {
                        for (int v = 0; v < S; ++v) syn_pair_mat(u, v) = flat[u * S + v];
                    }
                    mss_ll = mss.evaluate_composite_log_l(part, mss_crates, &g_scalers, &g_omegas);
                } else if (mss_nclasses > 1) {
                    const Scalar pen_w = std::max<Scalar>(settings.syn_shrinkage, 0.0);
                    mss_crates.assign(mss_nclasses, 1.0);
                    mss_ll = mss.fit_partition(
                        part, MSSNormalization::Flux, mss_crates, g_scalers, g_omegas,
                        true, 4, true, pen_w
                    );
                    if (mss_ll < mss_base_ll && pen_w == 0.0) {
                        mss_crates.assign(mss_nclasses, 1.0);
                        mss_ll = mss_base_ll;
                    }
                    mss_lrt = std::max<Scalar>(0.0, 2.0 * (mss_ll - mss_base_ll));
                    mss_pval = stats::chi2_p_value(mss_lrt, static_cast<Scalar>(mss_nclasses - 1));

                    const std::vector<Scalar> flat = part.expand_to_matrix(S, mss_crates);
                    for (int u = 0; u < S; ++u) {
                        for (int v = 0; v < S; ++v) syn_pair_mat(u, v) = flat[u * S + v];
                    }
                }
            }

            std::vector<PatternSiteStats> site_stats(L);
            std::vector<Scalar> omnibus_q_vals(L, 1.0);
            for (size_t site = 0; site < L; ++site) {
                const auto& psr = prime_res.site_results[site];
                auto& ss = site_stats[site];
                ss.alpha = psr.alpha;
                ss.beta = psr.beta;
                ss.beta_bg = psr.beta_nuisance;
                ss.beta_is_fel_flux = ((psr.fel_alpha == 0.0 && psr.fel_beta == 0.0) || psr.fel_beta <= 1e-4);
                ss.omnibus_lrt = psr.omnibus_lrt;
                ss.omnibus_p_value = psr.omnibus_p_value;
                ss.lambdas.resize(K, 0.0);
                for (size_t k = 0; k < K && k < psr.properties.size(); ++k) {
                    ss.lambdas[k] = psr.properties[k].lambda;
                }
                omnibus_q_vals[site] = psr.omnibus_q_value;
            }

            // 5. Exact Inside-Outside marginal posteriors with sampling-invariant AncAA weighting
            const bool has_bg = (prime.num_background > 0 && prime.num_tested > 0);
            std::vector<Vector> pat_anc_codon_probs;
            std::vector<std::array<Scalar, 20>> pat_anc_aa_probs;
            std::vector<int> pat_root_codon;
            compute_exact_inside_outside_anc_aa(
                working_tree, working_aln, prime.gtr_rates, prime.codon_prop_diffs,
                site_stats, prime.is_test_branch, has_bg, global_omega, settings.max_bound,
                eff_anc_weighting, pat_anc_codon_probs, pat_anc_aa_probs, pat_root_codon,
                &global_lambdas
            );

            // 6. Stage 6 generator assembly
            out = assemble_forecast_outputs(
                working_tree, working_aln, settings, eff_branches, eff_syn_model, eff_anc_weighting, "exact",
                original_taxa_count, compressed_taxa_count, working_ref_taxon_idx, resolved_ref_name,
                prime.gtr_rates, prime.gtr_log_l, prime.global_fit.log_likelihood, prime.global_fit.aicc,
                global_omega, global_lambdas, prime.properties, prime.codon_prop_diffs, syn_pair_mat,
                mss_base_ll, mss_ll, mss_lrt, mss_pval, mss_nclasses, std::move(mss_cnames), std::move(mss_crates),
                site_stats, omnibus_q_vals, pat_anc_codon_probs, pat_anc_aa_probs, pat_root_codon
            );
        }

        // Write fitted codon-scaled branch lengths back onto caller's tree topology (collapsed stems = 0.0)
        for (auto& nd : tree.nodes) {
            if (nd.id != tree.root_id) {
                nd.branch_length = 0.0;
            }
        }
        for (size_t wid = 0; wid < working_tree.num_nodes(); ++wid) {
            if (static_cast<int32_t>(wid) != working_tree.root_id && wid < working_to_orig_stem.size()) {
                const int32_t oid = working_to_orig_stem[wid];
                if (oid >= 0 && static_cast<size_t>(oid) < tree.nodes.size() && oid != tree.root_id) {
                    tree.nodes[static_cast<size_t>(oid)].branch_length = working_tree.nodes[wid].branch_length;
                }
            }
        }

        auto t_end = std::chrono::high_resolution_clock::now();
        out.runtime_seconds = std::chrono::duration<Scalar>(t_end - t_start).count();
        return out;
    }
};

} // namespace hyphy::analyses
