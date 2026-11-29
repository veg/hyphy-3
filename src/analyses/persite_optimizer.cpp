#include "hyphy/analyses/persite_optimizer.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/stats.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <utility>

namespace hyphy::analyses {

using hyphy::core::Scalar;
using hyphy::core::GeneticCode;
using hyphy::core::Preferences;
using hyphy::core::ExpCMParameters;
using hyphy::core::ExpCMQMatrix;
using hyphy::core::ExpCMFMatrix;
using hyphy::core::ExpCMSiteEigen;
using hyphy::core::ExpCMCodeStructure;
using hyphy::core::Matrix61Codon;
using hyphy::core::Vector61Codon;
using hyphy::core::Matrix;
using hyphy::core::Vector;
using hyphy::core::Tree;
using hyphy::core::Alignment;
using hyphy::core::Vector4;
using hyphy::core::LikelihoodEngine;

namespace {

struct SiteOmegaEvaluator {
    const Tree& tree;
    const Alignment& aln;
    const ExpCMCodeStructure& topo;
    const std::vector<size_t>& leaf_to_taxon;
    size_t pattern_idx = 0;

    Vector61Codon pi_site;
    Vector61Codon sqrt_pi;
    Vector61Codon inv_sqrt_pi;
    Matrix61Codon::Base S_syn;
    Matrix61Codon::Base S_nonsyn;
    Matrix61Codon P_syn;
    Matrix61Codon P_nonsyn;
    bool matrices_reversible = true;

    Scalar cached_omega = -1.0;
    ExpCMSiteEigen site_eigen;
    LikelihoodEngine::ExpCMSiteEvalWorkspace ws;

    SiteOmegaEvaluator(
        const Tree& t,
        const Alignment& a,
        const GeneticCode& gcode,
        const ExpCMCodeStructure& cp,
        const Matrix61Codon& Q,
        const Preferences& prefs,
        size_t site,
        double beta,
        const Vector4& phi,
        const std::vector<size_t>& l2t
    ) : tree(t), aln(a), topo(cp), leaf_to_taxon(l2t), pattern_idx(a.site_to_pattern[site]) {
        (void)gcode;
        const int N = topo.N;
        if (site >= prefs.num_sites()) {
            throw std::out_of_range("Site index " + std::to_string(site) +
                                   " exceeds num_sites " + std::to_string(prefs.num_sites()));
        }

        // Precompute stationary distribution p_r(beta, phi) and F_unit(beta, omega = 1) once per site
        Scalar pi_beta_aa[20];
        Scalar F_unit_aa[20][20];
        for (int a_i = 0; a_i < 20; ++a_i) {
            pi_beta_aa[a_i] = std::pow(prefs.at(site, static_cast<size_t>(a_i)), beta);
        }
        for (int ax = 0; ax < 20; ++ax) {
            F_unit_aa[ax][ax] = 1.0;
            for (int ay = 0; ay < 20; ++ay) {
                if (ax == ay) continue;
                Scalar ratio_beta = pi_beta_aa[ax] / pi_beta_aa[ay];
                if (std::fabs(1.0 - ratio_beta) < hyphy::core::EXPCM_ALMOST_ZERO) {
                    F_unit_aa[ax][ay] = 1.0;
                } else {
                    Scalar ln_ratio_beta = std::log(ratio_beta);
                    F_unit_aa[ax][ay] = -ln_ratio_beta / (1.0 - ratio_beta);
                }
            }
        }

        pi_site = Vector61Codon::Zero(N);
        Scalar Z = 0.0;
        for (int x = 0; x < N; ++x) {
            int8_t ax = topo.codon_aa_idx[static_cast<size_t>(x)];
            Scalar pb = (ax >= 0) ? pi_beta_aa[ax] : std::pow(prefs.at(site, topo.sense_codon_aa[static_cast<size_t>(x)]), beta);
            const auto& nucs = topo.codon_nucs[static_cast<size_t>(x)];
            Scalar nuc_freq = phi(nucs[0]) * phi(nucs[1]) * phi(nucs[2]);
            pi_site(x) = pb * nuc_freq;
            Z += pi_site(x);
        }
        if (Z > 0.0) {
            pi_site /= Z;
        }

        sqrt_pi.resize(N);
        inv_sqrt_pi.resize(N);
        for (int i = 0; i < N; ++i) {
            Scalar p = std::max(pi_site(i), Scalar(1e-30));
            sqrt_pi(i) = std::sqrt(p);
            inv_sqrt_pi(i) = 1.0 / sqrt_pi(i);
        }

        // Exact linear splitting P_r(omega) = P_syn + omega * P_nonsyn
        // and reversible similarity transform S_r(omega) = S_syn + omega * S_nonsyn
        S_syn = Matrix61Codon::Base::Zero(N, N);
        S_nonsyn = Matrix61Codon::Base::Zero(N, N);
        Vector61Codon diag_syn = Vector61Codon::Zero(N);
        Vector61Codon diag_nonsyn = Vector61Codon::Zero(N);

        for (const auto& e : topo.edges) {
            const Scalar q_xy = Q(e.x, e.y);
            if (e.is_syn) {
                S_syn(e.x, e.y) = sqrt_pi(e.x) * q_xy * inv_sqrt_pi(e.y);
                diag_syn(e.x) -= q_xy;
            } else {
                Scalar f_u = 1.0;
                if (e.aa_x >= 0 && e.aa_y >= 0) {
                    f_u = F_unit_aa[e.aa_x][e.aa_y];
                } else {
                    Scalar rb = std::pow(prefs.at(site, topo.sense_codon_aa[static_cast<size_t>(e.x)]) /
                                         prefs.at(site, topo.sense_codon_aa[static_cast<size_t>(e.y)]), beta);
                    f_u = (std::fabs(1.0 - rb) < hyphy::core::EXPCM_ALMOST_ZERO) ? 1.0 : (-std::log(rb) / (1.0 - rb));
                }
                const Scalar rate_u = f_u * q_xy;
                S_nonsyn(e.x, e.y) = sqrt_pi(e.x) * rate_u * inv_sqrt_pi(e.y);
                diag_nonsyn(e.x) -= rate_u;
            }
        }
        S_syn.diagonal() = diag_syn;
        S_nonsyn.diagonal() = diag_nonsyn;

        const Scalar asym_syn = (S_syn - S_syn.transpose()).cwiseAbs().maxCoeff();
        const Scalar asym_non = (S_nonsyn - S_nonsyn.transpose()).cwiseAbs().maxCoeff();
        const Scalar sc_syn = std::max<Scalar>(1.0, S_syn.cwiseAbs().maxCoeff());
        const Scalar sc_non = std::max<Scalar>(1.0, S_nonsyn.cwiseAbs().maxCoeff());
        if (asym_syn > Scalar(1e-7) * sc_syn || asym_non > Scalar(1e-7) * sc_non) {
            matrices_reversible = false;
            P_syn = Matrix61Codon::Zero(N, N);
            P_nonsyn = Matrix61Codon::Zero(N, N);
            for (const auto& e : topo.edges) {
                const Scalar q_xy = Q(e.x, e.y);
                if (e.is_syn) {
                    P_syn(e.x, e.y) = q_xy;
                } else {
                    Scalar f_u = (e.aa_x >= 0 && e.aa_y >= 0) ? F_unit_aa[e.aa_x][e.aa_y] : Scalar(1.0);
                    P_nonsyn(e.x, e.y) = f_u * q_xy;
                }
            }
            P_syn.diagonal() = diag_syn;
            P_nonsyn.diagonal() = diag_nonsyn;
        } else {
            matrices_reversible = true;
            S_syn = 0.5 * (S_syn + S_syn.transpose());
            S_nonsyn = 0.5 * (S_nonsyn + S_nonsyn.transpose());
        }

        ws.init(t.num_nodes(), t.bridges.size(), N);
    }

    void prepare_omega(double omega) {
        if (omega <= 0.0 || omega > 100.0) {
            throw std::invalid_argument("omega must be in (0, 100]");
        }
        if (std::abs(omega - cached_omega) <= 1e-14) {
            return;
        }
        cached_omega = omega;
        if (matrices_reversible) {
            Matrix61Codon::Base S_mat(topo.N, topo.N);
            S_mat.noalias() = S_syn + omega * S_nonsyn;
            site_eigen.decompose_symmetric(S_mat, pi_site, sqrt_pi, inv_sqrt_pi);
        } else {
            Matrix61Codon P = P_syn + omega * P_nonsyn;
            site_eigen.decompose(P, pi_site);
        }
    }

    double eval(double omega, double mu = 1.0) {
        prepare_omega(omega);
        return static_cast<double>(LikelihoodEngine::eval_expcm_pattern_from_eigen(
            tree, aln.patterns[pattern_idx], leaf_to_taxon, site_eigen, topo.N, mu, ws
        ));
    }
};

PersiteOptimizer::SiteResult optimize_site_with_precomp(
    const Tree& tree,
    const Alignment& aln,
    const GeneticCode& gcode,
    const ExpCMCodeStructure& topo,
    const Matrix61Codon& Q,
    const Preferences& prefs,
    size_t site,
    double beta_fixed,
    const Vector4& phi,
    const std::vector<size_t>& leaf_to_taxon,
    const double* omega_grid,
    size_t omega_grid_size
) {
    PersiteOptimizer::SiteResult result;
    result.site_id = site;

    SiteOmegaEvaluator ev(tree, aln, gcode, topo, Q, prefs, site, beta_fixed, phi, leaf_to_taxon);

    // Null hypothesis: ω = 1.0, with fixed μ = 1.0
    result.lnl_null = ev.eval(1.0, 1.0);

    // 1. Coarse 20-point grid search for best ω (reusing lnl_null at ω = 1.0)
    double best_lnl = result.lnl_null;
    double best_omega = 1.0;
    size_t best_idx = 12;

    for (size_t i = 0; i < omega_grid_size; ++i) {
        double omega = omega_grid[i];
        double lnl = (std::abs(omega - 1.0) < 1e-15) ? result.lnl_null : ev.eval(omega, 1.0);

        if (lnl > best_lnl + 1e-12) {
            best_lnl = lnl;
            best_omega = omega;
            best_idx = i;
        }
    }

    // 2. Continuous golden-section polish in log(ω) around the best grid point
    if (best_lnl > result.lnl_null + 1e-9) {
        double omega_low = (best_idx > 0) ? omega_grid[best_idx - 1] : omega_grid[0];
        double omega_high = (best_idx + 1 < omega_grid_size) ? omega_grid[best_idx + 1] : omega_grid[omega_grid_size - 1];

        const double inv_phi = (std::sqrt(5.0) - 1.0) * 0.5;
        double a = std::log(omega_low);
        double b = std::log(omega_high);
        double c = b - inv_phi * (b - a);
        double d = a + inv_phi * (b - a);

        double fc = ev.eval(std::exp(c), 1.0);
        double fd = ev.eval(std::exp(d), 1.0);

        for (int iter = 0; iter < 16; ++iter) {
            if (fc > fd) {
                b = d;
                d = c;
                fd = fc;
                c = b - inv_phi * (b - a);
                fc = ev.eval(std::exp(c), 1.0);
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + inv_phi * (b - a);
                fd = ev.eval(std::exp(d), 1.0);
            }
        }

        double polished_omega = std::clamp(std::exp(0.5 * (a + b)), omega_grid[0], omega_grid[omega_grid_size - 1]);
        double polished_lnl = ev.eval(polished_omega, 1.0);
        if (polished_lnl > best_lnl) {
            best_lnl = polished_lnl;
            best_omega = polished_omega;
        }
    }

    result.lnl_alt = best_lnl;
    result.omega_mle = best_omega;

    result.test_statistic = 2.0 * (result.lnl_alt - result.lnl_null);
    if (result.test_statistic < 0.0) result.test_statistic = 0.0;

    result.p_value = static_cast<double>(hyphy::core::stats::chi2_p_value(
        static_cast<Scalar>(result.test_statistic), static_cast<Scalar>(1)
    ));

    return result;
}

} // namespace

double PersiteOptimizer::compute_site_likelihood(
    const Tree& tree,
    const Alignment& aln,
    const GeneticCode& gcode,
    const Preferences& prefs,
    size_t site,
    double beta,
    double mu,
    double omega,
    double kappa,
    const Vector4& phi
) {
    // μ_r (mu) scales the site-specific rate (i.e. branch_scale = mu), NOT kappa * mu!
    ExpCMParameters params;
    params.beta = beta;
    params.omega = omega;
    params.kappa = kappa;
    params.phi = phi;

    Scalar lnl = LikelihoodEngine::compute_expcm_site_log_likelihood(
        tree, aln, gcode, prefs, site, params, mu
    );

    return static_cast<double>(lnl);
}

std::pair<double, double> PersiteOptimizer::optimize_mu_for_omega(
    const Tree& tree,
    const Alignment& aln,
    const GeneticCode& gcode,
    const Preferences& prefs,
    size_t site,
    double beta,
    double kappa,
    double omega,
    const Vector4& phi
) {
    ExpCMParameters base_p;
    base_p.beta = beta;
    base_p.omega = omega;
    base_p.kappa = kappa;
    base_p.phi = phi;
    base_p.validate();

    auto leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    const auto& topo = ExpCMCodeStructure::get(gcode);
    ExpCMQMatrix Q_matrix;
    Q_matrix.build(gcode, base_p);

    // Eigendecompose P_r(omega) ONCE; mu only scales branch lengths
    SiteOmegaEvaluator ev(tree, aln, gcode, topo, Q_matrix.Q, prefs, site, beta, phi, leaf_to_taxon);
    ev.prepare_omega(omega);

    // Golden-section search over log(mu) in [log(0.01), log(20.0)]
    const double inv_phi = (std::sqrt(5.0) - 1.0) * 0.5;
    double a = std::log(0.01);
    double b = std::log(20.0);
    double c = b - inv_phi * (b - a);
    double d = a + inv_phi * (b - a);

    double fc = ev.eval(omega, std::exp(c));
    double fd = ev.eval(omega, std::exp(d));

    for (int iter = 0; iter < 15; ++iter) {
        if (fc > fd) {
            b = d;
            d = c;
            fd = fc;
            c = b - inv_phi * (b - a);
            fc = ev.eval(omega, std::exp(c));
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + inv_phi * (b - a);
            fd = ev.eval(omega, std::exp(d));
        }
    }

    double best_mu = std::exp(0.5 * (a + b));
    double best_lnl = ev.eval(omega, best_mu);
    double lnl_unit = ev.eval(omega, 1.0);
    if (lnl_unit >= best_lnl) {
        return {1.0, lnl_unit};
    }
    return {best_mu, best_lnl};
}

double PersiteOptimizer::chi2_pvalue(double x, int df) {
    return static_cast<double>(hyphy::core::stats::chi2_p_value(static_cast<Scalar>(x), static_cast<Scalar>(df)));
}

PersiteOptimizer::SiteResult PersiteOptimizer::optimize_site_omega_grid(
    const Tree& tree,
    const Alignment& aln,
    const GeneticCode& gcode,
    const Preferences& prefs,
    size_t site,
    double beta_fixed,
    double kappa_fixed,
    const Vector4& phi
) {
    ExpCMParameters base_p;
    base_p.beta = beta_fixed;
    base_p.omega = 1.0;
    base_p.kappa = kappa_fixed;
    base_p.phi = phi;
    base_p.validate();

    auto leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    const auto& topo = ExpCMCodeStructure::get(gcode);
    ExpCMQMatrix Q_matrix;
    Q_matrix.build(gcode, base_p);

    return optimize_site_with_precomp(
        tree, aln, gcode, topo, Q_matrix.Q, prefs, site, beta_fixed, phi, leaf_to_taxon,
        OMEGA_GRID, OMEGA_GRID_SIZE
    );
}

PersiteOptimizer::SiteResult PersiteOptimizer::optimize_site_omega_1d(
    const Tree& tree,
    const Alignment& aln,
    const GeneticCode& gcode,
    const Preferences& prefs,
    size_t site,
    double beta_fixed,
    double kappa_fixed,
    const Vector4& phi
) {
    return optimize_site_omega_grid(
        tree, aln, gcode, prefs, site,
        beta_fixed, kappa_fixed, phi
    );
}

std::vector<PersiteOptimizer::SiteResult> PersiteOptimizer::optimize_all_sites(
    const Tree& tree,
    const Alignment& aln,
    const GeneticCode& gcode,
    const Preferences& prefs,
    double beta_fixed,
    double kappa_fixed,
    const Vector4& phi
) {
    ExpCMParameters base_p;
    base_p.beta = beta_fixed;
    base_p.omega = 1.0;
    base_p.kappa = kappa_fixed;
    base_p.phi = phi;
    base_p.validate();

    size_t num_sites = prefs.num_sites();
    std::vector<SiteResult> results(num_sites);
    auto leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    ExpCMQMatrix Q_matrix;
    Q_matrix.build(gcode, base_p);

    int n_threads = LikelihoodEngine::optimal_omp_threads(num_sites, 8);
    (void)n_threads;

    #pragma omp parallel for schedule(dynamic, 4) num_threads(n_threads)
    for (size_t site = 0; site < num_sites; ++site) {
        const auto& topo = ExpCMCodeStructure::get(gcode);
        results[site] = optimize_site_with_precomp(
            tree, aln, gcode, topo, Q_matrix.Q, prefs, site, beta_fixed, phi, leaf_to_taxon,
            OMEGA_GRID, OMEGA_GRID_SIZE
        );
    }

    return results;
}

void PersiteOptimizer::apply_fdr_correction(
    std::vector<SiteResult>& results,
    double alpha
) {
    (void)alpha;
    if (results.empty()) return;

    std::vector<size_t> up_indices, down_indices;

    for (size_t i = 0; i < results.size(); ++i) {
        if (results[i].omega_mle > 1.0) {
            up_indices.push_back(i);
        } else if (results[i].omega_mle < 1.0) {
            down_indices.push_back(i);
        }
        results[i].q_value = 1.0;
    }

    auto apply_bh_to_group = [&](const std::vector<size_t>& group_indices) {
        if (group_indices.empty()) return;

        size_t m = group_indices.size();

        std::vector<size_t> sorted_indices = group_indices;
        std::sort(sorted_indices.begin(), sorted_indices.end(),
            [&results](size_t a, size_t b) {
                double pa = std::isfinite(results[a].p_value) ? results[a].p_value : 1.0;
                double pb = std::isfinite(results[b].p_value) ? results[b].p_value : 1.0;
                return pa < pb;
            });

        double min_q = 1.0;
        for (int i = static_cast<int>(m) - 1; i >= 0; --i) {
            double p = std::isfinite(results[sorted_indices[i]].p_value)
                ? std::clamp(results[sorted_indices[i]].p_value, 0.0, 1.0)
                : 1.0;
            double q_candidate = p * static_cast<double>(m) / static_cast<double>(i + 1);
            min_q = std::clamp(std::min(min_q, q_candidate), 0.0, 1.0);
            results[sorted_indices[i]].q_value = min_q;
        }
    };

    apply_bh_to_group(up_indices);
    apply_bh_to_group(down_indices);
}

void PersiteOptimizer::write_omegabysite_file(
    const std::vector<SiteResult>& results,
    const std::string& filename,
    bool use_1based
) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Cannot open file: " + filename);
    }

    file << "site\tomega\tP\tdLnL\tQ\n";

    for (size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        int site_index = use_1based ? static_cast<int>(r.site_id + 1) : static_cast<int>(r.site_id);
        double dlnl = r.lnl_alt - r.lnl_null;

        file << site_index << "\t"
             << std::fixed << std::setprecision(6) << r.omega_mle << "\t"
             << std::scientific << std::setprecision(6) << r.p_value << "\t"
             << std::fixed << std::setprecision(6) << dlnl << "\t"
             << std::scientific << std::setprecision(6) << r.q_value << "\n";
    }

    file.close();
    if (file.fail()) {
        throw std::runtime_error("Failed to write output file: " + filename);
    }
}

} // namespace hyphy::analyses
