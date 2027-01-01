#include "hyphy/analyses/expcm_optimizer.hpp"
#include "hyphy/core/likelihood.hpp"
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cmath>

namespace hyphy::analyses {

using hyphy::core::Scalar;
using hyphy::core::GeneticCode;
using hyphy::core::Preferences;
using hyphy::core::ExpCMParameters;
using hyphy::core::Tree;
using hyphy::core::Alignment;
using hyphy::core::LikelihoodEngine;

ExpCMOptimizer::ExpCMOptimizer(
    const Tree& tree,
    const Alignment& aln,
    const GeneticCode& gcode,
    const Preferences& prefs
) : tree_(tree), aln_(aln), gcode_(gcode), prefs_(prefs) {}

ExpCMParameters ExpCMOptimizer::log_to_params(const Eigen::Vector3d& log_params) {
    ExpCMParameters params;
    params.beta = std::exp(log_params(0));
    params.omega = std::exp(log_params(1));
    params.kappa = std::exp(log_params(2));
    params.phi = phi_;
    return params;
}

Eigen::Vector3d ExpCMOptimizer::params_to_log(const ExpCMParameters& params) {
    if ((params.phi.array() > 0.0).all() && std::fabs(params.phi.sum() - 1.0) < 1e-6) {
        phi_ = params.phi;
    }
    Eigen::Vector3d log_params;
    log_params(0) = std::log(std::max<Scalar>(params.beta, Scalar(1e-12)));
    log_params(1) = std::log(std::max<Scalar>(params.omega, Scalar(1e-12)));
    log_params(2) = std::log(std::max<Scalar>(params.kappa, Scalar(1e-12)));
    return log_params;
}

void ExpCMOptimizer::enforce_bounds(Eigen::Vector3d& log_params) {
    const double lo_b = (bounds_.beta_min <= 0.0) ? std::log(1e-12) : std::log(bounds_.beta_min);
    const double lo_w = (bounds_.omega_min <= 0.0) ? std::log(1e-12) : std::log(bounds_.omega_min);
    const double lo_k = (bounds_.kappa_min <= 0.0) ? std::log(1e-12) : std::log(bounds_.kappa_min);
    log_params(0) = std::clamp(log_params(0), lo_b, std::log(bounds_.beta_max));
    log_params(1) = std::clamp(log_params(1), lo_w, std::log(bounds_.omega_max));
    log_params(2) = std::clamp(log_params(2), lo_k, std::log(bounds_.kappa_max));
}

Scalar ExpCMOptimizer::evaluate_objective(const Eigen::Vector3d& log_params) {
    ExpCMParameters params = log_to_params(log_params);
    Scalar lnL = LikelihoodEngine::compute_expcm_log_likelihood(tree_, aln_, gcode_, prefs_, params);
    return -lnL;
}

Eigen::Vector3d ExpCMOptimizer::evaluate_gradient(const Eigen::Vector3d& log_params) {
    return evaluate_objective_and_gradient(log_params).second;
}

std::pair<Scalar, Eigen::Vector3d> ExpCMOptimizer::evaluate_objective_and_gradient(const Eigen::Vector3d& log_params) {
    ExpCMParameters params = log_to_params(log_params);

    auto grads = LikelihoodEngine::compute_expcm_joint_frechet_gradients(
        tree_, aln_, gcode_, prefs_, params, 1.0
    );

    Eigen::Vector3d gradient;
    gradient(0) = -grads.grad_beta * params.beta;
    gradient(1) = -grads.grad_omega * params.omega;
    gradient(2) = -grads.grad_kappa * params.kappa;

    return {-grads.log_likelihood, gradient};
}

Eigen::Vector3d ExpCMOptimizer::compute_lbfgs_direction(const Eigen::Vector3d& gradient) {
    int m = std::min(static_cast<int>(past_steps_.size()), static_cast<int>(criteria_.memory_size));

    Eigen::Vector3d q = gradient;
    std::vector<double> alphas(m);
    for (int i = m - 1; i >= 0; --i) {
        alphas[i] = rho_[i] * past_steps_[i].dot(q);
        q = q - alphas[i] * past_gradients_[i];
    }

    double gamma = 1.0;
    if (m > 0) {
        double ys = past_gradients_[m - 1].dot(past_steps_[m - 1]);
        double yy = past_gradients_[m - 1].dot(past_gradients_[m - 1]);
        if (yy > 1e-16) gamma = ys / yy;
    }

    q = gamma * q;

    for (int i = 0; i < m; ++i) {
        double beta = rho_[i] * past_gradients_[i].dot(q);
        q = q + (alphas[i] - beta) * past_steps_[i];
    }

    return -q;
}

double ExpCMOptimizer::line_search_strong_wolfe(
    const Eigen::Vector3d& direction,
    Scalar f0,
    const Eigen::Vector3d& grad0
) {
    Eigen::Vector3d dummy_params, dummy_grad;
    Scalar dummy_f = 0.0;
    bool dummy_has = false;
    return line_search_strong_wolfe_with_eval(
        direction, f0, grad0, dummy_params, dummy_f, dummy_grad, dummy_has
    );
}

double ExpCMOptimizer::line_search_strong_wolfe_with_eval(
    const Eigen::Vector3d& direction,
    Scalar f0,
    const Eigen::Vector3d& grad0,
    Eigen::Vector3d& out_params,
    Scalar& out_f,
    Eigen::Vector3d& out_grad,
    bool& out_has_eval
) {
    const double c1 = 1e-4;
    const double c2 = 0.9;
    const int max_evals = 30;
    out_has_eval = false;

    double step_size = 1.0;
    const double upper_bounds[3] = {bounds_.beta_max, bounds_.omega_max, bounds_.kappa_max};
    const double lower_bounds[3] = {bounds_.beta_min, bounds_.omega_min, bounds_.kappa_min};

    double max_step = 10.0;
    for (int i = 0; i < 3; ++i) {
        if (direction(i) > 1e-10) {
            double bound_log = std::log(upper_bounds[i]);
            double max_step_i = (bound_log - current_log_params_(i)) / direction(i);
            max_step = std::min(max_step, max_step_i * 0.90);
        } else if (direction(i) < -1e-10) {
            double bound_log = std::log(lower_bounds[i]);
            double max_step_i = (bound_log - current_log_params_(i)) / direction(i);
            max_step = std::min(max_step, max_step_i * 0.90);
        }
    }

    const double dphi0 = grad0.dot(direction);
    if (!(dphi0 < 0.0) || !(max_step > 1e-12)) {
        return 0.0;
    }

    step_size = std::min(step_size, max_step);

    Eigen::Vector3d best_params = current_log_params_;
    Scalar best_f = f0;
    Eigen::Vector3d best_grad = grad0;
    double best_step = 0.0;
    bool has_best = false;
    int evals = 0;

    auto record_if_better = [&](double a, const Eigen::Vector3d& p, Scalar f, const Eigen::Vector3d& g) {
        if (std::isfinite(f) && f <= f0 + c1 * a * dphi0 && f < best_f) {
            best_step = a;
            best_params = p;
            best_f = f;
            best_grad = g;
            has_best = true;
        }
    };

    auto zoom = [&](double alpha_lo, Scalar f_lo, double dphi_lo,
                    double alpha_hi, Scalar f_hi) -> double {
        (void)dphi_lo;
        (void)f_hi;
        for (int zi = 0; zi < 20 && evals < max_evals; ++zi) {
            if (std::fabs(alpha_hi - alpha_lo) <= 1e-12 * std::max(1.0, std::fabs(alpha_hi))) {
                break;
            }
            double alpha_j = 0.5 * (alpha_lo + alpha_hi);
            Eigen::Vector3d x_j = current_log_params_ + alpha_j * direction;
            enforce_bounds(x_j);
            auto [f_j, g_j] = evaluate_objective_and_gradient(x_j);
            ++evals;
            record_if_better(alpha_j, x_j, f_j, g_j);

            if (!std::isfinite(f_j) || f_j > f0 + c1 * alpha_j * dphi0 || f_j >= f_lo) {
                alpha_hi = alpha_j;
                f_hi = f_j;
            } else {
                double dphi_j = g_j.dot(direction);
                if (std::fabs(dphi_j) <= c2 * std::fabs(dphi0)) {
                    out_params = x_j;
                    out_f = f_j;
                    out_grad = g_j;
                    out_has_eval = true;
                    return alpha_j;
                }
                if (dphi_j * (alpha_hi - alpha_lo) >= 0.0) {
                    alpha_hi = alpha_lo;
                    f_hi = f_lo;
                }
                alpha_lo = alpha_j;
                f_lo = f_j;
                dphi_lo = dphi_j;
            }
        }
        if (has_best) {
            out_params = best_params;
            out_f = best_f;
            out_grad = best_grad;
            out_has_eval = true;
            return best_step;
        }
        return 0.0;
    };

    // Nocedal-Wright Algorithm 3.5 bracketing phase
    double alpha_prev = 0.0;
    Scalar f_prev = f0;
    double dphi_prev = dphi0;

    for (int i = 0; i < max_evals && evals < max_evals; ++i) {
        Eigen::Vector3d new_params = current_log_params_ + step_size * direction;
        enforce_bounds(new_params);
        if ((new_params - current_log_params_).cwiseAbs().maxCoeff() == 0.0) {
            break;
        }

        auto [f_new, grad_new] = evaluate_objective_and_gradient(new_params);
        ++evals;
        record_if_better(step_size, new_params, f_new, grad_new);

        if (!std::isfinite(f_new) || f_new > f0 + c1 * step_size * dphi0 || (i > 0 && f_new >= f_prev)) {
            return zoom(alpha_prev, f_prev, dphi_prev, step_size, f_new);
        }

        double dphi_new = grad_new.dot(direction);
        if (std::fabs(dphi_new) <= c2 * std::fabs(dphi0)) {
            out_params = new_params;
            out_f = f_new;
            out_grad = grad_new;
            out_has_eval = true;
            return step_size;
        }

        if (dphi_new >= 0.0) {
            return zoom(step_size, f_new, dphi_new, alpha_prev, f_prev);
        }

        if (step_size >= max_step - 1e-12) {
            break;
        }

        alpha_prev = step_size;
        f_prev = f_new;
        dphi_prev = dphi_new;
        step_size = std::min(2.0 * step_size, max_step);
    }

    if (has_best) {
        out_params = best_params;
        out_f = best_f;
        out_grad = best_grad;
        out_has_eval = true;
        return best_step;
    }

    return 0.0;
}

void ExpCMOptimizer::update_lbfgs_state(
    const Eigen::Vector3d& s,
    const Eigen::Vector3d& y
) {
    double sy = s.dot(y);

    if (sy <= 1e-16) {
        return;
    }

    if (past_steps_.size() >= criteria_.memory_size) {
        past_steps_.erase(past_steps_.begin());
        past_gradients_.erase(past_gradients_.begin());
        rho_.erase(rho_.begin());
    }

    past_steps_.push_back(s);
    past_gradients_.push_back(y);
    rho_.push_back(1.0 / sy);
}

ExpCMOptimizer::Result ExpCMOptimizer::optimize(
    const ExpCMParameters& initial_params,
    const Bounds& bounds,
    const ConvergenceCriteria& criteria
) {
    bounds_ = bounds;
    criteria_ = criteria;
    past_steps_.clear();
    past_gradients_.clear();
    rho_.clear();

    if ((initial_params.phi.array() > 0.0).all() && std::fabs(initial_params.phi.sum() - 1.0) < 1e-6) {
        phi_ = initial_params.phi;
    }

    Result result;
    result.likelihood_history.clear();
    result.gradient_magnitude_history.clear();

    current_log_params_ = params_to_log(initial_params);
    enforce_bounds(current_log_params_);

    std::tie(current_likelihood_, current_gradient_) = evaluate_objective_and_gradient(current_log_params_);

    std::cout << "L-BFGS Optimization Starting\n";
    std::cout << "Initial parameters: β=" << std::exp(current_log_params_(0))
              << ", ω=" << std::exp(current_log_params_(1))
              << ", κ=" << std::exp(current_log_params_(2)) << "\n";
    std::cout << "Initial objective (negative ln L): " << current_likelihood_ << "\n";
    std::cout << std::string(80, '-') << "\n";

    for (size_t iteration = 0; iteration < criteria_.max_iterations; ++iteration) {
        Eigen::Vector3d direction = compute_lbfgs_direction(current_gradient_);

        Eigen::Vector3d ls_params;
        Scalar ls_f = 0.0;
        Eigen::Vector3d ls_grad;
        bool ls_has_eval = false;
        double step_size = line_search_strong_wolfe_with_eval(
            direction, current_likelihood_, current_gradient_,
            ls_params, ls_f, ls_grad, ls_has_eval
        );

        // If L-BFGS direction failed to yield a decreasing step, reset history and try steepest descent once.
        if ((step_size <= 0.0 || !ls_has_eval) && !past_steps_.empty()) {
            past_steps_.clear();
            past_gradients_.clear();
            rho_.clear();
            direction = -current_gradient_;
            step_size = line_search_strong_wolfe_with_eval(
                direction, current_likelihood_, current_gradient_,
                ls_params, ls_f, ls_grad, ls_has_eval
            );
        }

        if (step_size <= 0.0 || !ls_has_eval || !std::isfinite(ls_f) || ls_f >= current_likelihood_) {
            result.convergence_reason = "Line search could not find a decreasing step";
            result.iterations = iteration + 1;
            std::cout << "\n✓ Converged: " << result.convergence_reason << "\n";
            break;
        }

        Eigen::Vector3d new_log_params = ls_params;
        Scalar new_likelihood = ls_f;
        Eigen::Vector3d new_gradient = ls_grad;

        Eigen::Vector3d s = new_log_params - current_log_params_;
        Eigen::Vector3d y = new_gradient - current_gradient_;
        update_lbfgs_state(s, y);

        result.likelihood_history.push_back(-new_likelihood);
        double grad_magnitude = new_gradient.norm();
        result.gradient_magnitude_history.push_back(grad_magnitude);

        if (iteration % 10 == 0 || iteration == 0) {
            std::cout << "Iter " << std::setw(4) << iteration
                      << ": ln L = " << std::setw(10) << -new_likelihood
                      << ", ||grad|| = " << std::setw(12) << grad_magnitude
                      << ", β=" << std::setw(8) << std::exp(new_log_params(0))
                      << ", ω=" << std::setw(8) << std::exp(new_log_params(1))
                      << ", κ=" << std::setw(8) << std::exp(new_log_params(2)) << "\n";
        }

        double grad_norm = new_gradient.norm();
        if (grad_norm < criteria_.gradient_tolerance) {
            current_log_params_ = new_log_params;
            current_likelihood_ = new_likelihood;
            current_gradient_ = new_gradient;
            result.convergence_reason = "Gradient norm below tolerance";
            result.iterations = iteration + 1;
            std::cout << "\n✓ Converged: " << result.convergence_reason << "\n";
            break;
        }

        double relative_change = std::fabs(current_likelihood_ - new_likelihood) / (std::fabs(current_likelihood_) + 1e-10);
        if (relative_change < criteria_.relative_tol) {
            current_log_params_ = new_log_params;
            current_likelihood_ = new_likelihood;
            current_gradient_ = new_gradient;
            result.convergence_reason = "Relative change below tolerance";
            result.iterations = iteration + 1;
            std::cout << "\n✓ Converged: " << result.convergence_reason << "\n";
            break;
        }

        current_log_params_ = new_log_params;
        current_likelihood_ = new_likelihood;
        current_gradient_ = new_gradient;
    }

    result.optimal_params = current_log_params_;
    result.optimal_likelihood = -current_likelihood_;

    if (result.iterations == 0) {
        result.convergence_reason = "Max iterations reached";
        result.iterations = criteria_.max_iterations;
    }

    std::cout << std::string(80, '-') << "\n";
    std::cout << "Final parameters: β=" << std::setw(10) << std::exp(current_log_params_(0))
              << ", ω=" << std::setw(10) << std::exp(current_log_params_(1))
              << ", κ=" << std::setw(10) << std::exp(current_log_params_(2)) << "\n";
    std::cout << "Final objective (ln L): " << std::setw(12) << -current_likelihood_ << "\n";
    std::cout << "Final gradient norm: " << std::setw(12) << current_gradient_.norm() << "\n";
    std::cout << "Converged in " << result.iterations << " iterations\n";

    return result;
}

} // namespace hyphy::analyses
