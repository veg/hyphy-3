#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/console.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "nlohmann/json.hpp"

#include <vector>
#include <cmath>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <limits>
#include <unordered_map>
#include <memory>
#include <random>
#include <chrono>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

enum class FUBARMethod {
    VariationalBayes,  // 0-th order Variational Bayes (VB0, recommended default)
    CollapsedGibbs,    // Collapsed Gibbs sampler (CG)
    MetropolisHastings // Full Metropolis-Hastings MCMC (MH)
};

inline std::string fubar_method_to_string(FUBARMethod m) {
    switch (m) {
        case FUBARMethod::VariationalBayes: return "Variational-Bayes";
        case FUBARMethod::CollapsedGibbs: return "Collapsed-Gibbs";
        case FUBARMethod::MetropolisHastings: return "Metropolis-Hastings";
    }
    return "Variational-Bayes";
}

inline FUBARMethod string_to_fubar_method(const std::string& str) {
    std::string s = str;
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    if (s == "variational-bayes" || s == "variational_bayes" || s == "vb" || s == "vb0") {
        return FUBARMethod::VariationalBayes;
    }
    if (s == "collapsed-gibbs" || s == "collapsed_gibbs" || s == "cg" || s == "gibbs") {
        return FUBARMethod::CollapsedGibbs;
    }
    if (s == "metropolis-hastings" || s == "metropolis_hastings" || s == "mh" || s == "mcmc") {
        return FUBARMethod::MetropolisHastings;
    }
    throw std::invalid_argument("Unknown FUBAR method: '" + str + "' (expected VB0, CG, or MH)");
}

inline std::string format_float_val(Scalar val, int prec = 3) {
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(prec) << val;
    return ss.str();
}

struct FUBARSettings {
    int grid_points = 20;                     // Points per dimension (total G = D^2 = 400)
    FUBARMethod method = FUBARMethod::VariationalBayes;
    Scalar concentration = 0.5;              // Dirichlet prior hyperparameter alpha
    Scalar posterior_threshold = 0.9;         // Posterior cutoff for selection calls
    bool non_zero = false;                   // Enforce non-zero synonymous rate (min 1e-3)
    std::string tree_scaling = "grid";       // "grid" (default, HyPhy 2.5 standard) or "mg94"
    
    // MCMC settings
    int mcmc_chains = 5;
    int64_t mcmc_chain_length = 2000000;
    int64_t mcmc_burn_in = 1000000;
    int64_t mcmc_samples = 100;
    
    // Variational Bayes settings
    Scalar vb_tolerance = 1e-8;
    int vb_max_steps = 100000;
};

// Portable RNG distribution helpers built directly on std::mt19937_64 (F-073)
// Guarantees bit-identical trajectories across libstdc++ and libc++.
inline double portable_uniform01(std::mt19937_64& rng) {
    return static_cast<double>(rng() >> 11) * (1.0 / 9007199254740992.0);
}

inline size_t portable_uniform_int(std::mt19937_64& rng, size_t n) {
    if (n <= 1) return 0;
    uint64_t limit = std::numeric_limits<uint64_t>::max() - (std::numeric_limits<uint64_t>::max() % n);
    uint64_t r;
    do {
        r = rng();
    } while (r >= limit);
    return static_cast<size_t>(r % n);
}

inline double portable_standard_normal(std::mt19937_64& rng) {
    double u1, u2, s;
    do {
        u1 = 2.0 * portable_uniform01(rng) - 1.0;
        u2 = 2.0 * portable_uniform01(rng) - 1.0;
        s = u1 * u1 + u2 * u2;
    } while (s >= 1.0 || s <= 1e-300);
    return u1 * std::sqrt(-2.0 * std::log(s) / s);
}

inline Scalar portable_gamma(std::mt19937_64& rng, Scalar alpha) {
    if (alpha <= 0.0) return 0.0;
    if (alpha < 1.0) {
        double u = std::max(1e-300, portable_uniform01(rng));
        return portable_gamma(rng, alpha + 1.0) * std::pow(u, 1.0 / alpha);
    }
    // Marsaglia and Tsang (2000) for alpha >= 1
    double d = alpha - 1.0 / 3.0;
    double c = 1.0 / std::sqrt(9.0 * d);
    for (;;) {
        double x, v;
        do {
            x = portable_standard_normal(rng);
            v = 1.0 + c * x;
        } while (v <= 0.0);
        v = v * v * v;
        double u = std::max(1e-300, portable_uniform01(rng));
        if (u < 1.0 - 0.0331 * (x * x) * (x * x)) {
            return static_cast<Scalar>(d * v);
        }
        if (std::log(u) < 0.5 * x * x + d * (1.0 - v + std::log(v))) {
            return static_cast<Scalar>(d * v);
        }
    }
}

struct FUBARSiteResult {
    size_t site = 0;                          // 1-indexed codon site
    Scalar alpha = 0.0;                       // Mean posterior synonymous rate
    Scalar beta = 0.0;                        // Mean posterior non-synonymous rate
    Scalar beta_minus_alpha = 0.0;            // Mean posterior beta - alpha
    Scalar prob_neg = 0.0;                    // Posterior prob P(alpha > beta | D_s)
    Scalar prob_pos = 0.0;                    // Posterior prob P(beta > alpha | D_s)
    Scalar bayes_factor = 1.0;                // Empirical Bayes Factor for positive selection
    Scalar psrf = 1.0;                        // Potential Scale Reduction Factor (Gelman-Rubin R-hat)
    Scalar neff = 0.0;                        // Effective Sample Size (N_eff)
    std::string classification = "neutral";   // "diversifying", "purifying", "neutral"
    std::vector<Scalar> posterior_weights;    // Size G: P(g | D_s)
};

struct FUBARResult {
    std::vector<FUBARSiteResult> site_results;
    std::vector<std::pair<Scalar, Scalar>> grid; // Size G: (alpha_g, beta_g)
    std::vector<Scalar> posterior_grid_weights;  // Size G: theta_g
    std::vector<size_t> positive_sites;         // 1-indexed sites with prob_pos >= threshold
    std::vector<size_t> purifying_sites;        // 1-indexed sites with prob_neg >= threshold
    Scalar expected_false_positives = 0.0;
    std::pair<int, int> false_positives_ci_95 = {0, 0};
    Scalar weight_non_positive = 0.0;           // Prior weight on alpha >= beta
    
    // Model fit info
    bool has_gtr_fit = false;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    GTRParameters gtr_rates;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;
    
    Scalar baseline_tree_length = 0.0;
    Scalar best_scaler_alpha = 1.0;
    Scalar best_scaler_beta = 1.0;
    Scalar scaled_tree_length = 0.0;
    
    // Timings (seconds)
    Scalar time_gtr_sec = 0.0;
    Scalar time_grid_sec = 0.0;
    Scalar time_posterior_sec = 0.0;
    Scalar time_total_sec = 0.0;
};

class FUBARAnalyzer {
public:
    Tree tree;
    Alignment aln;
    MG94Parameters base_params;
    FUBARSettings settings;
    
    bool has_gtr_fit = false;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    GTRParameters gtr_rates;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;
    Scalar conversion_factor = 1.0;
    Scalar baseline_tree_length = 0.0;
    Scalar time_gtr_sec = 0.0;

    FUBARAnalyzer(Tree t, Alignment a, MG94Parameters params = MG94Parameters{}, FUBARSettings s = FUBARSettings{})
        : tree(std::move(t)), aln(std::move(a)), base_params(params), settings(std::move(s)) {
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                baseline_tree_length += node.branch_length;
            }
        }
    }

    // Static factory that performs Phase 1 GTR and branch-length conversion
    static FUBARAnalyzer create_and_fit(
        Tree input_tree,
        Alignment aln,
        FUBARSettings settings = FUBARSettings{},
        std::function<void(const std::string&, double)> progress_cb = nullptr
    ) {
        auto start_gtr = std::chrono::high_resolution_clock::now();
        if (progress_cb) progress_cb("Phase 1: Fitting Nucleotide GTR Model", 0.05);

        GTRFitter gtr_fitter(input_tree, aln);
        auto gtr_res = gtr_fitter.fit();
        auto end_gtr = std::chrono::high_resolution_clock::now();
        Scalar gtr_sec = std::chrono::duration<double>(end_gtr - start_gtr).count();

        MG94Parameters base_p;
        base_p.theta_AC = gtr_res.params.theta_AC;
        base_p.theta_AT = gtr_res.params.theta_AT;
        base_p.theta_CG = gtr_res.params.theta_CG;
        base_p.theta_CT = gtr_res.params.theta_CT;
        base_p.theta_GT = gtr_res.params.theta_GT;
        base_p.alpha = 1.0;
        base_p.beta = 1.0;

        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        MG94Matrix base_mg;
        base_mg.update(base_p, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

        // Convert nucleotide expected substitutions to codon expected substitutions
        // matching HyPhy 2.5 fubar.scalers.SetBranchLength
        Scalar codon_scale = base_mg.scale_factor;
        Scalar conv = (codon_scale > 1e-12) ? (3.0 / codon_scale) : 1.0;

        Tree codon_tree = gtr_res.tree;
        if (settings.tree_scaling == "mg94") {
            if (progress_cb) progress_cb("Phase 1b: Refining Tree Scale under MG94", 0.15);
            // Pass un-converted gtr_res.tree into MG94Fitter (which internally multiplies by s * conv(omega)),
            // then apply conv(omega*) so branch lengths match the exact MG94 scale without double-scaling (F-038).
            MG94Fitter mg_fitter(gtr_res.tree, aln);
            auto mg_res = mg_fitter.fit_omega_and_scale(1.0, base_p);
            MG94Parameters opt_p = base_p;
            opt_p.alpha = 1.0;
            opt_p.beta = mg_res.x_opt(0);
            MG94Matrix opt_mg;
            opt_mg.update(opt_p, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
            Scalar opt_conv = (opt_mg.scale_factor > 1e-12) ? (3.0 / opt_mg.scale_factor) : 1.0;
            codon_tree = mg_res.tree;
            for (auto& node : codon_tree.nodes) {
                if (node.id != codon_tree.root_id) {
                    node.branch_length *= opt_conv;
                }
            }
            codon_tree.scale_bridge_lengths(opt_conv);
            conv = opt_conv * mg_res.x_opt(1);
        } else {
            for (auto& node : codon_tree.nodes) {
                if (node.id != codon_tree.root_id) {
                    node.branch_length *= conv;
                }
            }
            codon_tree.scale_bridge_lengths(conv);
        }

        FUBARAnalyzer analyzer(codon_tree, std::move(aln), base_p, settings);
        analyzer.has_gtr_fit = true;
        analyzer.gtr_log_l = gtr_res.log_likelihood;
        analyzer.gtr_aicc = gtr_res.aicc;
        analyzer.gtr_rates = gtr_res.params;
        analyzer.conversion_factor = conv;
        analyzer.time_gtr_sec = gtr_sec;

        for (const auto& node : gtr_res.tree.nodes) {
            if (node.id != gtr_res.tree.root_id) {
                analyzer.gtr_branch_lengths[node.name] = node.branch_length;
            }
        }

        return analyzer;
    }

    // Generate bivariate (alpha, beta) grid matching HyPhy 2.5 fubar.DefineAlphaBetaGrid
    static std::vector<std::pair<Scalar, Scalar>> create_grid(int d, bool non_zero) {
        d = std::max(d, 5);
        int neg_points = static_cast<int>(std::floor(d * 0.7 + 0.5));
        int pos_points = static_cast<int>(std::floor((d - 1) * 0.3));
        if (neg_points + pos_points != d) {
            pos_points = d - neg_points;
        }

        std::vector<Scalar> u(d);
        Scalar neg_step = 1.0 / neg_points;
        for (int k = 0; k < neg_points; ++k) {
            u[k] = neg_step * k;
        }
        u[neg_points - 1] = 1.0;

        Scalar pos_step = std::pow(49.0, 1.0 / 3.0) / pos_points;
        for (int k = 1; k <= pos_points; ++k) {
            Scalar term = pos_step * k;
            u[neg_points + k - 1] = 1.0 + term * term * term;
        }

        Scalar min_val = non_zero ? std::max(1e-3, u[0]) : 0.0;
        std::vector<std::pair<Scalar, Scalar>> grid;
        grid.reserve(d * d);
        for (int r = 0; r < d; ++r) {
            for (int c = 0; c < d; ++c) {
                Scalar a = std::max(u[r], min_val);
                Scalar b = u[c];
                grid.push_back({a, b});
            }
        }
        return grid;
    }

    // Execute full FUBAR analysis
    FUBARResult run(
        std::function<void(const std::string&, double)> progress_cb = nullptr,
        bool verbose = true
    ) {
        auto start_total = std::chrono::high_resolution_clock::now();
        FUBARResult res;
        res.has_gtr_fit = has_gtr_fit;
        res.gtr_log_l = gtr_log_l;
        res.gtr_aicc = gtr_aicc;
        res.gtr_rates = gtr_rates;
        res.gtr_branch_lengths = gtr_branch_lengths;
        res.baseline_tree_length = baseline_tree_length;
        res.time_gtr_sec = time_gtr_sec;

        // 1. Grid definition
        int D = settings.grid_points;
        auto grid = create_grid(D, settings.non_zero);
        size_t G = grid.size();
        res.grid = grid;

        const auto& gcode = *(aln.code ? aln.code : GeneticCode::universal());
        int S_codons = gcode.num_sense_codons;
        size_t num_nodes = tree.num_nodes();
        size_t num_patterns = aln.patterns.size();
        size_t num_sites = aln.num_codons;

        auto leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);

        // Build spectral equivalence groups across the 2D (alpha, beta) grid so points
        // sharing omega = beta / alpha (plus (0,0), (0,beta>0), (alpha>0,0)) reuse one eigendecomposition.
        struct GridOmegaGroup {
            int kind = 3; // 0=(0,0), 1=(0,b>0), 2=(a>0,0), 3=(a>0,b>0)
            Scalar omega_ref = 1.0;
            std::vector<size_t> members;
        };
        std::vector<GridOmegaGroup> grid_groups;
        std::unordered_map<int64_t, std::vector<size_t>> ratio_buckets;
        size_t idx_zero_zero = static_cast<size_t>(-1);
        size_t idx_zero_alpha = static_cast<size_t>(-1);
        size_t idx_zero_beta = static_cast<size_t>(-1);

        for (size_t g = 0; g < G; ++g) {
            Scalar a = grid[g].first;
            Scalar b = grid[g].second;
            if (a <= 0.0 && b <= 0.0) {
                if (idx_zero_zero == static_cast<size_t>(-1)) {
                    idx_zero_zero = grid_groups.size();
                    grid_groups.push_back({0, 0.0, {g}});
                } else {
                    grid_groups[idx_zero_zero].members.push_back(g);
                }
            } else if (a <= 0.0) {
                if (idx_zero_alpha == static_cast<size_t>(-1)) {
                    idx_zero_alpha = grid_groups.size();
                    grid_groups.push_back({1, 1.0, {g}});
                } else {
                    grid_groups[idx_zero_alpha].members.push_back(g);
                }
            } else if (b <= 0.0) {
                if (idx_zero_beta == static_cast<size_t>(-1)) {
                    idx_zero_beta = grid_groups.size();
                    grid_groups.push_back({2, 0.0, {g}});
                } else {
                    grid_groups[idx_zero_beta].members.push_back(g);
                }
            } else {
                Scalar omega = b / a;
                int64_t bucket = static_cast<int64_t>(std::llround(omega * 1e12));
                size_t matched = static_cast<size_t>(-1);
                auto it = ratio_buckets.find(bucket);
                if (it != ratio_buckets.end()) {
                    for (size_t gid : it->second) {
                        Scalar ref_w = grid_groups[gid].omega_ref;
                        if (std::abs(omega - ref_w) <= 1e-11 * std::max<Scalar>(1.0, ref_w)) {
                            matched = gid;
                            break;
                        }
                    }
                }
                if (matched == static_cast<size_t>(-1)) {
                    matched = grid_groups.size();
                    grid_groups.push_back({3, omega, {g}});
                    ratio_buckets[bucket].push_back(matched);
                } else {
                    grid_groups[matched].members.push_back(g);
                }
            }
        }
        const size_t num_groups = grid_groups.size();

        auto evaluate_grid_log_l = [&](
            const Tree& cur_tree,
            Matrix& pat_log_l_grid,
            std::vector<Scalar>* out_total_ll,
            ProgressBar* pbar
        ) {
            pat_log_l_grid.resize(static_cast<Eigen::Index>(G), static_cast<Eigen::Index>(num_patterns));
            if (out_total_ll) out_total_ll->assign(G, 0.0);

            const bool has_bridges = !cur_tree.bridges.empty();
            const size_t tile_size = 64;
            int n_threads_grid = LikelihoodEngine::optimal_omp_threads(num_groups, 2, 8);
            (void)n_threads_grid;

            #pragma omp parallel num_threads(n_threads_grid) if(num_groups > 1 && n_threads_grid > 1)
            {
                MG94Matrix mg;
                std::vector<Matrix> P_branches(num_nodes);
                std::vector<std::array<Matrix, 3>> P_bridges(cur_tree.bridges.size());
                LikelihoodEngine::BatchedInsideWorkspace ws_in;

                #pragma omp for schedule(dynamic)
                for (size_t gi = 0; gi < num_groups; ++gi) {
                    const auto& grp = grid_groups[gi];
                    const Vector* pi_ptr = &aln.codon_frequencies_f3x4;
                    const std::vector<std::array<Matrix, 3>>* p_bridges_ptr = has_bridges ? &P_bridges : nullptr;

                    if (grp.kind == 0) {
                        for (const auto& node : cur_tree.nodes) {
                            if (node.id != cur_tree.root_id && node.parent_id != INVALID_INDEX) {
                                P_branches[node.id] = Matrix::Identity(S_codons, S_codons);
                            }
                        }
                        if (has_bridges) {
                            for (size_t k = 0; k < cur_tree.bridges.size(); ++k) {
                                for (int r = 0; r < 3; ++r) {
                                    P_bridges[k][r] = Matrix::Identity(S_codons, S_codons);
                                }
                            }
                        }
                    } else {
                        MG94Parameters params = base_params;
                        if (grp.kind == 1) {
                            params.alpha = 0.0;
                            params.beta = 1.0;
                        } else if (grp.kind == 2) {
                            params.alpha = 1.0;
                            params.beta = 0.0;
                        } else {
                            params.alpha = 1.0;
                            params.beta = grp.omega_ref;
                        }
                        mg.update(params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);
                        pi_ptr = &mg.pi;
                    }

                    for (size_t g : grp.members) {
                        if (grp.kind != 0) {
                            Scalar branch_mult = (grp.kind == 1) ? grid[g].second : grid[g].first;
                            for (const auto& node : cur_tree.nodes) {
                                if (node.id != cur_tree.root_id && node.parent_id != INVALID_INDEX) {
                                    mg.transition_matrix_into(node.branch_length * branch_mult, P_branches[node.id]);
                                }
                            }
                            if (has_bridges) {
                                for (size_t k = 0; k < cur_tree.bridges.size(); ++k) {
                                    const auto& wb = cur_tree.bridges[k];
                                    for (int r = 0; r < 3; ++r) {
                                        if (wb.weights[r] > 0.0 || r == 0) {
                                            mg.transition_matrix_into(wb.branch_lengths[r] * branch_mult, P_bridges[k][r]);
                                        } else {
                                            P_bridges[k][r] = Matrix::Identity(S_codons, S_codons);
                                        }
                                    }
                                }
                            }
                        }

                        Scalar total_ll = 0.0;
                        const Eigen::Index g_row = static_cast<Eigen::Index>(g);
                        for (size_t p_start = 0; p_start < num_patterns; p_start += tile_size) {
                            size_t p_end = std::min(num_patterns, p_start + tile_size);
                            LikelihoodEngine::compute_inside_batch_in_place(
                                cur_tree, aln, p_start, p_end, leaf_to_taxon,
                                P_branches, *pi_ptr, S_codons, ws_in, p_bridges_ptr
                            );
                            for (size_t p = p_start; p < p_end; ++p) {
                                Scalar lnl = ws_in.root_log_L(static_cast<Eigen::Index>(p - p_start));
                                pat_log_l_grid(g_row, static_cast<Eigen::Index>(p)) = lnl;
                                total_ll += LikelihoodEngine::pattern_weight(aln.patterns[p]) * lnl;
                            }
                        }
                        if (out_total_ll) {
                            (*out_total_ll)[g] = total_ll;
                        }
                    }

                    if (pbar) {
                        #pragma omp critical
                        {
                            pbar->tick();
                        }
                    }
                }
            }
        };

        // 2. Phase 2: Compute conditional pattern likelihoods on the grid
        auto start_grid = std::chrono::high_resolution_clock::now();
        if (progress_cb) progress_cb("Phase 2: Computing Site Likelihoods on Rate Grid", 0.20);

        Matrix pat_log_l_grid;
        std::vector<Scalar> total_log_l_grid;
        {
            std::unique_ptr<ProgressBar> pbar_grid;
            if (verbose && ProgressBar::is_terminal()) {
                pbar_grid = std::make_unique<ProgressBar>(
                    num_groups, "[FUBAR] Rate Grid", "grps", false, ProgressBar::Style::SmoothBlocks
                );
            }
            evaluate_grid_log_l(tree, pat_log_l_grid, &total_log_l_grid, pbar_grid.get());
            if (pbar_grid) pbar_grid->finish();
        }

        // Check best scaling on the grid
        size_t best_grid_idx = 0;
        Scalar max_grid_ll = total_log_l_grid[0];
        for (size_t g = 1; g < G; ++g) {
            if (total_log_l_grid[g] > max_grid_ll) {
                max_grid_ll = total_log_l_grid[g];
                best_grid_idx = g;
            }
        }

        res.best_scaler_alpha = grid[best_grid_idx].first;
        res.best_scaler_beta = grid[best_grid_idx].second;

        // If best grid point differs substantially from (1.0, 1.0) and settings require scaling:
        bool needs_rescaling = (settings.tree_scaling == "grid") &&
                               (std::abs(res.best_scaler_alpha - 1.0) > 1e-4 || std::abs(res.best_scaler_beta - 1.0) > 1e-4);

        if (needs_rescaling) {
            if (progress_cb) progress_cb("Phase 2b: Re-evaluating Grid with Optimal Tree Scaling", 0.40);

            MG94Matrix base_mg;
            base_mg.update(base_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

            MG94Parameters opt_params = base_params;
            opt_params.alpha = res.best_scaler_alpha;
            opt_params.beta = res.best_scaler_beta;

            MG94Matrix opt_mg;
            opt_mg.update(opt_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, gcode);

            Scalar tree_scale = (base_mg.scale_factor > 1e-12) ? (opt_mg.scale_factor / base_mg.scale_factor) : 1.0;

            for (auto& node : tree.nodes) {
                if (node.id != tree.root_id) {
                    node.branch_length *= tree_scale;
                }
            }
            tree.scale_bridge_lengths(tree_scale);
            baseline_tree_length *= tree_scale;
            res.baseline_tree_length = baseline_tree_length;

            std::unique_ptr<ProgressBar> pbar_rescale;
            if (verbose && ProgressBar::is_terminal()) {
                pbar_rescale = std::make_unique<ProgressBar>(
                    num_groups, "[FUBAR] Rescaling Grid", "grps", false, ProgressBar::Style::SmoothBlocks
                );
            }
            evaluate_grid_log_l(tree, pat_log_l_grid, nullptr, pbar_rescale.get());
            if (pbar_rescale) pbar_rescale->finish();
        }

        auto end_grid = std::chrono::high_resolution_clock::now();
        res.time_grid_sec = std::chrono::duration<double>(end_grid - start_grid).count();

        // Convert pattern log-likelihoods into normalized conditionals C_pat (G x num_patterns)
        // matching HyPhy 2.5 ConvertToConditionals, deduplicated by unique site pattern
        Matrix C_pat(G, num_patterns);
        Vector pat_weights(num_patterns);
        for (size_t p = 0; p < num_patterns; ++p) {
            pat_weights(static_cast<Eigen::Index>(p)) = LikelihoodEngine::pattern_weight(aln.patterns[p]);
            Scalar max_ll = pat_log_l_grid.col(static_cast<Eigen::Index>(p)).maxCoeff();
            Scalar norm_sum = 0.0;
            for (size_t g = 0; g < G; ++g) {
                Scalar diff = pat_log_l_grid(static_cast<Eigen::Index>(g), static_cast<Eigen::Index>(p)) - max_ll;
                Scalar w = (diff > -700.0) ? std::exp(diff) : 0.0;
                C_pat(static_cast<Eigen::Index>(g), static_cast<Eigen::Index>(p)) = w;
                norm_sum += w;
            }
            Scalar inv_norm = (norm_sum > 0.0) ? (1.0 / norm_sum) : 1.0;
            C_pat.col(static_cast<Eigen::Index>(p)) *= inv_norm;
        }

        // 3. Phase 3: Posterior estimation over the rate grid
        auto start_post = std::chrono::high_resolution_clock::now();
        if (progress_cb) progress_cb("Phase 3: Estimating Posterior Grid Weights", 0.70);

        std::vector<Scalar> posterior_grid_weights;
        // Multi-chain MCMC draws: chains_samples[c][m] is a Vector of size G (F-037, F-071)
        std::vector<std::vector<Vector>> chains_samples;

        if (settings.method == FUBARMethod::VariationalBayes) {
            posterior_grid_weights = run_variational_bayes_weighted(
                C_pat, pat_weights, settings.concentration, settings.vb_tolerance, settings.vb_max_steps
            );
        } else {
            int num_chains = std::max(1, settings.mcmc_chains);
            chains_samples.resize(num_chains);
            Vector total_w_sum = Vector::Zero(G);
            size_t total_draws = 0;

            int n_ch_threads = LikelihoodEngine::optimal_omp_threads(static_cast<size_t>(num_chains), 1, 8);
            (void)n_ch_threads;
            #pragma omp parallel for schedule(static) num_threads(n_ch_threads) if(num_chains > 1 && n_ch_threads > 1)
            for (int c = 0; c < num_chains; ++c) {
                uint64_t seed = 42ULL + static_cast<uint64_t>(c) * 1337ULL;
                if (settings.method == FUBARMethod::CollapsedGibbs) {
                    run_collapsed_gibbs_chain_weighted(
                        C_pat, pat_weights, settings.concentration, settings.mcmc_chain_length,
                        settings.mcmc_burn_in, settings.mcmc_samples, seed, chains_samples[c]
                    );
                } else {
                    run_metropolis_hastings_chain_weighted(
                        C_pat, pat_weights, settings.concentration, settings.mcmc_chain_length,
                        settings.mcmc_burn_in, settings.mcmc_samples, seed, chains_samples[c]
                    );
                }
            }

            for (int c = 0; c < num_chains; ++c) {
                for (const auto& w_draw : chains_samples[c]) {
                    total_w_sum += w_draw;
                    total_draws++;
                }
            }

            posterior_grid_weights.resize(G, 1.0 / static_cast<Scalar>(G));
            if (total_draws > 0) {
                total_w_sum /= static_cast<Scalar>(total_draws);
                for (size_t g = 0; g < G; ++g) {
                    posterior_grid_weights[g] = total_w_sum(g);
                }
            }
        }

        auto end_post = std::chrono::high_resolution_clock::now();
        res.time_posterior_sec = std::chrono::duration<double>(end_post - start_post).count();
        res.posterior_grid_weights = posterior_grid_weights;

        // Prior weight assigned to negative or neutral regime (alpha >= beta)
        Scalar weight_non_pos = 0.0;
        for (size_t g = 0; g < G; ++g) {
            if (grid[g].first >= grid[g].second) {
                weight_non_pos += posterior_grid_weights[g];
            }
        }
        res.weight_non_positive = weight_non_pos;

        // 4. Phase 4: Pattern-deduplicated inference & site tabulation
        if (progress_cb) progress_cb("Phase 4: Tabulating Site-Level Results", 0.90);
        res.site_results.resize(num_sites);
        std::vector<FUBARSiteResult> pat_results(num_patterns);

        Vector pos_mask(G);
        for (size_t g = 0; g < G; ++g) {
            pos_mask(static_cast<Eigen::Index>(g)) = (grid[g].first < grid[g].second) ? 1.0 : 0.0;
        }

        int n_threads_p4 = LikelihoodEngine::optimal_omp_threads(num_patterns, 8, 8);
        (void)n_threads_p4;

        if (chains_samples.empty()) {
            // Variational Bayes point estimate over unique site patterns
            Vector post_w_vec(G);
            for (size_t g = 0; g < G; ++g) {
                post_w_vec(static_cast<Eigen::Index>(g)) = posterior_grid_weights[g];
            }

            #pragma omp parallel for schedule(static) num_threads(n_threads_p4) if(num_patterns > 1 && n_threads_p4 > 1)
            for (size_t p = 0; p < num_patterns; ++p) {
                FUBARSiteResult& pr = pat_results[p];
                pr.posterior_weights.resize(G);

                Scalar denom = post_w_vec.dot(C_pat.col(static_cast<Eigen::Index>(p)));
                Scalar inv_denom = (denom > 0.0) ? (1.0 / denom) : (1.0 / static_cast<Scalar>(G));

                Scalar mean_a = 0.0, mean_b = 0.0, p_neg = 0.0, p_pos = 0.0;
                for (size_t g = 0; g < G; ++g) {
                    Scalar pp = post_w_vec(static_cast<Eigen::Index>(g)) *
                                C_pat(static_cast<Eigen::Index>(g), static_cast<Eigen::Index>(p)) * inv_denom;
                    pr.posterior_weights[g] = pp;
                    mean_a += grid[g].first * pp;
                    mean_b += grid[g].second * pp;
                    if (grid[g].first > grid[g].second) {
                        p_neg += pp;
                    } else if (grid[g].first < grid[g].second) {
                        p_pos += pp;
                    }
                }

                pr.alpha = mean_a;
                pr.beta = mean_b;
                pr.beta_minus_alpha = mean_b - mean_a;
                pr.prob_neg = p_neg;
                pr.prob_pos = p_pos;
                pr.psrf = 1.0;
                pr.neff = 0.0;
            }
        } else {
            // Full MCMC per-sample posterior averaging + Gelman-Rubin PSRF & N_eff over unique patterns
            size_t num_chains = chains_samples.size();
            size_t total_draws = 0;
            for (size_t c = 0; c < num_chains; ++c) total_draws += chains_samples[c].size();

            Matrix W_draws(static_cast<Eigen::Index>(total_draws), static_cast<Eigen::Index>(G));
            {
                Eigen::Index row = 0;
                for (size_t c = 0; c < num_chains; ++c) {
                    for (const auto& w_draw : chains_samples[c]) {
                        W_draws.row(row++) = w_draw.transpose();
                    }
                }
            }
            const Scalar fallback_pos = pos_mask.sum() / static_cast<Scalar>(G);
            const bool is_mcmc = (settings.method == FUBARMethod::MetropolisHastings ||
                                  settings.method == FUBARMethod::CollapsedGibbs);

            if (total_draws > 0) {
                // Batched BLAS dgemm products replacing 3*P separate dgemv calls
                std::vector<size_t> pos_indices;
                pos_indices.reserve(G);
                for (size_t g = 0; g < G; ++g) {
                    if (grid[g].second > grid[g].first) pos_indices.push_back(g);
                }
                const size_t G_pos = pos_indices.size();

                Matrix Denom_mat(static_cast<Eigen::Index>(total_draws), static_cast<Eigen::Index>(num_patterns));
                Denom_mat.noalias() = W_draws * C_pat;

                Matrix PosNum_mat;
                if (is_mcmc) {
                    if (G_pos > 0) {
                        Matrix W_draws_pos(static_cast<Eigen::Index>(total_draws), static_cast<Eigen::Index>(G_pos));
                        Matrix C_pat_pos(static_cast<Eigen::Index>(G_pos), static_cast<Eigen::Index>(num_patterns));
                        for (size_t k = 0; k < G_pos; ++k) {
                            Eigen::Index gk = static_cast<Eigen::Index>(pos_indices[k]);
                            W_draws_pos.col(static_cast<Eigen::Index>(k)) = W_draws.col(gk);
                            C_pat_pos.row(static_cast<Eigen::Index>(k)) = C_pat.row(gk);
                        }
                        PosNum_mat.resize(static_cast<Eigen::Index>(total_draws), static_cast<Eigen::Index>(num_patterns));
                        PosNum_mat.noalias() = W_draws_pos * C_pat_pos;
                    } else {
                        PosNum_mat = Matrix::Zero(static_cast<Eigen::Index>(total_draws), static_cast<Eigen::Index>(num_patterns));
                    }
                }

                const Scalar inv_draws = 1.0 / static_cast<Scalar>(total_draws);
                Matrix InvDenom_mat(static_cast<Eigen::Index>(total_draws), static_cast<Eigen::Index>(num_patterns));
                std::vector<Scalar> zero_draw_shares(num_patterns, 0.0);

                #pragma omp parallel for schedule(static) num_threads(n_threads_p4) if(num_patterns > 1 && n_threads_p4 > 1)
                for (size_t p = 0; p < num_patterns; ++p) {
                    Eigen::Index pi = static_cast<Eigen::Index>(p);
                    const Scalar* den_col = Denom_mat.col(pi).data();
                    Scalar* inv_col = InvDenom_mat.col(pi).data();
                    Scalar z_share = 0.0;
                    for (size_t d = 0; d < total_draws; ++d) {
                        Scalar den = den_col[d];
                        if (den > 0.0) {
                            inv_col[d] = inv_draws / den;
                        } else {
                            inv_col[d] = 0.0;
                            z_share += inv_draws / static_cast<Scalar>(G);
                        }
                    }
                    zero_draw_shares[p] = z_share;
                }

                Matrix MeanMult_mat(static_cast<Eigen::Index>(G), static_cast<Eigen::Index>(num_patterns));
                MeanMult_mat.noalias() = W_draws.transpose() * InvDenom_mat;

                std::vector<size_t> chain_lens(num_chains, 0);
                for (size_t c = 0; c < num_chains; ++c) chain_lens[c] = chains_samples[c].size();

                #pragma omp parallel num_threads(n_threads_p4) if(num_patterns > 1 && n_threads_p4 > 1)
                {
                    std::vector<Scalar> chain_means_buf(num_chains, 0.0);
                    std::vector<Scalar> chain_vars_buf(num_chains, 0.0);

                    #pragma omp for schedule(static)
                    for (size_t p = 0; p < num_patterns; ++p) {
                        Eigen::Index pi = static_cast<Eigen::Index>(p);
                        FUBARSiteResult& pr = pat_results[p];
                        pr.posterior_weights.resize(G);
                        const Scalar z_share = zero_draw_shares[p];
                        const Scalar* c_col = C_pat.col(pi).data();
                        const Scalar* m_col = MeanMult_mat.col(pi).data();

                        Scalar mean_a = 0.0, mean_b = 0.0, p_neg = 0.0, p_pos = 0.0;
                        for (size_t g = 0; g < G; ++g) {
                            Scalar pp = c_col[g] * m_col[g] + z_share;
                            pr.posterior_weights[g] = pp;
                            mean_a += grid[g].first * pp;
                            mean_b += grid[g].second * pp;
                            if (grid[g].first > grid[g].second) {
                                p_neg += pp;
                            } else if (grid[g].first < grid[g].second) {
                                p_pos += pp;
                            }
                        }

                        pr.alpha = mean_a;
                        pr.beta = mean_b;
                        pr.beta_minus_alpha = mean_b - mean_a;
                        pr.prob_neg = p_neg;
                        pr.prob_pos = p_pos;

                        if (is_mcmc) {
                            auto [psrf_val, neff_val] = compute_psrf_and_neff_cols(
                                PosNum_mat.col(pi).data(),
                                Denom_mat.col(pi).data(),
                                chain_lens,
                                fallback_pos,
                                chain_means_buf,
                                chain_vars_buf
                            );
                            pr.psrf = psrf_val;
                            pr.neff = neff_val;
                        } else {
                            pr.psrf = 0.0;
                            pr.neff = 0.0;
                        }
                    }
                }
            } else {
                for (size_t p = 0; p < num_patterns; ++p) {
                    pat_results[p].posterior_weights.assign(G, 0.0);
                    pat_results[p].psrf = 0.0;
                    pat_results[p].neff = 0.0;
                }
            }
        }

        std::vector<Scalar> p_err_positive;
        for (size_t s = 0; s < num_sites; ++s) {
            FUBARSiteResult& site_res = res.site_results[s];
            site_res = pat_results[aln.site_to_pattern[s]];
            site_res.site = s + 1;

            Scalar p_pos = site_res.prob_pos;
            Scalar p_neg = site_res.prob_neg;

            // Empirical Bayes Factor for positive selection
            if (weight_non_pos > 0.0 && weight_non_pos < 1.0 && p_pos < 1.0) {
                site_res.bayes_factor = (p_pos / (1.0 - p_pos)) / ((1.0 - weight_non_pos) / weight_non_pos);
            } else if (p_pos >= 1.0) {
                site_res.bayes_factor = 1e6;
            } else {
                site_res.bayes_factor = 1.0;
            }

            // Classification
            if (p_pos >= settings.posterior_threshold) {
                site_res.classification = "diversifying";
                res.positive_sites.push_back(s + 1);
                p_err_positive.push_back(1.0 - p_pos);
            } else if (p_neg >= settings.posterior_threshold) {
                site_res.classification = "purifying";
                res.purifying_sites.push_back(s + 1);
            } else {
                site_res.classification = "neutral";
            }
        }

        // Expected number of false positives & 95% Confidence Interval
        res.expected_false_positives = 0.0;
        for (Scalar p_err : p_err_positive) {
            res.expected_false_positives += p_err;
        }
        res.false_positives_ci_95 = compute_enfp_ci(p_err_positive, 0.05);

        auto end_total = std::chrono::high_resolution_clock::now();
        res.time_total_sec = std::chrono::duration<double>(end_total - start_total).count();

        if (progress_cb) progress_cb("FUBAR Analysis Complete", 1.0);
        return res;
    }

    // Zero-allocation PSRF & N_eff directly over contiguous column pointers of PosNum_mat and Denom_mat
    static std::pair<Scalar, Scalar> compute_psrf_and_neff_cols(
        const Scalar* pos_col,
        const Scalar* den_col,
        const std::vector<size_t>& chain_lens,
        Scalar fallback_val,
        std::vector<Scalar>& chain_means,
        std::vector<Scalar>& chain_vars
    ) {
        if (chain_lens.size() <= 1) return {0.0, 0.0};
        size_t M = 0;
        size_t N = std::numeric_limits<size_t>::max();
        for (size_t len : chain_lens) {
            if (len >= 2) {
                M++;
                if (len < N) N = len;
            }
        }
        if (M <= 1 || N < 2) return {0.0, 0.0};

        Scalar grand_mean = 0.0;
        size_t offset = 0;
        size_t valid_idx = 0;
        for (size_t len : chain_lens) {
            if (len >= 2) {
                Scalar m = 0.0;
                for (size_t i = 0; i < N; ++i) {
                    Scalar den = den_col[offset + i];
                    m += (den > 0.0) ? (pos_col[offset + i] / den) : fallback_val;
                }
                m /= static_cast<Scalar>(N);
                chain_means[valid_idx] = m;
                grand_mean += m;

                Scalar v = 0.0;
                for (size_t i = 0; i < N; ++i) {
                    Scalar den = den_col[offset + i];
                    Scalar val = (den > 0.0) ? (pos_col[offset + i] / den) : fallback_val;
                    Scalar d = val - m;
                    v += d * d;
                }
                chain_vars[valid_idx] = v / static_cast<Scalar>(N - 1);
                valid_idx++;
            }
            offset += len;
        }
        grand_mean /= static_cast<Scalar>(M);

        Scalar W = 0.0;
        Scalar B = 0.0;
        for (size_t c = 0; c < M; ++c) {
            W += chain_vars[c];
            Scalar d = chain_means[c] - grand_mean;
            B += d * d;
        }
        W /= static_cast<Scalar>(M);
        B *= static_cast<Scalar>(N) / static_cast<Scalar>(M - 1);

        if (W <= 1e-16 || B <= 1e-16) {
            return {0.0, 0.0};
        }

        Scalar total_draws = static_cast<Scalar>(M * N);
        Scalar var_hat = ((static_cast<Scalar>(N - 1)) / static_cast<Scalar>(N)) * W + (B / static_cast<Scalar>(N));
        Scalar psrf = std::sqrt(var_hat / W);
        Scalar neff = total_draws * var_hat / B;
        return {psrf, neff};
    }

    // Compute Gelman-Rubin PSRF (R-hat) and Effective Sample Size (N_eff) across chains (FUBAR.bf ComputeRandNeff)
    static std::pair<Scalar, Scalar> compute_psrf_and_neff(const std::vector<std::vector<Scalar>>& raw_chains) {
        if (raw_chains.size() <= 1) {
            return {0.0, 0.0};
        }
        std::vector<std::vector<Scalar>> chains;
        for (const auto& ch : raw_chains) {
            if (ch.size() >= 2) chains.push_back(ch);
        }

        size_t M = chains.size();
        if (M <= 1) return {0.0, 0.0};
        size_t N = chains[0].size();
        for (const auto& ch : chains) N = std::min(N, ch.size());
        if (N < 2) return {0.0, 0.0};

        std::vector<Scalar> chain_means(M, 0.0);
        std::vector<Scalar> chain_vars(M, 0.0);
        Scalar grand_mean = 0.0;

        for (size_t c = 0; c < M; ++c) {
            Scalar m = 0.0;
            for (size_t i = 0; i < N; ++i) m += chains[c][i];
            m /= static_cast<Scalar>(N);
            chain_means[c] = m;
            grand_mean += m;

            Scalar v = 0.0;
            for (size_t i = 0; i < N; ++i) {
                Scalar d = chains[c][i] - m;
                v += d * d;
            }
            chain_vars[c] = v / static_cast<Scalar>(N - 1);
        }
        grand_mean /= static_cast<Scalar>(M);

        Scalar W = 0.0;
        for (size_t c = 0; c < M; ++c) W += chain_vars[c];
        W /= static_cast<Scalar>(M);

        Scalar B = 0.0;
        for (size_t c = 0; c < M; ++c) {
            Scalar d = chain_means[c] - grand_mean;
            B += d * d;
        }
        B *= static_cast<Scalar>(N) / static_cast<Scalar>(M - 1);

        if (W <= 1e-16 || B <= 1e-16) {
            return {0.0, 0.0};
        }

        Scalar total_draws = static_cast<Scalar>(M * N);
        Scalar var_hat = ((static_cast<Scalar>(N - 1)) / static_cast<Scalar>(N)) * W + (B / static_cast<Scalar>(N));
        Scalar psrf = std::sqrt(var_hat / W);
        Scalar neff = total_draws * var_hat / B;

        return {psrf, neff};
    }

    // 0-th order Variational Bayes procedure (pattern-weighted)
    static std::vector<Scalar> run_variational_bayes_weighted(
        const Matrix& C_pat,
        const Vector& pat_weights,
        Scalar concentration,
        Scalar tolerance = 1e-8,
        int max_steps = 100000,
        std::function<void(int, Scalar)> progress_cb = nullptr
    ) {
        size_t G = C_pat.rows();
        size_t P = C_pat.cols();

        Vector grid_weights = C_pat * pat_weights;
        Vector last_grid_weights(G);
        Vector norm(P);
        Vector inv_norm(P);
        Vector tmp_g(G);

        for (int step = 1; step <= max_steps; ++step) {
            last_grid_weights = grid_weights;

            norm.noalias() = C_pat.transpose() * last_grid_weights;
            for (size_t p = 0; p < P; ++p) {
                Scalar n_p = norm(static_cast<Eigen::Index>(p));
                inv_norm(static_cast<Eigen::Index>(p)) = (n_p > 1e-300) ? (pat_weights(static_cast<Eigen::Index>(p)) / n_p) : 0.0;
            }

            tmp_g.noalias() = C_pat * inv_norm;
            grid_weights.array() = concentration + last_grid_weights.array() * tmp_g.array();

            Scalar total_weight = grid_weights.sum();
            if (total_weight > 0.0) grid_weights /= total_weight;

            Scalar err = (grid_weights - last_grid_weights).cwiseAbs().sum();
            if (progress_cb && (step % 10 == 0 || err < tolerance)) {
                progress_cb(step, err);
            }
            if (err < tolerance) {
                break;
            }
        }

        std::vector<Scalar> result(G);
        for (size_t g = 0; g < G; ++g) {
            result[g] = grid_weights(g);
        }
        return result;
    }

    static std::vector<Scalar> run_variational_bayes(
        const Matrix& C,
        Scalar concentration,
        Scalar tolerance = 1e-8,
        int max_steps = 100000,
        std::function<void(int, Scalar)> progress_cb = nullptr
    ) {
        Vector ones = Vector::Ones(C.cols());
        return run_variational_bayes_weighted(C, ones, concentration, tolerance, max_steps, std::move(progress_cb));
    }

    // Single-chain Collapsed Gibbs sampler (pattern-weighted, zero heap allocations per iteration)
    static void run_collapsed_gibbs_chain_weighted(
        const Matrix& C_pat,
        const Vector& pat_weights,
        Scalar concentration,
        int64_t chain_length,
        int64_t burn_in,
        int64_t samples,
        uint64_t seed,
        std::vector<Vector>& out_samples,
        std::function<void(int64_t, int64_t)> progress_cb = nullptr
    ) {
        size_t G = C_pat.rows();
        size_t P = C_pat.cols();

        std::mt19937_64 rng(seed);
        Vector current_weights(G);
        for (size_t g = 0; g < G; ++g) {
            current_weights(g) = portable_gamma(rng, std::max<Scalar>(1e-4, concentration));
        }
        Scalar init_sum = current_weights.sum();
        if (init_sum > 0.0) current_weights /= init_sum;

        int64_t sample_interval = std::max<int64_t>(1, (chain_length - burn_in) / std::max<int64_t>(1, samples));
        out_samples.clear();
        if (samples > 0) out_samples.reserve(static_cast<size_t>(samples));
        int64_t samples_drawn = 0;

        Vector norm(P);
        Vector dir_params(G);
        std::uniform_real_distribution<Scalar> u01(0.0, 1.0);

        for (int64_t step = 1; step <= chain_length; ++step) {
            norm.noalias() = C_pat.transpose() * current_weights;
            dir_params.setZero();
            for (size_t p = 0; p < P; ++p) {
                const Eigen::Index ep = static_cast<Eigen::Index>(p);
                const Scalar n_p = norm(ep);
                const int64_t m_p = static_cast<int64_t>(std::llround(pat_weights(ep)));
                if (m_p <= 0 || n_p <= 1e-300) continue;

                if (m_p == 1) {
                    const Scalar u = u01(rng) * n_p;
                    Scalar cum = 0.0;
                    size_t chosen = G - 1;
                    for (size_t g = 0; g < G; ++g) {
                        const Scalar wg = C_pat(static_cast<Eigen::Index>(g), ep) * current_weights(static_cast<Eigen::Index>(g));
                        if (wg > 0.0) {
                            chosen = g;
                            cum += wg;
                            if (cum >= u) break;
                        }
                    }
                    dir_params(static_cast<Eigen::Index>(chosen)) += 1.0;
                } else {
                    int64_t rem = m_p;
                    Scalar rem_prob = n_p;
                    size_t last_nz = G - 1;
                    for (size_t g = 0; g < G; ++g) {
                        const Scalar wg = C_pat(static_cast<Eigen::Index>(g), ep) * current_weights(static_cast<Eigen::Index>(g));
                        if (wg > 0.0) last_nz = g;
                    }
                    for (size_t g = 0; g < last_nz && rem > 0; ++g) {
                        const Scalar wg = C_pat(static_cast<Eigen::Index>(g), ep) * current_weights(static_cast<Eigen::Index>(g));
                        if (wg <= 0.0) continue;
                        const double p_cond = std::clamp(static_cast<double>(wg / std::max<Scalar>(rem_prob, wg)), 0.0, 1.0);
                        std::binomial_distribution<int64_t> binom(rem, p_cond);
                        const int64_t cnt = binom(rng);
                        dir_params(static_cast<Eigen::Index>(g)) += static_cast<Scalar>(cnt);
                        rem -= cnt;
                        rem_prob -= wg;
                    }
                    if (rem > 0) {
                        dir_params(static_cast<Eigen::Index>(last_nz)) += static_cast<Scalar>(rem);
                    }
                }
            }
            dir_params.array() += concentration;

            for (size_t g = 0; g < G; ++g) {
                current_weights(g) = portable_gamma(rng, std::max<Scalar>(1e-4, dir_params(g)));
            }
            Scalar sum_w = current_weights.sum();
            if (sum_w > 0.0) current_weights /= sum_w;

            if (step > burn_in && ((step - burn_in) % sample_interval == 0) && samples_drawn < samples) {
                out_samples.push_back(current_weights);
                samples_drawn++;
                if (progress_cb) progress_cb(step, samples_drawn);
            }
        }

        if (out_samples.empty()) {
            out_samples.push_back(current_weights);
        }
    }

    static void run_collapsed_gibbs_chain(
        const Matrix& C,
        Scalar concentration,
        int64_t chain_length,
        int64_t burn_in,
        int64_t samples,
        uint64_t seed,
        std::vector<Vector>& out_samples,
        std::function<void(int64_t, int64_t)> progress_cb = nullptr
    ) {
        Vector ones = Vector::Ones(C.cols());
        run_collapsed_gibbs_chain_weighted(C, ones, concentration, chain_length, burn_in, samples, seed, out_samples, std::move(progress_cb));
    }

    // Collapsed Gibbs sampler (returns mean weight vector for API compatibility)
    static std::vector<Scalar> run_collapsed_gibbs(
        const Matrix& C,
        Scalar concentration,
        int64_t chain_length = 2000000,
        int64_t burn_in = 1000000,
        int64_t samples = 100,
        std::function<void(int64_t, int64_t)> progress_cb = nullptr
    ) {
        size_t G = C.rows();
        std::vector<Vector> draws;
        run_collapsed_gibbs_chain(C, concentration, chain_length, burn_in, samples, 42ULL, draws, progress_cb);
        Vector mean_w = Vector::Zero(G);
        for (const auto& w : draws) mean_w += w;
        if (!draws.empty()) mean_w /= static_cast<Scalar>(draws.size());
        std::vector<Scalar> result(G);
        for (size_t g = 0; g < G; ++g) result[g] = mean_w(g);
        return result;
    }

    // Single-chain Metropolis-Hastings MCMC (pattern-weighted, contiguous columns, zero per-step allocs)
    static void run_metropolis_hastings_chain_weighted(
        const Matrix& C_pat,
        const Vector& pat_weights,
        Scalar concentration,
        int64_t chain_length,
        int64_t burn_in,
        int64_t samples,
        uint64_t seed,
        std::vector<Vector>& out_samples,
        std::function<void(int64_t, int64_t)> progress_cb = nullptr
    ) {
        size_t G = C_pat.rows();
        size_t P = C_pat.cols();
        const Scalar total_sites = std::max<Scalar>(1.0, pat_weights.sum());

        std::mt19937_64 rng(seed);

        // Initial loading from site-weighted row sums jiggled by +/- 20%
        Vector sum_by_site = C_pat * pat_weights;
        Vector weights(G);
        for (size_t g = 0; g < G; ++g) {
            Scalar jitter = 0.8 + 0.4 * portable_uniform01(rng);
            weights(g) = sum_by_site(g) * jitter;
        }
        weights /= weights.sum();

        // Match HyPhy's initial baseline_step = max(min(0.001, 1/sites), median(initial_weights)) (F-039)
        std::vector<Scalar> sorted_w(weights.data(), weights.data() + G);
        std::sort(sorted_w.begin(), sorted_w.end());
        Scalar median_initial_weight = (G > 0) ? sorted_w[G / 2] : (1.0 / static_cast<Scalar>(std::max<size_t>(1, G)));
        Scalar baseline_step = std::max<Scalar>(std::min<Scalar>(0.001, 1.0 / total_sites), median_initial_weight);

        // Contiguous P x G layout for unit-stride column access in inner proposal loop
        Matrix C_pat_T = C_pat.transpose();
        Vector current_pat_lik = C_pat_T * weights;
        Vector cur_log_lik(P);
        for (size_t p = 0; p < P; ++p) {
            cur_log_lik(static_cast<Eigen::Index>(p)) = std::log(std::max<Scalar>(current_pat_lik(static_cast<Eigen::Index>(p)), 1e-300));
        }
        Vector prop_lik(P);
        Vector prop_log_lik(P);

        int64_t sample_interval = std::max<int64_t>(1, (chain_length - burn_in) / std::max<int64_t>(1, samples));
        out_samples.clear();
        if (samples > 0) out_samples.reserve(static_cast<size_t>(samples));
        int64_t samples_drawn = 0;
        int64_t window_accepted = 0;
        const int64_t contracting_interval = std::max<int64_t>(100, chain_length / 50);

        for (int64_t step = 1; step <= chain_length; ++step) {
            size_t idx1 = portable_uniform_int(rng, G);
            size_t idx2 = portable_uniform_int(rng, G);
            while (idx1 == idx2 && G > 1) {
                idx2 = portable_uniform_int(rng, G);
            }

            if (step < burn_in && step % contracting_interval == 0) {
                Scalar acc_rate = static_cast<Scalar>(window_accepted) / static_cast<Scalar>(contracting_interval);
                window_accepted = 0;
                if (acc_rate < 0.25) baseline_step /= 1.6;
                else if (acc_rate > 0.5) baseline_step *= 1.6;
                baseline_step = std::clamp<Scalar>(baseline_step, 1e-7, 0.5);
            }

            Scalar change = portable_uniform01(rng) * baseline_step;
            if (weights(idx1) > change) {
                const auto col1 = C_pat_T.col(static_cast<Eigen::Index>(idx1));
                const auto col2 = C_pat_T.col(static_cast<Eigen::Index>(idx2));
                Scalar logLDiff = 0.0;
                for (size_t p = 0; p < P; ++p) {
                    const Eigen::Index pi = static_cast<Eigen::Index>(p);
                    Scalar new_lik = current_pat_lik(pi) + (col2(pi) - col1(pi)) * change;
                    prop_lik(pi) = new_lik;
                    Scalar nlog = std::log(std::max<Scalar>(new_lik, 1e-300));
                    prop_log_lik(pi) = nlog;
                    logLDiff += pat_weights(pi) * (nlog - cur_log_lik(pi));
                }

                Scalar diffPrior = (concentration - 1.0) * (
                    std::log((weights(idx1) - change) / weights(idx1)) +
                    std::log((weights(idx2) + change) / weights(idx2))
                );

                Scalar costOfMove = logLDiff + diffPrior;
                if (costOfMove >= 0.0 || portable_uniform01(rng) <= std::exp(costOfMove)) {
                    current_pat_lik.swap(prop_lik);
                    cur_log_lik.swap(prop_log_lik);
                    weights(idx1) -= change;
                    weights(idx2) += change;
                    window_accepted++;
                }
            }

            if (step > burn_in && ((step - burn_in) % sample_interval == 0) && samples_drawn < samples) {
                out_samples.push_back(weights);
                samples_drawn++;
                if (progress_cb) progress_cb(step, samples_drawn);
            }
        }

        if (out_samples.empty()) {
            out_samples.push_back(weights);
        }
    }

    static void run_metropolis_hastings_chain(
        const Matrix& C,
        Scalar concentration,
        int64_t chain_length,
        int64_t burn_in,
        int64_t samples,
        uint64_t seed,
        std::vector<Vector>& out_samples,
        std::function<void(int64_t, int64_t)> progress_cb = nullptr
    ) {
        Vector ones = Vector::Ones(C.cols());
        run_metropolis_hastings_chain_weighted(C, ones, concentration, chain_length, burn_in, samples, seed, out_samples, std::move(progress_cb));
    }

    // Full Metropolis-Hastings MCMC (returns mean weight vector for API compatibility)
    static std::vector<Scalar> run_metropolis_hastings(
        const Matrix& C,
        Scalar concentration,
        int64_t chain_length = 2000000,
        int64_t burn_in = 1000000,
        int64_t samples = 100,
        std::function<void(int64_t, int64_t)> progress_cb = nullptr
    ) {
        size_t G = C.rows();
        std::vector<Vector> draws;
        run_metropolis_hastings_chain(C, concentration, chain_length, burn_in, samples, 42ULL, draws, progress_cb);
        Vector mean_w = Vector::Zero(G);
        for (const auto& w : draws) mean_w += w;
        if (!draws.empty()) mean_w /= static_cast<Scalar>(draws.size());
        std::vector<Scalar> result(G);
        for (size_t g = 0; g < G; ++g) result[g] = mean_w(g);
        return result;
    }

    // Expected Number of False Positives 95% Confidence Interval
    // Convolves Bernoulli probabilities matching HyPhy 2.5 fubar.ComputeENFP_CI (double-buffered)
    static std::pair<int, int> compute_enfp_ci(const std::vector<Scalar>& p_err, Scalar sig_level = 0.05) {
        size_t N = p_err.size();
        if (N == 0) return {0, 0};

        std::vector<Scalar> pdf(N + 1, 0.0);
        std::vector<Scalar> next_pdf(N + 1, 0.0);
        pdf[0] = 1.0 - p_err[0];
        pdf[1] = p_err[0];
        for (size_t i = 1; i < N; ++i) {
            const Scalar pe = p_err[i];
            const Scalar q = 1.0 - pe;
            next_pdf[0] = pdf[0] * q;
            for (size_t x = 1; x <= i; ++x) {
                next_pdf[x] = pdf[x] * q + pdf[x - 1] * pe;
            }
            next_pdf[i + 1] = pdf[i] * pe;
            std::swap(pdf, next_pdf);
        }

        Scalar sum = 0.0;
        int lb = 0;
        for (size_t idx = 0; idx <= N; ++idx) {
            sum += pdf[idx];
            if (sum >= sig_level / 2.0) {
                lb = static_cast<int>(idx);
                break;
            }
        }

        sum = 0.0;
        int ub = static_cast<int>(N);
        for (size_t idx = 0; idx <= N; ++idx) {
            sum += pdf[idx];
            if (sum >= 1.0 - sig_level / 2.0) {
                ub = static_cast<int>(idx);
                break;
            }
        }
        return {lb, ub};
    }

    // Modern v3 JSON schema export
std::string to_modern_json(
        const FUBARResult& res,
        const std::string& cli_cmd = "hyphy3 fubar",
        const std::string& input_filepath = ""
    ) const;

std::string to_legacy_json(const FUBARResult& res, const std::string& input_filepath = "") const;

    // Unified JSON export: Modern v3.0 schema or legacy, with compatibility blocks
    std::string to_json(
        const FUBARResult& res,
        const std::string& fmt = "modern",
        const std::string& cli_cmd = "hyphy3 fubar",
        const std::string& input_filepath = ""
    ) const {
        if (fmt == "legacy") {
            return to_legacy_json(res, input_filepath);
        }
        nlohmann::json j = nlohmann::json::parse(to_modern_json(res, cli_cmd, input_filepath));
        nlohmann::json legacy = nlohmann::json::parse(to_legacy_json(res, input_filepath));

        // Inject compatibility blocks
        j["MLE"] = legacy["MLE"];
        j["grid"] = legacy["grid"];
        j["posterior"] = legacy["posterior"];
        j["settings"] = legacy["settings"];
        j["fits"] = legacy["fits"];
        j["input"] = legacy["input"];
        j["timers"] = legacy["timers"];
        j["runtime"] = legacy["runtime"];

        return j.dump(2);
    }

    // Print summary panel to console
    static void print_summary(const FUBARResult& res, const FUBARSettings& settings) {
        Panel::print_banner(
            "FUBAR RESULTS SUMMARY",
            "Fast, Unconstrained Bayesian AppRoximation",
            "Posterior distribution of substitution rates over bivariate (alpha, beta) grid",
            "HyPhy 3.0 • Site-level Selection Suite"
        );

        Table summary_tbl;
        summary_tbl.add_column("Metric");
        summary_tbl.add_column("Value");
        summary_tbl.add_column("Notes");

        summary_tbl.add_row({"Inference Method", fubar_method_to_string(settings.method), "Posterior weight optimization"});
        summary_tbl.add_row({"Grid Dimensions", std::to_string(settings.grid_points) + " x " + std::to_string(settings.grid_points), std::to_string(res.grid.size()) + " rate pairs"});
        summary_tbl.add_row({"Dirichlet Prior Alpha", format_float_val(settings.concentration, 2), "Hyperparameter"});
        summary_tbl.add_row({"Tree Scaling Factor", format_float_val(res.best_scaler_alpha, 3) + " / " + format_float_val(res.best_scaler_beta, 3), "Optimal grid scaling"});
        summary_tbl.add_row({"Total Tree Length", format_float_val(res.baseline_tree_length, 3), "Expected substitutions"});
        summary_tbl.add_row({"Positive Selection Threshold", "Prob[alpha < beta] >= " + format_float_val(settings.posterior_threshold, 2), "Credibility cutoff"});
        summary_tbl.add_row({"Diversifying Sites (Pos)", Console::bold(std::to_string(res.positive_sites.size())), "Posterior Prob >= " + format_float_val(settings.posterior_threshold, 2)});
        summary_tbl.add_row({"Purifying Sites (Neg)", Console::bold(std::to_string(res.purifying_sites.size())), "Posterior Prob >= " + format_float_val(settings.posterior_threshold, 2)});
        summary_tbl.add_row({"Expected False Positives", format_float_val(res.expected_false_positives, 2), "95% CI: [" + std::to_string(res.false_positives_ci_95.first) + " - " + std::to_string(res.false_positives_ci_95.second) + "]"});
        summary_tbl.add_row({"Total Runtime", format_float_val(res.time_total_sec, 2) + "s", "Grid: " + format_float_val(res.time_grid_sec, 2) + "s | Post: " + format_float_val(res.time_posterior_sec, 3) + "s"});

        summary_tbl.print();
        std::cout << "\n";

        if (res.positive_sites.empty()) {
            std::cout << Console::muted("  No sites detected under diversifying positive selection at posterior probability >= ") 
                      << settings.posterior_threshold << ".\n\n";
        } else {
            std::cout << Console::bold(Console::brand("  Detected " + std::to_string(res.positive_sites.size()) + 
                         " sites subject to diversifying positive selection (Prob[beta > alpha] >= " + 
                         format_float_val(settings.posterior_threshold, 2) + "):")) << "\n";
            std::cout << "  ";
            for (size_t i = 0; i < res.positive_sites.size(); ++i) {
                std::cout << Console::accent(std::to_string(res.positive_sites[i])) << (i + 1 < res.positive_sites.size() ? ", " : "\n");
            }
            std::cout << Console::muted("  Expected false positives: ") << format_float_val(res.expected_false_positives, 2)
                      << Console::muted(" (95% CI: ") << res.false_positives_ci_95.first << " - " << res.false_positives_ci_95.second << Console::muted(")\n\n");
        }
    }

    // Print table of significant sites
    static void print_results_table(const FUBARResult& res, const FUBARSettings& settings) {
        Table tbl;
        tbl.add_column("Codon");
        tbl.add_column("alpha");
        tbl.add_column("beta");
        tbl.add_column("beta - alpha");
        tbl.add_column("Prob[alpha>beta]");
        tbl.add_column("Prob[alpha<beta]");
        tbl.add_column("BayesFactor");
        tbl.add_column("Selection Mode");

        size_t shown_count = 0;
        for (const auto& sr : res.site_results) {
            bool is_pos = sr.prob_pos >= settings.posterior_threshold;
            bool is_neg = sr.prob_neg >= settings.posterior_threshold;

            if (is_pos || is_neg) {
                shown_count++;
                std::string mode_str;
                if (is_pos) {
                    mode_str = Console::danger("Diversifying (Prob=" + format_float_val(sr.prob_pos, 4) + ")");
                } else {
                    mode_str = Console::info("Purifying (Prob=" + format_float_val(sr.prob_neg, 4) + ")");
                }

                tbl.add_row({
                    std::to_string(sr.site),
                    format_float_val(sr.alpha, 3),
                    format_float_val(sr.beta, 3),
                    format_float_val(sr.beta_minus_alpha, 3),
                    format_float_val(sr.prob_neg, 4),
                    format_float_val(sr.prob_pos, 4),
                    format_float_val(sr.bayes_factor, 2),
                    mode_str
                });
            }
        }

        if (shown_count > 0) {
            std::cout << Console::bold("Significant Sites at Posterior Probability >= " + format_float_val(settings.posterior_threshold, 2) + ":\n");
            tbl.print();
            std::cout << "\n";
        }
    }

private:
    // IUPAC nucleotide bitmask (bit 0=A, bit 1=C, bit 2=G, bit 3=T) for partial codon resolution (F-036)
    static inline uint8_t iupac_nuc_mask(char c) {
        switch (std::toupper(static_cast<unsigned char>(c))) {
            case 'A': return 0b0001;
            case 'C': return 0b0010;
            case 'G': return 0b0100;
            case 'T': case 'U': return 0b1000;
            case 'R': return 0b0101; // A, G
            case 'Y': return 0b1010; // C, T
            case 'S': return 0b0110; // C, G
            case 'W': return 0b1001; // A, T
            case 'K': return 0b1100; // G, T
            case 'M': return 0b0011; // A, C
            case 'B': return 0b1110; // C, G, T
            case 'D': return 0b1101; // A, G, T
            case 'H': return 0b1011; // A, C, T
            case 'V': return 0b0111; // A, C, G
            default:  return 0b1111; // N, -, ?, etc.
        }
    }

    static Scalar compute_pattern_log_likelihood(
        const Tree& tree,
        const Alignment& aln,
        const GeneticCode& gcode,
        const SitePattern& pattern,
        const std::vector<size_t>& leaf_to_taxon,
        const MG94Matrix& mg94_model,
        const std::vector<Matrix>& P_branches,
        std::vector<Vector>& node_L,
        std::vector<double>& node_log_scale,
        int S
    ) {
        (void)aln;
        (void)gcode;
        for (int32_t node_id : tree.post_order) {
            const auto& node = tree.nodes[node_id];

            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[node_id];
                LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, S, node_L[node_id]);
                node_log_scale[node_id] = 0.0;
            } else {
                double child_scale_sum = 0.0;
                tree.eval_internal_node_with_model(node_id, P_branches, mg94_model, node_L, node_log_scale, node_L[node_id], child_scale_sum);
                node_log_scale[node_id] = child_scale_sum;
            }
        }

        Scalar pat_l = mg94_model.pi.dot(node_L[tree.root_id]);
        if (pat_l > 0.0) {
            return std::log(pat_l) + node_log_scale[tree.root_id];
        } else {
            return -1e20;
        }
    }
};

} // namespace hyphy::analyses
