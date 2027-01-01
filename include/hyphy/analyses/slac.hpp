#pragma once

#include "hyphy/core/types.hpp"
#include "hyphy/core/genetic_code.hpp"
#include "hyphy/core/alignment.hpp"
#include "hyphy/core/tree.hpp"
#include "hyphy/core/rate_matrix.hpp"
#include "hyphy/core/likelihood.hpp"
#include "hyphy/core/progress_bar.hpp"
#include "hyphy/core/provenance.hpp"
#include "hyphy/core/json_output.hpp"
#include "hyphy/core/stats.hpp"
#include "hyphy/analyses/site_visualizer.hpp"
#include "hyphy/core/console.hpp"
#include "hyphy/opt/optimizer.hpp"
#include "nlohmann/json.hpp"

#include <vector>
#include <string>
#include <array>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <memory>
#include <regex>
#include <unordered_set>
#include <unordered_map>
#include <random>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace hyphy::analyses {

using namespace hyphy::core;
using namespace hyphy::opt;

/**
 * Extended Binomial Tail Probability (Left-tail)
 *
 * Computes P(X <= ebx | ebn, ebp) for extended (possibly continuous / fractional)
 * observations under the binomial distribution.
 * Matches legacy HyPhy SLAC extendedBinTail() in SelectionAnalyses/SLAC.bf.
 */
inline double extended_bin_tail(double ebn, double ebp, double ebx) {
    if (ebp <= 0.0) {
        return 0.0;
    }
    if (ebp >= 1.0) {
        return 1.0;
    }
    if (ebx < 0.0) {
        return 0.0;
    }
    if (ebx >= ebn) {
        return 1.0;
    }

    double ebr = std::floor(ebx);
    if (ebn * std::log(1.0 - ebp) < -500.0) {
        int r_int = static_cast<int>(ebr);
        double log_p = std::log(ebp);
        double log_q = std::log(1.0 - ebp);
        double lg_n1 = std::lgamma(ebn + 1.0);
        std::vector<double> log_terms(static_cast<size_t>(r_int + 1));
        double max_log = -std::numeric_limits<double>::infinity();
        for (int ebk = 0; ebk <= r_int; ++ebk) {
            double lt = lg_n1 - std::lgamma(ebk + 1.0) - std::lgamma(ebn - ebk + 1.0)
                        + ebk * log_p + (ebn - ebk) * log_q;
            log_terms[static_cast<size_t>(ebk)] = lt;
            if (lt > max_log) max_log = lt;
        }
        double sum_exp = 0.0;
        if (std::isfinite(max_log)) {
            for (double lt : log_terms) {
                sum_exp += std::exp(lt - max_log);
            }
        }
        double bin_head = std::isfinite(max_log) ? (std::exp(max_log) * sum_exp) : 0.0;
        if (ebx <= std::floor(ebn)) {
            int k_next = r_int + 1;
            double lt_next = lg_n1 - std::lgamma(k_next + 1.0) - std::lgamma(ebn - k_next + 1.0)
                             + k_next * log_p + (ebn - k_next) * log_q;
            bin_head += std::exp(lt_next) * (ebx - ebr);
        } else {
            double denom = ebn - std::floor(ebn);
            if (denom > 1e-12) {
                bin_head += (1.0 - bin_head) * (ebx - ebr) / denom;
            }
        }
        return std::clamp(bin_head, 0.0, 1.0);
    }

    double current_bin_coeff = std::pow(1.0 - ebp, ebn);
    double bin_head = 0.0;

    for (int ebk = 0; ebk <= static_cast<int>(ebr); ++ebk) {
        bin_head += current_bin_coeff;
        current_bin_coeff = current_bin_coeff * (ebn - ebk) / (ebk + 1.0) * ebp / (1.0 - ebp);
    }

    if (ebx <= std::floor(ebn)) {
        bin_head += current_bin_coeff * (ebx - ebr);
    } else {
        double denom = ebn - std::floor(ebn);
        if (denom > 1e-12) {
            bin_head += (1.0 - bin_head) * (ebx - ebr) / denom;
        }
    }

    return std::clamp(bin_head, 0.0, 1.0);
}

/**
 * Decode standard IUPAC nucleotide character to possible base indices {0=A, 1=C, 2=G, 3=T}
 */
inline std::vector<int8_t> decode_iupac_nucleotide(char c) {
    switch (std::toupper(static_cast<unsigned char>(c))) {
        case 'A': return {0};
        case 'C': return {1};
        case 'G': return {2};
        case 'T': case 'U': return {3};
        case 'R': return {0, 2};             // A or G
        case 'Y': return {1, 3};             // C or T
        case 'S': return {1, 2};             // C or G
        case 'W': return {0, 3};             // A or T
        case 'K': return {2, 3};             // G or T
        case 'M': return {0, 1};             // A or C
        case 'B': return {1, 2, 3};          // C, G, T
        case 'D': return {0, 2, 3};          // A, G, T
        case 'H': return {0, 1, 3};          // A, C, T
        case 'V': return {0, 1, 2};          // A, C, G
        case 'N': case '?': case '.': return {0, 1, 2, 3};
        default: return {}; // gap '-' or invalid
    }
}

/**
 * Resolve a codon triplet into all compatible sense codon indices (0..S-1) under genetic code.
 * If gap/missing or stop-codon only, returns an empty vector.
 */
inline std::vector<int8_t> resolve_codon_to_sense(char c1, char c2, char c3, const GeneticCode& code) {
    auto n1s = decode_iupac_nucleotide(c1);
    auto n2s = decode_iupac_nucleotide(c2);
    auto n3s = decode_iupac_nucleotide(c3);
    if (n1s.empty() || n2s.empty() || n3s.empty()) return {};

    std::vector<int8_t> candidates;
    for (int8_t n1 : n1s) {
        for (int8_t n2 : n2s) {
            for (int8_t n3 : n3s) {
                int8_t s = code.codon_lookup[n1][n2][n3];
                if (s >= 0) {
                    candidates.push_back(s);
                }
            }
        }
    }
    return candidates;
}

inline uint8_t decode_iupac_nuc_bits(char c) {
    switch (std::toupper(static_cast<unsigned char>(c))) {
        case 'A': return 0b0001;
        case 'C': return 0b0010;
        case 'G': return 0b0100;
        case 'T': case 'U': return 0b1000;
        case 'R': return 0b0101;
        case 'Y': return 0b1010;
        case 'S': return 0b0110;
        case 'W': return 0b1001;
        case 'K': return 0b1100;
        case 'M': return 0b0011;
        case 'B': return 0b1110;
        case 'D': return 0b1101;
        case 'H': return 0b1011;
        case 'V': return 0b0111;
        case 'N': case '?': case '.': return 0b1111;
        default: return 0; // gap '-' or invalid
    }
}

inline int slac_popcount64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_popcountll(x);
#else
    int cnt = 0;
    while (x) {
        x &= (x - 1);
        ++cnt;
    }
    return cnt;
#endif
}

inline int slac_ctz64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_ctzll(x);
#else
    int idx = 0;
    while ((x & 1ULL) == 0ULL) {
        x >>= 1;
        ++idx;
    }
    return idx;
#endif
}

/**
 * Precomputed SLAC codon metrics:
 * Expected site potentials (SS, NS) and pairwise distance/potential matrices (EPS, EPN, OPS, OPN).
 */
struct SLACCodonMetric {
    int S = 61;
    std::vector<Scalar> SS_64; // Raw 64 codon index -> synonymous site potential [0..3]
    std::vector<Scalar> NS_64; // Raw 64 codon index -> non-synonymous site potential [0..3]
    std::vector<Scalar> SS;    // Sense codon index (0..S-1) -> SS
    std::vector<Scalar> NS;    // Sense codon index (0..S-1) -> NS

    Matrix EPS; // Expected synonymous sites for all sense codon pairs [S x S]
    Matrix EPN; // Expected non-synonymous sites for all sense codon pairs [S x S]
    Matrix OPS; // Inferred synonymous substitutions for all sense codon pairs [S x S]
    Matrix OPN; // Inferred non-synonymous substitutions for all sense codon pairs [S x S]

    static SLACCodonMetric compute(
        const GeneticCode& code,
        const Vector4& nuc_freqs,
        const GTRParameters& gtr_params
    ) {
        SLACCodonMetric m;
        m.S = code.num_sense_codons;
        m.SS_64.assign(64, 0.0);
        m.NS_64.assign(64, 0.0);
        m.SS.assign(m.S, 0.0);
        m.NS.assign(m.S, 0.0);
        m.EPS = Matrix::Zero(m.S, m.S);
        m.EPN = Matrix::Zero(m.S, m.S);
        m.OPS = Matrix::Zero(m.S, m.S);
        m.OPN = Matrix::Zero(m.S, m.S);

        // 1. Build counting bias matrix W (4x4)
        // W[i][j] = theta[i][j] * pi[j] for j != i
        Matrix4 W = Matrix4::Ones();
        Scalar theta[4][4];
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                theta[i][j] = 1.0;
            }
        }
        theta[0][1] = theta[1][0] = gtr_params.theta_AC;
        theta[0][2] = theta[2][0] = 1.0; // AG
        theta[0][3] = theta[3][0] = gtr_params.theta_AT;
        theta[1][2] = theta[2][1] = gtr_params.theta_CG;
        theta[1][3] = theta[3][1] = gtr_params.theta_CT;
        theta[2][3] = theta[3][2] = gtr_params.theta_GT;

        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                if (i != j) {
                    W(i, j) = theta[i][j] * nuc_freqs(j);
                } else {
                    W(i, j) = 1.0;
                }
            }
        }

        // 2. Compute SS_64 and NS_64 for all 64 codons
        for (int c64 = 0; c64 < 64; ++c64) {
            int n0 = c64 / 16;
            int n1 = (c64 / 4) % 4;
            int n2 = c64 % 4;

            if (code.is_stop[n0][n1][n2]) {
                continue;
            }

            char aa = code.codon_aa[n0][n1][n2];
            int nucs[3] = {n0, n1, n2};

            for (int pos = 0; pos < 3; ++pos) {
                Scalar norm_factor = 0.0;
                Scalar s_sites = 0.0;
                Scalar ns_sites = 0.0;

                for (int new_nuc = 0; new_nuc < 4; ++new_nuc) {
                    if (new_nuc != nucs[pos]) {
                        int copy_nucs[3] = {n0, n1, n2};
                        copy_nucs[pos] = new_nuc;
                        Scalar w = W(nucs[pos], new_nuc);

                        if (!code.is_stop[copy_nucs[0]][copy_nucs[1]][copy_nucs[2]]) {
                            char new_aa = code.codon_aa[copy_nucs[0]][copy_nucs[1]][copy_nucs[2]];
                            if (new_aa == aa) {
                                s_sites += w;
                            } else {
                                ns_sites += w;
                            }
                        }
                        norm_factor += w;
                    }
                }

                if (norm_factor > 0.0) {
                    m.SS_64[c64] += s_sites / norm_factor;
                    m.NS_64[c64] += ns_sites / norm_factor;
                }
            }
        }

        // Map SS/NS to sense codon indices
        for (int s = 0; s < m.S; ++s) {
            int c64 = code.sense_to_codon64[s];
            m.SS[s] = m.SS_64[c64];
            m.NS[s] = m.NS_64[c64];
        }

        // 3. Compute pairwise metrics for all sense codon pairs
        const int all_perms[6][3] = {
            {0, 1, 2},
            {0, 2, 1},
            {1, 0, 2},
            {1, 2, 0},
            {2, 0, 1},
            {2, 1, 0}
        };

        for (int s1 = 0; s1 < m.S; ++s1) {
            int c64_1 = code.sense_to_codon64[s1];
            int n1[3] = {c64_1 / 16, (c64_1 / 4) % 4, c64_1 % 4};
            char aa1 = code.codon_aa[n1[0]][n1[1]][n1[2]];

            m.EPS(s1, s1) = m.SS[s1];
            m.EPN(s1, s1) = m.NS[s1];
            m.OPS(s1, s1) = 0.0;
            m.OPN(s1, s1) = 0.0;

            for (int s2 = s1 + 1; s2 < m.S; ++s2) {
                int c64_2 = code.sense_to_codon64[s2];
                int n2[3] = {c64_2 / 16, (c64_2 / 4) % 4, c64_2 % 4};

                int path_count = 0;
                Scalar eps_total = 0.0;
                Scalar epn_total = 0.0;
                Scalar ops_total = 0.0;
                Scalar opn_total = 0.0;

                for (int path = 0; path < 6; ++path) {
                    int curr_codon[3] = {n1[0], n1[1], n1[2]};
                    char curr_aa = aa1;
                    int codon_seq[4];
                    int path_len = 0;
                    codon_seq[path_len++] = c64_1;

                    int ps = 0;
                    int pn = 0;
                    int step = 0;

                    for (step = 0; step < 3; ++step) {
                        int pos = all_perms[path][step];
                        if (curr_codon[pos] != n2[pos]) {
                            curr_codon[pos] = n2[pos];
                            int next_c64 = 16 * curr_codon[0] + 4 * curr_codon[1] + curr_codon[2];
                            if (code.is_stop[curr_codon[0]][curr_codon[1]][curr_codon[2]]) {
                                break; // invalid path through stop codon
                            }
                            char next_aa = code.codon_aa[curr_codon[0]][curr_codon[1]][curr_codon[2]];
                            codon_seq[path_len++] = next_c64;
                            if (curr_aa == next_aa) {
                                ps += 1;
                            } else {
                                pn += 1;
                            }
                            curr_aa = next_aa;
                        }
                    }

                    if (step == 3) {
                        path_count += 1;
                        Scalar pes = 0.0;
                        Scalar pns = 0.0;
                        for (int ci = 0; ci < path_len; ++ci) {
                            int c = codon_seq[ci];
                            pes += m.SS_64[c];
                            pns += m.NS_64[c];
                        }
                        eps_total += pes / static_cast<Scalar>(path_len);
                        epn_total += pns / static_cast<Scalar>(path_len);
                        ops_total += ps;
                        opn_total += pn;
                    }
                }

                if (path_count > 0) {
                    Scalar eps_val = eps_total / path_count;
                    Scalar epn_val = epn_total / path_count;
                    Scalar ops_val = ops_total / path_count;
                    Scalar opn_val = opn_total / path_count;

                    m.EPS(s1, s2) = m.EPS(s2, s1) = eps_val;
                    m.EPN(s1, s2) = m.EPN(s2, s1) = epn_val;
                    m.OPS(s1, s2) = m.OPS(s2, s1) = ops_val;
                    m.OPN(s1, s2) = m.OPN(s2, s1) = opn_val;
                }
            }
        }

        return m;
    }
};

/**
 * Site-level statistical results for SLAC (11 standard columns)
 */
struct SLACSiteResult {
    size_t site_index = 0;
    Scalar ES = 0.0;
    Scalar EN = 0.0;
    Scalar S = 0.0;
    Scalar N = 0.0;
    Scalar P_S = 0.0;
    Scalar dS = 0.0;
    Scalar dN = 0.0;
    Scalar dN_minus_dS = 0.0;
    Scalar p_positive = 1.0;
    Scalar p_negative = 1.0;
    Scalar total_branch_length = 0.0;

    bool has_dS = false;
    bool has_dN = false;
    bool has_dN_minus_dS = false;

    // Resampling confidence intervals (when samples > 0)
    std::vector<Scalar> quantiles_2_5;
    std::vector<Scalar> quantiles_median;
    std::vector<Scalar> quantiles_97_5;

    std::vector<nlohmann::json> to_legacy_row() const {
        auto f = [](Scalar v) -> nlohmann::json { return std::isfinite(v) ? nlohmann::json(v) : nlohmann::json(nullptr); };
        std::vector<nlohmann::json> row(11);
        row[0] = f(ES);
        row[1] = f(EN);
        row[2] = f(S);
        row[3] = f(N);
        row[4] = f(P_S);
        row[5] = has_dS ? f(dS) : nullptr;
        row[6] = has_dN ? f(dN) : nullptr;
        row[7] = has_dN_minus_dS ? f(dN_minus_dS) : nullptr;
        row[8] = f(p_positive);
        row[9] = f(p_negative);
        row[10] = f(total_branch_length);
        return row;
    }
};

/**
 * Branch-level statistical results for SLAC (11 standard columns)
 */
struct SLACBranchResult {
    std::string branch_name;
    Scalar ES = 0.0;
    Scalar EN = 0.0;
    Scalar S = 0.0;
    Scalar N = 0.0;
    Scalar P_S = 0.0;
    Scalar dS = 0.0;
    Scalar dN = 0.0;
    Scalar dN_minus_dS = 0.0;
    Scalar p_positive = 1.0;
    Scalar p_negative = 1.0;
    Scalar branch_length = 0.0;

    bool has_dS = false;
    bool has_dN = false;
    bool has_dN_minus_dS = false;

    std::vector<nlohmann::json> to_legacy_row() const {
        auto f = [](Scalar v) -> nlohmann::json { return std::isfinite(v) ? nlohmann::json(v) : nlohmann::json(nullptr); };
        std::vector<nlohmann::json> row(11);
        row[0] = f(ES);
        row[1] = f(EN);
        row[2] = f(S);
        row[3] = f(N);
        row[4] = f(P_S);
        row[5] = has_dS ? f(dS) : nullptr;
        row[6] = has_dN ? f(dN) : nullptr;
        row[7] = has_dN_minus_dS ? f(dN_minus_dS) : nullptr;
        row[8] = f(p_positive);
        row[9] = f(p_negative);
        row[10] = f(branch_length);
        return row;
    }
};

/**
 * Branch-site reconstructed sequences and substitution counts
 */
struct SLACBranchSiteAttributes {
    std::vector<std::string> codons;
    std::vector<std::string> amino_acids;
    std::vector<Scalar> syn_subs;
    std::vector<Scalar> nonsyn_subs;
};

/**
 * SLAC Analysis Configuration Settings
 */
struct SLACSettings {
    Scalar p_value_threshold = 0.1;
    size_t samples = 100;
    std::string test_branches = "All";
    std::string test_branch_regex = "";
    std::vector<std::string> test_branch_names = {};
    bool full_model = true;
    bool quiet = false;
    bool all_sites = false;
    unsigned int random_seed = 42;
};

/**
 * Complete SLAC Execution Result
 */
struct SLACResult {
    SLACSettings settings;
    Scalar baseline_log_l = 0.0;
    Scalar baseline_aicc = 0.0;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    GTRParameters gtr_rates;
    MG94Parameters mg94_params;
    Scalar global_omega = 1.0;

    Scalar total_tree_length = 0.0;
    Scalar total_tested_tree_length = 0.0;
    size_t num_tested_branches = 0;
    size_t num_background_branches = 0;
    std::vector<std::string> tested_branch_names;
    std::vector<std::string> background_branch_names;

    // Site results for RESOLVED and AVERAGED modes
    std::vector<SLACSiteResult> resolved_sites;
    std::vector<SLACSiteResult> averaged_sites;

    // Branch results for RESOLVED and AVERAGED modes
    std::vector<SLACBranchResult> resolved_branches;
    std::vector<SLACBranchResult> averaged_branches;

    // Branch site attributes: [branch_name] -> attributes
    std::unordered_map<std::string, SLACBranchSiteAttributes> branch_site_attrs;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;

    size_t total_sites = 0;
    size_t diversifying_sites = 0;
    size_t purifying_sites = 0;
    size_t neutral_sites = 0;
    double runtime_seconds = 0.0;

    Tree tree;
    Alignment aln;

nlohmann::json to_legacy_json(
        const std::string& input_filepath = "",
        const std::string& tree_string = ""
    ) const;

nlohmann::json to_modern_json(
        const std::string& input_filepath = "",
        const std::string& tree_string = "",
        const Provenance& prov = {}
    ) const;
};

/**
 * SLAC Analysis Engine
 */
class SLACAnalyzer {
public:
    Tree tree;
    Alignment aln;
    MG94Parameters base_params;
    SLACSettings settings;

    bool has_gtr_fit = false;
    Scalar gtr_log_l = 0.0;
    Scalar gtr_aicc = 0.0;
    GTRParameters gtr_rates;
    std::unordered_map<std::string, Scalar> gtr_branch_lengths;

    Scalar global_log_l = 0.0;
    Scalar global_aicc = 0.0;
    Scalar conversion_factor = 1.0;

    std::vector<bool> is_test_branch;
    std::vector<std::string> test_branch_names;
    std::vector<std::string> bg_branch_names;
    size_t num_tested = 0;
    size_t num_background = 0;
    Scalar total_tested_length = 0.0;

    MG94Matrix base_mg94_matrix;
    std::vector<Matrix> branch_transition_matrices;
    std::vector<size_t> leaf_to_taxon;

    SLACAnalyzer(Tree t, Alignment a, MG94Parameters params = MG94Parameters{}, SLACSettings s = SLACSettings{})
        : tree(std::move(t)), aln(std::move(a)), base_params(params), settings(std::move(s)) {
        init_leaf_mapping();
        partition_branches();
        prepare_branch_lengths();
    }

    static SLACAnalyzer create_and_fit(
        Tree input_tree,
        Alignment aln,
        SLACSettings settings = SLACSettings{},
        std::function<void(const std::string&, double)> progress_cb = nullptr
    ) {
        if (progress_cb) progress_cb("Phase 1: Fitting Nucleotide GTR Model", 0.1);
        GTRFitter gtr_fitter(input_tree, aln);
        auto gtr_res = gtr_fitter.fit();

        if (progress_cb) progress_cb("Phase 2: Refining under Global MG94 Model", 0.3);
        MG94Parameters base_p;
        base_p.theta_AC = gtr_res.params.theta_AC;
        base_p.theta_AT = gtr_res.params.theta_AT;
        base_p.theta_CG = gtr_res.params.theta_CG;
        base_p.theta_CT = gtr_res.params.theta_CT;
        base_p.theta_GT = gtr_res.params.theta_GT;

        MG94Fitter mg_fitter(gtr_res.tree, aln);
        FitResult mg_res;
        if (settings.full_model) {
            mg_res = mg_fitter.fit_full_model(1.0, base_p, progress_cb);
            base_p = mg_res.params;
        } else {
            mg_res = mg_fitter.fit_omega_and_scale(1.0, base_p);
            base_p.alpha = 1.0;
            base_p.beta = mg_res.x_opt(0);
        }

        SLACAnalyzer analyzer(mg_res.tree, std::move(aln), base_p, settings);
        analyzer.global_log_l = mg_res.log_likelihood;
        size_t K_mg = 5 + 1 + (mg_res.tree.num_nodes() - 1);
        size_t N_codons = analyzer.aln.num_codons;
        analyzer.global_aicc = hyphy::core::stats::compute_aicc(mg_res.log_likelihood, K_mg, N_codons);

        analyzer.has_gtr_fit = true;
        analyzer.gtr_log_l = gtr_res.log_likelihood;
        analyzer.gtr_aicc = gtr_res.aicc;
        analyzer.gtr_rates = gtr_res.params;
        for (const auto& node : gtr_res.tree.nodes) {
            if (node.id != gtr_res.tree.root_id) {
                analyzer.gtr_branch_lengths[node.name] = node.branch_length;
            }
        }

        return analyzer;
    }

    void init_leaf_mapping() {
        leaf_to_taxon = LikelihoodEngine::build_leaf_to_taxon_map(tree, aln);
    }

    void partition_branches() {
        auto sel = tree.select_branches(
            settings.test_branches,
            settings.test_branch_regex,
            settings.test_branch_names,
            true
        );
        is_test_branch = std::move(sel.is_selected);
        test_branch_names = std::move(sel.selected_names);
        bg_branch_names = std::move(sel.unselected_names);
        num_tested = sel.num_selected;
        num_background = sel.num_unselected;
    }

    void prepare_branch_lengths() {
        base_mg94_matrix.update(base_params, aln.pos_nuc_frequencies, aln.codon_frequencies_f3x4, *(aln.code ? aln.code : GeneticCode::universal()));
        Scalar Q_scale = base_mg94_matrix.scale_factor;
        conversion_factor = (Q_scale > 1e-12) ? (3.0 / Q_scale) : 1.0;

        total_tested_length = 0.0;
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                if (is_test_branch[node.id]) {
                    total_tested_length += node.branch_length;
                }
            }
        }

        // Branch transition matrices for ancestral reconstruction
        branch_transition_matrices.resize(tree.num_nodes());
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                Scalar bl_scaled = node.branch_length * conversion_factor;
                branch_transition_matrices[node.id] = base_mg94_matrix.transition_matrix(bl_scaled);
            }
        }
    }

    /**
     * Joint ML Ancestral State Reconstruction for a single pattern (workspace-reusing)
     */
    void reconstruct_joint_ml_pattern_into(
        size_t p,
        const std::vector<Matrix>& P_T,
        Matrix& M_flat,
        std::vector<int8_t>& ptr_flat,
        Vector& val,
        std::vector<int32_t>& stack,
        std::vector<int8_t>& out_states
    ) const {
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        const int S = code.num_sense_codons;
        const size_t num_nodes = tree.num_nodes();
        const auto& pattern = aln.patterns[p];

        M_flat.setOnes(S, static_cast<Eigen::Index>(num_nodes));
        ptr_flat.assign(num_nodes * static_cast<size_t>(S), 0);
        if (val.size() != S) val.resize(S);

        // Bottom-up pass with contiguous reads on P_T[nid].col(p_state) and M_flat.col(nid)
        for (int32_t node_id : tree.post_order) {
            const auto& node = tree.nodes[node_id];
            Scalar* M_node = M_flat.data() + static_cast<size_t>(node_id) * static_cast<size_t>(S);

            if (node.is_leaf) {
                size_t t_idx = leaf_to_taxon[node_id];
                if (t_idx != static_cast<size_t>(-1)) {
                    Eigen::Map<Vector> M_view(M_node, S);
                    LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, S, M_view);
                } else {
                    std::fill(M_node, M_node + S, 1.0);
                }
            }

            if (node_id != tree.root_id) {
                const Matrix& PT = P_T[node_id];
                Scalar* val_ptr = val.data();
                int8_t* ptr_node = ptr_flat.data() + static_cast<size_t>(node_id) * static_cast<size_t>(S);
                Scalar max_val = 0.0;

                for (int p_state = 0; p_state < S; ++p_state) {
                    const Scalar* PT_col = PT.data() + static_cast<size_t>(p_state) * static_cast<size_t>(S);
                    Scalar best_score = -1.0;
                    int8_t best_c = 0;
                    for (int c = 0; c < S; ++c) {
                        Scalar score = PT_col[c] * M_node[c];
                        if (score > best_score) {
                            best_score = score;
                            best_c = static_cast<int8_t>(c);
                        }
                    }
                    ptr_node[p_state] = best_c;
                    Scalar v = (best_score > 0.0) ? best_score : 0.0;
                    val_ptr[p_state] = v;
                    if (v > max_val) max_val = v;
                }

                if (max_val > 0.0) {
                    Scalar scale = 1.0 / max_val;
                    for (int p_state = 0; p_state < S; ++p_state) {
                        val_ptr[p_state] *= scale;
                    }
                }

                int32_t parent_id = node.parent_id;
                Scalar* M_parent = M_flat.data() + static_cast<size_t>(parent_id) * static_cast<size_t>(S);
                Scalar p_max = 0.0;
                for (int p_state = 0; p_state < S; ++p_state) {
                    M_parent[p_state] *= val_ptr[p_state];
                    if (M_parent[p_state] > p_max) p_max = M_parent[p_state];
                }
                if (p_max > 0.0 && p_max < 1e-100) {
                    Scalar p_scale = 1.0 / p_max;
                    for (int p_state = 0; p_state < S; ++p_state) {
                        M_parent[p_state] *= p_scale;
                    }
                }
            }
        }

        // Root selection
        int8_t root_state = 0;
        Scalar best_root_score = -1.0;
        const Scalar* M_root = M_flat.data() + static_cast<size_t>(tree.root_id) * static_cast<size_t>(S);
        for (int c = 0; c < S; ++c) {
            Scalar score = base_mg94_matrix.pi(c) * M_root[c];
            if (score > best_root_score) {
                best_root_score = score;
                root_state = static_cast<int8_t>(c);
            }
        }

        // Top-down traceback
        out_states.assign(num_nodes, -1);
        out_states[tree.root_id] = root_state;

        stack.clear();
        stack.push_back(tree.root_id);
        while (!stack.empty()) {
            int32_t curr = stack.back();
            stack.pop_back();
            const int8_t parent_st = out_states[curr];

            for (int32_t child_id : tree.nodes[curr].children) {
                out_states[child_id] = ptr_flat[static_cast<size_t>(child_id) * static_cast<size_t>(S) + static_cast<size_t>(parent_st)];
                stack.push_back(child_id);
            }
        }
    }

    /**
     * Joint ML Ancestral State Reconstruction for a single pattern
     */
    std::vector<int8_t> reconstruct_joint_ml_pattern(size_t p) const {
        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        int S = code.num_sense_codons;
        size_t num_nodes = tree.num_nodes();
        std::vector<Matrix> P_T(num_nodes);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                P_T[node.id] = branch_transition_matrices[node.id].transpose();
            }
        }
        Matrix M_flat(S, static_cast<Eigen::Index>(num_nodes));
        std::vector<int8_t> ptr_flat(num_nodes * static_cast<size_t>(S));
        Vector val(S);
        std::vector<int32_t> stack;
        std::vector<int8_t> out_states(num_nodes, -1);
        reconstruct_joint_ml_pattern_into(p, P_T, M_flat, ptr_flat, val, stack, out_states);
        return out_states;
    }

    /**
     * Compute full SLAC analysis
     */
    SLACResult run(
        std::function<void(const std::string&, double)> progress_cb = nullptr,
        bool show_progress = false,
        bool force_progress = false
    ) {
        auto start_time = std::chrono::high_resolution_clock::now();
        SLACResult res;
        res.settings = settings;
        res.baseline_log_l = global_log_l;
        res.baseline_aicc = global_aicc;
        res.gtr_log_l = gtr_log_l;
        res.gtr_aicc = gtr_aicc;
        res.gtr_rates = gtr_rates;
        res.mg94_params = base_params;
        res.global_omega = (base_params.alpha > 0.0) ? (base_params.beta / base_params.alpha) : base_params.beta;
        res.total_tested_tree_length = total_tested_length;
        res.num_tested_branches = num_tested;
        res.num_background_branches = num_background;
        res.tested_branch_names = test_branch_names;
        res.background_branch_names = bg_branch_names;
        res.gtr_branch_lengths = gtr_branch_lengths;
        res.total_sites = aln.num_codons;
        res.tree = tree;
        res.aln = aln;

        // Tree length
        res.total_tree_length = 0.0;
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                res.total_tree_length += node.branch_length;
            }
        }

        if (total_tested_length <= 0.0) {
            throw std::runtime_error("SLAC cannot be applied to a branch selection with total zero branch length.");
        }

        const auto& code = *(aln.code ? aln.code : GeneticCode::universal());
        int S = code.num_sense_codons;
        size_t num_sites = aln.num_codons;
        size_t num_nodes = tree.num_nodes();

        // 1. Precompute codon differences & potential matrices
        if (progress_cb) progress_cb("Precomputing codon pairwise difference and potential matrices", 0.35);
        SLACCodonMetric metric = SLACCodonMetric::compute(code, aln.nuc_frequencies, gtr_rates);

        // 2. Joint ML Ancestral State Reconstruction for each pattern (parallelized, flat workspace, transposed P)
        if (progress_cb) progress_cb("Performing joint maximum likelihood ancestral state reconstruction", 0.45);
        size_t num_patterns = aln.patterns.size();
        std::vector<Matrix> P_T(num_nodes);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id && node.parent_id != INVALID_INDEX) {
                P_T[node.id] = branch_transition_matrices[node.id].transpose();
            }
        }
        std::vector<std::vector<int8_t>> pattern_ancestors(num_patterns);

        int n_threads_asr = LikelihoodEngine::optimal_omp_threads(num_patterns, 4, 8);
        (void)n_threads_asr;
        #pragma omp parallel num_threads(n_threads_asr) if(num_patterns > 1 && n_threads_asr > 1)
        {
            Matrix M_flat(S, static_cast<Eigen::Index>(num_nodes));
            std::vector<int8_t> ptr_flat(num_nodes * static_cast<size_t>(S), 0);
            Vector val(S);
            std::vector<int32_t> stack;

            #pragma omp for schedule(dynamic)
            for (size_t p = 0; p < num_patterns; ++p) {
                reconstruct_joint_ml_pattern_into(
                    p, P_T, M_flat, ptr_flat, val, stack, pattern_ancestors[p]
                );
            }
        }

        // 3. Substitution counting on tested branches (bitmask tip encoding + deduplicated SLAC columns)
        if (progress_cb) progress_cb("Counting substitutions and evaluating binomial selection tests", 0.6);

        // Map node_id -> tested branch index (or -1)
        std::vector<int> node_to_tested_idx(num_nodes, -1);
        std::vector<Scalar> branch_tested_lengths(num_tested, 0.0);
        size_t t_cnt = 0;
        for (size_t i = 0; i < num_nodes; ++i) {
            if (i != static_cast<size_t>(tree.root_id) && is_test_branch[i]) {
                node_to_tested_idx[i] = static_cast<int>(t_cnt);
                branch_tested_lengths[t_cnt] = tree.nodes[i].branch_length;
                t_cnt++;
            }
        }

        const size_t num_taxa = aln.num_taxa;
        const bool use_bitmask_tips = (S <= 64);

        // Prebuild O(1) 16x16x16 -> uint64_t codon mask lookup table when S <= 64
        std::vector<uint64_t> mask_lut;
        std::vector<uint64_t> tip_masks; // column-major by site: tip_masks[s * num_taxa + t]
        std::vector<std::vector<std::vector<int8_t>>> fallback_tip_candidates;

        if (use_bitmask_tips) {
            mask_lut.assign(4096, 0ULL);
            for (int m1 = 0; m1 < 16; ++m1) {
                if (m1 == 0) continue;
                for (int m2 = 0; m2 < 16; ++m2) {
                    if (m2 == 0) continue;
                    for (int m3 = 0; m3 < 16; ++m3) {
                        if (m3 == 0) continue;
                        uint64_t mask = 0ULL;
                        for (int n1 = 0; n1 < 4; ++n1) {
                            if ((m1 & (1 << n1)) == 0) continue;
                            for (int n2 = 0; n2 < 4; ++n2) {
                                if ((m2 & (1 << n2)) == 0) continue;
                                for (int n3 = 0; n3 < 4; ++n3) {
                                    if ((m3 & (1 << n3)) == 0) continue;
                                    int8_t s_cod = code.codon_lookup[n1][n2][n3];
                                    if (s_cod >= 0) {
                                        mask |= (1ULL << s_cod);
                                    }
                                }
                            }
                        }
                        mask_lut[(m1 << 8) | (m2 << 4) | m3] = mask;
                    }
                }
            }

            tip_masks.resize(num_sites * num_taxa, 0ULL);
            int n_threads_tips = LikelihoodEngine::optimal_omp_threads(num_taxa, 4, 8);
            (void)n_threads_tips;
            #pragma omp parallel for schedule(static) num_threads(n_threads_tips) if(num_taxa > 1 && n_threads_tips > 1)
            for (size_t t = 0; t < num_taxa; ++t) {
                const auto& raw_seq = aln.sequences[t].raw_seq;
                for (size_t s = 0; s < num_sites; ++s) {
                    uint8_t m1 = decode_iupac_nuc_bits(raw_seq[3 * s]);
                    uint8_t m2 = decode_iupac_nuc_bits(raw_seq[3 * s + 1]);
                    uint8_t m3 = decode_iupac_nuc_bits(raw_seq[3 * s + 2]);
                    tip_masks[s * num_taxa + t] = (m1 && m2 && m3) ? mask_lut[(m1 << 8) | (m2 << 4) | m3] : 0ULL;
                }
            }
        } else {
            fallback_tip_candidates.assign(num_taxa, std::vector<std::vector<int8_t>>(num_sites));
            for (size_t t = 0; t < num_taxa; ++t) {
                const auto& raw_seq = aln.sequences[t].raw_seq;
                for (size_t s = 0; s < num_sites; ++s) {
                    fallback_tip_candidates[t][s] = resolve_codon_to_sense(raw_seq[3 * s], raw_seq[3 * s + 1], raw_seq[3 * s + 2], code);
                }
            }
        }

        // Deduplicate sites by (aln.site_to_pattern[s], tip column masks/candidates) into unique SLAC columns
        std::vector<size_t> site_to_slac_pat(num_sites, 0);
        std::vector<size_t> slac_pat_orig_pat;
        std::vector<std::vector<size_t>> slac_pat_sites;
        if (use_bitmask_tips) {
            std::unordered_map<uint64_t, std::vector<size_t>> bucket_map;
            bucket_map.reserve(num_sites);
            for (size_t s = 0; s < num_sites; ++s) {
                size_t orig_p = aln.site_to_pattern[s];
                const uint64_t* col_s = tip_masks.data() + s * num_taxa;
                uint64_t h = static_cast<uint64_t>(orig_p) * 1099511628211ULL ^ 14695981039346656037ULL;
                for (size_t t = 0; t < num_taxa; ++t) {
                    h ^= col_s[t] + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
                }
                auto& cand_ids = bucket_map[h];
                size_t matched = static_cast<size_t>(-1);
                for (size_t u : cand_ids) {
                    if (slac_pat_orig_pat[u] == orig_p) {
                        size_t r_site = slac_pat_sites[u][0];
                        if (std::equal(col_s, col_s + num_taxa, tip_masks.data() + r_site * num_taxa)) {
                            matched = u;
                            break;
                        }
                    }
                }
                if (matched == static_cast<size_t>(-1)) {
                    matched = slac_pat_sites.size();
                    slac_pat_orig_pat.push_back(orig_p);
                    slac_pat_sites.push_back({s});
                    cand_ids.push_back(matched);
                } else {
                    slac_pat_sites[matched].push_back(s);
                }
                site_to_slac_pat[s] = matched;
            }
        } else {
            slac_pat_sites.resize(num_sites);
            slac_pat_orig_pat.resize(num_sites);
            for (size_t s = 0; s < num_sites; ++s) {
                slac_pat_sites[s] = {s};
                slac_pat_orig_pat[s] = aln.site_to_pattern[s];
                site_to_slac_pat[s] = s;
            }
        }

        const size_t num_slac_pats = slac_pat_sites.size();
        std::vector<uint64_t> slac_pat_full_masks;
        std::vector<uint64_t> slac_pat_res_masks;

        if (use_bitmask_tips) {
            slac_pat_full_masks.resize(num_slac_pats * num_taxa, 0ULL);
            slac_pat_res_masks.resize(num_slac_pats * num_taxa, 0ULL);
            int n_threads_res = LikelihoodEngine::optimal_omp_threads(num_slac_pats, 8, 8);
            (void)n_threads_res;
            #pragma omp parallel num_threads(n_threads_res) if(num_slac_pats > 1 && n_threads_res > 1)
            {
                std::vector<int> counts(S, 0);
                #pragma omp for schedule(static)
                for (size_t u = 0; u < num_slac_pats; ++u) {
                    size_t rep_s = slac_pat_sites[u][0];
                    const uint64_t* src = tip_masks.data() + rep_s * num_taxa;
                    uint64_t* dst_full = slac_pat_full_masks.data() + u * num_taxa;
                    uint64_t* dst_res = slac_pat_res_masks.data() + u * num_taxa;
                    std::fill(counts.begin(), counts.end(), 0);
                    for (size_t t = 0; t < num_taxa; ++t) {
                        uint64_t m = src[t];
                        dst_full[t] = m;
                        if (slac_popcount64(m) == 1) {
                            counts[slac_ctz64(m)]++;
                        }
                    }
                    for (size_t t = 0; t < num_taxa; ++t) {
                        uint64_t m = dst_full[t];
                        if (slac_popcount64(m) <= 1) {
                            dst_res[t] = m;
                        } else {
                            int max_cnt = 0;
                            uint64_t tmp = m;
                            while (tmp) {
                                int c = slac_ctz64(tmp);
                                tmp &= (tmp - 1);
                                if (counts[c] > max_cnt) max_cnt = counts[c];
                            }
                            if (max_cnt > 0) {
                                uint64_t rmask = 0ULL;
                                tmp = m;
                                while (tmp) {
                                    int c = slac_ctz64(tmp);
                                    tmp &= (tmp - 1);
                                    if (counts[c] == max_cnt) rmask |= (1ULL << c);
                                }
                                dst_res[t] = rmask;
                            } else {
                                dst_res[t] = m;
                            }
                        }
                    }
                }
            }
        }

        std::vector<std::array<Scalar, 5>> pat_acc_res(num_slac_pats, {0.0, 0.0, 0.0, 0.0, total_tested_length});
        std::vector<std::array<Scalar, 5>> pat_acc_avg(num_slac_pats, {0.0, 0.0, 0.0, 0.0, total_tested_length});
        std::vector<std::array<Scalar, 4>> branch_acc_res(num_tested, {0.0, 0.0, 0.0, 0.0});
        std::vector<std::array<Scalar, 4>> branch_acc_avg(num_tested, {0.0, 0.0, 0.0, 0.0});

        // Pre-insert all branch attribute maps so parallel workers write only disjoint site slots
        std::unordered_map<std::string, SLACBranchSiteAttributes> branch_attrs;
        std::vector<SLACBranchSiteAttributes*> node_bsa_ptrs(num_nodes, nullptr);
        for (const auto& node : tree.nodes) {
            if (node.id != tree.root_id) {
                SLACBranchSiteAttributes bsa;
                bsa.codons.resize(num_sites, "---");
                bsa.amino_acids.resize(num_sites, "-");
                bsa.syn_subs.resize(num_sites, 0.0);
                bsa.nonsyn_subs.resize(num_sites, 0.0);
                auto [it, inserted] = branch_attrs.emplace(node.name, std::move(bsa));
                (void)inserted;
                node_bsa_ptrs[node.id] = &it->second;
            }
        }

        // Main substitution counting loop parallelized over deduplicated SLAC columns
        int n_threads_cnt = LikelihoodEngine::optimal_omp_threads(num_slac_pats, 4, 8);
        (void)n_threads_cnt;
        #pragma omp parallel num_threads(n_threads_cnt) if(num_slac_pats > 1 && n_threads_cnt > 1)
        {
            std::vector<std::array<Scalar, 4>> local_br_res(num_tested, {0.0, 0.0, 0.0, 0.0});
            std::vector<std::array<Scalar, 4>> local_br_avg(num_tested, {0.0, 0.0, 0.0, 0.0});
            std::vector<int> fallback_counts;
            if (!use_bitmask_tips) fallback_counts.resize(S, 0);

            #pragma omp for schedule(static)
            for (size_t u = 0; u < num_slac_pats; ++u) {
                const size_t orig_p = slac_pat_orig_pat[u];
                const auto& anc_vec = pattern_ancestors[orig_p];
                const auto& pat_sites = slac_pat_sites[u];
                const size_t rep_s = pat_sites[0];
                const Scalar mult = static_cast<Scalar>(pat_sites.size());

                if (!use_bitmask_tips) {
                    std::fill(fallback_counts.begin(), fallback_counts.end(), 0);
                    for (size_t t = 0; t < num_taxa; ++t) {
                        if (fallback_tip_candidates[t][rep_s].size() == 1) {
                            fallback_counts[fallback_tip_candidates[t][rep_s][0]]++;
                        }
                    }
                }

                for (size_t node_id = 0; node_id < num_nodes; ++node_id) {
                    if (node_id == static_cast<size_t>(tree.root_id)) continue;
                    const auto& node = tree.nodes[node_id];
                    int32_t parent_id = node.parent_id;
                    if (parent_id < 0) continue;

                    int8_t parent_st = anc_vec[parent_id];
                    if (parent_st < 0 || parent_st >= S) continue;

                    bool is_tested = is_test_branch[node_id];
                    int t_idx = node_to_tested_idx[node_id];
                    Scalar bl = node.branch_length;
                    Scalar rel_bl = bl / total_tested_length;
                    SLACBranchSiteAttributes* bsa_ptr = node_bsa_ptrs[node_id];

                    int8_t child_st = -1;
                    uint64_t full_mask = 0ULL;
                    uint64_t res_mask = 0ULL;
                    const std::vector<int8_t>* cand_ptr = nullptr;
                    std::vector<int8_t> resolved_cand_fb;

                    if (node.is_leaf) {
                        size_t taxon_idx = leaf_to_taxon[node_id];
                        if (use_bitmask_tips) {
                            if (taxon_idx != static_cast<size_t>(-1)) {
                                full_mask = slac_pat_full_masks[u * num_taxa + taxon_idx];
                                res_mask = slac_pat_res_masks[u * num_taxa + taxon_idx];
                            }
                            int pc = slac_popcount64(full_mask);
                            if (pc == 1) {
                                child_st = static_cast<int8_t>(slac_ctz64(full_mask));
                            } else if (pc == 0) {
                                child_st = -1;
                            } else {
                                child_st = -2;
                            }
                        } else {
                            if (taxon_idx != static_cast<size_t>(-1)) {
                                cand_ptr = &fallback_tip_candidates[taxon_idx][rep_s];
                            }
                            if (cand_ptr && cand_ptr->size() == 1) {
                                child_st = (*cand_ptr)[0];
                            } else if (!cand_ptr || cand_ptr->empty()) {
                                child_st = -1;
                            } else {
                                child_st = -2;
                            }
                        }
                    } else {
                        child_st = anc_vec[node_id];
                    }

                    // Format branch attributes once per unique SLAC column and write to disjoint site slots
                    if (bsa_ptr) {
                        std::string bsa_codon = "---";
                        std::string bsa_aa = "-";
                        Scalar bsa_syn = 0.0;
                        Scalar bsa_nsyn = 0.0;

                        if (child_st >= 0 && child_st < S) {
                            bsa_codon = code.sense_codons[child_st];
                            bsa_aa = std::string(1, code.sense_codon_aa[child_st]);
                            bsa_syn = metric.OPS(parent_st, child_st);
                            bsa_nsyn = metric.OPN(parent_st, child_st);
                        } else if (child_st == -2 && ((use_bitmask_tips && full_mask != 0ULL) || (!use_bitmask_tips && cand_ptr && !cand_ptr->empty()))) {
                            if (use_bitmask_tips) {
                                int first_c = slac_ctz64(full_mask);
                                bsa_codon = code.sense_codons[first_c];
                                std::string aa_set;
                                Scalar s_sum = 0.0, n_sum = 0.0;
                                uint64_t tmp = full_mask;
                                int k_cand = 0;
                                while (tmp) {
                                    int c = slac_ctz64(tmp);
                                    tmp &= (tmp - 1);
                                    char a = code.sense_codon_aa[c];
                                    if (aa_set.find(a) == std::string::npos) aa_set += a;
                                    s_sum += metric.OPS(parent_st, c);
                                    n_sum += metric.OPN(parent_st, c);
                                    ++k_cand;
                                }
                                bsa_aa = std::move(aa_set);
                                bsa_syn = s_sum / static_cast<Scalar>(k_cand);
                                bsa_nsyn = n_sum / static_cast<Scalar>(k_cand);
                            } else {
                                bsa_codon = code.sense_codons[(*cand_ptr)[0]];
                                std::string aa_set;
                                Scalar s_sum = 0.0, n_sum = 0.0;
                                for (int8_t c : *cand_ptr) {
                                    char a = code.sense_codon_aa[c];
                                    if (aa_set.find(a) == std::string::npos) aa_set += a;
                                    s_sum += metric.OPS(parent_st, c);
                                    n_sum += metric.OPN(parent_st, c);
                                }
                                bsa_aa = std::move(aa_set);
                                bsa_syn = s_sum / static_cast<Scalar>(cand_ptr->size());
                                bsa_nsyn = n_sum / static_cast<Scalar>(cand_ptr->size());
                            }
                        }

                        if (pat_sites.size() == 1) {
                            bsa_ptr->codons[rep_s] = std::move(bsa_codon);
                            bsa_ptr->amino_acids[rep_s] = std::move(bsa_aa);
                            bsa_ptr->syn_subs[rep_s] = bsa_syn;
                            bsa_ptr->nonsyn_subs[rep_s] = bsa_nsyn;
                        } else {
                            for (size_t s : pat_sites) {
                                bsa_ptr->codons[s] = bsa_codon;
                                bsa_ptr->amino_acids[s] = bsa_aa;
                                bsa_ptr->syn_subs[s] = bsa_syn;
                                bsa_ptr->nonsyn_subs[s] = bsa_nsyn;
                            }
                        }
                    }

                    if (!is_tested) continue;

                    if (child_st >= 0 && child_st < S) {
                        Scalar eps = metric.EPS(parent_st, child_st);
                        Scalar epn = metric.EPN(parent_st, child_st);
                        Scalar ops = metric.OPS(parent_st, child_st);
                        Scalar opn = metric.OPN(parent_st, child_st);

                        Scalar es_site = eps * rel_bl;
                        Scalar en_site = epn * rel_bl;

                        pat_acc_res[u][0] += es_site;
                        pat_acc_res[u][1] += en_site;
                        pat_acc_res[u][2] += ops;
                        pat_acc_res[u][3] += opn;

                        pat_acc_avg[u][0] += es_site;
                        pat_acc_avg[u][1] += en_site;
                        pat_acc_avg[u][2] += ops;
                        pat_acc_avg[u][3] += opn;

                        local_br_res[t_idx][0] += mult * eps;
                        local_br_res[t_idx][1] += mult * epn;
                        local_br_res[t_idx][2] += mult * ops;
                        local_br_res[t_idx][3] += mult * opn;

                        local_br_avg[t_idx][0] += mult * eps;
                        local_br_avg[t_idx][1] += mult * epn;
                        local_br_avg[t_idx][2] += mult * ops;
                        local_br_avg[t_idx][3] += mult * opn;
                    } else if (child_st == -1) {
                        pat_acc_res[u][4] -= bl;
                        pat_acc_avg[u][4] -= bl;

                        Scalar eps = metric.EPS(parent_st, parent_st);
                        Scalar epn = metric.EPN(parent_st, parent_st);
                        local_br_res[t_idx][0] += mult * eps;
                        local_br_res[t_idx][1] += mult * epn;
                        local_br_avg[t_idx][0] += mult * eps;
                        local_br_avg[t_idx][1] += mult * epn;
                    } else if (child_st == -2) {
                        Scalar eps_avg = 0.0, epn_avg = 0.0, ops_avg = 0.0, opn_avg = 0.0;
                        Scalar eps_res = 0.0, epn_res = 0.0, ops_res = 0.0, opn_res = 0.0;

                        if (use_bitmask_tips && full_mask != 0ULL) {
                            int k_cand = 0;
                            uint64_t tmp = full_mask;
                            while (tmp) {
                                int c = slac_ctz64(tmp);
                                tmp &= (tmp - 1);
                                eps_avg += metric.EPS(parent_st, c);
                                epn_avg += metric.EPN(parent_st, c);
                                ops_avg += metric.OPS(parent_st, c);
                                opn_avg += metric.OPN(parent_st, c);
                                ++k_cand;
                            }
                            Scalar inv_k = 1.0 / static_cast<Scalar>(k_cand);
                            eps_avg *= inv_k;
                            epn_avg *= inv_k;
                            ops_avg *= inv_k;
                            opn_avg *= inv_k;

                            int k_res = 0;
                            tmp = res_mask;
                            while (tmp) {
                                int c = slac_ctz64(tmp);
                                tmp &= (tmp - 1);
                                eps_res += metric.EPS(parent_st, c);
                                epn_res += metric.EPN(parent_st, c);
                                ops_res += metric.OPS(parent_st, c);
                                opn_res += metric.OPN(parent_st, c);
                                ++k_res;
                            }
                            Scalar inv_kr = 1.0 / static_cast<Scalar>(k_res);
                            eps_res *= inv_kr;
                            epn_res *= inv_kr;
                            ops_res *= inv_kr;
                            opn_res *= inv_kr;
                        } else if (cand_ptr && !cand_ptr->empty()) {
                            for (int8_t c : *cand_ptr) {
                                eps_avg += metric.EPS(parent_st, c);
                                epn_avg += metric.EPN(parent_st, c);
                                ops_avg += metric.OPS(parent_st, c);
                                opn_avg += metric.OPN(parent_st, c);
                            }
                            Scalar inv_k = 1.0 / static_cast<Scalar>(cand_ptr->size());
                            eps_avg *= inv_k;
                            epn_avg *= inv_k;
                            ops_avg *= inv_k;
                            opn_avg *= inv_k;

                            int max_cnt = 0;
                            for (int8_t c : *cand_ptr) {
                                if (fallback_counts[c] > max_cnt) max_cnt = fallback_counts[c];
                            }
                            resolved_cand_fb.clear();
                            if (max_cnt > 0) {
                                for (int8_t c : *cand_ptr) {
                                    if (fallback_counts[c] == max_cnt) resolved_cand_fb.push_back(c);
                                }
                            } else {
                                resolved_cand_fb = *cand_ptr;
                            }
                            for (int8_t c : resolved_cand_fb) {
                                eps_res += metric.EPS(parent_st, c);
                                epn_res += metric.EPN(parent_st, c);
                                ops_res += metric.OPS(parent_st, c);
                                opn_res += metric.OPN(parent_st, c);
                            }
                            Scalar inv_kr = 1.0 / static_cast<Scalar>(resolved_cand_fb.size());
                            eps_res *= inv_kr;
                            epn_res *= inv_kr;
                            ops_res *= inv_kr;
                            opn_res *= inv_kr;
                        } else {
                            continue;
                        }

                        pat_acc_avg[u][0] += eps_avg * rel_bl;
                        pat_acc_avg[u][1] += epn_avg * rel_bl;
                        pat_acc_avg[u][2] += ops_avg;
                        pat_acc_avg[u][3] += opn_avg;

                        local_br_avg[t_idx][0] += mult * eps_avg;
                        local_br_avg[t_idx][1] += mult * epn_avg;
                        local_br_avg[t_idx][2] += mult * ops_avg;
                        local_br_avg[t_idx][3] += mult * opn_avg;

                        pat_acc_res[u][0] += eps_res * rel_bl;
                        pat_acc_res[u][1] += epn_res * rel_bl;
                        pat_acc_res[u][2] += ops_res;
                        pat_acc_res[u][3] += opn_res;

                        local_br_res[t_idx][0] += mult * eps_res;
                        local_br_res[t_idx][1] += mult * epn_res;
                        local_br_res[t_idx][2] += mult * ops_res;
                        local_br_res[t_idx][3] += mult * opn_res;
                    }
                }
            }

            #pragma omp critical
            {
                for (size_t b = 0; b < num_tested; ++b) {
                    for (int m = 0; m < 4; ++m) {
                        branch_acc_res[b][m] += local_br_res[b][m];
                        branch_acc_avg[b][m] += local_br_avg[b][m];
                    }
                }
            }
        }

        // Expand deduplicated SLAC column accumulators back to sites
        std::vector<std::array<Scalar, 5>> site_acc_res(num_sites);
        std::vector<std::array<Scalar, 5>> site_acc_avg(num_sites);
        for (size_t s = 0; s < num_sites; ++s) {
            size_t u = site_to_slac_pat[s];
            site_acc_res[s] = pat_acc_res[u];
            site_acc_avg[s] = pat_acc_avg[u];
        }

        // 4. Normalize and finalize site-level statistics
        res.resolved_sites.resize(num_sites);
        res.averaged_sites.resize(num_sites);

        auto finalize_site_stats = [&](const std::array<Scalar, 5>& acc, size_t s) -> SLACSiteResult {
            SLACSiteResult sr;
            sr.site_index = s;
            Scalar k = acc[4]; // effective branch length
            sr.total_branch_length = k;

            sr.ES = acc[0];
            sr.EN = acc[1];
            sr.S = acc[2];
            sr.N = acc[3];

            if (k > 0.0) {
                Scalar sc = total_tested_length / k;
                sr.ES *= sc;
                sr.EN *= sc;
            }

            Scalar total_exp = sr.ES + sr.EN;
            sr.P_S = (total_exp > 0.0) ? (sr.ES / total_exp) : 0.0;

            if (sr.ES > 0.0) {
                sr.dS = sr.S / sr.ES;
                sr.has_dS = true;
            } else {
                sr.dS = 0.0;
                sr.has_dS = false;
            }

            if (sr.EN > 0.0) {
                sr.dN = sr.N / sr.EN;
                sr.has_dN = true;
            } else {
                sr.dN = 0.0;
                sr.has_dN = false;
            }

            if (sr.has_dS && sr.has_dN && k > 0.0) {
                sr.dN_minus_dS = (sr.dN - sr.dS) / k;
                sr.has_dN_minus_dS = true;
            } else {
                sr.dN_minus_dS = 0.0;
                sr.has_dN_minus_dS = false;
            }

            Scalar total_subs = sr.S + sr.N;
            if (total_subs > 0.0) {
                sr.p_positive = extended_bin_tail(total_subs, sr.P_S, sr.S);
                if (sr.S <= 0.0) {
                    sr.p_negative = 1.0;
                } else {
                    sr.p_negative = 1.0 - extended_bin_tail(total_subs, sr.P_S, std::max(0.0, sr.S - 1.0));
                }
            } else {
                sr.p_positive = 1.0;
                sr.p_negative = 1.0;
            }

            return sr;
        };

        SiteVisualizer viz(num_sites, num_sites, SiteVisualizerConfig{
            .method_name = "SLAC",
            .p_value_threshold = settings.p_value_threshold,
            .pos_label = "positive",
            .neg_label = "negative",
            .sig_label = "significant",
            .quiet = !show_progress,
            .force_tty = force_progress,
            .enable_chart = true
        });

        for (size_t s = 0; s < num_sites; ++s) {
            res.resolved_sites[s] = finalize_site_stats(site_acc_res[s], s);
            res.averaged_sites[s] = finalize_site_stats(site_acc_avg[s], s);

            Scalar p_pos = res.resolved_sites[s].p_positive;
            Scalar p_neg = res.resolved_sites[s].p_negative;
            Scalar p_min = std::min(p_pos, p_neg);

            SiteSelectionType type = SiteSelectionType::Neutral;
            std::string detail;
            Scalar metric = res.resolved_sites[s].dN_minus_dS;

            if (p_pos <= settings.p_value_threshold) {
                res.diversifying_sites++;
                type = SiteSelectionType::Positive;
                detail = "▲ dN-dS=" + SiteVisualizer::format_scalar(metric, 2) + ", p=" + SiteVisualizer::format_pvalue(p_pos);
            } else if (p_neg <= settings.p_value_threshold) {
                res.purifying_sites++;
                type = SiteSelectionType::Negative;
                detail = "▼ dN-dS=" + SiteVisualizer::format_scalar(metric, 2) + ", p=" + SiteVisualizer::format_pvalue(p_neg);
            } else {
                res.neutral_sites++;
            }

            viz.record_site(s, type, p_min, metric, detail);
        }

        viz.finish();

        // 5. Finalize branch-level statistics
        res.resolved_branches.resize(num_tested);
        res.averaged_branches.resize(num_tested);

        auto finalize_branch_stats = [&](const std::array<Scalar, 4>& acc, const std::string& bname, Scalar bl) -> SLACBranchResult {
            SLACBranchResult br;
            br.branch_name = bname;
            br.branch_length = bl;
            br.ES = acc[0];
            br.EN = acc[1];
            br.S = acc[2];
            br.N = acc[3];

            Scalar total_exp = br.ES + br.EN;
            br.P_S = (total_exp > 0.0) ? (br.ES / total_exp) : 0.0;

            if (br.ES > 0.0) {
                br.dS = br.S / br.ES;
                br.has_dS = true;
            }
            if (br.EN > 0.0) {
                br.dN = br.N / br.EN;
                br.has_dN = true;
            }
            if (br.has_dS && br.has_dN && bl > 0.0) {
                br.dN_minus_dS = (br.dN - br.dS) / bl;
                br.has_dN_minus_dS = true;
            }

            Scalar total_subs = br.S + br.N;
            if (total_subs > 0.0) {
                br.p_positive = extended_bin_tail(total_subs, br.P_S, br.S);
                if (br.S <= 0.0) {
                    br.p_negative = 1.0;
                } else {
                    br.p_negative = 1.0 - extended_bin_tail(total_subs, br.P_S, std::max(0.0, br.S - 1.0));
                }
            } else {
                br.p_positive = 1.0;
                br.p_negative = 1.0;
            }

            return br;
        };

        for (size_t b = 0; b < num_tested; ++b) {
            res.resolved_branches[b] = finalize_branch_stats(branch_acc_res[b], test_branch_names[b], branch_tested_lengths[b]);
            res.averaged_branches[b] = finalize_branch_stats(branch_acc_avg[b], test_branch_names[b], branch_tested_lengths[b]);
        }

        res.branch_site_attrs = std::move(branch_attrs);

        // 6. Ancestral State Resampling (Confidence Intervals) when samples > 0
        if (settings.samples > 0) {
            if (progress_cb) progress_cb("Generating ancestral sequence samples for confidence intervals", 0.75);

            const size_t n_samp = settings.samples;

            // Precompute conditional likelihood prunings pattern_L[p](c, node_id) in parallel using Eigen BLAS GEMV
            std::vector<Matrix> pattern_L(num_patterns, Matrix::Ones(S, static_cast<Eigen::Index>(num_nodes)));
            int n_threads_pl = LikelihoodEngine::optimal_omp_threads(num_patterns, 4, 8);
            (void)n_threads_pl;
            #pragma omp parallel num_threads(n_threads_pl) if(num_patterns > 1 && n_threads_pl > 1)
            {
                Vector val(S);
                #pragma omp for schedule(dynamic)
                for (size_t p = 0; p < num_patterns; ++p) {
                    const auto& pattern = aln.patterns[p];
                    Matrix& L_mat = pattern_L[p];
                    for (int32_t node_id : tree.post_order) {
                        const auto& node = tree.nodes[node_id];
                        if (node.is_leaf) {
                            size_t t_idx = leaf_to_taxon[node_id];
                            auto col_view = L_mat.col(node_id);
                            LikelihoodEngine::init_leaf_likelihood(pattern, t_idx, S, col_view);
                        }

                        if (node_id != tree.root_id) {
                            int8_t exact_leaf_st = -1;
                            if (node.is_leaf) {
                                size_t t_idx = leaf_to_taxon[node_id];
                                if (t_idx != static_cast<size_t>(-1) && t_idx < pattern.states.size()) {
                                    int8_t st = pattern.states[t_idx];
                                    if (st >= 0 && st < S) exact_leaf_st = st;
                                }
                            }
                            if (exact_leaf_st >= 0) {
                                val = branch_transition_matrices[node_id].col(exact_leaf_st);
                            } else {
                                val.noalias() = branch_transition_matrices[node_id] * L_mat.col(node_id);
                            }
                            Scalar max_v = val.maxCoeff();
                            if (max_v > 0.0) {
                                val /= max_v;
                            }

                            int32_t parent_id = node.parent_id;
                            L_mat.col(parent_id).array() *= val.array();
                            Scalar p_max = L_mat.col(parent_id).maxCoeff();
                            if (p_max > 0.0 && p_max < 1e-100) {
                                L_mat.col(parent_id) /= p_max;
                            }
                        }
                    }
                }
            }

            // Replicate-major storage eliminates multi-thread cache-line false sharing:
            // index: (rep * num_slac_pats + u) * 11 + col
            std::vector<Scalar> rep_vals_res(n_samp * num_slac_pats * 11, 0.0);
            std::vector<Scalar> rep_vals_avg(n_samp * num_slac_pats * 11, 0.0);

            auto sample_from_cdf = [](const Scalar* weights, int len, std::mt19937_64& rng, std::vector<Scalar>& cdf) -> int8_t {
                Scalar tot = 0.0;
                for (int c = 0; c < len; ++c) {
                    Scalar w = (weights[c] > 0.0) ? weights[c] : 0.0;
                    tot += w;
                    cdf[static_cast<size_t>(c)] = tot;
                }
                if (tot <= 0.0) return 0;
                Scalar r = static_cast<Scalar>(rng() >> 11) * (1.0 / 9007199254740992.0) * tot;
                auto it = std::upper_bound(cdf.begin(), cdf.begin() + len, r);
                int idx = static_cast<int>(it - cdf.begin());
                if (idx >= len) idx = len - 1;
                return static_cast<int8_t>(idx);
            };

            int n_threads_rep = LikelihoodEngine::optimal_omp_threads(n_samp, 1, 8);
            (void)n_threads_rep;
            #pragma omp parallel num_threads(n_threads_rep) if(n_samp > 1 && n_threads_rep > 1)
            {
                std::vector<int8_t> sampled_states_pattern(num_patterns * num_nodes, -1);
                std::vector<int32_t> stack;
                stack.reserve(num_nodes);
                Vector weights_vec(S);
                std::vector<Scalar> cdf(static_cast<size_t>(S), 0.0);
                std::vector<std::array<Scalar, 5>> s_acc_res(num_slac_pats);
                std::vector<std::array<Scalar, 5>> s_acc_avg(num_slac_pats);
                std::vector<int> fallback_counts;
                std::vector<int8_t> resolved_cand_fb;
                if (!use_bitmask_tips) fallback_counts.resize(static_cast<size_t>(S), 0);

                #pragma omp for schedule(dynamic)
                for (size_t rep = 0; rep < n_samp; ++rep) {
                    std::mt19937_64 rng(settings.random_seed + static_cast<uint64_t>(rep) * 1000003ULL + 1ULL);

                    for (size_t p = 0; p < num_patterns; ++p) {
                        int8_t* p_states = sampled_states_pattern.data() + p * num_nodes;
                        const Matrix& L_mat = pattern_L[p];

                        weights_vec.array() = base_mg94_matrix.pi.array() * L_mat.col(tree.root_id).array();
                        p_states[tree.root_id] = sample_from_cdf(weights_vec.data(), S, rng, cdf);

                        stack.clear();
                        stack.push_back(tree.root_id);
                        while (!stack.empty()) {
                            int32_t curr = stack.back();
                            stack.pop_back();
                            int8_t parent_st = p_states[curr];

                            for (int32_t child_id : tree.nodes[curr].children) {
                                const auto& child_node = tree.nodes[child_id];
                                if (child_node.is_leaf) {
                                    size_t t_idx = leaf_to_taxon[child_id];
                                    int8_t exact_st = (t_idx != static_cast<size_t>(-1)) ? aln.patterns[p].states[t_idx] : -1;
                                    if (exact_st >= 0 && exact_st < S) {
                                        p_states[child_id] = exact_st;
                                    } else if (t_idx != static_cast<size_t>(-1) &&
                                               t_idx < aln.patterns[p].ambiguous_masks.size()) {
                                        const uint64_t all_sense = (S >= 64) ? ~uint64_t(0) : ((uint64_t(1) << S) - 1);
                                        const uint64_t eff_mask = aln.patterns[p].ambiguous_masks[t_idx] & all_sense;
                                        if (eff_mask != 0 && eff_mask != all_sense) {
                                            weights_vec.array() = P_T[child_id].col(parent_st).array() * L_mat.col(child_id).array();
                                            p_states[child_id] = sample_from_cdf(weights_vec.data(), S, rng, cdf);
                                        } else {
                                            p_states[child_id] = -1;
                                        }
                                    } else {
                                        p_states[child_id] = -1;
                                    }
                                } else {
                                    weights_vec.array() = P_T[child_id].col(parent_st).array() * L_mat.col(child_id).array();
                                    p_states[child_id] = sample_from_cdf(weights_vec.data(), S, rng, cdf);
                                    stack.push_back(child_id);
                                }
                            }
                        }
                    }

                    // Count substitution events across deduplicated SLAC columns
                    for (size_t u = 0; u < num_slac_pats; ++u) {
                        s_acc_res[u] = {0.0, 0.0, 0.0, 0.0, total_tested_length};
                        s_acc_avg[u] = {0.0, 0.0, 0.0, 0.0, total_tested_length};
                    }

                    for (size_t node_id = 0; node_id < num_nodes; ++node_id) {
                        if (node_id == static_cast<size_t>(tree.root_id) || !is_test_branch[node_id]) continue;
                        const auto& node = tree.nodes[node_id];
                        int32_t parent_id = node.parent_id;
                        if (parent_id < 0) continue;
                        Scalar bl = node.branch_length;
                        Scalar rel_bl = bl / total_tested_length;
                        const bool is_leaf = node.is_leaf;
                        size_t t_idx = is_leaf ? leaf_to_taxon[node_id] : static_cast<size_t>(-1);

                        for (size_t u = 0; u < num_slac_pats; ++u) {
                            const int8_t* p_states = sampled_states_pattern.data() + slac_pat_orig_pat[u] * num_nodes;
                            int8_t parent_st = p_states[parent_id];
                            if (parent_st < 0 || parent_st >= S) continue;

                            if (is_leaf) {
                                int8_t child_st = -1;
                                if (use_bitmask_tips) {
                                    uint64_t full_mask = (t_idx != static_cast<size_t>(-1)) ? slac_pat_full_masks[u * num_taxa + t_idx] : 0ULL;
                                    int pc = slac_popcount64(full_mask);
                                    if (pc == 0) {
                                        s_acc_res[u][4] -= bl;
                                        s_acc_avg[u][4] -= bl;
                                    } else if (pc == 1) {
                                        child_st = static_cast<int8_t>(slac_ctz64(full_mask));
                                        Scalar eps = metric.EPS(parent_st, child_st);
                                        Scalar epn = metric.EPN(parent_st, child_st);
                                        Scalar ops = metric.OPS(parent_st, child_st);
                                        Scalar opn = metric.OPN(parent_st, child_st);

                                        s_acc_res[u][0] += eps * rel_bl;
                                        s_acc_res[u][1] += epn * rel_bl;
                                        s_acc_res[u][2] += ops;
                                        s_acc_res[u][3] += opn;

                                        s_acc_avg[u][0] += eps * rel_bl;
                                        s_acc_avg[u][1] += epn * rel_bl;
                                        s_acc_avg[u][2] += ops;
                                        s_acc_avg[u][3] += opn;
                                    } else {
                                        int8_t sampled_st = p_states[node_id];
                                        if (sampled_st >= 0 && sampled_st < S) {
                                            Scalar eps = metric.EPS(parent_st, sampled_st);
                                            Scalar epn = metric.EPN(parent_st, sampled_st);
                                            Scalar ops = metric.OPS(parent_st, sampled_st);
                                            Scalar opn = metric.OPN(parent_st, sampled_st);

                                            s_acc_res[u][0] += eps * rel_bl;
                                            s_acc_res[u][1] += epn * rel_bl;
                                            s_acc_res[u][2] += ops;
                                            s_acc_res[u][3] += opn;

                                            s_acc_avg[u][0] += eps * rel_bl;
                                            s_acc_avg[u][1] += epn * rel_bl;
                                            s_acc_avg[u][2] += ops;
                                            s_acc_avg[u][3] += opn;
                                        } else {
                                            Scalar eps_avg = 0.0, epn_avg = 0.0, ops_avg = 0.0, opn_avg = 0.0;
                                            uint64_t tmp = full_mask;
                                            while (tmp) {
                                                int c = slac_ctz64(tmp);
                                                tmp &= (tmp - 1);
                                                eps_avg += metric.EPS(parent_st, c);
                                                epn_avg += metric.EPN(parent_st, c);
                                                ops_avg += metric.OPS(parent_st, c);
                                                opn_avg += metric.OPN(parent_st, c);
                                            }
                                            Scalar inv_k = 1.0 / static_cast<Scalar>(pc);
                                            s_acc_avg[u][0] += (eps_avg * inv_k) * rel_bl;
                                            s_acc_avg[u][1] += (epn_avg * inv_k) * rel_bl;
                                            s_acc_avg[u][2] += ops_avg * inv_k;
                                            s_acc_avg[u][3] += opn_avg * inv_k;

                                            uint64_t res_mask = slac_pat_res_masks[u * num_taxa + t_idx];
                                            int kr = slac_popcount64(res_mask);
                                            Scalar eps_res = 0.0, epn_res = 0.0, ops_res = 0.0, opn_res = 0.0;
                                            tmp = res_mask;
                                            while (tmp) {
                                                int c = slac_ctz64(tmp);
                                                tmp &= (tmp - 1);
                                                eps_res += metric.EPS(parent_st, c);
                                                epn_res += metric.EPN(parent_st, c);
                                                ops_res += metric.OPS(parent_st, c);
                                                opn_res += metric.OPN(parent_st, c);
                                            }
                                            Scalar inv_kr = 1.0 / static_cast<Scalar>(kr);
                                            s_acc_res[u][0] += (eps_res * inv_kr) * rel_bl;
                                            s_acc_res[u][1] += (epn_res * inv_kr) * rel_bl;
                                            s_acc_res[u][2] += ops_res * inv_kr;
                                            s_acc_res[u][3] += opn_res * inv_kr;
                                        }
                                    }
                                } else {
                                    size_t rep_s = slac_pat_sites[u][0];
                                    const auto& cand = (t_idx != static_cast<size_t>(-1)) ? fallback_tip_candidates[t_idx][rep_s] : std::vector<int8_t>{};
                                    if (cand.empty()) {
                                        s_acc_res[u][4] -= bl;
                                        s_acc_avg[u][4] -= bl;
                                    } else if (cand.size() == 1) {
                                        child_st = cand[0];
                                        Scalar eps = metric.EPS(parent_st, child_st);
                                        Scalar epn = metric.EPN(parent_st, child_st);
                                        Scalar ops = metric.OPS(parent_st, child_st);
                                        Scalar opn = metric.OPN(parent_st, child_st);

                                        s_acc_res[u][0] += eps * rel_bl;
                                        s_acc_res[u][1] += epn * rel_bl;
                                        s_acc_res[u][2] += ops;
                                        s_acc_res[u][3] += opn;

                                        s_acc_avg[u][0] += eps * rel_bl;
                                        s_acc_avg[u][1] += epn * rel_bl;
                                        s_acc_avg[u][2] += ops;
                                        s_acc_avg[u][3] += opn;
                                    } else {
                                        std::fill(fallback_counts.begin(), fallback_counts.end(), 0);
                                        for (size_t tt = 0; tt < num_taxa; ++tt) {
                                            if (fallback_tip_candidates[tt][rep_s].size() == 1) {
                                                fallback_counts[fallback_tip_candidates[tt][rep_s][0]]++;
                                            }
                                        }
                                        Scalar eps_avg = 0.0, epn_avg = 0.0, ops_avg = 0.0, opn_avg = 0.0;
                                        int max_cnt = 0;
                                        for (int8_t c : cand) {
                                            eps_avg += metric.EPS(parent_st, c);
                                            epn_avg += metric.EPN(parent_st, c);
                                            ops_avg += metric.OPS(parent_st, c);
                                            opn_avg += metric.OPN(parent_st, c);
                                            if (fallback_counts[c] > max_cnt) max_cnt = fallback_counts[c];
                                        }
                                        Scalar inv_k = 1.0 / static_cast<Scalar>(cand.size());
                                        s_acc_avg[u][0] += (eps_avg * inv_k) * rel_bl;
                                        s_acc_avg[u][1] += (epn_avg * inv_k) * rel_bl;
                                        s_acc_avg[u][2] += ops_avg * inv_k;
                                        s_acc_avg[u][3] += opn_avg * inv_k;

                                        resolved_cand_fb.clear();
                                        if (max_cnt > 0) {
                                            for (int8_t c : cand) {
                                                if (fallback_counts[c] == max_cnt) resolved_cand_fb.push_back(c);
                                            }
                                        } else {
                                            resolved_cand_fb = cand;
                                        }
                                        Scalar eps_res = 0.0, epn_res = 0.0, ops_res = 0.0, opn_res = 0.0;
                                        for (int8_t c : resolved_cand_fb) {
                                            eps_res += metric.EPS(parent_st, c);
                                            epn_res += metric.EPN(parent_st, c);
                                            ops_res += metric.OPS(parent_st, c);
                                            opn_res += metric.OPN(parent_st, c);
                                        }
                                        Scalar inv_kr = 1.0 / static_cast<Scalar>(resolved_cand_fb.size());
                                        s_acc_res[u][0] += (eps_res * inv_kr) * rel_bl;
                                        s_acc_res[u][1] += (epn_res * inv_kr) * rel_bl;
                                        s_acc_res[u][2] += ops_res * inv_kr;
                                        s_acc_res[u][3] += opn_res * inv_kr;
                                    }
                                }
                            } else {
                                int8_t child_st = p_states[node_id];
                                if (child_st >= 0 && child_st < S) {
                                    Scalar eps = metric.EPS(parent_st, child_st);
                                    Scalar epn = metric.EPN(parent_st, child_st);
                                    Scalar ops = metric.OPS(parent_st, child_st);
                                    Scalar opn = metric.OPN(parent_st, child_st);

                                    s_acc_res[u][0] += eps * rel_bl;
                                    s_acc_res[u][1] += epn * rel_bl;
                                    s_acc_res[u][2] += ops;
                                    s_acc_res[u][3] += opn;

                                    s_acc_avg[u][0] += eps * rel_bl;
                                    s_acc_avg[u][1] += epn * rel_bl;
                                    s_acc_avg[u][2] += ops;
                                    s_acc_avg[u][3] += opn;
                                }
                            }
                        }
                    }

                    // Store statistics per deduplicated SLAC column contiguously for this replicate
                    for (size_t u = 0; u < num_slac_pats; ++u) {
                        auto r_res = finalize_site_stats(s_acc_res[u], 0);
                        auto r_avg = finalize_site_stats(s_acc_avg[u], 0);
                        Scalar* dst_r = rep_vals_res.data() + (rep * num_slac_pats + u) * 11;
                        Scalar* dst_a = rep_vals_avg.data() + (rep * num_slac_pats + u) * 11;

                        dst_r[0] = r_res.ES;
                        dst_r[1] = r_res.EN;
                        dst_r[2] = r_res.S;
                        dst_r[3] = r_res.N;
                        dst_r[4] = r_res.P_S;
                        dst_r[5] = r_res.dS;
                        dst_r[6] = r_res.dN;
                        dst_r[7] = r_res.dN_minus_dS;
                        dst_r[8] = r_res.p_positive;
                        dst_r[9] = r_res.p_negative;
                        dst_r[10] = r_res.total_branch_length;

                        dst_a[0] = r_avg.ES;
                        dst_a[1] = r_avg.EN;
                        dst_a[2] = r_avg.S;
                        dst_a[3] = r_avg.N;
                        dst_a[4] = r_avg.P_S;
                        dst_a[5] = r_avg.dS;
                        dst_a[6] = r_avg.dN;
                        dst_a[7] = r_avg.dN_minus_dS;
                        dst_a[8] = r_avg.p_positive;
                        dst_a[9] = r_avg.p_negative;
                        dst_a[10] = r_avg.total_branch_length;
                    }
                }
            }

            // Parallel quantile computation over deduplicated SLAC columns
            auto calc_sorted_quantile = [](const Scalar* v, size_t len, double q) -> Scalar {
                if (len == 0) return 0.0;
                if (len == 1) return v[0];
                double idx = q * static_cast<double>(len - 1);
                size_t lo = static_cast<size_t>(std::floor(idx));
                size_t hi = static_cast<size_t>(std::ceil(idx));
                double w = idx - static_cast<double>(lo);
                return (1.0 - w) * v[lo] + w * v[hi];
            };

            std::vector<std::array<Scalar, 11>> pat_q25_res(num_slac_pats), pat_qmed_res(num_slac_pats), pat_q975_res(num_slac_pats);
            std::vector<std::array<Scalar, 11>> pat_q25_avg(num_slac_pats), pat_qmed_avg(num_slac_pats), pat_q975_avg(num_slac_pats);

            int n_threads_q = LikelihoodEngine::optimal_omp_threads(num_slac_pats, 4, 8);
            (void)n_threads_q;
            #pragma omp parallel num_threads(n_threads_q) if(num_slac_pats > 1 && n_threads_q > 1)
            {
                std::vector<Scalar> q_buf_r(n_samp);
                std::vector<Scalar> q_buf_a(n_samp);
                const size_t stride = num_slac_pats * 11;
                #pragma omp for schedule(static)
                for (size_t u = 0; u < num_slac_pats; ++u) {
                    const size_t u_off = u * 11;
                    for (size_t col = 0; col < 11; ++col) {
                        const size_t off = u_off + col;
                        for (size_t rep = 0; rep < n_samp; ++rep) {
                            q_buf_r[rep] = rep_vals_res[rep * stride + off];
                            q_buf_a[rep] = rep_vals_avg[rep * stride + off];
                        }
                        std::sort(q_buf_r.begin(), q_buf_r.end());
                        pat_q25_res[u][col] = calc_sorted_quantile(q_buf_r.data(), n_samp, 0.025);
                        pat_qmed_res[u][col] = calc_sorted_quantile(q_buf_r.data(), n_samp, 0.50);
                        pat_q975_res[u][col] = calc_sorted_quantile(q_buf_r.data(), n_samp, 0.975);

                        std::sort(q_buf_a.begin(), q_buf_a.end());
                        pat_q25_avg[u][col] = calc_sorted_quantile(q_buf_a.data(), n_samp, 0.025);
                        pat_qmed_avg[u][col] = calc_sorted_quantile(q_buf_a.data(), n_samp, 0.50);
                        pat_q975_avg[u][col] = calc_sorted_quantile(q_buf_a.data(), n_samp, 0.975);
                    }
                }
            }

            for (size_t s = 0; s < num_sites; ++s) {
                size_t u = site_to_slac_pat[s];
                res.resolved_sites[s].quantiles_2_5.assign(pat_q25_res[u].begin(), pat_q25_res[u].end());
                res.resolved_sites[s].quantiles_median.assign(pat_qmed_res[u].begin(), pat_qmed_res[u].end());
                res.resolved_sites[s].quantiles_97_5.assign(pat_q975_res[u].begin(), pat_q975_res[u].end());

                res.averaged_sites[s].quantiles_2_5.assign(pat_q25_avg[u].begin(), pat_q25_avg[u].end());
                res.averaged_sites[s].quantiles_median.assign(pat_qmed_avg[u].begin(), pat_qmed_avg[u].end());
                res.averaged_sites[s].quantiles_97_5.assign(pat_q975_avg[u].begin(), pat_q975_avg[u].end());
            }
        }

        auto end_time = std::chrono::high_resolution_clock::now();
        res.runtime_seconds = std::chrono::duration<double>(end_time - start_time).count();

        if (progress_cb) progress_cb("SLAC analysis complete", 1.0);
        return res;
    }
};

} // namespace hyphy::analyses
