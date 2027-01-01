#pragma once

#include <hyphy/core/types.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <vector>

namespace hyphy::core::stats {

/**
 * Lower regularized incomplete gamma function P(a, z) = gamma(a, z) / Gamma(a).
 * Uses series expansion for z < a + 1 and Lentz's continued fraction for z >= a + 1.
 */
inline Scalar regularized_gamma_p(Scalar a, Scalar z) {
    if (!std::isfinite(a) || !std::isfinite(z) || z <= 0.0 || a <= 0.0) {
        return (std::isfinite(a) && std::isfinite(z) && a <= 0.0 && z > 0.0) ? 1.0 : 0.0;
    }
    if (z < a + 1.0) {
        Scalar sum = 1.0 / a;
        Scalar term = sum;
        for (int n = 1; n < 200; ++n) {
            term *= z / (a + n);
            sum += term;
            if (std::abs(term) < std::abs(sum) * 1e-15) break;
        }
        Scalar val = sum * std::exp(-z + a * std::log(z) - std::lgamma(a));
        return std::isfinite(val) ? std::clamp(val, 0.0, 1.0) : 0.0;
    }
    Scalar tiny = 1e-30;
    Scalar b = z + 1.0 - a;
    Scalar c = 1.0 / tiny;
    Scalar d = 1.0 / b;
    Scalar h = d;
    for (int i = 1; i < 200; ++i) {
        Scalar an = -i * (i - a);
        b += 2.0;
        d = an * d + b;
        if (std::abs(d) < tiny) d = tiny;
        c = b + an / c;
        if (std::abs(c) < tiny) c = tiny;
        d = 1.0 / d;
        Scalar del = d * c;
        h *= del;
        if (std::abs(del - 1.0) < 1e-15) break;
    }
    Scalar q = std::exp(-z + a * std::log(z) - std::lgamma(a)) * h;
    return std::isfinite(q) ? std::clamp(1.0 - q, 0.0, 1.0) : 1.0;
}

/**
 * Upper regularized incomplete gamma function Q(a, z) = 1 - P(a, z).
 * Uses Lentz's continued fraction directly for z >= a + 1 to avoid catastrophic cancellation in tails.
 */
inline Scalar regularized_gamma_q(Scalar a, Scalar z) {
    if (!std::isfinite(a) || !std::isfinite(z) || z <= 0.0 || a <= 0.0) return 1.0;
    if (z < a + 1.0) {
        return std::clamp(1.0 - regularized_gamma_p(a, z), 0.0, 1.0);
    }
    Scalar tiny = 1e-30;
    Scalar b = z + 1.0 - a;
    Scalar c = 1.0 / tiny;
    Scalar d = 1.0 / b;
    Scalar h = d;
    for (int i = 1; i < 200; ++i) {
        Scalar an = -i * (i - a);
        b += 2.0;
        d = an * d + b;
        if (std::abs(d) < tiny) d = tiny;
        c = b + an / c;
        if (std::abs(c) < tiny) c = tiny;
        d = 1.0 / d;
        Scalar del = d * c;
        h *= del;
        if (std::abs(del - 1.0) < 1e-15) break;
    }
    Scalar q = std::exp(-z + a * std::log(z) - std::lgamma(a)) * h;
    return std::isfinite(q) ? std::clamp(q, 0.0, 1.0) : 0.0;
}

/**
 * Right-tail p-value for a chi-squared test statistic with `df` degrees of freedom.
 * Fast exact paths for df = 1 (erfc) and df = 2 (exp), general incomplete gamma otherwise.
 */
inline Scalar chi2_p_value(Scalar chi2, Scalar df = 1.0) {
    if (!std::isfinite(df) || df <= 0.0) return 1.0;
    if (std::isnan(chi2) || chi2 <= 0.0) return 1.0;
    if (std::isinf(chi2)) return 0.0;
    if (df == 1.0) {
        return std::clamp(std::erfc(std::sqrt(chi2 / 2.0)), 0.0, 1.0);
    }
    if (df == 2.0) {
        return std::clamp(std::exp(-chi2 / 2.0), 0.0, 1.0);
    }
    return regularized_gamma_q(df / 2.0, chi2 / 2.0);
}

/**
 * Asymptotic right-tail p-value for a boundary mixture of chi-squared distributions:
 *   w0 * chi2_0 + w1 * chi2_1 + w2 * chi2_2
 * Default weights correspond to MEME's mixture: (1/3)*chi2_0 + 0.30*chi2_1 + 0.3667*chi2_2.
 */
inline Scalar mixture_chi2_p_value(Scalar lrt, Scalar w1, Scalar w2) {
    if (!std::isfinite(w1) || !std::isfinite(w2)) return 1.0;
    if (std::isnan(lrt) || lrt <= 0.0) return 1.0;
    if (std::isinf(lrt)) return 0.0;
    Scalar p1 = std::erfc(std::sqrt(lrt / 2.0));
    Scalar p2 = std::exp(-lrt / 2.0);
    Scalar val = w1 * p1 + w2 * p2;
    return std::isfinite(val) ? std::clamp(val, 0.0, 1.0) : 1.0;
}

/**
 * Small-sample corrected Akaike Information Criterion (AICc):
 *   AICc = -2 * log_l + 2 * k * n / (n - k - 1)
 * When n <= k + 1, evaluates at the continuous finite floor eff_n = k + 2
 * (matching n = k + 2 continuously and staying strictly increasing in k).
 */
inline Scalar compute_aicc(Scalar log_l, size_t k_params, size_t n_obs) {
    Scalar k = static_cast<Scalar>(k_params);
    Scalar n = static_cast<Scalar>(n_obs);
    if (n > k + 1.0) {
        return -2.0 * log_l + (2.0 * k * n) / (n - k - 1.0);
    }
    Scalar eff_n = k + 2.0;
    return -2.0 * log_l + 2.0 * k * eff_n;
}

/**
 * Benjamini-Hochberg False Discovery Rate (FDR) step-up q-values.
 * Excludes NaN entries from hypothesis multiplicity m and preserves NaN at untested indices.
 * Preserves input ordering and guarantees monotonicity in sorted p-value rank.
 */
inline std::vector<Scalar> benjamini_hochberg_fdr(const std::vector<Scalar>& p_values) {
    size_t n = p_values.size();
    std::vector<Scalar> q_values(n, std::numeric_limits<Scalar>::quiet_NaN());
    if (n == 0) return q_values;

    std::vector<size_t> order;
    order.reserve(n);
    std::vector<Scalar> clean_p(n, std::numeric_limits<Scalar>::quiet_NaN());
    for (size_t i = 0; i < n; ++i) {
        if (std::isnan(p_values[i])) continue;
        clean_p[i] = std::isfinite(p_values[i])
            ? std::clamp(p_values[i], Scalar(0.0), Scalar(1.0))
            : (p_values[i] < 0.0 ? Scalar(0.0) : Scalar(1.0));
        order.push_back(i);
    }
    const size_t m = order.size();
    if (m == 0) return q_values;

    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return clean_p[a] < clean_p[b];
    });

    Scalar running_min_q = 1.0;
    for (int rank = static_cast<int>(m) - 1; rank >= 0; --rank) {
        size_t idx = order[rank];
        Scalar q = (clean_p[idx] * static_cast<Scalar>(m)) / static_cast<Scalar>(rank + 1);
        running_min_q = std::clamp(std::min(running_min_q, q), Scalar(0.0), Scalar(1.0));
        q_values[idx] = running_min_q;
    }
    return q_values;
}

/**
 * Holm-Bonferroni step-down family-wise error rate (FWER) adjusted p-values.
 * Excludes NaN entries from hypothesis multiplicity m and preserves NaN at untested indices.
 * Preserves input ordering and guarantees monotonicity in sorted p-value rank.
 */
inline std::vector<Scalar> holm_bonferroni(const std::vector<Scalar>& p_values) {
    size_t n = p_values.size();
    std::vector<Scalar> adj_p(n, std::numeric_limits<Scalar>::quiet_NaN());
    if (n == 0) return adj_p;

    std::vector<size_t> order;
    order.reserve(n);
    std::vector<Scalar> clean_p(n, std::numeric_limits<Scalar>::quiet_NaN());
    for (size_t i = 0; i < n; ++i) {
        if (std::isnan(p_values[i])) continue;
        clean_p[i] = std::isfinite(p_values[i])
            ? std::clamp(p_values[i], Scalar(0.0), Scalar(1.0))
            : (p_values[i] < 0.0 ? Scalar(0.0) : Scalar(1.0));
        order.push_back(i);
    }
    const size_t m = order.size();
    if (m == 0) return adj_p;

    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return clean_p[a] < clean_p[b];
    });

    Scalar running_max = 0.0;
    for (size_t rank = 0; rank < m; ++rank) {
        size_t idx = order[rank];
        Scalar p = clean_p[idx] * static_cast<Scalar>(m - rank);
        running_max = std::clamp(std::max(running_max, p), Scalar(0.0), Scalar(1.0));
        adj_p[idx] = running_max;
    }
    return adj_p;
}

/**
 * Small-sample bias-corrected Hedges' g effect size (group x minus group y).
 * Returns quiet_NaN() if pooled variance <= 1e-30 or total finite count < 3.
 */
inline Scalar hedges_g(const std::vector<Scalar>& x_in, const std::vector<Scalar>& y_in) {
    std::vector<Scalar> x, y;
    x.reserve(x_in.size());
    y.reserve(y_in.size());
    for (Scalar v : x_in) {
        if (std::isfinite(v)) x.push_back(v);
    }
    for (Scalar v : y_in) {
        if (std::isfinite(v)) y.push_back(v);
    }
    const size_t n1 = x.size();
    const size_t n2 = y.size();
    if (n1 == 0 || n2 == 0 || (n1 + n2) < 3) {
        return std::numeric_limits<Scalar>::quiet_NaN();
    }

    Scalar mean_x = 0.0, mean_y = 0.0;
    for (Scalar v : x) mean_x += v;
    for (Scalar v : y) mean_y += v;
    mean_x /= static_cast<Scalar>(n1);
    mean_y /= static_cast<Scalar>(n2);

    Scalar ss1 = 0.0, ss2 = 0.0;
    for (Scalar v : x) {
        Scalar d = v - mean_x;
        ss1 += d * d;
    }
    for (Scalar v : y) {
        Scalar d = v - mean_y;
        ss2 += d * d;
    }

    const Scalar denom_df = static_cast<Scalar>(n1 + n2 - 2);
    const Scalar sp2 = (ss1 + ss2) / denom_df;
    if (!std::isfinite(sp2) || sp2 <= 1e-30) {
        return std::numeric_limits<Scalar>::quiet_NaN();
    }
    const Scalar df4_m9 = 4.0 * static_cast<Scalar>(n1 + n2) - 9.0;
    const Scalar J = (df4_m9 > 0.0) ? (1.0 - 3.0 / df4_m9) : 1.0;
    return J * (mean_x - mean_y) / std::sqrt(sp2);
}

/**
 * Two-sided Mann-Whitney U test p-value with exact midrank enumeration for N <= 22
 * and tie-variance-corrected normal approximation (with continuity correction) for N > 22.
 */
inline Scalar mann_whitney_u_two_sided_p(const std::vector<Scalar>& x_in, const std::vector<Scalar>& y_in) {
    struct RankedItem {
        Scalar val;
        uint8_t grp;
    };
    std::vector<RankedItem> pooled;
    pooled.reserve(x_in.size() + y_in.size());
    size_t n1 = 0, n2 = 0;
    for (Scalar v : x_in) {
        if (std::isfinite(v)) {
            pooled.push_back({v, 0});
            ++n1;
        }
    }
    for (Scalar v : y_in) {
        if (std::isfinite(v)) {
            pooled.push_back({v, 1});
            ++n2;
        }
    }
    if (n1 == 0 || n2 == 0) {
        return 1.0;
    }
    const size_t N = n1 + n2;
    std::sort(pooled.begin(), pooled.end(), [](const RankedItem& a, const RankedItem& b) {
        if (a.val != b.val) return a.val < b.val;
        return a.grp < b.grp;
    });

    std::vector<Scalar> ranks(N, 0.0);
    Scalar tie_sum = 0.0;
    Scalar r1_obs = 0.0;
    for (size_t i = 0; i < N;) {
        size_t j = i + 1;
        while (j < N && std::abs(pooled[j].val - pooled[i].val) <= 1e-12) {
            ++j;
        }
        const size_t t = j - i;
        const Scalar midrank = 0.5 * (static_cast<Scalar>(i + 1) + static_cast<Scalar>(j));
        for (size_t k = i; k < j; ++k) {
            ranks[k] = midrank;
            if (pooled[k].grp == 0) {
                r1_obs += midrank;
            }
        }
        if (t > 1) {
            const Scalar td = static_cast<Scalar>(t);
            tie_sum += td * td * td - td;
        }
        i = j;
    }

    const Scalar nd = static_cast<Scalar>(N);
    if (tie_sum >= (nd * nd * nd - nd) - 1e-9) {
        return 1.0;
    }

    const Scalar mu_r1 = static_cast<Scalar>(n1) * (nd + 1.0) * 0.5;
    const Scalar diff_obs = std::abs(r1_obs - mu_r1);
    if (diff_obs <= 1e-12) {
        return 1.0;
    }

    if (N <= 22) {
        const size_t k_choose = std::min(n1, n2);
        const Scalar mu_k = static_cast<Scalar>(k_choose) * (nd + 1.0) * 0.5;
        // Total rank sum is invariant, so deviation magnitude for group 0 (size n1) equals
        // deviation magnitude for group 1 (size n2): |R1 - E[R1]| == |R2 - E[R2]|.
        const Scalar thresh = diff_obs - 1e-11;
        uint64_t total_cnt = 0;
        uint64_t extreme_cnt = 0;
        auto recurse = [&](auto& self, size_t idx, size_t left, Scalar cur_sum) -> void {
            if (left == 0) {
                ++total_cnt;
                if (std::abs(cur_sum - mu_k) >= thresh) {
                    ++extreme_cnt;
                }
                return;
            }
            const size_t max_start = N - left;
            for (size_t pos = idx; pos <= max_start; ++pos) {
                self(self, pos + 1, left - 1, cur_sum + ranks[pos]);
            }
        };
        recurse(recurse, 0, k_choose, 0.0);
        if (total_cnt == 0) return 1.0;
        return std::clamp<Scalar>(static_cast<Scalar>(extreme_cnt) / static_cast<Scalar>(total_cnt), 0.0, 1.0);
    }

    const Scalar var_u = (static_cast<Scalar>(n1) * static_cast<Scalar>(n2) / 12.0) *
                         ((nd + 1.0) - tie_sum / (nd * (nd - 1.0)));
    if (!std::isfinite(var_u) || var_u <= 1e-24) {
        return 1.0;
    }
    const Scalar sigma_u = std::sqrt(var_u);
    const Scalar z = std::max<Scalar>(0.0, diff_obs - 0.5) / sigma_u;
    return std::clamp<Scalar>(std::erfc(z / std::sqrt(2.0)), 0.0, 1.0);
}

} // namespace hyphy::core::stats
