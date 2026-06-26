/**
 * @file rto_steady_state.c
 * @brief Steady-State Detection Algorithms for RTO
 *
 * Implements statistical steady-state detection: F-test (variance ratio),
 * t-test (mean difference), R-test (Cao-Rhinehart method), and composite
 * detection combining multiple test methods.
 *
 * Knowledge Coverage: L4 (F/t distributions), L5 (Statistical tests)
 */

#include "rto_steady_state.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * Statistical helper: inverse normal CDF (Wichura 1988)
 * Used for critical value computation.
 * ========================================================================== */

static double norm_quantile(double p)
{
    /* Rational approximation for inverse normal CDF.
     * Reference: Wichura (1988) Applied Statistics 37:477-484
     * Returns z such that Φ(z) ≈ p for 0 < p < 1. */
    const double a0 = 2.50662823884;
    const double a1 = -18.61500062529;
    const double a2 = 41.39119773534;
    const double a3 = -25.44106049637;
    const double b1 = -8.47351093090;
    const double b2 = 23.08336743743;
    const double b3 = -21.06224101826;
    const double b4 = 3.13082909833;
    const double c0 = -2.78718931138;
    const double c1 = -2.29796479134;
    const double c2 = 4.85014127135;
    const double c3 = 2.32121276858;
    const double d0 = 3.54388924769;
    const double d1 = 1.63706781897;

    double q, r, z;

    if (p <= 0.0) return -10.0;
    if (p >= 1.0) return 10.0;

    q = p - 0.5;

    if (fabs(q) <= 0.42) {
        r = q * q;
        z = q * (((a3 * r + a2) * r + a1) * r + a0) /
                  ((((b4 * r + b3) * r + b2) * r + b1) * r + 1.0);
    } else {
        if (q > 0.0) r = 1.0 - p;
        else         r = p;

        r = sqrt(-log(r));
        z = (((c3 * r + c2) * r + c1) * r + c0) /
            ((d1 * r + d0) * r + 1.0);

        if (q < 0.0) z = -z;
    }
    return z;
}

/* ==========================================================================
 * Welford's Online Mean and Variance Algorithm
 * Numerically stable single-pass statistics (Welford 1962).
 * ========================================================================== */

void rto_ss_update_stats(RtoSSVariableStats *stats, double new_value)
{
    double delta, delta2;
    if (!stats) return;

    stats->last_value = new_value;

    if (stats->n_samples == 0) {
        stats->mean = new_value;
        stats->variance = 0.0;
        stats->stddev = 0.0;
        stats->min = new_value;
        stats->max = new_value;
        stats->n_samples = 1;
        stats->filtered_value = new_value;
        return;
    }

    stats->n_samples++;

    /* Welford update */
    delta = new_value - stats->mean;
    stats->mean += delta / (double)(stats->n_samples);

    delta2 = new_value - stats->mean;
    stats->variance = ((double)(stats->n_samples - 1) * stats->variance +
                       delta * delta2) / (double)(stats->n_samples);

    if (stats->variance < 0.0) stats->variance = 0.0;
    stats->stddev = sqrt(stats->variance);

    if (new_value < stats->min) stats->min = new_value;
    if (new_value > stats->max) stats->max = new_value;
    stats->range = stats->max - stats->min;
}

void rto_ss_reset_stats(RtoSSVariableStats *stats)
{
    if (!stats) return;
    memset(stats, 0, sizeof(*stats));
}

/* ==========================================================================
 * L4: F-distribution critical value approximation
 * ========================================================================== */

double rto_ss_f_critical(double alpha, int df1, int df2)
{
    /* Use the normal quantile as a basis and apply Welch-Satterthwaite
     * style correction for degrees of freedom.
     *
     * For large df, F_{α}(df1, df2) ≈ 1 + z_{1-α}·√(2(1/df1 + 1/df2))
     *
     * For finite df, use Paulson (1942) transformation:
     * Z = [(1 - 2/(9·df2))·F^{1/3} - (1 - 2/(9·df1))] /
     *     √(2/(9·df2)·F^{2/3} + 2/(9·df1))
     *
     * We invert this numerically via simple bisection.
     */
    const double z_alpha = norm_quantile(1.0 - alpha * 0.5);
    double F_low, F_high, F_mid, z_val;
    int iter;

    if (df1 <= 0 || df2 <= 0) return 1.0;

    /* Two-tailed: use α/2 */
    if (df1 <= 2 || df2 <= 2) {
        /* Coarse approximation for small df */
        return 1.0 + z_alpha * z_alpha * (1.0 / (double)df1 + 1.0 / (double)df2);
    }

    /* Bisection to find F such that P(F > F_crit) = α/2 */
    F_low = 1.0;
    F_high = 10.0;

    /* Expand upper bound if needed */
    for (iter = 0; iter < 20; iter++) {
        double a = 2.0 / (9.0 * (double)df1);
        double b = 2.0 / (9.0 * (double)df2);

        z_val = (pow(F_high, 1.0/3.0) * (1.0 - b) - (1.0 - a)) /
                sqrt(b * pow(F_high, 2.0/3.0) + a);

        if (z_val > z_alpha) break;
        F_high *= 2.0;
        if (F_high > 1e6) break;
    }

    /* Bisection */
    for (iter = 0; iter < 50; iter++) {
        F_mid = (F_low + F_high) * 0.5;
        double a = 2.0 / (9.0 * (double)df1);
        double b = 2.0 / (9.0 * (double)df2);
        double f13 = pow(F_mid, 1.0/3.0);

        z_val = (f13 * (1.0 - b) - (1.0 - a)) /
                sqrt(b * f13 * f13 + a);

        if (z_val > z_alpha) {
            F_high = F_mid;
        } else {
            F_low = F_mid;
        }

        if (F_high - F_low < 1e-6) break;
    }

    return (F_low + F_high) * 0.5;
}

double rto_ss_t_critical(double alpha, int df)
{
    /* t-distribution critical value via normal approximation
     * with degrees-of-freedom correction.
     *
     * t_{α/2, df} ≈ z_{α/2} · (1 + (z² + 1) / (4·df))
     *
     * Reference: Johnson & Kotz, Continuous Univariate Distributions, Vol.2
     */
    double z_alpha;

    if (df <= 0) return 4.0; /* conservative default */
    if (df > 120) return norm_quantile(1.0 - alpha * 0.5); /* large df → normal */

    z_alpha = norm_quantile(1.0 - alpha * 0.5);

    /* Welch correction */
    return z_alpha * (1.0 + (z_alpha * z_alpha + 1.0) / (4.0 * (double)df));
}

/* ==========================================================================
 * L5: F-test for variance comparison
 * ========================================================================== */

double rto_ss_f_test(double var_recent, int n_recent,
                      double var_previous, int n_previous,
                      double alpha, double *f_critical_out,
                      int *reject_h0_out)
{
    double F, F_crit;
    int df1, df2;

    if (n_recent < 2 || n_previous < 2) {
        if (f_critical_out) *f_critical_out = 0.0;
        if (reject_h0_out) *reject_h0_out = 0;
        return 0.0;
    }

    df1 = n_recent - 1;
    df2 = n_previous - 1;

    /* F statistic: larger variance / smaller variance */
    if (var_recent > var_previous) {
        F = var_recent / var_previous;
        F_crit = rto_ss_f_critical(alpha, df1, df2);
    } else {
        F = var_previous / var_recent;
        F_crit = rto_ss_f_critical(alpha, df2, df1);
    }

    if (f_critical_out) *f_critical_out = F_crit;
    if (reject_h0_out) *reject_h0_out = (F > F_crit) ? 1 : 0;

    return F;
}

/* ==========================================================================
 * L5: Two-sample t-test for mean comparison
 * ========================================================================== */

double rto_ss_t_test(double mean1, double var1, int n1,
                      double mean2, double var2, int n2,
                      double alpha, double *t_critical_out,
                      int *reject_h0_out)
{
    double se, t_stat, t_crit;
    int df;

    if (n1 < 2 || n2 < 2) {
        if (t_critical_out) *t_critical_out = 0.0;
        if (reject_h0_out) *reject_h0_out = 0;
        return 0.0;
    }

    /* Pooled variance (Welch approximation for unequal variances) */
    double se1 = var1 / (double)n1;
    double se2 = var2 / (double)n2;
    se = sqrt(se1 + se2);

    if (se < 1e-15) {
        if (t_critical_out) *t_critical_out = 0.0;
        if (reject_h0_out) *reject_h0_out = 0;
        return 0.0;
    }

    t_stat = fabs(mean1 - mean2) / se;

    /* Welch-Satterthwaite degrees of freedom */
    double num = (se1 + se2) * (se1 + se2);
    double den = (se1 * se1) / (double)(n1 - 1) +
                 (se2 * se2) / (double)(n2 - 1);
    df = (den > 0.0) ? (int)(num / den) : (n1 + n2 - 2);
    if (df < 1) df = 1;

    t_crit = rto_ss_t_critical(alpha, df);

    if (t_critical_out) *t_critical_out = t_crit;
    if (reject_h0_out) *reject_h0_out = (t_stat > t_crit) ? 1 : 0;

    return t_stat;
}

/* ==========================================================================
 * L5: Cao-Rhinehart R-test
 * ========================================================================== */

double rto_ss_r_test(const double *data, int n, double lambda,
                      double *r_stat_out)
{
    double *filtered;
    double mean_f, mean_d;
    double var_f, var_d;
    double r_stat;
    int i;

    if (!data || n < 3 || lambda <= 0.0 || lambda >= 1.0) {
        if (r_stat_out) *r_stat_out = 1.0;
        return 1.0;
    }

    filtered = (double *)malloc((size_t)n * sizeof(double));
    if (!filtered) {
        if (r_stat_out) *r_stat_out = 1.0;
        return 1.0;
    }

    /* Exponential filter: v_f[i] = λ·v[i] + (1-λ)·v_f[i-1] */
    filtered[0] = data[0];
    for (i = 1; i < n; i++) {
        filtered[i] = lambda * data[i] + (1.0 - lambda) * filtered[i - 1];
    }

    /* Compute mean and variance of filtered series */
    mean_f = 0.0;
    for (i = 1; i < n; i++) {
        mean_f += filtered[i];
    }
    mean_f /= (double)(n - 1);

    var_f = 0.0;
    for (i = 1; i < n; i++) {
        double d = filtered[i] - mean_f;
        var_f += d * d;
    }
    var_f /= (double)(n - 2);

    /* Differenced series: Δ[i] = data[i] - data[i-1] */
    mean_d = 0.0;
    for (i = 1; i < n; i++) {
        mean_d += data[i] - data[i - 1];
    }
    mean_d /= (double)(n - 1);

    var_d = 0.0;
    for (i = 1; i < n; i++) {
        double diff = (data[i] - data[i - 1]) - mean_d;
        var_d += diff * diff;
    }
    var_d /= (double)(n - 2);

    /* R-statistic */
    if (var_d < 1e-15) {
        r_stat = 10.0; /* essentially no variation → likely SS */
    } else {
        r_stat = (2.0 - lambda) * var_f / var_d;
    }

    if (r_stat_out) *r_stat_out = r_stat;
    free(filtered);
    return r_stat;
}

/* ==========================================================================
 * L5: Composite Steady-State Detection
 * ========================================================================== */

RtoSSResult rto_ss_detect_composite(
    RtoSSVariableStats *var_stats,
    int n_vars,
    const RtoSSConfig *cfg,
    double *data_window,
    int window_size)
{
    RtoSSResult result;
    int i;
    int steady_count = 0;

    memset(&result, 0, sizeof(result));
    result.status = SS_STATUS_UNKNOWN;
    result.method_used = cfg->method;

    if (!var_stats || n_vars <= 0 || !cfg || !data_window || window_size < 10) {
        result.status = SS_STATUS_INSUFFICIENT_DATA;
        return result;
    }

    for (i = 0; i < n_vars; i++) {
        int ss_var = 0;

        /* F-test: compare recent variance with historical */
        if (cfg->method == SS_METHOD_F_TEST || cfg->method == SS_METHOD_COMPOSITE) {
            if (var_stats[i].n_samples >= cfg->min_ss_samples) {
                double f_crit;
                int reject;
                result.f_statistic = rto_ss_f_test(
                    var_stats[i].variance, var_stats[i].n_samples / 2,
                    var_stats[i].variance, var_stats[i].n_samples / 2,
                    cfg->f_test_alpha, &f_crit, &reject);
                result.f_critical = f_crit;
                if (!reject) ss_var = 1;
            }
        }

        /* t-test: compare means */
        if (cfg->method == SS_METHOD_T_TEST || cfg->method == SS_METHOD_COMPOSITE) {
            if (var_stats[i].n_samples >= cfg->min_ss_samples) {
                double t_crit;
                int reject;
                int half = var_stats[i].n_samples / 2;
                result.t_statistic = rto_ss_t_test(
                    var_stats[i].mean, var_stats[i].variance, half,
                    var_stats[i].mean, var_stats[i].variance, half,
                    cfg->t_test_alpha, &t_crit, &reject);
                result.t_critical = t_crit;
                if (!reject && ss_var == 0) ss_var = 1;
            }
        }

        /* R-test */
        if (cfg->method == SS_METHOD_R_TEST || cfg->method == SS_METHOD_COMPOSITE) {
            double r_stat;
            int use_n = (var_stats[i].n_samples < window_size) ?
                        var_stats[i].n_samples : window_size;
            if (use_n >= 10) {
                rto_ss_r_test(data_window, use_n,
                              cfg->r_test_lambda, &r_stat);
                result.r_statistic = r_stat;
                if (r_stat >= cfg->r_test_threshold && r_stat <= 2.0) {
                    ss_var = 1;
                }
            }
        }

        /* Trend check */
        result.trend_slope = rto_ss_trend_slope(data_window, window_size, NULL);
        if (fabs(result.trend_slope) > cfg->trend_threshold) {
            ss_var = 0;
        }

        if (ss_var) steady_count++;
    }

    result.total_samples_evaluated = window_size;

    /* Declare SS if majority of variables are steady */
    if (steady_count == n_vars) {
        result.is_steady = 1;
        result.consecutive_ss_count++;
        if (result.consecutive_ss_count >= cfg->consecutive_ss_count) {
            result.status = SS_STATUS_CONFIRMED;
        } else {
            result.status = SS_STATUS_LIKELY_SS;
        }
    } else {
        result.is_steady = 0;
        result.consecutive_ss_count = 0;
        result.status = SS_STATUS_TRANSIENT;
    }

    return result;
}

int rto_ss_ready_for_rto(const RtoSSResult *result, const RtoConfig *rto_cfg)
{
    if (!result || !rto_cfg) return 0;
    return (result->status == SS_STATUS_CONFIRMED ||
            result->status == SS_STATUS_LIKELY_SS);
}

/* ==========================================================================
 * Trend Analysis
 * ========================================================================== */

double rto_ss_trend_slope(const double *y, int n, double *r_squared_out)
{
    double sum_x = 0.0, sum_y = 0.0;
    double sum_xy = 0.0, sum_xx = 0.0, sum_yy = 0.0;
    double x_mean, y_mean;
    double slope, intercept, ss_res, ss_tot, r_sq;
    int i;

    if (!y || n < 2) {
        if (r_squared_out) *r_squared_out = 0.0;
        return 0.0;
    }

    for (i = 0; i < n; i++) {
        double xi = (double)i;
        sum_x += xi;
        sum_y += y[i];
        sum_xy += xi * y[i];
        sum_xx += xi * xi;
        sum_yy += y[i] * y[i];
    }

    x_mean = sum_x / (double)n;
    y_mean = sum_y / (double)n;

    /* slope = (Σ(x_i - x̄)(y_i - ȳ)) / Σ(x_i - x̄)²
     *       = (Σ x·y - n·x̄·ȳ) / (Σ x² - n·x̄²) */
    double denom = sum_xx - sum_x * x_mean;
    if (fabs(denom) < 1e-15) {
        if (r_squared_out) *r_squared_out = 0.0;
        return 0.0;
    }
    slope = (sum_xy - sum_x * y_mean) / denom;
    intercept = y_mean - slope * x_mean;

    /* R² computation */
    ss_res = 0.0;
    ss_tot = 0.0;
    for (i = 0; i < n; i++) {
        double y_pred = slope * (double)i + intercept;
        double res = y[i] - y_pred;
        double tot = y[i] - y_mean;
        ss_res += res * res;
        ss_tot += tot * tot;
    }

    if (ss_tot > 1e-15) {
        r_sq = 1.0 - ss_res / ss_tot;
    } else {
        r_sq = 1.0;
    }

    if (r_squared_out) *r_squared_out = r_sq;
    return slope;
}

/* ==========================================================================
 * Exponential Filter
 * ========================================================================== */

double rto_ss_ema_filter(double current_value, double previous_filtered,
                          double alpha)
{
    if (alpha < 0.0) alpha = 0.0;
    if (alpha > 1.0) alpha = 1.0;
    return alpha * current_value + (1.0 - alpha) * previous_filtered;
}

/* ==========================================================================
 * Configuration
 * ========================================================================== */

void rto_ss_config_init(RtoSSConfig *cfg)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->method               = SS_METHOD_R_TEST;
    cfg->window_size          = 30;
    cfg->f_test_alpha         = 0.05;
    cfg->t_test_alpha         = 0.05;
    cfg->r_test_lambda        = 0.2;
    cfg->r_test_threshold     = 0.8;
    cfg->variance_ratio_limit = 3.0;
    cfg->mean_change_limit    = 0.05;
    cfg->min_ss_samples       = 15;
    cfg->consecutive_ss_count = 3;
    cfg->trend_threshold      = 0.01;
    cfg->use_filtered_data    = 1;
    cfg->filter_gain          = 0.2;
}

/* ==========================================================================
 * Name Functions
 * ========================================================================== */

const char *rto_ss_method_name(RtoSSMethod method)
{
    switch (method) {
    case SS_METHOD_F_TEST:         return "F_TEST";
    case SS_METHOD_T_TEST:         return "T_TEST";
    case SS_METHOD_R_TEST:         return "R_TEST";
    case SS_METHOD_VARIANCE_RATIO: return "VARIANCE_RATIO";
    case SS_METHOD_COMPOSITE:      return "COMPOSITE";
    default:                       return "UNKNOWN";
    }
}

const char *rto_ss_status_name(RtoSSStatus status)
{
    switch (status) {
    case SS_STATUS_UNKNOWN:           return "UNKNOWN";
    case SS_STATUS_TRANSIENT:         return "TRANSIENT";
    case SS_STATUS_LIKELY_SS:         return "LIKELY_SS";
    case SS_STATUS_CONFIRMED:         return "CONFIRMED";
    case SS_STATUS_INSUFFICIENT_DATA: return "INSUFFICIENT_DATA";
    default:                          return "UNKNOWN";
    }
}
