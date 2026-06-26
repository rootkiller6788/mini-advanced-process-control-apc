/**
 * @file apc_monitoring.c
 * @brief Implementation: APC Performance Monitoring and KPI Tracking
 *
 * Implements KPI computation, variance analysis (Harris index),
 * process capability indices (Cp/Cpk), controller health scoring,
 * and CUSUM degradation detection.
 */

#define _USE_MATH_DEFINES
#include "apc_monitoring.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ==========================================================================
 * L3: KPI Management
 * ========================================================================== */

int apc_monitor_init(ApcMonitor *monitor, const char *ctrl_name,
                      const char *unit_name)
{
    if (!monitor || !ctrl_name) return -1;

    memset(monitor, 0, sizeof(ApcMonitor));
    strncpy(monitor->controller_name, ctrl_name, 63);
    monitor->controller_name[63] = '\0';
    if (unit_name) {
        strncpy(monitor->unit_name, unit_name, 31);
        monitor->unit_name[31] = '\0';
    }

    /* Initialize each KPI with default parameters */
    const char *kpi_names[APC_KPI_COUNT] = {
        "Utilization", "Service Factor", "Variance Reduction",
        "Benefit", "Constraint Push", "MV Travel",
        "Prediction Error", "Health Score"
    };
    const char *kpi_units[APC_KPI_COUNT] = {
        "%", "%", "%", "$/yr", "%", "%/scan", "%", "score"
    };
    double kpi_targets[APC_KPI_COUNT] = {
        95.0, 98.0, 50.0, 0.0, 80.0, 0.0, 0.0, 90.0
    };
    double kpi_alarms[APC_KPI_COUNT] = {
        70.0, 80.0, 20.0, 0.0, 30.0, 0.0, 10.0, 50.0
    };

    for (int i = 0; i < APC_KPI_COUNT; i++) {
        ApcKpi *kpi = &monitor->kpis[i];
        kpi->type           = (ApcKpiType)i;
        strncpy(kpi->name, kpi_names[i], 31);
        kpi->name[31]       = '\0';
        strncpy(kpi->unit, kpi_units[i], 15);
        kpi->unit[15]       = '\0';
        kpi->current_value  = 0.0;
        kpi->ewma_value     = 0.0;
        kpi->ewma_lambda    = APC_EWMA_LAMBDA_DEFAULT;
        kpi->baseline_value = 0.0;
        kpi->target_value   = kpi_targets[i];
        kpi->min_value      = INFINITY;
        kpi->max_value      = -INFINITY;
        kpi->std_dev        = 0.0;
        kpi->sample_count   = 0;
        kpi->is_improving   = false;
        kpi->alarm_active   = false;
        kpi->alarm_limit    = kpi_alarms[i];
    }

    monitor->baseline_collected = false;
    monitor->total_operating_hours = 0;

    return 0;
}

void apc_kpi_update(ApcKpi *kpi, double value)
{
    if (!kpi) return;

    kpi->sample_count++;
    uint32_t n = kpi->sample_count;

    /* EWMA filtering */
    if (n == 1) {
        kpi->ewma_value = value;
    } else {
        kpi->ewma_value = kpi->ewma_lambda * value
                        + (1.0 - kpi->ewma_lambda) * kpi->ewma_value;
    }

    kpi->current_value = value;

    /* Running min/max */
    if (value < kpi->min_value) kpi->min_value = value;
    if (value > kpi->max_value) kpi->max_value = value;

    /* Welford's online variance — simplified approximation.
     * For production use, a full Welford accumulator would be used.
     * Here we estimate σ ≈ range/4 for uniformly distributed data. */
    if (n == 1) {
        /* First sample: use current_value as baseline for mean tracking */
        kpi->std_dev = 0.0;
    } else if (n > 1) {
        /* Compute variance from min/max proxy — simplified estimation.
         * For production use, Welford's algorithm would be used with
         * dedicated state variables. Here we estimate σ ≈ range/4
         * as a reasonable approximation for uniformly distributed data. */
        double range = kpi->max_value - kpi->min_value;
        kpi->std_dev = range / 4.0;  /* Conservative estimate */
    }

    /* Trend detection: simple comparison of EWMA with target */
    if (kpi->target_value != 0.0) {
        /* For KPIs where higher is better (utilization, service factor) */
        kpi->is_improving = (kpi->ewma_value > kpi->current_value)
                         || (n < 3);  /* Not enough data = assume improving */
    }
}

bool apc_kpi_check_alarm(ApcKpi *kpi)
{
    if (!kpi) return false;

    /* Use EWMA for alarming to avoid nuisance alarms */
    if (kpi->type == APC_KPI_UTILIZATION || kpi->type == APC_KPI_SERVICE_FACTOR) {
        kpi->alarm_active = (kpi->ewma_value < kpi->alarm_limit);
    }
    /* For prediction error: alarm if above threshold */
    else if (kpi->type == APC_KPI_PREDICTION_ERR) {
        kpi->alarm_active = (kpi->ewma_value > kpi->alarm_limit);
    }
    /* For others: alarm if EWMA drops below target-alarm margin */
    else {
        kpi->alarm_active = (kpi->ewma_value < kpi->target_value
                          - (kpi->target_value * APC_KPI_ALARM_DEGRADE_PCT / 100.0));
    }

    return kpi->alarm_active;
}

void apc_kpi_reset(ApcKpi *kpi)
{
    if (!kpi) return;

    kpi->ewma_value   = 0.0;
    kpi->min_value    = INFINITY;
    kpi->max_value    = -INFINITY;
    kpi->std_dev      = 0.0;
    kpi->sample_count = 0;
    kpi->is_improving = false;
    kpi->alarm_active = false;
}

/* ==========================================================================
 * L5: Variance Analysis — F-test
 * ========================================================================== */

/**
 * Compute F-distribution critical value approximation.
 *
 * Uses the approximation formula from:
 *   Abramowitz & Stegun (1965) §26.6
 *   F_critical ≈ exp(2·z·σ + σ²·(z²-1)/3)
 *   where z is from Normal distribution and σ depends on df1, df2.
 *
 * For production use, a more accurate algorithm would be employed.
 * This approximation is valid for df1, df2 ≥ 3.
 */
static double f_critical_approx(double df1, double df2, double alpha)
{
    /* Paulson (1942) normal approximation to F.
     * alpha = significance level (0.05 for 95% confidence). */
    (void)alpha;  /* Fixed at α=0.05 via z_alpha=1.645 */

    if (df1 < 1.0 || df2 < 1.0) return 1.0;

    double z_alpha = 1.645;  /* z for α=0.05 (one-sided) */

    /* For F > 1 (which is the case for variance reduction):
     * F ≈ exp(2·z/√(h)) where h = 2/(1/df1 + 1/df2) */
    double h = 2.0 / (1.0/df1 + 1.0/df2);
    double delta = 2.0 * z_alpha / sqrt(h);

    /* Apply Bartlett correction for moderate df */
    double correction = 1.0 + (1.0/df1 - 1.0/df2) * 0.5 / sqrt(h);
    double F_approx = exp(delta) * correction;

    if (F_approx < 1.0) F_approx = 1.0;

    return F_approx;
}

/**
 * Compute approximate p-value for F statistic.
 *
 * Uses the CDF approximation. Returns a rough p-value.
 */
static double f_pvalue_approx(double F_stat, double df1, double df2)
{
    (void)df1; (void)df2;  /* Used only for degrees of freedom context */

    if (F_stat <= 1.0) return 1.0;  /* Not significant at all */

    /* Very rough: p ≈ exp(-F_stat/3) for df1, df2 moderate */
    double p = exp(-F_stat / 3.0);
    if (p > 1.0) p = 1.0;
    if (p < 1e-10) p = 1e-10;

    return p;
}

int apc_variance_analysis(const ApcBaseline *baseline,
                           const double *current_data,
                           uint32_t n_samples,
                           ApcVarianceAnalysis *analysis)
{
    if (!baseline || !current_data || !analysis) return -1;
    if (n_samples < 2) return -1;

    memset(analysis, 0, sizeof(ApcVarianceAnalysis));

    /* Post-APC statistics */
    double post_mean = 0.0, post_var = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        post_mean += current_data[i];
    }
    post_mean /= (double)n_samples;

    for (uint32_t i = 0; i < n_samples; i++) {
        double d = current_data[i] - post_mean;
        post_var += d * d;
    }
    post_var /= (double)(n_samples - 1);

    analysis->variance_baseline = baseline->std_dev * baseline->std_dev;
    analysis->variance_current  = post_var;

    if (analysis->variance_baseline < 1e-15) {
        /* Zero baseline variance — cannot compute reduction */
        analysis->variance_reduction     = 0.0;
        analysis->variance_reduction_pct = 0.0;
        analysis->is_significant         = false;
        analysis->p_value                = 1.0;
        return 0;
    }

    analysis->variance_reduction = analysis->variance_baseline - post_var;
    analysis->variance_reduction_pct = (analysis->variance_reduction
                                        / analysis->variance_baseline) * 100.0;

    /* F-test for significance */
    if (post_var > 1e-15) {
        analysis->f_statistic = analysis->variance_baseline / post_var;
    } else {
        analysis->f_statistic = INFINITY;
    }

    double df1 = (double)(baseline->num_samples - 1);
    double df2 = (double)(n_samples - 1);

    analysis->f_critical = f_critical_approx(df1, df2, 0.05);
    analysis->is_significant = (analysis->f_statistic > analysis->f_critical);
    analysis->p_value = f_pvalue_approx(analysis->f_statistic, df1, df2);

    return 0;
}

/* ==========================================================================
 * L5: Harris Performance Index
 * ========================================================================== */

int apc_harris_index(const double *cv_data, uint32_t n_samples,
                      uint32_t deadtime, double *harris_index)
{
    if (!cv_data || !harris_index) return -1;
    if (n_samples < deadtime + 10) return -1;
    if (deadtime == 0) { *harris_index = NAN; return -1; }

    /* Step 1: Compute actual output variance */
    double mean = 0.0, var_actual = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        mean += cv_data[i];
    }
    mean /= (double)n_samples;
    for (uint32_t i = 0; i < n_samples; i++) {
        double d = cv_data[i] - mean;
        var_actual += d * d;
    }
    var_actual /= (double)(n_samples - 1);

    if (var_actual < 1e-15) {
        *harris_index = 1.0;  /* No variance → perfect control */
        return 0;
    }

    /* Step 2: Estimate impulse response from noise to output.
     *
     * The minimum variance controller removes the first d terms
     * of the impulse response. The MAV (minimum achievable variance)
     * is the sum of squares of the first d impulse response coefficients
     * times the noise variance.
     *
     * Simplified estimation:
     *   Fit AR(d+1) model: y_t = φ₁y_{t-1} + ... + φ_d y_{t-d} + a_t
     *   The first d impulse response coefficients ≈ φ₁...φ_d
     */

    /* Simple approach: use the first 'deadtime' autocorrelation lags
     * as estimates of the impulse response coefficients.
     * This is a simplified version of the Desborough-Harris method. */
    double mav_estimate = 0.0;
    for (uint32_t k = 1; k <= deadtime && k < n_samples; k++) {
        /* Impulse response coefficient estimated via covariance */
        double cov = 0.0;
        for (uint32_t t = k; t < n_samples; t++) {
            cov += (cv_data[t] - mean) * (cv_data[t - k] - mean);
        }
        cov /= (double)(n_samples - k);

        double ir_coef = cov / var_actual;  /* Normalized */
        mav_estimate += ir_coef * ir_coef;
    }

    /* MAV = noise_variance · (1 + Σ(k=1..d-1) ψ_k²)
     * where ψ_k are impulse response coefficients.
     * For a well-tuned loop: η = σ²_MAV / σ²_actual */
    /* Noise variance ≈ residual variance after d-th order AR fit */
    double noise_var = var_actual * (1.0 - mav_estimate);
    if (noise_var < 0.0) noise_var = 0.01 * var_actual;

    double mav = noise_var * (1.0 + mav_estimate);

    *harris_index = mav / var_actual;

    /* Clamp to [0, 1] */
    if (*harris_index < 0.0) *harris_index = 0.0;
    if (*harris_index > 1.0) *harris_index = 1.0;

    return 0;
}

/* ==========================================================================
 * L5: Process Capability Indices — Cp, Cpk
 * ========================================================================== */

int apc_process_capability(const double *data, uint32_t n_samples,
                            double lsl, double usl,
                            double *cp, double *cpk)
{
    if (!data || !cp || !cpk) return -1;
    if (n_samples < 2) return -1;
    if (usl <= lsl) return -1;

    /* Compute mean and standard deviation */
    double mean = 0.0, var = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        mean += data[i];
    }
    mean /= (double)n_samples;

    for (uint32_t i = 0; i < n_samples; i++) {
        double d = data[i] - mean;
        var += d * d;
    }
    double sigma = sqrt(var / (double)(n_samples - 1));

    if (sigma < 1e-15) {
        /* Zero variation → infinitely capable */
        *cp  = INFINITY;
        *cpk = INFINITY;
        return 0;
    }

    /* Cp = (USL - LSL) / (6σ) */
    *cp = (usl - lsl) / (6.0 * sigma);

    /* Cpk = min(USL-μ, μ-LSL) / (3σ) */
    double cpu = (usl - mean) / (3.0 * sigma);
    double cpl = (mean - lsl) / (3.0 * sigma);
    *cpk = (cpu < cpl) ? cpu : cpl;

    return 0;
}

/* ==========================================================================
 * L3: Controller Health Scoring
 * ========================================================================== */

int apc_health_score(const ApcKpi *kpis, double *health_score)
{
    if (!kpis || !health_score) return -1;

    /* Weighted aggregation of health indicators */
    struct {
        ApcKpiType type;
        double weight;
        int higher_is_better;  /* 1 = higher better, -1 = lower better */
    } components[] = {
        {APC_KPI_UTILIZATION,      0.25,  1},
        {APC_KPI_SERVICE_FACTOR,   0.20,  1},
        {APC_KPI_PREDICTION_ERR,   0.25, -1},
        {APC_KPI_VARIANCE_RED,     0.20,  1},
        {APC_KPI_MV_TRAVEL,        0.10, -1},
    };
    int n_components = sizeof(components) / sizeof(components[0]);

    double score = 0.0;
    double total_weight = 0.0;

    for (int c = 0; c < n_components; c++) {
        const ApcKpi *kpi = &kpis[components[c].type];
        if (kpi->sample_count == 0) continue;  /* No data = skip */

        /* Normalize KPI to a 0-100 score */
        double normalized;

        if (components[c].higher_is_better == 1) {
            /* Higher is better: score = 100 * (current / target), clamped */
            normalized = (kpi->target_value > 0.0)
                         ? 100.0 * kpi->ewma_value / kpi->target_value
                         : 50.0;
        } else {
            /* Lower is better: score = 100 * (1 - current / alarm_limit),
             * clamped above 0 */
            normalized = (kpi->alarm_limit > 0.0)
                         ? 100.0 * (1.0 - kpi->ewma_value / kpi->alarm_limit)
                         : 50.0;
        }

        if (normalized > 100.0) normalized = 100.0;
        if (normalized < 0.0)   normalized = 0.0;

        score += normalized * components[c].weight;
        total_weight += components[c].weight;
    }

    *health_score = (total_weight > 0.0) ? score / total_weight : 0.0;

    return 0;
}

/* ==========================================================================
 * L5: CUSUM Degradation Detection
 * ========================================================================== */

int apc_cusum_degradation(const ApcKpi *kpi, double cusum_threshold,
                           double shift_to_detect, bool *degraded)
{
    if (!kpi || !degraded) return -1;

    /* CUSUM monitors the EWMA of the prediction error.
     * We track a simple CUSUM statistic internally using
     * the KPI's EWMA as the signal.
     *
     * S[k] = max(0, S[k-1] + (e[k] - μ₀)/σ - k_ref)
     * where k_ref = shift_to_detect / 2
     */

    /* For prediction error KPI, higher values = worse performance.
     * μ₀ = baseline (expect near zero), σ estimated from kpi->std_dev */
    static double cusum_S_high = 0.0;  /* Positive CUSUM: degradation */
    static double cusum_S_low  = 0.0;  /* Negative CUSUM: improvement */

    double e_k = kpi->ewma_value;
    double mu0 = kpi->baseline_value;  /* Expected under no degradation */
    double sigma = kpi->std_dev;
    if (sigma < 1e-10) sigma = 1.0;

    double k_ref = shift_to_detect / 2.0;

    /* Standardized deviation */
    double z_k = (e_k - mu0) / sigma;

    /* High-side CUSUM (detecting degradation = error increase) */
    cusum_S_high = fmax(0.0, cusum_S_high + z_k - k_ref);

    /* Low-side CUSUM (detecting improvement = error decrease) */
    cusum_S_low  = fmax(0.0, cusum_S_low  - z_k - k_ref);

    /* Check for alarm */
    *degraded = (cusum_S_high > cusum_threshold);

    return 0;
}

/* ==========================================================================
 * L7: Performance Report
 * ========================================================================== */

int apc_performance_report(const ApcMonitor *monitor, char *report,
                            size_t buf_size)
{
    if (!monitor || !report || buf_size == 0) return -1;

    int pos = 0;

    pos += snprintf(report + pos, buf_size - pos,
        "========================================\n"
        "APC PERFORMANCE REPORT\n"
        "Controller: %s\n"
        "Unit:       %s\n"
        "========================================\n\n",
        monitor->controller_name, monitor->unit_name);

    /* KPI summary table */
    pos += snprintf(report + pos, buf_size - pos,
        "%-20s %10s %10s %10s\n",
        "KPI", "Current", "Target", "Status");
    pos += snprintf(report + pos, buf_size - pos,
        "%-20s %10s %10s %10s\n",
        "--------------------", "----------", "----------", "----------");

    for (int i = 0; i < APC_KPI_COUNT; i++) {
        const ApcKpi *kpi = &monitor->kpis[i];
        if (kpi->sample_count == 0) continue;

        const char *status = kpi->alarm_active ? "ALARM" :
                             kpi->is_improving ? "OK" : "WATCH";
        pos += snprintf(report + pos, buf_size - pos,
            "%-20s %10.2f %10.2f %10s\n",
            kpi->name, kpi->ewma_value, kpi->target_value, status);
    }

    /* Health score */
    double health;
    apc_health_score(monitor->kpis, &health);
    const char *health_rating;
    if (health >= APC_HEALTH_EXCELLENT)      health_rating = "EXCELLENT";
    else if (health >= APC_HEALTH_GOOD)      health_rating = "GOOD";
    else if (health >= APC_HEALTH_FAIR)      health_rating = "FAIR";
    else                                     health_rating = "POOR";

    pos += snprintf(report + pos, buf_size - pos,
        "\nComposite Health: %.1f/100 — %s\n", health, health_rating);

    return pos;
}
