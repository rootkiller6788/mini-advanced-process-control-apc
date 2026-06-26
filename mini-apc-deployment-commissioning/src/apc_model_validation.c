/**
 * @file apc_model_validation.c
 * @brief Implementation: Model Validation Statistics for APC
 *
 * Implements R², RMSE, AIC/BIC, FIR error, residual analysis, and
 * model quality aggregation. Each function implements an independent
 * knowledge point per SKILL.md §1.2.
 */

#define _USE_MATH_DEFINES
#include "apc_model_validation.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ==========================================================================
 * L3: R² Computation
 * ========================================================================== */

int apc_compute_r_squared(const double *y_measured, const double *y_predicted,
                           uint32_t n_samples, uint32_t n_params,
                           double *r2, double *r2_adj)
{
    if (!y_measured || !y_predicted || !r2 || !r2_adj) return -1;
    if (n_samples < 2) return -1;

    /* Compute mean of measured values */
    double y_mean = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        y_mean += y_measured[i];
    }
    y_mean /= (double)n_samples;

    /* SS_res = Σ(y_i - ŷ_i)², SS_tot = Σ(y_i - ȳ)² */
    double ss_res = 0.0, ss_tot = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        double residual = y_measured[i] - y_predicted[i];
        double deviation = y_measured[i] - y_mean;
        ss_res += residual * residual;
        ss_tot += deviation * deviation;
    }

    if (ss_tot < 1e-15) {
        /* Zero variance in data — R² is undefined */
        *r2 = NAN;
        *r2_adj = NAN;
        return 0;
    }

    *r2 = 1.0 - ss_res / ss_tot;

    /* Adjusted R²: penalize extra parameters */
    /* R²_adj = 1 - (1-R²)·(n-1)/(n-p-1) */
    if (n_samples > n_params + 1) {
        *r2_adj = 1.0 - (1.0 - *r2) * (double)(n_samples - 1)
                        / (double)(n_samples - n_params - 1);
    } else {
        *r2_adj = *r2;  /* Cannot adjust with insufficient DOF */
    }

    return 0;
}

/* ==========================================================================
 * L3: RMSE and MAE
 * ========================================================================== */

int apc_compute_rmse_mae(const double *y_measured, const double *y_predicted,
                          uint32_t n_samples, double y_range,
                          double *rmse, double *rmse_pct, double *mae)
{
    if (!y_measured || !y_predicted || !rmse || !rmse_pct || !mae) return -1;
    if (n_samples == 0) return -1;

    double sum_sq = 0.0, sum_abs = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        double err = y_measured[i] - y_predicted[i];
        sum_sq  += err * err;
        sum_abs += fabs(err);
    }

    *rmse = sqrt(sum_sq / (double)n_samples);
    *mae  = sum_abs / (double)n_samples;

    if (y_range > 1e-15) {
        *rmse_pct = (*rmse / y_range) * 100.0;
    } else {
        *rmse_pct = NAN;
    }

    return 0;
}

/* ==========================================================================
 * L5: Information Criteria — AIC, AICc, BIC
 * ========================================================================== */

int apc_compute_information_criteria(const double *y_measured,
                                      const double *y_predicted,
                                      uint32_t n_samples, uint32_t n_params,
                                      double *aic, double *aicc, double *bic)
{
    if (!y_measured || !y_predicted || !aic || !aicc || !bic) return -1;
    if (n_samples < 2) return -1;

    /* Compute SSE (Sum of Squared Errors) */
    double sse = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        double err = y_measured[i] - y_predicted[i];
        sse += err * err;
    }

    if (sse < 1e-15) {
        /* Perfect fit — use a small epsilon for log calculation */
        sse = 1e-15;
    }

    double n = (double)n_samples;
    double p = (double)n_params;
    double log_sse_n = log(sse / n);

    /* AIC = n·ln(SSE/n) + 2p */
    *aic = n * log_sse_n + 2.0 * p;

    /* AICc = AIC + 2p(p+1)/(n-p-1)  (Hurvich & Tsai, 1989) */
    if (n > p + 2.0) {
        *aicc = *aic + (2.0 * p * (p + 1.0)) / (n - p - 1.0);
    } else {
        *aicc = *aic;  /* Correction not applicable for very small samples */
    }

    /* BIC = n·ln(SSE/n) + p·ln(n) */
    *bic = n * log_sse_n + p * log(n);

    return 0;
}

/* ==========================================================================
 * L5: FIR Prediction Error
 * ========================================================================== */

int apc_fir_prediction_error(const double *y_step_true,
                              const double *y_step_pred,
                              uint32_t horizon, double ss_gain,
                              double *max_err, double *max_err_pct)
{
    if (!y_step_true || !y_step_pred || !max_err || !max_err_pct) return -1;
    if (horizon == 0) return -1;

    *max_err = 0.0;
    for (uint32_t k = 0; k < horizon; k++) {
        double err = fabs(y_step_true[k] - y_step_pred[k]);
        if (err > *max_err) {
            *max_err = err;
        }
    }

    if (fabs(ss_gain) > 1e-15) {
        *max_err_pct = (*max_err / fabs(ss_gain)) * 100.0;
    } else {
        *max_err_pct = NAN;
    }

    return 0;
}

/* ==========================================================================
 * L5: Durbin-Watson Statistic
 * ========================================================================== */

int apc_durbin_watson(const double *residuals, uint32_t n_samples, double *dw)
{
    if (!residuals || !dw) return -1;
    if (n_samples < 3) return -1;

    double sum_diff_sq = 0.0;  /* Σ(e_t - e_{t-1})² */
    double sum_sq = 0.0;       /* Σ(e_t)² */

    for (uint32_t i = 1; i < n_samples; i++) {
        double diff = residuals[i] - residuals[i - 1];
        sum_diff_sq += diff * diff;
    }
    for (uint32_t i = 0; i < n_samples; i++) {
        sum_sq += residuals[i] * residuals[i];
    }

    if (sum_sq < 1e-15) {
        *dw = 2.0;  /* All residuals zero → perfectly random */
    } else {
        *dw = sum_diff_sq / sum_sq;
    }

    return 0;
}

/* ==========================================================================
 * L5: Ljung-Box Q Test for Whiteness
 * ========================================================================== */

/**
 * Compute sample autocorrelation at lag k.
 *
 * ρ̂_k = Σ(t=k+1..n) e_t·e_{t-k} / Σ(t=1..n) e_t²
 */
static double sample_autocorr(const double *residuals, uint32_t n, uint32_t k)
{
    double num = 0.0, den = 0.0;
    for (uint32_t t = k; t < n; t++) {
        num += residuals[t] * residuals[t - k];
    }
    for (uint32_t t = 0; t < n; t++) {
        den += residuals[t] * residuals[t];
    }
    if (fabs(den) < 1e-15) return 0.0;
    return num / den;
}

/**
 * Chi-squared complementary CDF approximation (Wilson-Hilferty).
 *
 * Approximates P(χ²(ν) > x) using the Wilson-Hilferty transformation.
 * Valid for ν ≥ 0.5 and reasonably accurate for ν ≥ 3.
 *
 * Reference: Wilson, E.B. & Hilferty, M.M. (1931) "The Distribution of
 *   Chi-Square", PNAS, 17(12), 684-688.
 */
static double chi2_survival_approx(double x, double nu)
{
    if (x <= 0.0) return 1.0;
    if (nu <= 0.0) return 0.0;

    /* Wilson-Hilferty: (χ²/ν)^(1/3) ~ Normal(1 - 2/(9ν), 2/(9ν)) */
    double z = (pow(x / nu, 1.0 / 3.0) - (1.0 - 2.0 / (9.0 * nu)))
               / sqrt(2.0 / (9.0 * nu));

    /* Standard normal survival function approximation */
    /* Abramowitz & Stegun 26.2.17 */
    double t = 1.0 / (1.0 + 0.2316419 * fabs(z));
    double phi = exp(-z * z / 2.0) / sqrt(2.0 * M_PI);
    double cdf = 1.0 - phi * (0.3193815 * t - 0.3565638 * t * t
                   + 1.781478 * t * t * t - 1.821256 * t * t * t * t
                   + 1.330274 * t * t * t * t * t);

    if (z < 0.0) {
        return 1.0 - cdf;
    }
    return cdf;
}

int apc_ljung_box_test(const double *residuals, uint32_t n_samples,
                        uint32_t max_lag, double *q_stat, double *p_value)
{
    if (!residuals || !q_stat || !p_value) return -1;
    if (n_samples < 5 || max_lag == 0) return -1;
    if (max_lag >= n_samples) {
        max_lag = n_samples / 5;  /* Rule of thumb: max_lag ≤ n/5 */
    }
    if (max_lag == 0) max_lag = 1;

    double n = (double)n_samples;
    double Q = 0.0;

    for (uint32_t k = 1; k <= max_lag; k++) {
        double rho = sample_autocorr(residuals, n_samples, k);
        Q += (rho * rho) / (n - (double)k);
    }
    Q *= n * (n + 2.0);

    *q_stat = Q;

    /* Under H0, Q ~ χ²(max_lag).
     * Compute approximate p-value using Wilson-Hilferty approximation. */
    *p_value = chi2_survival_approx(Q, (double)max_lag);

    return 0;
}

/* ==========================================================================
 * L5: Residual Cross-Correlation
 * ========================================================================== */

int apc_residual_cross_correlation(const double *residuals,
                                    const double *input,
                                    uint32_t n_samples,
                                    uint32_t max_lag,
                                    double *cross_corr,
                                    double *max_abs_corr)
{
    if (!residuals || !input || !cross_corr || !max_abs_corr) return -1;
    if (n_samples < 3 || max_lag == 0) return -1;

    /* Compute denominator: ||e|| · ||u|| */
    double e_norm = 0.0, u_norm = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        e_norm += residuals[i] * residuals[i];
        u_norm += input[i] * input[i];
    }
    double den = sqrt(e_norm * u_norm);

    *max_abs_corr = 0.0;
    uint32_t output_idx = 0;

    for (int32_t tau = -(int32_t)max_lag; tau <= (int32_t)max_lag; tau++) {
        double num = 0.0;
        uint32_t count = 0;

        for (uint32_t t = 0; t < n_samples; t++) {
            int32_t s = (int32_t)t - tau;
            if (s >= 0 && (uint32_t)s < n_samples) {
                num += residuals[t] * input[s];
                count++;
            }
        }

        double corr = (den > 1e-15 && count > 0)
                      ? num / den : 0.0;
        cross_corr[output_idx++] = corr;

        if (fabs(corr) > *max_abs_corr) {
            *max_abs_corr = fabs(corr);
        }
    }

    return 0;
}

/* ==========================================================================
 * L5: Full Residual Analysis
 * ========================================================================== */

int apc_residual_analysis_full(const double *residuals,
                                const double *inputs,
                                uint32_t n_samples,
                                uint32_t n_inputs,
                                uint32_t max_lag,
                                ApcResidualAnalysis *analysis)
{
    if (!residuals || !inputs || !analysis) return -1;
    if (n_samples < 5 || n_inputs == 0) return -1;

    memset(analysis, 0, sizeof(ApcResidualAnalysis));

    /* --- Residual mean and standard deviation --- */
    double sum = 0.0, sum_sq = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        sum    += residuals[i];
        sum_sq += residuals[i] * residuals[i];
    }
    analysis->residual_mean = sum / (double)n_samples;
    analysis->residual_std  = sqrt((sum_sq / (double)n_samples)
                             - analysis->residual_mean * analysis->residual_mean);

    /* --- Skewness and kurtosis --- */
    if (analysis->residual_std > 1e-15) {
        double m3 = 0.0, m4 = 0.0;
        for (uint32_t i = 0; i < n_samples; i++) {
            double z = (residuals[i] - analysis->residual_mean)
                       / analysis->residual_std;
            double z2 = z * z;
            m3 += z2 * z;
            m4 += z2 * z2;
        }
        double n = (double)n_samples;
        analysis->residual_skewness = m3 / n;
        analysis->residual_kurtosis = m4 / n - 3.0;  /* Excess kurtosis */
    }

    /* --- Durbin-Watson --- */
    apc_durbin_watson(residuals, n_samples, &analysis->durbin_watson);

    /* --- Ljung-Box --- */
    uint32_t lb_lag = max_lag;
    if (lb_lag > n_samples / 5) lb_lag = n_samples / 5;
    if (lb_lag < 1) lb_lag = 1;
    apc_ljung_box_test(residuals, n_samples, lb_lag,
                        &analysis->lbq_stat, &analysis->lbq_pvalue);

    /* --- Whiteness test: DW in [1.5, 2.5] AND Ljung-Box p > 0.05 --- */
    analysis->is_white = (analysis->durbin_watson >= APC_DW_STAT_WHITE_MIN
                       && analysis->durbin_watson <= APC_DW_STAT_WHITE_MAX
                       && analysis->lbq_pvalue >= APC_LBQ_PVALUE_MIN);

    /* --- Bias test: is the mean approximately zero? --- */
    /* t-test: |mean| / (std/sqrt(n)) < 2 for α≈0.05 */
    double se = analysis->residual_std / sqrt((double)n_samples);
    analysis->is_unbiased = (fabs(analysis->residual_mean) < 2.0 * se);

    /* --- Cross-correlation test with all inputs --- */
    analysis->cross_corr_max = 0.0;
    for (uint32_t j = 0; j < n_inputs; j++) {
        const double *input_j = inputs + j * n_samples;
        double *cc_buf = (double *)malloc((2 * max_lag + 1) * sizeof(double));
        if (!cc_buf) continue;

        double max_cc;
        apc_residual_cross_correlation(residuals, input_j, n_samples,
                                        max_lag, cc_buf, &max_cc);
        if (max_cc > analysis->cross_corr_max) {
            analysis->cross_corr_max = max_cc;
        }
        free(cc_buf);
    }

    /* Cross-correlation significance: |r| < 2/sqrt(n) for α≈0.05 */
    double cc_threshold = 2.0 / sqrt((double)n_samples);
    analysis->is_uncorrelated = (analysis->cross_corr_max < cc_threshold);

    return 0;
}

/* ==========================================================================
 * L5: Model Quality Aggregation
 * ========================================================================== */

int apc_model_quality_assess(const ApcModelMetric *models,
                              uint32_t num_models,
                              const double *weights,
                              ApcModelQuality *quality)
{
    if (!models || !quality) return -1;
    if (num_models == 0) return -1;

    memset(quality, 0, sizeof(ApcModelQuality));
    quality->models     = (ApcModelMetric *)models;  /* Non-owning reference */
    quality->num_models = num_models;

    double sum_r2 = 0.0, sum_gain = 0.0;
    double min_r2_val = 2.0;  /* R² max is 1, so start above */
    double max_rmse_val = 0.0;
    uint32_t passing = 0, failing = 0;
    uint32_t stable_count = 0;
    double total_weight = 0.0;

    for (uint32_t i = 0; i < num_models; i++) {
        const ApcModelMetric *m = &models[i];
        double w = (weights) ? weights[i] : 1.0;

        sum_r2 += m->r_squared * w;
        sum_gain += m->gain_ratio * w;
        total_weight += w;

        if (m->r_squared < min_r2_val) min_r2_val = m->r_squared;
        if (m->rmse_pct > max_rmse_val) max_rmse_val = m->rmse_pct;
        if (m->is_stable) stable_count++;

        /* Individual model pass/fail assessment */
        bool pass = (m->r_squared >= APC_MODEL_R2_MIN
                  && m->rmse_pct <= APC_MODEL_RMSE_PCT_MAX
                  && m->is_stable
                  && m->gain_ratio >= APC_GAIN_RATIO_MIN
                  && m->gain_ratio <= APC_GAIN_RATIO_MAX);
        if (pass) passing++; else failing++;
    }

    quality->avg_r2         = (total_weight > 0.0) ? sum_r2 / total_weight : 0.0;
    quality->min_r2         = min_r2_val;
    quality->max_rmse_pct   = max_rmse_val;
    quality->avg_gain_ratio = (total_weight > 0.0) ? sum_gain / total_weight : 0.0;
    quality->stable_fraction = (double)stable_count / (double)num_models;
    quality->models_passing  = passing;
    quality->models_failing  = failing;

    /* Overall pass: all critical criteria met */
    quality->overall_pass = (min_r2_val >= APC_MODEL_R2_MIN
                          && max_rmse_val <= APC_MODEL_RMSE_PCT_MAX
                          && stable_count == num_models
                          && ((double)passing / (double)num_models) >= 0.90);

    return 0;
}
