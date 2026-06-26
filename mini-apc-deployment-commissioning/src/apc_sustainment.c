/**
 * @file apc_sustainment.c
 * @brief Implementation: APC Sustainment — Benefit Tracking, Audit Trail, Model Freshness
 *
 * Implements benefit accounting, audit trail logging, model freshness assessment,
 * and Bayesian change-point detection for model degradation.
 */

#define _USE_MATH_DEFINES
#include "apc_sustainment.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

/* ==========================================================================
 * L3: Sustainment Lifecycle
 * ========================================================================== */

int apc_sustainment_init(ApcSustainment *sustain, const char *ctrl_name,
                          uint32_t audit_size)
{
    if (!sustain || !ctrl_name) return -1;

    memset(sustain, 0, sizeof(ApcSustainment));
    strncpy(sustain->controller_name, ctrl_name, 63);
    sustain->controller_name[63] = '\0';

    /* Allocate audit trail */
    if (audit_size > 0) {
        sustain->audit_log = (ApcAuditEntry *)calloc(audit_size, sizeof(ApcAuditEntry));
        if (!sustain->audit_log) return -1;
        sustain->audit_capacity = audit_size;
    }
    sustain->audit_count = 0;
    sustain->sustainment_active = true;

    /* Initialize model freshness */
    sustain->model_health.freshness_score = 100.0;
    sustain->model_health.needs_update = false;
    sustain->model_health.days_since_last_update = 0;

    return 0;
}

void apc_sustainment_free(ApcSustainment *sustain)
{
    if (!sustain) return;
    free(sustain->audit_log);
    memset(sustain, 0, sizeof(ApcSustainment));
}

/* ==========================================================================
 * L3: Audit Trail
 * ========================================================================== */

int apc_audit_log(ApcSustainment *sustain, ApcAuditEventType event_type,
                   const char *user_id, const char *description,
                   const char *old_value, const char *new_value,
                   const char *reason)
{
    if (!sustain || !user_id || !description) return -1;
    if (sustain->audit_count >= sustain->audit_capacity) return -1;

    ApcAuditEntry *entry = &sustain->audit_log[sustain->audit_count];
    entry->event_type = event_type;
    entry->timestamp  = (uint64_t)time(NULL);
    entry->event_id   = sustain->audit_count;

    strncpy(entry->user_id, user_id, 31);
    entry->user_id[31] = '\0';
    strncpy(entry->description, description, 255);
    entry->description[255] = '\0';
    strncpy(entry->old_value, old_value ? old_value : "", 127);
    entry->old_value[127] = '\0';
    strncpy(entry->new_value, new_value ? new_value : "", 127);
    entry->new_value[127] = '\0';
    strncpy(entry->reason, reason ? reason : "", 255);
    entry->reason[255] = '\0';

    sustain->audit_count++;
    return 0;
}

uint32_t apc_audit_search(const ApcSustainment *sustain,
                           ApcAuditEventType event_type,
                           const char *user_id,
                           uint64_t start_time, uint64_t end_time,
                           uint32_t *results, uint32_t max_results)
{
    if (!sustain || !results || max_results == 0) return 0;

    uint32_t found = 0;
    for (uint32_t i = 0; i < sustain->audit_count && found < max_results; i++) {
        const ApcAuditEntry *e = &sustain->audit_log[i];

        /* Filter by event type */
        if (event_type != APC_AUDIT_COUNT && e->event_type != event_type) {
            continue;
        }

        /* Filter by user */
        if (user_id && strlen(user_id) > 0) {
            if (strncmp(e->user_id, user_id, 31) != 0) continue;
        }

        /* Filter by time range */
        if (start_time > 0 && e->timestamp < start_time) continue;
        if (end_time < UINT64_MAX && e->timestamp > end_time) continue;

        results[found++] = i;
    }

    return found;
}

/* ==========================================================================
 * L2: Benefit Accounting
 * ========================================================================== */

int apc_benefit_init(ApcBenefit *benefit, ApcBenefitType type,
                      double baseline, double unit_value)
{
    if (!benefit) return -1;

    memset(benefit, 0, sizeof(ApcBenefit));
    benefit->type = type;

    const char *names[APC_BENEFIT_COUNT] = {
        "Throughput Increase", "Yield Improvement",
        "Energy Reduction", "Quality Improvement",
        "Raw Material Savings", "Catalyst Life Extension",
        "Emissions Reduction", "Maintenance Cost Reduction",
        "Operator Workload Reduction"
    };
    const char *units[APC_BENEFIT_COUNT] = {
        "bbl/day", "%", "MMBtu/hr", "% std dev", "ton/day",
        "months", "ton/yr", "$/yr", "hr/day"
    };

    if (type < APC_BENEFIT_COUNT) {
        strncpy(benefit->name, names[type], 47);
        benefit->name[47] = '\0';
        strncpy(benefit->unit, units[type], 15);
        benefit->unit[15] = '\0';
    }

    benefit->baseline_value   = baseline;
    benefit->current_value    = baseline;  /* Start at baseline */
    benefit->unit_value       = unit_value;
    benefit->annualized_benefit = 0.0;
    benefit->confidence       = 0.0;
    benefit->is_validated     = false;
    benefit->data_points      = 0;

    return 0;
}

int apc_benefit_update(ApcBenefit *benefit, double current_value,
                        double confidence, double operating_hours_yr)
{
    if (!benefit) return -1;

    benefit->current_value = current_value;
    benefit->confidence    = confidence;
    benefit->data_points++;

    /* Delta: difference from baseline.
     * Sign convention:
     *   Throughput: more is better → positive delta = positive benefit
     *   Energy:     less is better → negative delta = positive benefit
     *   (unit_value sign handles direction) */
    double delta = current_value - benefit->baseline_value;

    /* Annualized benefit ($/yr) = delta × unit_value × operating_hours */
    /* For throughput: delta in bbl/day × $/bbl × days/year */
    /* For energy: delta in MMBtu/hr × $/MMBtu × hours/year */
    /* Generic formula: hours conversion depends on unit time base */
    double hours_factor = operating_hours_yr;
    if (benefit->type == APC_BENEFIT_THROUGHPUT) {
        hours_factor = operating_hours_yr / 24.0;  /* Per-day to per-year */
    }

    benefit->annualized_benefit = delta * benefit->unit_value * hours_factor;

    /* Validate if confidence exceeds threshold */
    if (confidence >= APC_BENEFIT_CONFIDENCE_MIN) {
        benefit->is_validated = true;
    }

    return 0;
}

int apc_benefit_total(const ApcBenefit *benefits, uint32_t num_benefits,
                       double *total)
{
    if (!benefits || !total) return -1;

    *total = 0.0;
    for (uint32_t i = 0; i < num_benefits; i++) {
        *total += benefits[i].annualized_benefit;
    }

    return 0;
}

int apc_benefit_baseline_correct(ApcBenefit *benefit,
                                  double correction_factor)
{
    if (!benefit) return -1;

    /* Adjust baseline: new_baseline = original_baseline × (1 + correction) */
    /* correction_factor = 0.05 means 5% upward adjustment */
    benefit->baseline_value *= (1.0 + correction_factor);

    /* Recompute benefit with new baseline */
    double delta = benefit->current_value - benefit->baseline_value;
    benefit->annualized_benefit = delta * benefit->unit_value * 8000.0;
    /* 8000 hrs/yr default, actual would be from update call */

    return 0;
}

/* ==========================================================================
 * L5: Model Freshness Assessment
 * ========================================================================== */

/**
 * Simple linear regression: y = α + β·x
 *
 * β = Σ(x_i - x̄)(y_i - ȳ) / Σ(x_i - x̄)²
 * α = ȳ - β·x̄
 */
static double linear_regression_slope(const double *x, const double *y,
                                       uint32_t n)
{
    if (n < 2) return 0.0;

    double x_mean = 0.0, y_mean = 0.0;
    for (uint32_t i = 0; i < n; i++) {
        x_mean += x[i];
        y_mean += y[i];
    }
    x_mean /= (double)n;
    y_mean /= (double)n;

    double num = 0.0, den = 0.0;
    for (uint32_t i = 0; i < n; i++) {
        double dx = x[i] - x_mean;
        double dy = y[i] - y_mean;
        num += dx * dy;
        den += dx * dx;
    }

    return (den > 1e-15) ? num / den : 0.0;
}

int apc_model_freshness_assess(const double *prediction_errors,
                                const double *timestamps,
                                uint32_t n_samples,
                                double model_days,
                                ApcModelFreshness *freshness)
{
    if (!prediction_errors || !timestamps || !freshness) return -1;
    if (n_samples < 5) return -1;

    memset(freshness, 0, sizeof(ApcModelFreshness));

    /* Prediction error trend (slope of error vs time) */
    double trend = linear_regression_slope(timestamps, prediction_errors,
                                            n_samples);
    freshness->prediction_error_trend = trend;

    /* Model age */
    freshness->model_age_days = model_days;

    /* Operating point shift: estimated from mean prediction error */
    double mean_error = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        mean_error += prediction_errors[i];
    }
    mean_error /= (double)n_samples;
    freshness->operating_point_shift = fabs(mean_error);

    /* Gain mismatch ratio: approximate from prediction error growth.
     * Using mean absolute error as proxy for gain shift magnitude. */
    freshness->gain_mismatch_ratio = 1.0 + fabs(mean_error);
    freshness->time_const_drift_ratio = 1.0;

    /* Freshness score: composite [0, 100].
     * Degrades with: age, prediction error trend, operating point shift */
    double age_score = 100.0 * (1.0 - model_days / (double)APC_MODEL_CRITICAL_AGE_DAYS);
    if (age_score < 0.0) age_score = 0.0;

    double trend_score = 100.0 * (1.0 - fabs(trend) / APC_PRED_ERR_TREND_MAX);
    if (trend_score < 0.0) trend_score = 0.0;

    double shift_score = 100.0 * (1.0 - freshness->operating_point_shift
                                      / APC_OP_SHIFT_MAX);
    if (shift_score < 0.0) shift_score = 0.0;

    /* Weighted combination: age 30%, trend 40%, shift 30% */
    freshness->freshness_score = 0.30 * age_score
                               + 0.40 * trend_score
                               + 0.30 * shift_score;

    freshness->needs_update = (freshness->freshness_score < APC_FRESHNESS_UPDATE_THRESH);
    freshness->days_since_last_update = (uint32_t)model_days;

    /* Generate recommendation */
    if (freshness->freshness_score >= 80.0) {
        snprintf(freshness->recommendation, 256, "Model is healthy. Continue monitoring.");
    } else if (freshness->freshness_score >= 60.0) {
        snprintf(freshness->recommendation, 256,
                 "Model is aging. Schedule re-identification within %d days.",
                 (int)(APC_MODEL_MAX_AGE_DAYS - model_days));
    } else {
        snprintf(freshness->recommendation, 256,
                 "Model update strongly recommended. Freshness score: %.1f.",
                 freshness->freshness_score);
    }

    return 0;
}

int apc_model_update_decision(const ApcModelFreshness *freshness,
                               char *recommendation, size_t buf_size)
{
    if (!freshness || !recommendation || buf_size == 0) return -1;

    int decision;
    if (freshness->freshness_score < APC_FRESHNESS_UPDATE_THRESH) {
        decision = 2;  /* Update strongly recommended */
        snprintf(recommendation, buf_size, "UPDATE RECOMMENDED");
    } else if (freshness->freshness_score < APC_FRESHNESS_UPDATE_THRESH + 20.0) {
        decision = 1;  /* Monitor closely */
        snprintf(recommendation, buf_size, "MONITOR");
    } else {
        decision = 0;  /* OK */
        snprintf(recommendation, buf_size, "OK");
    }

    return decision;
}

/* ==========================================================================
 * L8: Bayesian Online Change-Point Detection
 * ========================================================================== */

/**
 * Compute the predictive probability of a new observation under
 * the Student-t distribution (conjugate prior for Normal with unknown mean).
 *
 * This is the posterior predictive for a Normal likelihood with
 * conjugate Normal-Gamma prior, marginalized to a Student-t.
 *
 * P(x_{t+1} | x_{1:t}) ~ t_{ν}(μ_n, σ_n²·(1 + 1/n))
 *
 * For simplicity, we use a Normal predictive with the known parameters
 * specified by the user.
 */
static double predictive_probability(double x, double mu, double sigma)
{
    /* Normal distribution density */
    double z = (x - mu) / sigma;
    return exp(-0.5 * z * z) / (sigma * sqrt(2.0 * M_PI));
}

void apc_change_detect_init(double *run_length_prob, uint32_t max_run_length)
{
    if (!run_length_prob) return;

    /* Start with run length 0 (just after a change-point).
     * P(r_0 = 0) = 1.0 */
    run_length_prob[0] = 1.0;
    for (uint32_t i = 1; i < max_run_length; i++) {
        run_length_prob[i] = 0.0;
    }
}

int apc_bayesian_change_detect(double error, double mu0, double mu1,
                                double sigma, double hazard_rate,
                                double *run_length_prob,
                                uint32_t max_run_length,
                                bool *change_detected)
{
    if (!run_length_prob || !change_detected) return -1;
    if (max_run_length < 2) return -1;
    if (sigma <= 0.0) return -1;

    /* Step 1: Compute predictive probabilities for each run length.
     *
     * For run length r_t = r (meaning no change in last r observations),
     * the posterior predictive for the next observation uses:
     *   - If r < some threshold: use pre-change parameters (mu0)
     *   - If r >= threshold: transition to post-change parameters (mu1)
     *
     * Actually, the standard BOCD algorithm works as follows:
     *   P(x_t | r_{t-1}, x^{(r)}) = Student-t predictive
     * For simplicity, use Normal predictive with given parameters.
     */

    double *pred_probs = (double *)malloc(max_run_length * sizeof(double));
    if (!pred_probs) return -1;

    /* Predictive: if run length is short (< max_run_length/2), use mu0.
     * If long, we've likely passed the change-point, use mu1. */
    for (uint32_t r = 0; r < max_run_length; r++) {
        /* The data in the current run (last r points) determines
         * which parameters to use for prediction.
         * If r < half max, we predict using mu0 (before change).
         * If r >= half max, we predict using mu1 (after change). */
        double mu_pred = (r < max_run_length / 2) ? mu0 : mu1;
        pred_probs[r] = predictive_probability(error, mu_pred, sigma);
    }

    /* Step 2: Calculate growth probabilities (changepoint prior).
     *
     * P(r_t = r_{t-1} + 1 | r_{t-1}) = 1 - H(r_{t-1})
     * where H is the hazard function.
     *
     * For constant hazard rate h:
     *   P(growth | r) = 1 - h
     *   P(reset | r) = h  (i.e., r_t = 0)
     */
    double *growth_probs = (double *)malloc(max_run_length * sizeof(double));
    if (!growth_probs) { free(pred_probs); return -1; }

    growth_probs[0] = hazard_rate;  /* Reset: probability of change */
    for (uint32_t r = 1; r < max_run_length; r++) {
        growth_probs[r] = 1.0 - hazard_rate;  /* No change = run length grows */
    }

    /* Step 3: Compute the unnormalized posterior run length distribution.
     *
     * P(r_t = 0 | x_{1:t}) ∝ Σ(r) P(r_{t-1}=r) · growth_probs[r] · pred_probs[0]
     *   Wait, this is the reset case. Actually:
     *
     * P(r_t = r+1 | x_{1:t}) ∝ P(r_{t-1}=r) · (1-h) · P(x_t | r_t = r+1, ...)
     * P(r_t = 0   | x_{1:t}) ∝ Σ(r) P(r_{t-1}=r) · h · P(x_t | r_t = 0)
     */
    double *new_rl_prob = (double *)calloc(max_run_length, sizeof(double));
    if (!new_rl_prob) { free(pred_probs); free(growth_probs); return -1; }

    /* Case 1: r_t = 0 (change-point occurred at time t) */
    double p_reset = 0.0;
    for (uint32_t r = 0; r < max_run_length; r++) {
        p_reset += run_length_prob[r] * hazard_rate;
    }
    new_rl_prob[0] = p_reset * pred_probs[0];

    /* Case 2: r_t = r + 1 (run length grew by 1) */
    for (uint32_t r = 0; r < max_run_length - 1; r++) {
        new_rl_prob[r + 1] = run_length_prob[r] * (1.0 - hazard_rate)
                           * pred_probs[r + 1];
    }

    /* Step 4: Normalize */
    double total = 0.0;
    for (uint32_t r = 0; r < max_run_length; r++) {
        total += new_rl_prob[r];
    }

    if (total > 1e-15) {
        for (uint32_t r = 0; r < max_run_length; r++) {
            run_length_prob[r] = new_rl_prob[r] / total;
        }
    } else {
        /* Reset to uniform if numerical issues */
        for (uint32_t r = 0; r < max_run_length; r++) {
            run_length_prob[r] = 1.0 / (double)max_run_length;
        }
    }

    /* Step 5: Check for change-point.
     * A change is detected if the posterior probability of
     * r_t < change_threshold_run_length is high.
     * r_t = 0 means a change just occurred. */
    double short_run_prob = run_length_prob[0];  /* P(r_t = 0) */
    *change_detected = (short_run_prob > 0.50);  /* >50% chance of recent change */

    free(pred_probs);
    free(growth_probs);
    free(new_rl_prob);

    return 0;
}

/* ==========================================================================
 * L7: Sustainment Report
 * ========================================================================== */

int apc_sustainment_report(const ApcSustainment *sustain, char *report,
                            size_t buf_size)
{
    if (!sustain || !report || buf_size == 0) return -1;

    int pos = 0;

    pos += snprintf(report + pos, buf_size - pos,
        "========================================\n"
        "APC SUSTAINMENT REPORT\n"
        "Controller: %s\n"
        "========================================\n\n",
        sustain->controller_name);

    /* Benefit summary */
    pos += snprintf(report + pos, buf_size - pos,
        "--- Annual Benefits ---\n");
    for (int i = 0; i < APC_BENEFIT_COUNT; i++) {
        const ApcBenefit *b = &sustain->benefits[i];
        if (b->data_points == 0) continue;
        pos += snprintf(report + pos, buf_size - pos,
            "  %-30s: $%12.0f/yr  (confidence: %.0f%%)\n",
            b->name, b->annualized_benefit, b->confidence * 100.0);
    }

    pos += snprintf(report + pos, buf_size - pos,
        "\n  Total Annual Benefit:   $%12.0f\n",
        sustain->total_annual_benefit);
    pos += snprintf(report + pos, buf_size - pos,
        "  Sustainment Cost:       $%12.0f\n",
        sustain->sustainment_cost_annual);
    pos += snprintf(report + pos, buf_size - pos,
        "  Net Benefit:            $%12.0f\n\n",
        sustain->net_benefit);

    /* Model health */
    pos += snprintf(report + pos, buf_size - pos,
        "--- Model Health ---\n");
    pos += snprintf(report + pos, buf_size - pos,
        "  Freshness Score:   %.1f/100\n", sustain->model_health.freshness_score);
    pos += snprintf(report + pos, buf_size - pos,
        "  Model Age:         %.0f days\n", sustain->model_health.model_age_days);
    pos += snprintf(report + pos, buf_size - pos,
        "  Recommendation:    %s\n\n", sustain->model_health.recommendation);

    /* Recent audit events (last 5) */
    pos += snprintf(report + pos, buf_size - pos,
        "--- Recent Audit Events ---\n");
    uint32_t start = (sustain->audit_count > 5)
                     ? sustain->audit_count - 5 : 0;
    for (uint32_t i = start; i < sustain->audit_count; i++) {
        const ApcAuditEntry *e = &sustain->audit_log[i];
        pos += snprintf(report + pos, buf_size - pos,
            "  [%u] %s by %s: %s\n",
            e->event_id, e->description, e->user_id, e->reason);
    }

    pos += snprintf(report + pos, buf_size - pos,
        "  Total events: %u\n", sustain->audit_count);

    return pos;
}
