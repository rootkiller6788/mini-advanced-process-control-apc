/**
 * @file example_benefit_analysis.c
 * @brief Example: APC Benefit Analysis and Sustainment
 *
 * Demonstrates benefit quantification, performance monitoring,
 * and model freshness assessment for an operating APC controller.
 *
 * L7 Industrial Application: APC benefit tracking (refinery/chemical)
 * L8 Advanced Topic: Bayesian degradation detection
 */

#include "apc_monitoring.h"
#include "apc_sustainment.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void)
{
    printf("========================================\n");
    printf("APC Benefit Analysis & Sustainment Demo\n");
    printf("========================================\n\n");

    /* ================================================================
     * Part 1: Benefit Quantification
     * ================================================================ */
    printf("--- Part 1: Benefit Quantification ---\n\n");

    ApcSustainment sustain;
    apc_sustainment_init(&sustain, "Ethylene_Cracker_APC", 50);

    /* Initialize benefits */
    ApcBenefit benefits[4];
    apc_benefit_init(&benefits[0], APC_BENEFIT_THROUGHPUT, 100.0, 500.0);
    apc_benefit_init(&benefits[1], APC_BENEFIT_YIELD, 32.0, 800000.0);
    apc_benefit_init(&benefits[2], APC_BENEFIT_ENERGY, 85.0, -150.0);
    apc_benefit_init(&benefits[3], APC_BENEFIT_QUALITY, 2.5, -200000.0);

    /* Update with post-APC data */
    apc_benefit_update(&benefits[0], 105.0, 0.95, 8000.0);  /* +5% throughput */
    apc_benefit_update(&benefits[1], 32.8,  0.93, 8000.0);  /* +0.8% yield */
    apc_benefit_update(&benefits[2], 80.0,  0.97, 8000.0);  /* -5 MMBtu/hr energy */
    apc_benefit_update(&benefits[3], 1.8,   0.91, 8000.0);  /* -0.7 std dev quality */

    printf("Benefit Categories:\n");
    printf("  %-30s %15s %15s\n", "Category", "Delta", "Annual Benefit");
    printf("  %-30s %15s %15s\n", "------------------------------", "---------------", "---------------");

    double total_benefit = 0.0;
    for (int i = 0; i < 4; i++) {
        double delta = benefits[i].current_value - benefits[i].baseline_value;
        printf("  %-30s %+12.2f %s  $%12.0f/yr\n",
               benefits[i].name, delta, benefits[i].unit,
               benefits[i].annualized_benefit);
        total_benefit += benefits[i].annualized_benefit;
        sustain.benefits[benefits[i].type] = benefits[i];
    }

    /* Total */
    sustain.total_annual_benefit = total_benefit;
    sustain.sustainment_cost_annual = 75.0;  /* $75k/yr sustainment cost */
    sustain.net_benefit = total_benefit - sustain.sustainment_cost_annual;

    printf("  %-30s %15s  $%12.0f/yr\n", "TOTAL", "", total_benefit);
    printf("  %-30s %15s  $%12.0f/yr\n", "Sustainment Cost", "", sustain.sustainment_cost_annual);
    printf("  %-30s %15s  $%12.0f/yr\n", "NET BENEFIT", "", sustain.net_benefit);

    /* ================================================================
     * Part 2: Performance Monitoring
     * ================================================================ */
    printf("\n--- Part 2: Performance Monitoring ---\n\n");

    ApcMonitor monitor;
    apc_monitor_init(&monitor, "Ethylene_Cracker_APC", "Cracker-Unit-2");

    /* Simulate KPI data collection */
    ApcKpi *kpi_util = &monitor.kpis[APC_KPI_UTILIZATION];
    ApcKpi *kpi_pred = &monitor.kpis[APC_KPI_PREDICTION_ERR];
    ApcKpi *kpi_var  = &monitor.kpis[APC_KPI_VARIANCE_RED];

    kpi_util->target_value = 95.0;
    kpi_pred->alarm_limit  = 5.0;
    kpi_var->target_value  = 50.0;

    /* Feed in daily KPI values for 30 days */
    printf("Simulating 30 days of KPI data...\n");
    for (int day = 0; day < 30; day++) {
        double util = 92.0 + 3.0 * sin((double)day / 5.0);
        double pred_err = 2.0 + 0.5 * sin((double)day / 7.0);
        double var_red = 45.0 + 5.0 * cos((double)day / 10.0);

        apc_kpi_update(kpi_util, util);
        apc_kpi_update(kpi_pred, pred_err);
        apc_kpi_update(kpi_var, var_red);
    }

    printf("\nKPI Summary (after 30 days):\n");
    printf("  %-25s %10s %10s %10s\n", "KPI", "EWMA", "Target", "Status");
    printf("  %-25s %10s %10s %10s\n", "-------------------------", "----------", "----------", "----------");

    for (int i = 0; i < 3; i++) {
        const ApcKpi *k = &monitor.kpis[i == 0 ? APC_KPI_UTILIZATION :
                                         i == 1 ? APC_KPI_PREDICTION_ERR :
                                                  APC_KPI_VARIANCE_RED];
        if (k->sample_count == 0) continue;
        bool alarm = apc_kpi_check_alarm((ApcKpi *)k);
        printf("  %-25s %10.2f %10.2f %10s\n",
               k->name, k->ewma_value, k->target_value,
               alarm ? "ALARM" : "OK");
    }

    /* Health score */
    double health;
    apc_health_score(monitor.kpis, &health);
    printf("\n  Composite Health Score: %.1f/100\n", health);

    /* Process capability example */
    printf("\n  Process Capability (product purity):\n");
    double purity_data[50];
    for (int i = 0; i < 50; i++) {
        purity_data[i] = 99.0 + 0.5 * sin((double)i / 8.0)
                       + 0.2 * ((double)rand() / RAND_MAX - 0.5);
    }
    double cp, cpk;
    apc_process_capability(purity_data, 50, 98.0, 100.0, &cp, &cpk);
    printf("    Specification: [98.0, 100.0]\n");
    printf("    Cp:  %.2f  (potential capability)\n", cp);
    printf("    Cpk: %.2f  (actual capability)\n", cpk);

    /* Variance analysis */
    printf("\n  Variance Analysis:\n");
    ApcBaseline baseline = {
        .std_dev = 1.2, .mean = 99.2,
        .num_samples = 100
    };
    double post_data[100];
    for (int i = 0; i < 100; i++) {
        post_data[i] = 99.2 + 0.5 * sin((double)i / 12.0);
    }

    ApcVarianceAnalysis var_analysis;
    apc_variance_analysis(&baseline, post_data, 100, &var_analysis);
    printf("    Pre-APC std dev:  %.2f\n", baseline.std_dev);
    printf("    Post-APC std dev: %.2f\n", sqrt(var_analysis.variance_current));
    printf("    Reduction:        %.1f%%\n", var_analysis.variance_reduction_pct);
    printf("    Significant:      %s\n", var_analysis.is_significant ? "YES" : "NO");

    /* ================================================================
     * Part 3: Model Freshness & Sustainment
     * ================================================================ */
    printf("\n--- Part 3: Model Freshness & Sustainment ---\n\n");

    /* Simulate model degradation over 200 days */
    uint32_t N = 30;
    double *errors = (double *)malloc(N * sizeof(double));
    double *times  = (double *)malloc(N * sizeof(double));
    for (uint32_t i = 0; i < N; i++) {
        times[i]  = (double)i;
        errors[i] = 0.5 + 0.003 * (double)i + 0.1 * sin((double)i / 5.0);
    }

    ApcModelFreshness freshness;
    apc_model_freshness_assess(errors, times, N, 200.0, &freshness);

    printf("Model Health:\n");
    printf("  Age:                %.0f days\n", freshness.model_age_days);
    printf("  Prediction trend:   %.4f /day\n", freshness.prediction_error_trend);
    printf("  Gain mismatch:      %.3f\n", freshness.gain_mismatch_ratio);
    printf("  Freshness score:    %.1f/100\n", freshness.freshness_score);
    printf("  Needs update:       %s\n", freshness.needs_update ? "YES" : "NO");
    printf("  Recommendation:     %s\n", freshness.recommendation);

    char decision[64];
    int dec = apc_model_update_decision(&freshness, decision, 64);
    printf("  Decision:           %s (code %d)\n", decision, dec);

    free(errors);
    free(times);

    /* ================================================================
     * Part 4: Audit Trail
     * ================================================================ */
    printf("\n--- Part 4: Audit Trail ---\n\n");

    apc_audit_log(&sustain, APC_AUDIT_STATE_CHANGE, "j.smith",
                  "Controller started", "OFF", "INITIALIZE",
                  "Scheduled commissioning");
    apc_audit_log(&sustain, APC_AUDIT_PARAM_CHANGE, "m.jones",
                  "Tuned reactor severity CV", "Kc=1.2,Ti=180",
                  "Kc=1.0,Ti=240", "Reduce overshoot");
    apc_audit_log(&sustain, APC_AUDIT_BENEFIT_UPDATE, "system",
                  "Monthly benefit update", "", "",
                  "Automatic scheduled update");

    printf("Audit log entries: %u\n", sustain.audit_count);
    printf("Recent events:\n");
    for (uint32_t i = 0; i < sustain.audit_count; i++) {
        printf("  [%u] %s by %s\n",
               sustain.audit_log[i].event_id,
               sustain.audit_log[i].description,
               sustain.audit_log[i].user_id);
    }

    /* Bayesian change detection demo */
    printf("\n  Bayesian Change Detection:\n");
    uint32_t max_rl = 30;
    double *rl_prob = (double *)malloc(max_rl * sizeof(double));
    apc_change_detect_init(rl_prob, max_rl);

    bool changed_detected = false;
    /* Pre-change: mean=0 */
    for (int i = 0; i < 15; i++) {
        double e = 0.1 * ((double)rand() / RAND_MAX - 0.5);
        apc_bayesian_change_detect(e, 0.0, 2.0, 1.0, 0.02,
                                    rl_prob, max_rl, &changed_detected);
    }
    printf("    After 15 pre-change samples: change=%s\n",
           changed_detected ? "DETECTED" : "no");

    /* Post-change: mean shifted to 2.0 */
    for (int i = 0; i < 20; i++) {
        double e = 2.0 + 0.1 * ((double)rand() / RAND_MAX - 0.5);
        apc_bayesian_change_detect(e, 0.0, 2.0, 1.0, 0.02,
                                    rl_prob, max_rl, &changed_detected);
    }
    printf("    After 20 post-change samples: change=%s\n",
           changed_detected ? "DETECTED" : "no");
    printf("    P(r_t < 3) = %.4f\n", rl_prob[0] + rl_prob[1] + rl_prob[2]);

    free(rl_prob);

    /* Generate reports */
    printf("\n========================================\n");
    char report[4096];
    apc_performance_report(&monitor, report, sizeof(report));
    printf("%s", report);

    printf("\n");
    apc_sustainment_report(&sustain, report, sizeof(report));
    printf("%s", report);

    apc_sustainment_free(&sustain);

    printf("\n========================================\n");
    printf("Benefit Analysis & Sustainment Complete\n");
    printf("========================================\n");

    return 0;
}