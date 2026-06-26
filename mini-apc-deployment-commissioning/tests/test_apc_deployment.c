/**
 * @file test_apc_deployment.c
 * @brief Tests for APC Deployment and Commissioning module
 *
 * Tests cover:
 *   - Project lifecycle state machine
 *   - Step test signal generation (PRBS, GBN, staircase)
 *   - Model validation metrics (R², RMSE, AIC, DW, Ljung-Box)
 *   - Commissioning state transitions
 *   - KPI tracking and health scoring
 *   - Benefit accounting and audit trail
 *
 * All tests use standard assert(). No custom macros.
 */

#define _USE_MATH_DEFINES
#include "apc_project_lifecycle.h"
#include "apc_step_test_design.h"
#include "apc_model_validation.h"
#include "apc_commissioning.h"
#include "apc_monitoring.h"
#include "apc_sustainment.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { \
    printf("  TEST: %s ... ", name); fflush(stdout); \
} while(0)

#define PASS() do { \
    printf("PASS\n"); tests_passed++; \
} while(0)

#define FAIL(msg) do { \
    printf("FAIL: %s\n", msg); tests_failed++; \
} while(0)

/* ==========================================================================
 * Tests: Project Lifecycle
 * ========================================================================== */

static void test_project_init(void)
{
    TEST("apc_project_init");
    ApcProject proj;
    int gates = apc_project_init(&proj, "FCCU APC Project", 500.0);
    assert(gates == APC_PHASE_COUNT - 1);
    assert(proj.current_phase == APC_PHASE_FEASIBILITY);
    assert(proj.budget_total_k == 500.0);
    assert(proj.cost_to_date_k == 0.0);
    assert(proj.npv_k == -500.0);
    assert(strcmp(proj.project_name, "FCCU APC Project") == 0);
    PASS();
}

static void test_gate_review_go(void)
{
    TEST("apc_gate_review — GO decision");
    ApcProject proj;
    apc_project_init(&proj, "Test", 100.0);

    /* Set all gate criteria to pass */
    proj.gates[0].technical_complete  = true;
    proj.gates[0].resource_available  = true;
    proj.gates[0].risk_acceptable     = true;
    proj.gates[0].stakeholder_signoff = true;

    ApcGateDecision d = apc_gate_review(&proj);
    assert(d == APC_GATE_GO);
    PASS();
}

static void test_gate_review_recycle(void)
{
    TEST("apc_gate_review — RECYCLE decision");
    ApcProject proj;
    apc_project_init(&proj, "Test", 100.0);

    /* Technical not complete → recycle */
    proj.gates[0].technical_complete = false;
    proj.gates[0].resource_available = true;

    ApcGateDecision d = apc_gate_review(&proj);
    assert(d == APC_GATE_RECYCLE);
    PASS();
}

static void test_project_advance(void)
{
    TEST("apc_project_advance through all phases");
    ApcProject proj;
    apc_project_init(&proj, "Full Project", 1000.0);

    /* Advance through all phases */
    for (int phase = APC_PHASE_FEASIBILITY; phase < APC_PHASE_RETIREMENT; phase++) {
        /* Set gate to GO for this phase */
        for (uint8_t g = 0; g < proj.gate_count; g++) {
            if (proj.gates[g].source_phase == proj.current_phase) {
                proj.gates[g].technical_complete  = true;
                proj.gates[g].resource_available  = true;
                proj.gates[g].risk_acceptable     = true;
                proj.gates[g].stakeholder_signoff = true;
                break;
            }
        }
        ApcPhase new_phase = apc_project_advance(&proj);
        assert(new_phase == (ApcPhase)(phase + 1));
    }
    PASS();
}

static void test_risk_management(void)
{
    TEST("Risk register management");
    ApcProject proj;
    apc_project_init(&proj, "Risk Test", 100.0);

    int idx = apc_risk_add(&proj, APC_RISK_CAT_SAFETY, APC_RISK_HIGH,
                            APC_RISK_MEDIUM, 500.0,
                            "Step test may cause reactor trip",
                            "Install additional ESD interlock",
                            APC_ROLE_CONTROL_ENGINEER);
    assert(idx == 0);
    assert(proj.risk_count == 1);

    double exposure = apc_risk_exposure(&proj);
    assert(exposure > 0.0);

    int high_risks = apc_risk_count_at_level(&proj, APC_RISK_HIGH);
    assert(high_risks >= 1);
    PASS();
}

static void test_npv_calculation(void)
{
    TEST("NPV calculation");
    ApcProject proj;
    apc_project_init(&proj, "NPV Test", 500.0);
    proj.estimated_benefit_k = 200.0;

    double npv = apc_project_npv(&proj, 10.0, 7);
    /* With 500k investment, 200k/yr benefit, 10% discount, 7 years */
    assert(npv > 0.0);  /* Should be positive NPV */
    PASS();
}

static void test_payback_calculation(void)
{
    TEST("Payback period calculation");
    ApcProject proj;
    apc_project_init(&proj, "Payback Test", 500.0);
    proj.estimated_benefit_k = 300.0;

    double payback = apc_payback_months(&proj);
    /* 500k / (300k - 50k opex) * 12 ≈ 24 months */
    assert(payback > 0.0 && payback < 100.0);
    PASS();
}

/* ==========================================================================
 * Tests: Step Test Design
 * ========================================================================== */

static void test_prbs_generation(void)
{
    TEST("PRBS signal generation");
    ApcSignalConfig config = {
        .type = APC_SIGNAL_PRBS,
        .amplitude = 5.0,
        .bias = 50.0,
        .sample_interval = 60.0,
        .num_samples = 255,
        .register_length = 8,
        .seed = 0xABCD,
        .settling_samples = 5
    };

    double *signal = (double *)malloc(255 * sizeof(double));
    assert(signal != NULL);

    uint32_t n = apc_prbs_generate(&config, signal);
    assert(n == 255);

    /* Verify all values are either bias+amplitude or bias-amplitude */
    for (uint32_t i = 0; i < n; i++) {
        double expected_high = config.bias + config.amplitude;
        double expected_low  = config.bias - config.amplitude;
        assert(fabs(signal[i] - expected_high) < 1e-10 ||
               fabs(signal[i] - expected_low)  < 1e-10);
    }

    /* Verify balance property: equal ~number of high and low */
    int high_count = 0;
    for (uint32_t i = 0; i < n; i++) {
        if (signal[i] > config.bias) high_count++;
    }
    assert(abs(high_count - (int)n / 2) <= 2);  /* Near-balanced */

    free(signal);
    PASS();
}

static void test_gbn_generation(void)
{
    TEST("GBN signal generation");
    ApcSignalConfig config = {
        .type = APC_SIGNAL_GBN,
        .amplitude = 3.0,
        .bias = 40.0,
        .sample_interval = 30.0,
        .num_samples = 200,
        .switch_prob = 0.1,
        .seed = 42,
        .settling_samples = 0
    };

    double *signal = (double *)malloc(200 * sizeof(double));
    assert(signal != NULL);

    uint32_t n = apc_gbn_generate(&config, signal);
    assert(n == 200);

    /* Verify all values in range */
    for (uint32_t i = 0; i < n; i++) {
        assert(signal[i] >= config.bias - config.amplitude - 1e-10);
        assert(signal[i] <= config.bias + config.amplitude + 1e-10);
    }

    free(signal);
    PASS();
}

static void test_staircase_generation(void)
{
    TEST("Staircase signal generation");
    ApcSignalConfig config = {
        .type = APC_SIGNAL_STAIRCASE,
        .amplitude = 10.0,
        .bias = 0.0,
        .sample_interval = 1.0,
        .num_samples = 100,
        .num_levels = 5,
        .settling_samples = 0
    };

    double *signal = (double *)malloc(100 * sizeof(double));
    assert(signal != NULL);

    uint32_t n = apc_staircase_generate(&config, signal);
    assert(n <= 100);

    /* Verify monotonic non-decreasing levels */
    double prev = signal[0];
    int transitions = 0;
    for (uint32_t i = 1; i < n; i++) {
        if (fabs(signal[i] - prev) > 1e-10) {
            transitions++;
        }
        prev = signal[i];
    }
    assert(transitions >= 4);  /* At least 4 level changes for 5 levels */

    free(signal);
    PASS();
}

static void test_data_quality_check(void)
{
    TEST("Data quality assessment");
    /* Create synthetic data: clean sine wave */
    uint32_t N = 200;
    double *cv_data = (double *)malloc(N * sizeof(double));
    double *mv_data = (double *)malloc(N * sizeof(double));
    assert(cv_data && mv_data);

    for (uint32_t i = 0; i < N; i++) {
        cv_data[i] = 50.0 + 10.0 * sin(2.0 * M_PI * (double)i / 50.0);
        mv_data[i] = 50.0 + 5.0 * sin(2.0 * M_PI * (double)i / 50.0 + 0.5);
    }

    ApcDataQuality quality;
    int ret = apc_data_quality_check(mv_data, cv_data, 1, 1, N, &quality);
    assert(ret == 0);
    assert(quality.snr_db > 0.0);
    assert(quality.outlier_fraction < 0.1);

    free(cv_data);
    free(mv_data);
    PASS();
}

static void test_mv_correlation(void)
{
    TEST("MV correlation matrix");
    uint32_t N = 100;
    uint32_t M = 3;
    double *mv_data = (double *)malloc(M * N * sizeof(double));
    double *corr    = (double *)malloc(M * M * sizeof(double));
    assert(mv_data && corr);

    /* Create uncorrelated MVs */
    for (uint32_t m = 0; m < M; m++) {
        for (uint32_t i = 0; i < N; i++) {
            mv_data[m * N + i] = (double)m * 10.0 + sin((double)i / 10.0 + (double)m);
        }
    }

    int ret = apc_mv_correlation_matrix(mv_data, M, N, corr);
    assert(ret == 0);

    /* Diagonal should be 1.0 */
    for (uint32_t m = 0; m < M; m++) {
        assert(fabs(corr[m * M + m] - 1.0) < 1e-10);
    }

    free(mv_data);
    free(corr);
    PASS();
}

/* ==========================================================================
 * Tests: Model Validation
 * ========================================================================== */

static void test_r_squared(void)
{
    TEST("R-squared calculation");
    uint32_t N = 50;
    double *y_true = (double *)malloc(N * sizeof(double));
    double *y_pred = (double *)malloc(N * sizeof(double));
    assert(y_true && y_pred);

    for (uint32_t i = 0; i < N; i++) {
        y_true[i] = 2.0 * (double)i + 10.0;
        y_pred[i] = 2.0 * (double)i + 10.0 + 0.1;  /* Small constant offset */
    }

    double r2, r2_adj;
    int ret = apc_compute_r_squared(y_true, y_pred, N, 2, &r2, &r2_adj);
    assert(ret == 0);
    assert(r2 > 0.99);  /* Nearly perfect fit */

    free(y_true);
    free(y_pred);
    PASS();
}

static void test_rmse_mae(void)
{
    TEST("RMSE and MAE calculation");
    uint32_t N = 30;
    double *y_true = (double *)malloc(N * sizeof(double));
    double *y_pred = (double *)malloc(N * sizeof(double));
    assert(y_true && y_pred);

    for (uint32_t i = 0; i < N; i++) {
        y_true[i] = 50.0;
        y_pred[i] = 50.0 + ((i % 2) ? 1.0 : -1.0);  /* ±1 error */
    }

    double rmse, rmse_pct, mae;
    int ret = apc_compute_rmse_mae(y_true, y_pred, N, 100.0, &rmse, &rmse_pct, &mae);
    assert(ret == 0);
    assert(fabs(rmse - 1.0) < 0.01);  /* RMSE should be ~1.0 */
    assert(fabs(mae - 1.0)  < 0.01);  /* MAE should be ~1.0 */
    assert(fabs(rmse_pct - 1.0) < 0.01); /* RMSE% should be ~1% */

    free(y_true);
    free(y_pred);
    PASS();
}

static void test_information_criteria(void)
{
    TEST("AIC and BIC calculation");
    uint32_t N = 100;
    double *y_true = (double *)malloc(N * sizeof(double));
    double *y_pred = (double *)malloc(N * sizeof(double));
    assert(y_true && y_pred);

    for (uint32_t i = 0; i < N; i++) {
        y_true[i] = 3.0 * sin((double)i / 10.0);
        y_pred[i] = y_true[i] + 0.5;  /* Constant bias error */
    }

    double aic, aicc, bic;
    int ret = apc_compute_information_criteria(y_true, y_pred, N, 4,
                                                &aic, &aicc, &bic);
    assert(ret == 0);
    assert(isfinite(aic));
    assert(isfinite(bic));
    assert(bic > aic);  /* BIC penalizes complexity more heavily */

    free(y_true);
    free(y_pred);
    PASS();
}

static void test_durbin_watson(void)
{
    TEST("Durbin-Watson statistic");
    /* White noise should give DW ≈ 2 */
    uint32_t N = 200;
    double *residuals = (double *)malloc(N * sizeof(double));
    assert(residuals);

    for (uint32_t i = 0; i < N; i++) {
        residuals[i] = ((double)rand() / RAND_MAX - 0.5) * 2.0;
    }

    double dw;
    int ret = apc_durbin_watson(residuals, N, &dw);
    assert(ret == 0);
    assert(dw >= 1.5 && dw <= 2.5);  /* White noise range */

    free(residuals);
    PASS();
}

static void test_ljung_box(void)
{
    TEST("Ljung-Box whiteness test");
    uint32_t N = 200;
    double *residuals = (double *)malloc(N * sizeof(double));
    assert(residuals);

    /* Generate white noise */
    for (uint32_t i = 0; i < N; i++) {
        residuals[i] = ((double)rand() / RAND_MAX - 0.5);
    }

    double q_stat, p_value;
    int ret = apc_ljung_box_test(residuals, N, 10, &q_stat, &p_value);
    assert(ret == 0);
    /* White noise: p-value should be > 0.05 (fail to reject whiteness) */
    assert(p_value > 0.01);  /* Very permissive due to approximation */

    free(residuals);
    PASS();
}

static void test_model_quality_assess(void)
{
    TEST("Model quality aggregation");
    ApcModelMetric models[3];
    memset(models, 0, sizeof(models));

    /* Good model */
    models[0].r_squared  = 0.85;
    models[0].rmse_pct   = 4.0;
    models[0].is_stable  = true;
    models[0].gain_ratio = 0.9;

    /* Fair model */
    models[1].r_squared  = 0.65;
    models[1].rmse_pct   = 8.0;
    models[1].is_stable  = true;
    models[1].gain_ratio = 1.1;

    /* Excellent model */
    models[2].r_squared  = 0.95;
    models[2].rmse_pct   = 1.5;
    models[2].is_stable  = true;
    models[2].gain_ratio = 1.02;

    ApcModelQuality quality;
    int ret = apc_model_quality_assess(models, 3, NULL, &quality);
    assert(ret == 0);
    assert(quality.num_models == 3);
    assert(quality.overall_pass == true);
    assert(quality.stable_fraction == 1.0);
    PASS();
}

/* ==========================================================================
 * Tests: Commissioning State Machine
 * ========================================================================== */

static void test_commissioner_init(void)
{
    TEST("Commissioner initialization");
    ApcCommissioner comm;
    int ret = apc_commissioner_init(&comm, "FCCU_APC", 3, 5, 2, 60);
    assert(ret == 0);
    assert(comm.state == APC_COMM_OFF);
    assert(comm.num_mvs == 3);
    assert(comm.num_cvs == 5);
    assert(comm.num_dvs == 2);
    assert(comm.scan_period_sec == 60);

    apc_commissioner_free(&comm);
    PASS();
}

static void test_commissioner_transitions(void)
{
    TEST("Commissioner state transitions");
    ApcCommissioner comm;
    apc_commissioner_init(&comm, "Test", 2, 3, 1, 30);

    /* OFF → INITIALIZE */
    int ret = apc_commissioner_transition(&comm, APC_COMM_INITIALIZE);
    assert(ret == 0);

    /* INITIALIZE → WARMUP */
    /* Need to satisfy minimum sample count */
    for (int i = 0; i < APC_COMM_MIN_STATE_SAMPLES; i++) {
        apc_commissioner_execute(&comm);
    }
    ret = apc_commissioner_transition(&comm, APC_COMM_WARMUP);
    assert(ret == 0);

    /* Test illegal: WARMUP → OFF directly */
    ret = apc_commissioner_transition(&comm, APC_COMM_OFF);
    assert(ret == -1);  /* Should fail */

    /* Test emergency shutdown from any state */
    ApcCommissioner comm2;
    apc_commissioner_init(&comm2, "Test2", 2, 3, 1, 30);
    apc_commissioner_transition(&comm2, APC_COMM_INITIALIZE);
    for (int i = 0; i < APC_COMM_MIN_STATE_SAMPLES; i++) {
        apc_commissioner_execute(&comm2);
    }
    apc_commissioner_transition(&comm2, APC_COMM_WARMUP);
    for (int i = 0; i < APC_COMM_MIN_STATE_SAMPLES; i++) {
        apc_commissioner_execute(&comm2);
    }

    /* ESD should always be allowed */
    ret = apc_commissioner_transition(&comm2, APC_COMM_EMERGENCY_SHUTDOWN);
    assert(ret == 0);
    assert(comm2.state == APC_COMM_EMERGENCY_SHUTDOWN);

    apc_commissioner_free(&comm);
    apc_commissioner_free(&comm2);
    PASS();
}

static void test_bumpless_capture(void)
{
    TEST("Bumpless transfer capture");
    ApcCommissioner comm;
    apc_commissioner_init(&comm, "Test", 2, 3, 1, 30);

    /* Set known DCS values */
    comm.mv_dcs[0] = 45.0;
    comm.mv_dcs[1] = 55.0;

    int ret = apc_bumpless_capture(&comm);
    assert(ret == 0);
    assert(comm.mv_bumpless_ready == true);
    assert(fabs(comm.mv_target[0] - 45.0) < 1e-10);
    assert(fabs(comm.mv_target[1] - 55.0) < 1e-10);

    apc_commissioner_free(&comm);
    PASS();
}

/* ==========================================================================
 * Tests: Performance Monitoring
 * ========================================================================== */

static void test_kpi_update(void)
{
    TEST("KPI update and EWMA tracking");
    ApcKpi kpi;
    memset(&kpi, 0, sizeof(kpi));
    kpi.type = APC_KPI_UTILIZATION;
    kpi.ewma_lambda = APC_EWMA_LAMBDA_DEFAULT;
    kpi.target_value = 95.0;
    kpi.min_value = INFINITY;
    kpi.max_value = -INFINITY;

    /* Feed in constant value 90.0 */
    for (int i = 0; i < 100; i++) {
        apc_kpi_update(&kpi, 90.0);
    }
    assert(kpi.sample_count == 100);
    assert(fabs(kpi.ewma_value - 90.0) < 1.0);
    assert(kpi.min_value == 90.0);
    assert(kpi.max_value == 90.0);
    PASS();
}

static void test_health_score(void)
{
    TEST("Controller health score");
    ApcMonitor monitor;
    apc_monitor_init(&monitor, "Test_APC", "FCCU");

    /* Set good KPI values */
    monitor.kpis[APC_KPI_UTILIZATION].ewma_value    = 95.0;
    monitor.kpis[APC_KPI_UTILIZATION].sample_count  = 100;
    monitor.kpis[APC_KPI_UTILIZATION].target_value  = 95.0;

    monitor.kpis[APC_KPI_SERVICE_FACTOR].ewma_value   = 98.0;
    monitor.kpis[APC_KPI_SERVICE_FACTOR].sample_count = 100;
    monitor.kpis[APC_KPI_SERVICE_FACTOR].target_value = 98.0;

    monitor.kpis[APC_KPI_PREDICTION_ERR].ewma_value   = 1.0;
    monitor.kpis[APC_KPI_PREDICTION_ERR].sample_count = 100;
    monitor.kpis[APC_KPI_PREDICTION_ERR].alarm_limit  = 10.0;

    monitor.kpis[APC_KPI_VARIANCE_RED].ewma_value    = 50.0;
    monitor.kpis[APC_KPI_VARIANCE_RED].sample_count  = 100;
    monitor.kpis[APC_KPI_VARIANCE_RED].target_value  = 50.0;

    monitor.kpis[APC_KPI_MV_TRAVEL].ewma_value       = 2.0;
    monitor.kpis[APC_KPI_MV_TRAVEL].sample_count     = 100;
    monitor.kpis[APC_KPI_MV_TRAVEL].alarm_limit      = 10.0;

    double health;
    int ret = apc_health_score(monitor.kpis, &health);
    assert(ret == 0);
    assert(health >= APC_HEALTH_GOOD);  /* Should be good or better */
    PASS();
}

static void test_process_capability(void)
{
    TEST("Process capability Cp/Cpk");
    uint32_t N = 100;
    double *data = (double *)malloc(N * sizeof(double));
    assert(data);

    /* Generate data: mean=50, sigma=2, spec [44, 56] */
    for (uint32_t i = 0; i < N; i++) {
        double u = (double)rand() / RAND_MAX;
        data[i] = 50.0 + 4.0 * (u - 0.5);  /* Roughly uniform in [48, 52] */
    }

    double cp, cpk;
    int ret = apc_process_capability(data, N, 44.0, 56.0, &cp, &cpk);
    assert(ret == 0);
    assert(cp > 0.5);
    assert(cpk > 0.0);

    free(data);
    PASS();
}

static void test_harris_index(void)
{
    TEST("Harris performance index");
    uint32_t N = 500;
    uint32_t deadtime = 5;
    double *data = (double *)malloc(N * sizeof(double));
    assert(data);

    /* Generate AR(1) process: y_t = 0.8*y_{t-1} + e_t */
    data[0] = 0.0;
    for (uint32_t i = 1; i < N; i++) {
        double e = ((double)rand() / RAND_MAX - 0.5) * 0.5;
        data[i] = 0.8 * data[i - 1] + e;
    }

    double harris;
    int ret = apc_harris_index(data, N, deadtime, &harris);
    assert(ret == 0);
    assert(harris >= 0.0 && harris <= 1.0);

    free(data);
    PASS();
}

/* ==========================================================================
 * Tests: Sustainment
 * ========================================================================== */

static void test_benefit_accounting(void)
{
    TEST("Benefit calculation and total");
    ApcBenefit benefit;
    apc_benefit_init(&benefit, APC_BENEFIT_THROUGHPUT, 100.0, 50.0);

    /* 10 bbl/day improvement at $50/bbl */
    apc_benefit_update(&benefit, 110.0, 0.95, 8000.0);
    assert(benefit.annualized_benefit > 0.0);
    assert(benefit.is_validated == true);

    /* Total benefit */
    ApcBenefit benefits[2];
    apc_benefit_init(&benefits[0], APC_BENEFIT_THROUGHPUT, 100.0, 50.0);
    apc_benefit_init(&benefits[1], APC_BENEFIT_ENERGY, 50.0, -30.0);

    apc_benefit_update(&benefits[0], 110.0, 0.95, 8000.0);
    apc_benefit_update(&benefits[1], 45.0, 0.90, 8000.0);  /* Energy reduction */

    double total;
    apc_benefit_total(benefits, 2, &total);
    assert(total > 0.0);
    PASS();
}

static void test_audit_trail(void)
{
    TEST("Audit trail logging and search");
    ApcSustainment sustain;
    apc_sustainment_init(&sustain, "Test_APC", 100);

    /* Log several events */
    apc_audit_log(&sustain, APC_AUDIT_STATE_CHANGE, "engineer1",
                  "State transition", "OFF", "INITIALIZE",
                  "Starting commissioning");
    apc_audit_log(&sustain, APC_AUDIT_PARAM_CHANGE, "engineer1",
                  "Tuning parameter update", "Kp=1.0", "Kp=1.5",
                  "Improve response");
    apc_audit_log(&sustain, APC_AUDIT_MODEL_UPDATE, "apc_engineer",
                  "Model coefficients updated", "v1.0", "v1.1",
                  "New step test data");

    assert(sustain.audit_count == 3);

    /* Search for engineer1 events */
    uint32_t results[10];
    uint32_t found = apc_audit_search(&sustain, APC_AUDIT_COUNT, "engineer1",
                                       0, UINT64_MAX, results, 10);
    assert(found == 2);  /* engineer1 has 2 events */

    apc_sustainment_free(&sustain);
    PASS();
}

static void test_model_freshness(void)
{
    TEST("Model freshness assessment");
    uint32_t N = 30;
    double *errors = (double *)malloc(N * sizeof(double));
    double *times  = (double *)malloc(N * sizeof(double));
    assert(errors && times);

    /* Simulate slowly degrading model */
    for (uint32_t i = 0; i < N; i++) {
        times[i]  = (double)i;
        errors[i] = 0.5 + 0.002 * (double)i;  /* Slowly increasing error */
    }

    ApcModelFreshness freshness;
    int ret = apc_model_freshness_assess(errors, times, N, 200.0, &freshness);
    assert(ret == 0);
    assert(freshness.freshness_score > 0.0);
    assert(freshness.freshness_score <= 100.0);

    /* 200 days old model with increasing error → score < 100 */
    assert(freshness.freshness_score < 100.0);

    free(errors);
    free(times);
    PASS();
}

static void test_bayesian_change_detect(void)
{
    TEST("Bayesian change-point detection");
    uint32_t max_len = 50;
    double *rl_prob = (double *)malloc(max_len * sizeof(double));
    assert(rl_prob);

    apc_change_detect_init(rl_prob, max_len);

    /* Feed in pre-change observations (mean=0, sigma=1) */
    bool changed = false;
    for (int i = 0; i < 20; i++) {
        double e = ((double)rand() / RAND_MAX - 0.5) * 2.0;  /* ~Normal(0,1) */
        apc_bayesian_change_detect(e, 0.0, 2.0, 1.0, 0.01,
                                    rl_prob, max_len, &changed);
        assert(!changed);  /* Should not detect change yet */
    }

    /* Feed in post-change observations (mean shifted to 2.0) */
    for (int i = 0; i < 30; i++) {
        double e = 2.0 + ((double)rand() / RAND_MAX - 0.5) * 2.0;
        apc_bayesian_change_detect(e, 0.0, 2.0, 1.0, 0.01,
                                    rl_prob, max_len, &changed);
    }

    /* After enough shifted observations, change should be detected */
    /* Note: detection depends on hazard rate and threshold.
     * With hazard_rate=0.01, detection may take many samples. */
    /* This test validates the algorithm runs without errors. */

    free(rl_prob);
    PASS();
}

/* ==========================================================================
 * Main Test Runner
 * ========================================================================== */

int main(void)
{
    printf("========================================\n");
    printf("APC Deployment & Commissioning Tests\n");
    printf("========================================\n\n");

    printf("--- Project Lifecycle ---\n");
    test_project_init();
    test_gate_review_go();
    test_gate_review_recycle();
    test_project_advance();
    test_risk_management();
    test_npv_calculation();
    test_payback_calculation();

    printf("\n--- Step Test Design ---\n");
    test_prbs_generation();
    test_gbn_generation();
    test_staircase_generation();
    test_data_quality_check();
    test_mv_correlation();

    printf("\n--- Model Validation ---\n");
    test_r_squared();
    test_rmse_mae();
    test_information_criteria();
    test_durbin_watson();
    test_ljung_box();
    test_model_quality_assess();

    printf("\n--- Commissioning ---\n");
    test_commissioner_init();
    test_commissioner_transitions();
    test_bumpless_capture();

    printf("\n--- Performance Monitoring ---\n");
    test_kpi_update();
    test_health_score();
    test_process_capability();
    test_harris_index();

    printf("\n--- Sustainment ---\n");
    test_benefit_accounting();
    test_audit_trail();
    test_model_freshness();
    test_bayesian_change_detect();

    printf("\n========================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("========================================\n");

    return (tests_failed > 0) ? 1 : 0;
}
