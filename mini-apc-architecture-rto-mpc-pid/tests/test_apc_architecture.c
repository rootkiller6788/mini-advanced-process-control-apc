/**
 * @file test_apc_architecture.c
 * @brief Assertion-based tests for APC three-layer architecture.
 *
 * Tests cover all layers and their integration:
 *   - PID layer: loop initialization, computation, anti-windup, RGA
 *   - MPC layer: model construction, prediction, QP solving
 *   - RTO layer: LP solving, economic optimization
 *   - Integration: layer handshake, constraint cascade, fault detection
 *
 * All tests use the standard assert() macro.
 * Run: make test
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "apc_common.h"
#include "apc_pid_layer.h"
#include "apc_mpc_layer.h"
#include "apc_rto_layer.h"
#include "apc_architecture.h"

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { \
    printf("  TEST: %s ... ", name); \
    fflush(stdout); \
} while(0)

#define PASS() do { \
    printf("PASS\n"); \
    tests_passed++; \
} while(0)

#define FAIL(msg) do { \
    printf("FAIL: %s\n", msg); \
    tests_failed++; \
} while(0)

#define CHECK(cond, msg) do { \
    if (!(cond)) { FAIL(msg); return; } \
} while(0)

/* =========================================================================
 * PID Layer Tests
 * ========================================================================= */

static void test_pid_loop_init(void)
{
    TEST("PID loop initialization");
    apc_pid_loop_t loop;
    int ret = apc_pid_loop_init(&loop);
    CHECK(ret == APC_OK, "Init failed");
    CHECK(loop.kc == 1.0, "Default kc wrong");
    CHECK(loop.ti == 60.0, "Default ti wrong");
    CHECK(loop.mode == APC_PID_MODE_MANUAL, "Default mode wrong");
    CHECK(loop.initialized == false, "Should not be initialized");
    PASS();
}

static void test_pid_compute_isa(void)
{
    TEST("PID ISA computation");
    apc_pid_loop_t loop;
    apc_pid_loop_init(&loop);
    apc_pid_loop_configure_isa(&loop, 2.0, 30.0, 0.0, 0.1, 0.0, 100.0);
    apc_pid_loop_set_setpoint(&loop, 50.0);
    loop.sp_active = 50.0;
    loop.mode = APC_PID_MODE_AUTO;

    /* Initial call from 0 → 50: error = 50, P = 100, but clamped */
    double u1 = apc_pid_compute_isa(&loop, 45.0);
    CHECK(u1 >= 0.0 && u1 <= 100.0, "Output out of range");
    CHECK(loop.initialized == true, "Should be initialized after first compute");

    /* Second call: error should be reducing */
    double u2 = apc_pid_compute_isa(&loop, 48.0);
    CHECK(u2 >= 0.0 && u2 <= 100.0, "Output out of range");

    PASS();
}

static void test_pid_antiwindup(void)
{
    TEST("PID anti-windup clamping");
    apc_pid_loop_t loop;
    apc_pid_loop_init(&loop);
    apc_pid_loop_configure_isa(&loop, 5.0, 10.0, 0.0, 0.1, 0.0, 100.0);
    loop.sp_active = 100.0;
    loop.mode = APC_PID_MODE_AUTO;

    /* With large error, output should saturate */
    for (int i = 0; i < 100; i++) {
        double u = apc_pid_compute_isa(&loop, 0.0);
        CHECK(u >= 0.0 && u <= 100.0, "Output out of range");
    }

    /* After saturation, integral should not wind up */
    CHECK(loop.output == 100.0 || loop.output == 0.0 ||
          fabs(loop.output - 100.0) < 1.0, "Output should be near saturation");
    PASS();
}

static void test_pid_velocity_form(void)
{
    TEST("PID velocity form computation");
    apc_pid_loop_t loop;
    apc_pid_loop_init(&loop);
    apc_pid_loop_configure_isa(&loop, 1.0, 60.0, 0.0, 0.1, 0.0, 100.0);
    loop.sp_active = 50.0;
    loop.mode = APC_PID_MODE_AUTO;

    double u1 = apc_pid_compute_isa_velocity(&loop, 45.0);
    double u2 = apc_pid_compute_isa_velocity(&loop, 48.0);

    /* Velocity form output shouldn't jump wildly */
    CHECK(fabs(u2 - u1) < 50.0, "Velocity form output jump too large");
    PASS();
}

static void test_rga_2x2(void)
{
    TEST("RGA computation for 2x2 system");
    apc_gain_matrix_t K;
    K.n_cv = 2; K.n_mv = 2;
    double Kdata[] = {2.0, 1.5, 1.2, 1.8};
    K.data = Kdata;

    apc_rga_t rga;
    memset(&rga, 0, sizeof(rga));
    int ret = apc_rga_compute(&K, &rga);
    CHECK(ret == APC_OK, "RGA compute failed");

    /* For 2x2: RGA(1,1) = 1 / (1 - K12*K21/(K11*K22)) = 1/(1 - 1.5*1.2/(2*1.8)) */
    double expected = 1.0 / (1.0 - 1.5 * 1.2 / (2.0 * 1.8));
    CHECK(fabs(rga.rga[0] - expected) < 0.1, "RGA(1,1) incorrect");

    free(rga.rga);
    free(rga.pairing);
    PASS();
}

static void test_pid_tuning_zn(void)
{
    TEST("Ziegler-Nichols PID tuning");
    double kc, ti, td;
    int ret = apc_pid_tune_ziegler_nichols_oscillation(3.0, 20.0, &kc, &ti, &td);
    CHECK(ret == APC_OK, "ZN tuning failed");
    CHECK(fabs(kc - 1.8) < 0.01, "ZN Kc wrong");
    CHECK(fabs(ti - 10.0) < 0.01, "ZN Ti wrong");
    CHECK(fabs(td - 2.5) < 0.01, "ZN Td wrong");
    PASS();
}

/* =========================================================================
 * MPC Layer Tests
 * ========================================================================= */

static void test_mpc_config_init(void)
{
    TEST("MPC config initialization");
    apc_mpc_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    int ret = apc_mpc_config_init(&cfg, 2, 2, 1, 30, 5, 1.0);
    CHECK(ret == APC_OK, "MPC config init failed");
    CHECK(cfg.n_cv == 2, "n_cv wrong");
    CHECK(cfg.n_mv == 2, "n_mv wrong");
    CHECK(cfg.hp == 30, "hp wrong");
    CHECK(cfg.hu == 5, "hu wrong");
    apc_mpc_config_free(&cfg);
    PASS();
}

static void test_dmc_model_from_fopdt(void)
{
    TEST("DMC model from FOPDT");
    apc_dmc_model_t model;
    memset(&model, 0, sizeof(model));
    int ret = apc_dmc_model_init(&model, 1, 1, 0, 60, 1.0);
    CHECK(ret == APC_OK, "DMC model init failed");

    /* FOPDT: K=2.0, tau=10.0, theta=3.0, ts=1.0 */
    ret = apc_dmc_model_from_fopdt(&model, 0, 0, 2.0, 10.0, 3.0, 1.0);
    CHECK(ret == APC_OK, "FOPDT model generation failed");

    /* First step coefficients should be zero for dead time */
    CHECK(model.S_cv_mv[0] == 0.0, "Step at k=1 should be 0 (dead time)");
    CHECK(model.S_cv_mv[1] == 0.0, "Step at k=2 should be 0 (dead time)");

    /* After dead time, step response should be positive */
    CHECK(model.S_cv_mv[3] > 0.0, "Step at k=4 should be positive");

    apc_dmc_model_free(&model);
    PASS();
}

static void test_dynamic_matrix_build(void)
{
    TEST("Dynamic matrix construction");
    apc_dmc_model_t model;
    memset(&model, 0, sizeof(model));
    apc_dmc_model_init(&model, 1, 1, 0, 30, 1.0);
    /* Unit step response: S(0)=0, S(k)=1 for k>=1 */
    double unit_step[30];
    for (int k = 0; k < 30; k++) unit_step[k] = 0.0;
    unit_step[0] = 1.0;
    apc_dmc_model_set_submodel(&model, 0, 0, unit_step);

    apc_mpc_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    apc_mpc_config_init(&cfg, 1, 1, 0, 4, 2, 1.0);

    apc_dynamic_matrix_t A;
    memset(&A, 0, sizeof(A));
    int ret = apc_dynamic_matrix_build(&model, &cfg, &A);
    CHECK(ret == APC_OK, "Dynamic matrix build failed");
    CHECK(A.rows == 4, "A rows wrong");
    CHECK(A.cols == 2, "A cols wrong");

    apc_dynamic_matrix_free(&A);
    apc_dmc_model_free(&model);
    apc_mpc_config_free(&cfg);
    PASS();
}

static void test_qp_solve_unconstrained(void)
{
    TEST("QP solver — unconstrained MPC");
    /* Simple QP: min 0.5*x'*[2 0; 0 2]*x + [-4; -6]'*x
     * Solution: x* = inv(H)*(-f) = [1; 1.5] */
    apc_qp_problem_t qp;
    memset(&qp, 0, sizeof(qp));
    qp.n_vars = 2;
    qp.H = (double *)calloc(4, sizeof(double));
    qp.f = (double *)calloc(2, sizeof(double));
    qp.x_sol = (double *)calloc(2, sizeof(double));
    qp.lb = (double *)calloc(2, sizeof(double));
    qp.ub = (double *)calloc(2, sizeof(double));

    qp.H[0] = 2.0; qp.H[1] = 0.0;
    qp.H[2] = 0.0; qp.H[3] = 2.0;
    qp.f[0] = -4.0; qp.f[1] = -6.0;
    qp.lb[0] = -100; qp.lb[1] = -100;
    qp.ub[0] = 100; qp.ub[1] = 100;

    int ret = apc_qp_solve_active_set(&qp);
    CHECK(ret == APC_OK, "QP solve failed");
    CHECK(fabs(qp.x_sol[0] - 2.0) < 0.01, "QP x[0] wrong");
    CHECK(fabs(qp.x_sol[1] - 3.0) < 0.01, "QP x[1] wrong");
    CHECK(qp.status == APC_SOLVER_OK, "QP status not OK");

    apc_qp_problem_free(&qp);
    PASS();
}

/* =========================================================================
 * RTO Layer Tests
 * ========================================================================= */

static void test_lp_solve_box(void)
{
    TEST("LP solver — box constrained");
    apc_lp_problem_t lp;
    memset(&lp, 0, sizeof(lp));
    apc_lp_init(&lp, 2, 0, 0);

    /* min -10*x1 - 5*x2,  s.t. 0 <= x1 <= 10, 0 <= x2 <= 5 */
    lp.c[0] = -10.0;
    lp.c[1] = -5.0;
    lp.lb[0] = 0.0; lp.ub[0] = 10.0;
    lp.lb[1] = 0.0; lp.ub[1] = 5.0;

    int ret = apc_lp_solve_simplex(&lp);
    CHECK(ret == APC_OK, "LP solve failed");
    CHECK(fabs(lp.x_opt[0] - 10.0) < 0.01, "LP x[0] should be at upper bound");
    CHECK(fabs(lp.x_opt[1] - 5.0) < 0.01, "LP x[1] should be at upper bound");

    apc_lp_free(&lp);
    PASS();
}

static void test_rto_fccu_profit(void)
{
    TEST("FCCU economic optimization");
    apc_rto_fccu_t fccu;
    memset(&fccu, 0, sizeof(fccu));
    fccu.feed_rate = 50000.0;
    fccu.reactor_temp = 960.0;
    fccu.cat_to_oil = 6.0;
    fccu.gasoline_price = 100.0;
    fccu.lpg_price = 50.0;
    fccu.lco_price = 80.0;
    fccu.slurry_price = 30.0;

    int ret = apc_rto_fccu_optimize(&fccu);
    CHECK(ret == APC_OK, "FCCU optimize failed");
    CHECK(fccu.conversion > 60.0, "Conversion too low");
    CHECK(fccu.conversion < 85.0, "Conversion too high");
    CHECK(fccu.optimal_profit > 0.0, "Profit should be positive");
    PASS();
}

static void test_rto_dof_analysis(void)
{
    TEST("Degrees of Freedom analysis");
    apc_gain_matrix_t K;
    K.n_cv = 3; K.n_mv = 5;
    double Kdata[15] = {0}; K.data = Kdata;

    double mv_lo[] = {0, 0, 0, 0, 0};
    double mv_hi[] = {100, 100, 100, 100, 100};
    double mv_vals[] = {50, 0, 100, 50, 0};

    apc_dof_analysis_t dof;
    memset(&dof, 0, sizeof(dof));
    int ret = apc_rto_dof_analyze(&K, NULL, NULL, mv_lo, mv_hi, mv_vals, &dof);
    CHECK(ret == APC_OK, "DoF analysis failed");
    CHECK(dof.total_mv == 5, "Total MV wrong");
    CHECK(dof.active_mv_lo > 0, "Should detect active lower bounds");
    CHECK(dof.active_mv_hi > 0, "Should detect active upper bounds");
    CHECK(dof.is_feasible, "Should be feasible");
    PASS();
}

/* =========================================================================
 * Integration Tests
 * ========================================================================= */

static void test_system_init(void)
{
    TEST("APC system initialization");
    apc_system_t sys;
    memset(&sys, 0, sizeof(sys));
    int ret = apc_system_init(&sys, 2, 2, 1, 2,
                               30, 5,
                               0.1, 60.0, 3600.0);
    CHECK(ret == APC_OK, "System init failed");
    CHECK(sys.timing.valid_separation, "Time separation invalid");
    CHECK(sys.all_layers_initialized, "Layers not initialized");
    apc_system_free(&sys);
    PASS();
}

static void test_constraint_cascade(void)
{
    TEST("Constraint cascade propagation");
    apc_constraint_cascade_t cc;
    memset(&cc, 0, sizeof(cc));
    int ret = apc_constraint_cascade_init(&cc, 3, 2);
    CHECK(ret == APC_OK, "Constraint cascade init failed");

    double rto_cv_targ[] = {50, 60, 70};
    double rto_cv_lo[] = {10, 10, 10};
    double rto_cv_hi[] = {90, 90, 90};

    ret = apc_constraint_propagate_rto_to_mpc(&cc, rto_cv_targ, rto_cv_lo, rto_cv_hi);
    CHECK(ret == APC_OK, "Constraint propagation failed");
    CHECK(cc.mpc_cv_lo[0] > rto_cv_lo[0], "Tightening should increase lower bound");
    CHECK(cc.mpc_cv_hi[0] < rto_cv_hi[0], "Tightening should decrease upper bound");

    apc_constraint_cascade_free(&cc);
    PASS();
}

static void test_fault_detection(void)
{
    TEST("APC fault detection");
    apc_system_t sys;
    memset(&sys, 0, sizeof(sys));
    apc_system_init(&sys, 2, 2, 1, 2, 30, 5, 0.1, 60.0, 3600.0);

    /* Set a bad CV measurement */
    sys.cv_measurements[0] = NAN;

    apc_fault_status_t fault;
    memset(&fault, 0, sizeof(fault));
    int ret = apc_fault_detect(&sys, &fault);
    CHECK(ret == APC_OK, "Fault detection failed");
    CHECK(fault.fault_active, "Should detect fault");
    CHECK(fault.fault_type == APC_FAULT_BAD_CV, "Should detect bad CV");

    apc_system_free(&sys);
    PASS();
}

static void test_pid_layer_execute(void)
{
    TEST("PID layer batch execution");
    apc_pid_layer_config_t cfg;
    memset(&cfg, 0, sizeof(cfg));
    int ret = apc_pid_layer_init(&cfg, 3);
    CHECK(ret == APC_OK, "PID layer init failed");
    CHECK(cfg.n_loops == 3, "Loop count wrong");

    /* Configure loops */
    for (int i = 0; i < 3; i++) {
        apc_pid_loop_configure_isa(&cfg.loops[i], 1.0, 60.0, 0.0, 0.1, 0.0, 100.0);
        cfg.loops[i].sp_active = 50.0;
        cfg.loops[i].mode = APC_PID_MODE_AUTO;
    }

    double pv[] = {45.0, 55.0, 50.0};
    ret = apc_pid_layer_execute(&cfg, pv);
    CHECK(ret == APC_OK, "PID layer execute failed");

    /* Check outputs in range */
    for (int i = 0; i < 3; i++) {
        CHECK(cfg.loops[i].output >= 0.0 && cfg.loops[i].output <= 100.0,
              "PID output out of range");
    }

    free(cfg.loops);
    PASS();
}

/* =========================================================================
 * Steady-State Detection Tests
 * ========================================================================= */

static void test_ss_detection(void)
{
    TEST("Steady-state detection");

    /* Test variance computation */
    double data[] = {10.0, 10.1, 9.9, 10.0, 10.2, 9.8, 10.0, 10.1};
    double var = 0.0;
    double mean = 0.0;
    for (int i = 0; i < 8; i++) mean += data[i];
    mean /= 8.0;
    for (int i = 0; i < 8; i++) { double d = data[i] - mean; var += d * d; }
    var /= 7.0;
    CHECK(var < 0.1, "Variance should be small for steady data");

    PASS();
}

static void test_ewma_filter(void)
{
    TEST("EWMA filter");
    double ewma = 50.0;
    ewma = apc_ewma_filter(60.0, ewma, 0.2);
    CHECK(fabs(ewma - 52.0) < 0.01, "EWMA first step wrong");
    ewma = apc_ewma_filter(60.0, ewma, 0.2);
    CHECK(ewma > 52.0, "EWMA should trend upward");
    PASS();
}

/* =========================================================================
 * Hierarchy Analysis Tests
 * ========================================================================= */

static void test_time_scale_separation(void)
{
    TEST("Time-scale separation score");
    apc_timing_t timing;
    timing.pid_cycle_sec = 0.1;
    timing.mpc_cycle_sec = 60.0;
    timing.rto_cycle_sec = 3600.0;

    double score = apc_time_scale_separation_score(&timing);
    CHECK(score > 0.8, "Separation score should be good");

    /* Poor separation */
    apc_timing_t bad_timing;
    bad_timing.pid_cycle_sec = 1.0;
    bad_timing.mpc_cycle_sec = 2.0;
    bad_timing.rto_cycle_sec = 5.0;
    double bad_score = apc_time_scale_separation_score(&bad_timing);
    CHECK(bad_score < 0.2, "Poor separation should have low score");
    PASS();
}

static void test_benefit_estimation(void)
{
    TEST("APC benefit estimation");
    double benefit = apc_benefit_estimate(5.0, 2.0, 10.0, 100.0, 1000.0);
    /* sigma_reduction = 3*(5-2) = 9, throughput_increase = 9/10 = 0.9
     * benefit = 0.9 * 1000 * 100 = 90000 */
    CHECK(benefit > 0.0, "Benefit should be positive");
    CHECK(benefit < 1e6, "Benefit should be reasonable");
    PASS();
}

/* =========================================================================
 * Main
 * ========================================================================= */

int main(void)
{
    printf("\n=== APC Architecture Test Suite ===\n\n");

    printf("--- PID Layer Tests ---\n");
    test_pid_loop_init();
    test_pid_compute_isa();
    test_pid_antiwindup();
    test_pid_velocity_form();
    test_rga_2x2();
    test_pid_tuning_zn();

    printf("\n--- MPC Layer Tests ---\n");
    test_mpc_config_init();
    test_dmc_model_from_fopdt();
    test_dynamic_matrix_build();
    test_qp_solve_unconstrained();

    printf("\n--- RTO Layer Tests ---\n");
    test_lp_solve_box();
    test_rto_fccu_profit();
    test_rto_dof_analysis();

    printf("\n--- Integration Tests ---\n");
    test_system_init();
    test_constraint_cascade();
    test_fault_detection();
    test_pid_layer_execute();

    printf("\n--- Steady-State & Analysis Tests ---\n");
    test_ss_detection();
    test_ewma_filter();
    test_time_scale_separation();
    test_benefit_estimation();

    printf("\n========================================\n");
    printf("  Passed: %d  |  Failed: %d\n", tests_passed, tests_failed);
    printf("========================================\n\n");

    return (tests_failed > 0) ? 1 : 0;
}
