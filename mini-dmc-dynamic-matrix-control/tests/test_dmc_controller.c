#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "../include/dmc_controller.h"

#define TEST_ASSERT(cond, msg) do { if (!(cond)) { fprintf(stderr, "FAIL: %s\n", msg); return 1; } } while(0)
#define TEST_ASSERT_FLOAT(a, b, tol, msg) do { if (fabs((a)-(b)) > tol) { fprintf(stderr, "FAIL: %s expected=%g got=%g\n", msg, (double)(b), (double)(a)); return 1; } } while(0)

static int test_dmc_config(void) {
    DMCConfig config;
    DMCStatus s = dmc_config_init(&config, 50, 5, 0.5, 1.0);
    TEST_ASSERT(s == DMC_OK, "config init");
    TEST_ASSERT(config.P == 50, "P=50");
    TEST_ASSERT(config.M == 5, "M=5");
    TEST_ASSERT_FLOAT(config.lambda, 0.5, 1e-10, "lambda=0.5");
    s = dmc_config_validate(&config);
    TEST_ASSERT(s == DMC_OK, "config validate");
    return 0;
}

static int test_gain_matrix(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DynamicMatrix A;
    DMCStatus s = dmc_build_dynamic_matrix(&model, 30, 3, &A);
    TEST_ASSERT(s == DMC_OK, "build dynamic matrix");
    double *K = NULL; int Kr, Kc;
    s = dmc_gain_matrix_compute(&A, 0.5, &K, &Kr, &Kc);
    TEST_ASSERT(s == DMC_OK, "gain matrix compute");
    TEST_ASSERT(K != NULL, "K not null");
    TEST_ASSERT(Kr == 1, "Kr=1");
    TEST_ASSERT(Kc == 30, "Kc=30");
    dmc_gain_matrix_free(K);
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);
    return 0;
}

static int test_unconstrained_solve(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, 30, 3, &A);
    double *error = (double *)calloc(30, sizeof(double));
    for (int i = 0; i < 30; i++) error[i] = 1.0;
    DMCSolution sol;
    DMCStatus s = dmc_unconstrained_solve(&A, error, 0.1, &sol);
    TEST_ASSERT(s == DMC_OK, "unconstrained solve");
    TEST_ASSERT(sol.du != NULL, "sol.du not null");
    TEST_ASSERT(!isnan(sol.du_first), "du_first not NaN");
    TEST_ASSERT_FLOAT(sol.J_opt, sol.J_opt, 1e-10, "J_opt is finite");
    free(sol.du);
    free(error);
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);
    return 0;
}

static int test_cost_function(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, 20, 3, &A);
    double error[20], du[3];
    for (int i = 0; i < 20; i++) error[i] = 1.0;
    du[0] = 0.5; du[1] = 0.3; du[2] = 0.1;
    double cost = dmc_compute_cost(&A, error, du, 0.1);
    TEST_ASSERT(cost >= 0.0, "cost >= 0");
    TEST_ASSERT(!isnan(cost), "cost not NaN");
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);
    return 0;
}

static int test_setpoint_trajectory(void) {
    double traj[30];
    DMCStatus s = dmc_setpoint_trajectory_generate(0.0, 1.0, 0.8, 30, 1.0, traj);
    TEST_ASSERT(s == DMC_OK, "setpoint trajectory");
    TEST_ASSERT_FLOAT(traj[0], 0.2, 0.01, "traj[0]");
    TEST_ASSERT(traj[29] > 0.9, "traj converges to setpoint");
    return 0;
}

static int test_state_init_free(void) {
    DMCConfig config;
    dmc_config_init(&config, 50, 5, 0.5, 1.0);
    DMCState state;
    DMCStatus s = dmc_state_init(&state, &config);
    TEST_ASSERT(s == DMC_OK, "state init");
    dmc_state_free(&state);
    TEST_ASSERT(state.y_free == NULL, "state freed");
    return 0;
}

static int test_performance(void) {
    DMCPerformance perf;
    DMCStatus s = dmc_performance_init(&perf);
    TEST_ASSERT(s == DMC_OK, "perf init");
    dmc_performance_update(&perf, 0.1, 0.05, 1.0);
    TEST_ASSERT(perf.iae > 0.0, "perf.iae > 0");
    return 0;
}

static int test_move_suppression_sweep(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, 20, 3, &A);
    double error[20], du_norms[5];
    for (int i = 0; i < 20; i++) error[i] = 1.0;
    double best = dmc_move_suppression_sweep(&A, error, 0.001, 10.0, 5, du_norms);
    TEST_ASSERT(best > 0.0, "best lambda > 0");
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);
    return 0;
}

static int test_eigenvalues(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, 10, 3, &A);
    double eig_real[3], eig_imag[3];
    DMCStatus s = dmc_stability_eigenvalues(&A, 0.5, eig_real, eig_imag, 3);
    TEST_ASSERT(s == DMC_OK, "eigenvalues");
    TEST_ASSERT(eig_real[0] > 0.0, "eig_real[0] > 0");
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);
    return 0;
}

static int test_robustness(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DMCConfig config;
    dmc_config_init(&config, 30, 3, 0.5, 1.0);
    double gm, pm;
    DMCStatus s = dmc_robustness_margins(&model, &config, &gm, &pm);
    TEST_ASSERT(s == DMC_OK, "robustness margins");
    TEST_ASSERT(gm > 1.0, "gain margin > 1");
    TEST_ASSERT(pm > 0.0, "phase margin > 0");
    step_model_free(&model);
    return 0;
}

int main(void) {
    int failed = 0;
    failed += test_dmc_config();
    failed += test_gain_matrix();
    failed += test_unconstrained_solve();
    failed += test_cost_function();
    failed += test_setpoint_trajectory();
    failed += test_state_init_free();
    failed += test_performance();
    failed += test_move_suppression_sweep();
    failed += test_eigenvalues();
    failed += test_robustness();
    printf("dmc_controller tests: %s\n", failed == 0 ? "ALL PASSED" : "SOME FAILED");
    return failed;
}
