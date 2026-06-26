#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "../include/dmc_model.h"

#define TEST_ASSERT(cond, msg) do { if (!(cond)) { fprintf(stderr, "FAIL: %s\n", msg); return 1; } } while(0)
#define TEST_ASSERT_FLOAT(a, b, tol, msg) do { if (fabs((a)-(b)) > tol) { fprintf(stderr, "FAIL: %s expected=%g got=%g\n", msg, (double)(b), (double)(a)); return 1; } } while(0)

static int test_step_model_alloc_free(void) {
    StepResponseModel model;
    DMCStatus s = step_model_alloc(&model, 50);
    TEST_ASSERT(s == DMC_OK, "step_model_alloc");
    TEST_ASSERT(model.N == 50, "model.N");
    TEST_ASSERT(model.coeff != NULL, "model.coeff not null");
    step_model_free(&model);
    TEST_ASSERT(model.coeff == NULL, "model.coeff freed");
    return 0;
}

static int test_first_order_model(void) {
    StepResponseModel model;
    double Kp = 2.0, tau = 10.0, theta = 5.0, Ts = 1.0;
    DMCStatus s = step_model_from_first_order(&model, Kp, tau, theta, Ts);
    TEST_ASSERT(s == DMC_OK, "step_model_from_first_order");
    TEST_ASSERT(model.N > 0, "model N > 0");
    TEST_ASSERT_FLOAT(model.coeff[0], 0.0, 1e-10, "deadtime coeff=0");
    int dead_samples = (int)ceil(theta / Ts);
    if (dead_samples < model.N) {
        TEST_ASSERT(model.coeff[dead_samples] > 0.0, "first non-zero coeff > 0");
    }
    double gain = step_model_gain(&model);
    TEST_ASSERT_FLOAT(gain, Kp, 0.01, "steady-state gain");
    double tau63 = step_model_tau63(&model);
    TEST_ASSERT(tau63 > 0.0, "tau63 > 0");
    step_model_free(&model);
    return 0;
}

static int test_second_order_model(void) {
    StepResponseModel model;
    double Kp = 1.5, tau1 = 5.0, tau2 = 3.0, zeta = 0.7, theta = 2.0, Ts = 0.5;
    DMCStatus s = step_model_from_second_order(&model, Kp, tau1, tau2, zeta, theta, Ts);
    TEST_ASSERT(s == DMC_OK, "step_model_from_second_order");
    TEST_ASSERT(model.type == STEPMODEL_SECOND_ORDER, "type=second_order");
    double gain = step_model_gain(&model);
    TEST_ASSERT_FLOAT(gain, Kp, 0.01, "second order gain");
    step_model_free(&model);
    return 0;
}

static int test_second_order_overdamped(void) {
    StepResponseModel model;
    DMCStatus s = step_model_from_second_order(&model, 1.0, 8.0, 2.0, 1.5, 0.0, 0.5);
    TEST_ASSERT(s == DMC_OK, "overdamped second order");
    TEST_ASSERT(model.N > 0, "N > 0");
    step_model_free(&model);
    return 0;
}

static int test_second_order_critically_damped(void) {
    StepResponseModel model;
    DMCStatus s = step_model_from_second_order(&model, 1.0, 4.0, 4.0, 1.0, 0.0, 0.5);
    TEST_ASSERT(s == DMC_OK, "crit damped second order");
    step_model_free(&model);
    return 0;
}

static double test_tf_callback(double omega, void *params) {
    double tau = *((double*)params);
    return 1.0 / (1.0 + tau * tau * omega * omega);
}

static int test_transfer_function_to_step(void) {
    StepResponseModel model;
    double tau = 2.0;
    DMCStatus s = step_model_from_transfer_function(&model, test_tf_callback, &tau, 0.5, 30, 1e-3);
    TEST_ASSERT(s == DMC_OK, "tf to step");
    TEST_ASSERT(model.N == 30, "N = 30");
    step_model_free(&model);
    return 0;
}

static int test_model_truncate(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    int orig_N = model.N;
    DMCStatus s = step_model_truncate(&model, 20);
    TEST_ASSERT(s == DMC_OK || s == DMC_ERR_INVALID_CONFIG, "truncate return");
    if (orig_N > 20) {
        TEST_ASSERT(model.N == 20, "truncated N");
    }
    step_model_free(&model);
    return 0;
}

static int test_settling_time(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    double st = step_model_settling_time(&model, 0.02);
    TEST_ASSERT(st > 0.0, "settling time > 0");
    step_model_free(&model);
    return 0;
}

static int test_mimo_alloc(void) {
    MIMOStepModel mimo;
    DMCStatus s = mimo_step_alloc(&mimo, 2, 2);
    TEST_ASSERT(s == DMC_OK, "mimo alloc");
    TEST_ASSERT(mimo.ny == 2, "ny=2");
    TEST_ASSERT(mimo.nu == 2, "nu=2");
    mimo_step_free(&mimo);
    return 0;
}

static int test_mimo_set_model(void) {
    MIMOStepModel mimo;
    mimo_step_alloc(&mimo, 2, 1);
    StepResponseModel s11;
    step_model_from_first_order(&s11, 2.0, 5.0, 1.0, 1.0);
    DMCStatus s = mimo_step_set_model(&mimo, 0, 0, &s11);
    TEST_ASSERT(s == DMC_OK, "mimo set model");
    step_model_free(&s11);
    mimo_step_free(&mimo);
    return 0;
}

int main(void) {
    int failed = 0;
    failed += test_step_model_alloc_free();
    failed += test_first_order_model();
    failed += test_second_order_model();
    failed += test_second_order_overdamped();
    failed += test_second_order_critically_damped();
    failed += test_transfer_function_to_step();
    failed += test_model_truncate();
    failed += test_settling_time();
    failed += test_mimo_alloc();
    failed += test_mimo_set_model();
    printf("dmc_model tests: %s\n", failed == 0 ? "ALL PASSED" : "SOME FAILED");
    return failed;
}
