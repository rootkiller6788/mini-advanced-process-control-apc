/** Test file for model identification library.
 *  Uses assert() for validation, puts() for output.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "model_identification.h"
#include "least_squares.h"
#include "model_validation.h"
#include "step_test_design.h"

static int t_buf(void) {
    MIDataBuffer *b = mi_buffer_alloc(100, 0.1);
    assert(b != NULL);
    assert(b->capacity == 100);
    assert(b->length == 0);
    mi_buffer_free(b);
    mi_buffer_free(NULL);

    b = mi_buffer_alloc(10, 0.5);
    size_t i;
    for (i = 0; i < 10; i++) {
        int rc = mi_buffer_append(b, 1.0, (double)i);
        assert(rc == 0);
    }
    assert(mi_buffer_append(b, 1.0, 99.0) == -1);
    assert(b->length == 10);
    mi_buffer_free(b);
    puts("  PASS: buffer alloc/append");
    return 0;
}

static int t_buf_ss(void) {
    MIDataBuffer *b = mi_buffer_alloc(50, 1.0);
    size_t i;
    for (i = 0; i < 50; i++) b->y_data[i] = 10.0 + (double)i * 0.02;
    b->length = 50;
    b->step_amp = 1.0;
    double ss = mi_buffer_steady_state(b, 10);
    assert(fabs(ss - 10.88) < 0.5);
    mi_buffer_free(b);
    puts("  PASS: buffer steady-state");
    return 0;
}

static int t_fopdt_area(void) {
    MIDataBuffer *b = mi_buffer_alloc(200, 0.1);
    MIFOPDT tm = {2.0, 3.0, 1.0};
    mi_buffer_fill_fopdt_sim(b, &tm, 1.0, 0.02);
    MIModelResult r;
    int rc = mi_identify_fopdt_area(b, &r);
    assert(rc == 0);
    assert(r.converged == 1);
    assert(r.model_type == MI_MODEL_FOPDT);
    assert(r.r_squared > 0.5);
    mi_buffer_free(b);
    puts("  PASS: FOPDT area method");
    return 0;
}

static int t_fopdt_tp(void) {
    MIDataBuffer *b = mi_buffer_alloc(200, 0.1);
    MIFOPDT tm = {1.5, 4.0, 0.5};
    mi_buffer_fill_fopdt_sim(b, &tm, 1.0, 0.01);
    MIModelResult r;
    int rc = mi_identify_fopdt_twopoint(b, &r);
    assert(rc == 0);
    assert(r.model_type == MI_MODEL_FOPDT);
    mi_buffer_free(b);
    puts("  PASS: FOPDT two-point method");
    return 0;
}

static int t_ols2(void) {
    size_t n = 80;
    double *y = malloc(n * sizeof(double));
    double *p0 = malloc(n * sizeof(double));
    double *p1 = malloc(n * sizeof(double));
    size_t i;
    for (i = 0; i < n; i++) {
        p0[i] = (double)(i % 10);
        p1[i] = (double)((i * 7) % 13);
        y[i] = 2.0 * p0[i] + 3.0 * p1[i] + 0.01 * ((double)rand() / RAND_MAX - 0.5);
    }
    double beta[2], var;
    int rc = mi_ols_2param(y, p0, p1, n, beta, &var);
    assert(rc == 0);
    assert(fabs(beta[0] - 2.0) < 0.5);
    assert(fabs(beta[1] - 3.0) < 0.5);
    free(y); free(p0); free(p1);
    puts("  PASS: OLS 2-parameter");
    return 0;
}

static int t_ols3(void) {
    size_t n = 80;
    double *y = malloc(n * sizeof(double));
    double *p0 = malloc(n * sizeof(double));
    double *p1 = malloc(n * sizeof(double));
    double *p2 = malloc(n * sizeof(double));
    size_t i;
    for (i = 0; i < n; i++) {
        p0[i] = 1.0;
        p1[i] = (double)(i % 7);
        p2[i] = (double)((i * 3) % 11);
        y[i] = 1.0 + 2.0 * p1[i] + 0.5 * p2[i] + 0.005 * ((double)rand() / RAND_MAX - 0.5);
    }
    double beta[3], var;
    int rc = mi_ols_3param(y, p0, p1, p2, n, beta, &var);
    assert(rc == 0);
    assert(fabs(beta[0] - 1.0) < 0.3);
    assert(fabs(beta[1] - 2.0) < 0.3);
    free(y); free(p0); free(p1); free(p2);
    puts("  PASS: OLS 3-parameter");
    return 0;
}

static int t_ridge(void) {
    size_t n = 50;
    double *y = malloc(n * sizeof(double));
    double *p0 = malloc(n * sizeof(double));
    double *p1 = malloc(n * sizeof(double));
    size_t i;
    for (i = 0; i < n; i++) {
        p0[i] = 1.0;
        p1[i] = p0[i] + 0.001 * ((double)rand() / RAND_MAX);
        y[i] = 3.0 * p0[i] + 3.0 * p1[i] + 0.01 * ((double)rand() / RAND_MAX - 0.5);
    }
    double beta[2], var;
    int rc = mi_ridge_2param(y, p0, p1, n, 10.0, beta, &var);
    assert(rc == 0);
    assert(beta[0] > 0.0);
    assert(beta[1] > 0.0);
    free(y); free(p0); free(p1);
    puts("  PASS: Ridge regression");
    return 0;
}

static int t_r2(void) {
    double y[] = {1, 2, 3, 4, 5};
    double yh[] = {1.1, 2.1, 2.9, 4.0, 4.8};
    double r2 = mi_r_squared(y, yh, 5);
    assert(r2 > 0.9);
    double yh2[] = {1, 2, 3, 4, 5};
    double r2p = mi_r_squared(y, yh2, 5);
    assert(fabs(r2p - 1.0) < 0.01);
    puts("  PASS: R-squared");
    return 0;
}

static int t_aic(void) {
    double a = mi_aic(100, 10.0, 3);
    double b = mi_bic(100, 10.0, 3);
    assert(a < 0.0);
    assert(b > a);
    assert(mi_aicc(100, 10.0, 3) >= a);
    puts("  PASS: AIC/BIC");
    return 0;
}

static int t_sim(void) {
    MIFOPDT m = {2.0, 3.0, 1.0};
    size_t n = 100;
    double *y = malloc(n * sizeof(double));
    mi_simulate_fopdt(&m, 1.0, 0.1, n, y);
    double expected = 2.0 * (1.0 - exp(-(4.0 - 1.0) / 3.0));
    assert(fabs(y[40] - expected) < 0.1);
    assert(fabs(y[9]) < 0.01);
    size_t i;
    for (i = 1; i < n; i++) assert(y[i] >= y[i - 1] - 0.01);
    free(y);
    puts("  PASS: FOPDT simulation");
    return 0;
}

static int t_step_signal(void) {
    size_t n = 50;
    double *u = malloc(n * sizeof(double));
    mi_generate_step_signal(u, n, 10, 0.0, 2.0);
    assert(fabs(u[5]) < 0.01);
    assert(fabs(u[15] - 2.0) < 0.01);
    free(u);
    puts("  PASS: Step signal generation");
    return 0;
}

static int t_deadtime(void) {
    MIDataBuffer *b = mi_buffer_alloc(100, 0.1);
    MIFOPDT m = {1.0, 2.0, 0.5};
    mi_buffer_fill_fopdt_sim(b, &m, 1.0, 0.01);
    double dt = mi_estimate_deadtime(b, 0.05);
    assert(dt >= 0.0);
    assert(dt < 3.0); /* allow looseness with noise */
    mi_buffer_free(b);
    puts("  PASS: Dead time estimation");
    return 0;
}

static int t_ls(void) {
    MIDataBuffer *b = mi_buffer_alloc(200, 0.1);
    MIFOPDT tm = {1.8, 2.5, 0.3};
    mi_buffer_fill_fopdt_sim(b, &tm, 1.0, 0.01);
    MIModelResult r;
    int rc = mi_identify_fopdt_ls(b, &r);
    assert(rc == 0);
    assert(r.model_type == MI_MODEL_FOPDT);
    mi_buffer_free(b);
    puts("  PASS: FOPDT LS method");
    return 0;
}

int main(void) {
    puts("Running model identification tests...");
    int f = 0;
    f += t_buf();
    f += t_buf_ss();
    f += t_fopdt_area();
    f += t_fopdt_tp();
    f += t_ols2();
    f += t_ols3();
    f += t_ridge();
    f += t_r2();
    f += t_aic();
    f += t_sim();
    f += t_step_signal();
    f += t_deadtime();
    f += t_ls();
    if (f == 0) puts("\nAll tests passed!");
    else printf("%d test failures\n", f);
    return f;
}
