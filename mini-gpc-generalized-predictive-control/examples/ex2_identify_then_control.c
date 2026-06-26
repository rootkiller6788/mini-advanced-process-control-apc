/** @file ex2_identify_then_control.c - Identify FOPDT from step test, then control */

#include "gpc_core.h"
#include "gpc_model.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Example 2: Identify then Control ===\n\n");

    /* Step 1: Generate synthetic step-test data */
    int N = 80;
    double* t = (double*)malloc(N * sizeof(double));
    double* u = (double*)malloc(N * sizeof(double));
    double* y = (double*)malloc(N * sizeof(double));
    double yv = 0.0;
    for (int i = 0; i < N; i++) {
        t[i] = (double)i;
        u[i] = (i >= 2) ? 1.0 : 0.0;
        yv = 0.85 * yv + 0.15 * u[i];
        y[i] = yv;
    }

    gpc_step_test_data_t data;
    gpc_step_test_data_init(&data);
    gpc_step_test_load(&data, t, u, y, N, 1.0);

    /* Step 2: Fit FOPDT model */
    gpc_fopdt_model_t fopdt;
    gpc_status_t st = gpc_fit_fopdt_two_point(&data, &fopdt);
    if (st != GPC_SUCCESS) { printf("FOPDT fit failed\n"); return 1; }
    printf("FOPDT fit: K=%.4f, tau=%.4f, theta=%.4f, fit=%.2f%%\n",
           fopdt.K, fopdt.tau, fopdt.theta, fopdt.fit_quality * 100.0);

    /* Step 3: Convert to CARIMA */
    gpc_carima_model_t model;
    gpc_fopdt_to_carima(&fopdt, 1.0, &model);
    printf("Discrete: a1=%.4f, b0=%.4f, delay=%u\n\n",
           model.a.coeff[1], model.b.coeff[0], (unsigned)model.delay);

    /* Step 4: GPC control using identified model */
    gpc_config_t cfg; gpc_config_init(&cfg);
    cfg.n1 = 1; cfg.n2 = 10; cfg.nu = 3; cfg.lambda = 0.05;

    gpc_state_t state;
    gpc_state_init(&state, &cfg);

    double y_plant = 0.0, u_ctrl = 0.0, u_prev = 0.0, sp = 2.0;
    printf("Step\tSetpoint\tOutput\t\tControl\n");
    for (int k = 0; k < 30; k++) {
        gpc_control_step(&state, &model, &cfg, sp, y_plant, &u_ctrl);
        /* Plant: y_k = 0.82*y_{k-1} + 0.18*u_{k-1} (one-step delay) */
        y_plant = 0.82 * y_plant + 0.18 * u_prev;
        u_prev = u_ctrl;
        printf("%4d\t%8.4f\t%8.4f\t%8.4f\n", k, sp, y_plant, u_ctrl);
    }

    printf("\nFinal tracking error: %.4f\n", sp - y_plant);

    gpc_state_free(&state);
    gpc_step_test_data_free(&data);
    free(t); free(u); free(y);
    return 0;
}