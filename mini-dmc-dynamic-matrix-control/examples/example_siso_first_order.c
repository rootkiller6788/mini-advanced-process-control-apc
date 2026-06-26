/**
 * example_siso_first_order.c - DMC Setpoint Tracking: First-Order Process
 *
 * Demonstrates DMC on a simple FOPDT process:
 *   G(s) = 2.0 * exp(-3*s) / (10*s + 1)
 *
 * This is a canonical process control problem (L6).
 * The DMC controller tracks a step change in setpoint from 0 to 1.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/dmc_controller.h"

int main(void)
{
    printf("=== DMC Example: SISO First-Order Process ===\n\n");

    /* Process model: Kp=2.0, tau=10, theta=3, Ts=1.0 */
    StepResponseModel model;
    DMCStatus s = step_model_from_first_order(&model, 2.0, 10.0, 3.0, 1.0);
    if (s != DMC_OK) {
        printf("Model creation failed: %d\n", s);
        return 1;
    }
    printf("Step response model: N=%d, Kp=%.2f, tau63=%.1f\n",
           model.N, step_model_gain(&model), step_model_tau63(&model));

    /* DMC configuration: P=50, M=5, lambda=0.5 */
    DMCConfig config;
    dmc_config_init(&config, 50, 5, 0.5, 1.0);
    printf("DMC config: P=%d, M=%d, lambda=%.3f\n\n", config.P, config.M, config.lambda);

    /* Build dynamic matrix and precompute gain */
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, config.P, config.M, &A);
    printf("Dynamic matrix: %d x %d\n", A.P, A.M);

    double *K; int Kr, Kc;
    dmc_gain_matrix_compute(&A, config.lambda, &K, &Kr, &Kc);
    printf("Pre-computed DMC gain vector: %d x %d\n\n", Kr, Kc);

    /* Simulate closed-loop response */
    int n_steps = 150;
    double *u_out = (double *)calloc((size_t)n_steps, sizeof(double));
    double *y_out = (double *)calloc((size_t)n_steps, sizeof(double));
    double setpoint = 1.0;
    double y0 = 0.0;

    dmc_simulate_step_response(&model, &config, y0, setpoint, n_steps, u_out, y_out);

    printf("Time\tSetpoint\tOutput\t\tInput\n");
    printf("----\t--------\t------\t\t-----\n");
    for (int k = 0; k < n_steps; k += 10) {
        printf("%3d\t%8.3f\t%8.3f\t%8.3f\n", k, setpoint, y_out[k], u_out[k]);
    }
    printf("\nFinal steady-state: y=%.4f, u=%.4f\n", y_out[n_steps-1], u_out[n_steps-1]);

    /* Performance summary */
    DMCPerformance perf;
    dmc_performance_init(&perf);
    for (int k = 1; k < n_steps; k++) {
        dmc_performance_update(&perf, setpoint - y_out[k], u_out[k] - u_out[k-1], 1.0);
    }
    printf("ISE=%.4f, IAE=%.4f, TVE=%.4f\n", perf.ise, perf.iae, perf.tve);

    /* Cleanup */
    free(u_out); free(y_out);
    dmc_gain_matrix_free(K);
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);

    printf("\nExample completed successfully.\n");
    return 0;
}
