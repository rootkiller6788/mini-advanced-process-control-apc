/**
 * example_deadtime_process.c - DMC for Process with Significant Dead Time
 *
 * Demonstrates DMC control of a process with large deadtime-to-time-constant ratio:
 *   G(s) = 1.5 * exp(-15*s) / (8*s + 1)
 *
 * Deadtime-dominant processes are challenging for PID but well-handled by DMC
 * because the prediction horizon naturally accounts for the delay.
 *
 * This example demonstrates:
 *   1. How DMC prediction handles deadtime
 *   2. Effect of prediction horizon P on deadtime compensation
 *   3. Tuning lambda for deadtime processes
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/dmc_controller.h"

int main(void)
{
    printf("=== DMC Example: Deadtime-Dominant Process ===\n\n");

    /* Process: Kp=1.5, tau=8, theta=15 (theta/tau=1.875) */
    StepResponseModel model;
    step_model_from_first_order(&model, 1.5, 8.0, 15.0, 1.0);
    printf("Process: G(s)=1.5*exp(-15s)/(8s+1)\n");
    printf("Model N=%d, deadtime samples=%d, theta/tau=%.2f\n\n",
           model.N, (int)model.deadtime, 15.0/8.0);

    /* Compare different DMC tunings */
    printf("Comparing DMC tunings for deadtime-dominant process:\n\n");

    struct { int P; int M; double lambda; const char *label; } tunings[] = {
        {40, 5, 0.1, "Aggressive (small lambda)"},
        {40, 5, 1.0, "Moderate (medium lambda)"},
        {60, 5, 0.5, "Long horizon (P=60)"},
        {40, 10, 0.5, "Long control horizon (M=10)"},
    };
    int n_tunings = 4;

    for (int t = 0; t < n_tunings; t++) {
        DMCConfig config;
        dmc_config_init(&config, tunings[t].P, tunings[t].M, tunings[t].lambda, 1.0);

        int n_steps = 200;
        double *u_out = (double *)calloc((size_t)n_steps, sizeof(double));
        double *y_out = (double *)calloc((size_t)n_steps, sizeof(double));

        dmc_simulate_step_response(&model, &config, 0.0, 1.0, n_steps, u_out, y_out);

        /* Compute settling time (to within 5% of setpoint) */
        int settle_step = n_steps - 1;
        for (int k = 1; k < n_steps; k++) {
            if (fabs(y_out[k] - 1.0) < 0.05) { settle_step = k; break; }
        }

        /* Compute overshoot */
        double overshoot = 0.0;
        for (int k = 0; k < n_steps; k++)
            if (y_out[k] > overshoot) overshoot = y_out[k];
        double os_pct = (overshoot > 1.0) ? (overshoot - 1.0) * 100.0 : 0.0;

        printf("  %-32s: settle=%3d steps, overshoot=%.1f%%, final_u=%.3f\n",
               tunings[t].label, settle_step, os_pct, u_out[n_steps-1]);

        free(u_out); free(y_out);
    }

    /* Disturbance rejection demo */
    printf("\nDisturbance rejection test (disturbance=0.3 at step 80):\n");
    DMCConfig config;
    dmc_config_init(&config, 50, 5, 0.5, 1.0);
    int n_steps = 200;
    double *u_out = (double *)calloc((size_t)n_steps, sizeof(double));
    double *y_out = (double *)calloc((size_t)n_steps, sizeof(double));

    dmc_simulate_disturbance_rejection(&model, &config, 0.0, 1.0, 0.3, 80,
                                        n_steps, u_out, y_out);
    printf("  Peak deviation after disturbance: ");
    double peak_dev = 0.0;
    for (int k = 80; k < n_steps; k++) {
        double dev = fabs(y_out[k] - 1.0);
        if (dev > peak_dev) peak_dev = dev;
    }
    printf("%.3f\n", peak_dev);

    free(u_out); free(y_out);
    step_model_free(&model);

    printf("\nExample completed successfully.\n");
    return 0;
}
