/**
 * @file example_pid_regulatory.c
 * @brief Example: PID regulatory control for a distillation column temperature loop.
 *
 * Demonstrates:
 *   - PID loop configuration and execution over time
 *   - Setpoint tracking with disturbance rejection
 *   - Anti-windup under output saturation
 *   - Performance metric computation
 *   - Cascade control simulation
 *
 * This is a canonical L6 problem: distillation column temperature regulation.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "apc_common.h"
#include "apc_pid_layer.h"

int main(void)
{
    printf("=== Example: PID Regulatory Control for Distillation Column ===\n\n");

    /* Configure a PID loop for top temperature control */
    apc_pid_loop_t temp_loop;
    apc_pid_loop_init(&temp_loop);
    apc_pid_loop_configure_isa(&temp_loop,
                                2.5,   /* Kc — moderate gain */
                                120.0, /* Ti — slow integral for composition lag */
                                10.0,  /* Td — derivative for temperature dynamics */
                                1.0,   /* Ts — 1 second scan */
                                0.0,   /* Output min */
                                100.0);/* Output max */

    /* Set target temperature */
    apc_pid_loop_set_setpoint(&temp_loop, 180.0);
    temp_loop.sp_active = 180.0;
    temp_loop.mode = APC_PID_MODE_AUTO;

    /* Simulate process:
     * First-order + dead time model for tray temperature:
     * tau = 300 sec, theta = 60 sec, K = 0.8 degC/%output
     */
    printf("Time(s)  Setpoint  PV(degC)  Output(%%)  Error\n");
    printf("-------  --------  ---------  ----------  -----\n");

    double pv = 170.0;  /* Initial temperature */
    double u = 50.0;    /* Initial output */
    double tau = 300.0; /* Process time constant */
    double theta = 60.0;/* Dead time */
    double Kp = 0.8;    /* Process gain */
    double ts = 1.0;    /* Simulation timestep */

    /* Delay line for dead time */
    int delay_steps = (int)(theta / ts);
    double *delay_line = (double *)calloc(delay_steps + 1, sizeof(double));
    int delay_idx = 0;

    for (int t = 0; t <= 2000; t += (int)ts) {
        /* Compute PID output */
        u = apc_pid_compute_isa(&temp_loop, pv);

        /* Process model: first-order + dead time */
        double pv_delayed = delay_line[delay_idx];
        delay_line[delay_idx] = u * Kp;
        delay_idx = (delay_idx + 1) % (delay_steps + 1);

        /* First-order dynamics */
        double pv_next = pv_delayed + (1.0 - exp(-ts / tau)) * (pv_delayed - pv);
        (void)pv_next;
        if (t > 0) pv = pv_delayed;

        pv = pv + (ts / tau) * (pv_delayed * Kp - pv);

        /* Print every 100 seconds */
        if (t % 100 == 0) {
            printf("%7d  %8.1f  %9.1f  %10.1f  %+6.2f\n",
                   t, temp_loop.sp_active, pv, u,
                   temp_loop.sp_active - pv);
        }

        /* Disturbance at t=1000: feed rate increase drops temperature */
        if (t == 1000) {
            pv -= 5.0;
            printf("  *** Disturbance: feed rate increase at t=%d ***\n", t);
        }

        /* Setpoint change at t=1500 */
        if (t == 1500) {
            temp_loop.sp_active = 185.0;
            printf("  *** Setpoint change to 185.0 at t=%d ***\n", t);
        }
    }

    printf("\nFinal conditions:\n");
    printf("  Setpoint: %.1f degC\n", temp_loop.sp_active);
    printf("  PV:       %.1f degC\n", pv);
    printf("  Output:   %.1f %%\n", u);
    printf("  Cycles:   %lld\n", (long long)temp_loop.cycle_count);
    printf("  IAE sum:  %.2f\n", temp_loop.error_abs_sum);

    free(delay_line);
    printf("\n=== Example Complete ===\n");
    return 0;
}
