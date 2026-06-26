/**
 * @file example_cutover_workflow.c
 * @brief Example: APC Commissioning Cutover Workflow
 *
 * Demonstrates the complete commissioning lifecycle:
 *   OFF → INITIALIZE → WARMUP → OPEN_LOOP → CLOSED_LOOP → OPTIMIZATION
 *
 * Including bumpless transfer, constraint checking, and safety interlocks.
 *
 * L6 Canonical Problem: Distillation column APC cutover
 */

#include "apc_commissioning.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

int main(void)
{
    printf("========================================\n");
    printf("APC Commissioning Cutover Demo\n");
    printf("========================================\n\n");

    /* Initialize commissioner for a 3×5×2 APC controller */
    ApcCommissioner comm;
    int ret = apc_commissioner_init(&comm, "Crude_Distillation_APC", 3, 5, 2, 60);
    if (ret != 0) {
        printf("ERROR: Commissioner initialization failed\n");
        return 1;
    }

    printf("Controller: %s\n", comm.controller_name);
    printf("MVs=%u, CVs=%u, DVs=%u, Scan=%us\n\n",
           comm.num_mvs, comm.num_cvs, comm.num_dvs, comm.scan_period_sec);

    /* Set MV constraints (typical crude unit) */
    double mv_limits_low[3]  = {0.0, 40.0, 20.0};
    double mv_limits_high[3] = {100.0, 90.0, 80.0};
    double mv_dcs_vals[3]    = {55.0, 65.0, 50.0};

    for (uint32_t i = 0; i < 3; i++) {
        comm.mv_lower_limit[i] = mv_limits_low[i];
        comm.mv_upper_limit[i] = mv_limits_high[i];
        comm.mv_dcs[i]         = mv_dcs_vals[i];
        comm.mv_current[i]     = mv_dcs_vals[i];
    }

    /* Set CV constraints */
    for (uint32_t i = 0; i < 5; i++) {
        comm.cv_lower_limit[i] = 10.0;
        comm.cv_upper_limit[i] = 90.0;
        comm.cv_setpoint[i]    = 50.0;
        comm.cv_current[i]     = 50.0 + ((double)i - 2.0) * 5.0;
        comm.cv_predicted[i]   = comm.cv_current[i] + 0.5;  /* Small bias */
    }

    printf("Commissioning State Machine:\n");
    printf("  %-20s %s\n", "State", "Action");

    /* Step 1: OFF → INITIALIZE */
    printf("  %-20s ", apc_comm_state_name(comm.state));
    ret = apc_commissioner_transition(&comm, APC_COMM_INITIALIZE);
    printf("→ %-20s (config validation)\n", apc_comm_state_name(comm.state));

    /* Step 2: INITIALIZE → WARMUP (after minimum samples) */
    for (uint32_t i = 0; i < APC_COMM_MIN_STATE_SAMPLES; i++) {
        apc_commissioner_execute(&comm);
    }
    printf("  %-20s ", apc_comm_state_name(comm.state));
    ret = apc_commissioner_transition(&comm, APC_COMM_WARMUP);
    printf("→ %-20s (collecting stable data)\n", apc_comm_state_name(comm.state));

    /* Step 3: WARMUP — run for warmup period */
    for (uint32_t i = 0; i < comm.warmup_samples + APC_COMM_MIN_STATE_SAMPLES; i++) {
        /* Simulate DCS data arriving */
        for (uint32_t j = 0; j < 3; j++) {
            comm.mv_dcs[j] = mv_dcs_vals[j] + 0.1 * sin((double)i / 10.0);
        }
        for (uint32_t j = 0; j < 5; j++) {
            comm.cv_current[j] = 50.0 + ((double)j - 2.0) * 5.0
                               + 0.2 * sin((double)i / 15.0 + (double)j);
            comm.cv_predicted[j] = comm.cv_current[j] - 0.1;
        }
        apc_commissioner_execute(&comm);
    }
    printf("  %-20s → %-20s (warmup complete, auto-advance)\n",
           apc_comm_state_name(APC_COMM_WARMUP), apc_comm_state_name(comm.state));

    /* Step 4: OPEN_LOOP → CLOSED_LOOP */
    /* First, capture bumpless transfer */
    apc_bumpless_capture(&comm);
    printf("\n  Bumpless capture: MV targets = DCS values\n");
    for (uint32_t i = 0; i < 3; i++) {
        printf("    MV[%u]: target=%.1f, dcs=%.1f\n",
               i, comm.mv_target[i], comm.mv_dcs[i]);
    }

    /* Run open-loop for required period */
    comm.model_valid = true;
    comm.operator_approved = true;
    for (uint32_t i = 0; i < comm.openloop_samples + APC_COMM_MIN_STATE_SAMPLES; i++) {
        /* Update predictions */
        for (uint32_t j = 0; j < 5; j++) {
            comm.cv_current[j] = 50.0 + ((double)j - 2.0) * 5.0
                               + 0.1 * sin((double)i / 20.0 + (double)j);
            comm.cv_predicted[j] = comm.cv_current[j] - 0.05;
        }
        apc_commissioner_execute(&comm);
    }
    printf("\n  %-20s → %-20s (closed-loop engaged)\n",
           apc_comm_state_name(APC_COMM_OPEN_LOOP), apc_comm_state_name(comm.state));

    /* Step 5: CLOSED_LOOP → OPTIMIZATION (after stable operation) */
    for (uint32_t i = 0; i < APC_COMM_MIN_STATE_SAMPLES; i++) {
        /* Simulate APC computing MV moves */
        comm.mv_target[0] = comm.mv_current[0] + 0.5;
        comm.mv_target[1] = comm.mv_current[1] - 0.3;

        apc_commissioner_execute(&comm);
    }
    ret = apc_commissioner_transition(&comm, APC_COMM_OPTIMIZATION);
    printf("  %-20s → %-20s (optimizer active)\n",
           apc_comm_state_name(APC_COMM_CLOSED_LOOP), apc_comm_state_name(comm.state));

    /* Constraint check */
    printf("\nConstraint Status:\n");
    double cv_viol[5], mv_viol[3];
    int violations = apc_constraint_check(&comm, cv_viol, mv_viol);
    printf("  Active violations: %d\n", violations);
    printf("  All CVs within limits: %s\n", violations == 0 ? "YES" : "NO");

    /* Utilization tracking */
    double util;
    apc_controller_utilization(&comm, 720.0, 680.0, &util);
    printf("\n  Controller utilization: %.1f%%\n", util * 100.0);

    /* Test emergency shutdown */
    printf("\n  Testing EMERGENCY SHUTDOWN...\n");
    ret = apc_commissioner_transition(&comm, APC_COMM_EMERGENCY_SHUTDOWN);
    printf("  State: %s\n", apc_comm_state_name(comm.state));
    printf("  Safety interlock: %s\n", comm.safety_interlock ? "OK" : "TRIPPED");

    /* Reset to OFF */
    ret = apc_commissioner_transition(&comm, APC_COMM_OFF);
    printf("  %-20s → %-20s (reset complete)\n",
           apc_comm_state_name(APC_COMM_EMERGENCY_SHUTDOWN), apc_comm_state_name(comm.state));

    apc_commissioner_free(&comm);

    printf("\n========================================\n");
    printf("Commissioning Workflow Complete\n");
    printf("========================================\n");

    return 0;
}