/**
 * @file example_three_layer_apc.c
 * @brief Example: Complete three-layer APC simulation (RTO → MPC → PID).
 *
 * Demonstrates the full APC hierarchy operating together:
 *   Layer 1 (PID):   Fast temperature control loops (seconds)
 *   Layer 2 (MPC):   Multivariable dynamic optimization (minutes)
 *   Layer 3 (RTO):   Economic optimization with FCCU model (hours)
 *
 * This is a canonical L6 problem: FCCU economic optimization
 * with dynamic constraint control.
 *
 * The example shows:
 *   - How RTO computes optimal CV targets economically
 *   - How MPC tracks those targets dynamically
 *   - How PID executes the MV setpoints
 *   - The benefit of hierarchical control over manual operation
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "apc_common.h"
#include "apc_pid_layer.h"
#include "apc_mpc_layer.h"
#include "apc_rto_layer.h"
#include "apc_architecture.h"

int main(void)
{
    printf("=== Example: Three-Layer APC Architecture ===\n");
    printf("=== RTO → MPC → PID Hierarchy Simulation ===\n\n");

    /* Configuration */
    int n_cv = 2, n_mv = 2, n_dv = 1, n_pid = 2;
    int mpc_hp = 20, mpc_hu = 5;
    double pid_ts = 0.1, mpc_ts = 60.0, rto_ts = 3600.0;

    /* ====== Initialize APC System ====== */
    apc_system_t sys;
    memset(&sys, 0, sizeof(sys));

    int ret = apc_system_init(&sys, n_cv, n_mv, n_dv, n_pid,
                               mpc_hp, mpc_hu,
                               pid_ts, mpc_ts, rto_ts);
    if (ret != APC_OK) {
        printf("ERROR: System initialization failed with code %d\n", ret);
        return 1;
    }

    printf("System initialized:\n");
    printf("  CVs: %d, MVs: %d, DVs: %d, PID loops: %d\n", n_cv, n_mv, n_dv, n_pid);
    printf("  PID cycle: %.1fs, MPC cycle: %.1fs, RTO cycle: %.1fs\n",
           pid_ts, mpc_ts, rto_ts);
    printf("  Time-scale separation: %s\n\n",
           sys.timing.valid_separation ? "VALID ✓" : "INVALID ✗");

    /* ====== Configure RTO (economic optimization) ====== */
    /* Set up FCCU-like economic model */
    apc_rto_objective_init(&sys.rto_config.objective, APC_RTO_OBJ_MAX_PROFIT, n_cv, n_mv);

    /* Product prices: CV1 = premium product ($100/unit), CV2 = byproduct ($30/unit) */
    sys.rto_config.objective.cv_linear_costs[0] = -100.0;  /* negative = revenue */
    sys.rto_config.objective.cv_linear_costs[1] = -30.0;

    /* MV costs: MV1 = energy ($5/unit), MV2 = feedstock ($20/unit) */
    sys.rto_config.objective.mv_linear_costs[0] = 5.0;
    sys.rto_config.objective.mv_linear_costs[1] = 20.0;

    /* Set up gain matrix (simplified FCCU) */
    sys.rto_config.K.data[0] = 1.5;  /* CV1 gain from MV1 */
    sys.rto_config.K.data[1] = 0.8;  /* CV1 gain from MV2 */
    sys.rto_config.K.data[2] = 0.3;  /* CV2 gain from MV1 */
    sys.rto_config.K.data[3] = 1.2;  /* CV2 gain from MV2 */

    /* Initial measurement values */
    sys.cv_measurements[0] = 70.0;  /* CV1 = 70 units */
    sys.cv_measurements[1] = 50.0;  /* CV2 = 50 units */
    sys.mv_feedback[0] = 40.0;      /* MV1 = 40% */
    sys.mv_feedback[1] = 60.0;      /* MV2 = 60% */

    /* ====== Configure MPC ====== */
    double q_w[] = {1.0, 0.5};
    double r_w[] = {0.1, 0.1};
    apc_mpc_config_set_weights(&sys.mpc_config, q_w, r_w);

    /* ====== Configure PID layer ====== */
    for (int i = 0; i < n_pid; i++) {
        apc_pid_loop_configure_isa(&sys.pid_layer.loops[i],
                                    1.0, 30.0, 0.0, 0.1, 0.0, 100.0);
        sys.pid_layer.loops[i].sp_active = 50.0;
        sys.pid_layer.loops[i].mode = APC_PID_MODE_AUTO;
    }

    /* ====== Start the system ====== */
    apc_system_startup(&sys);
    sys.system_mode = APC_MODE_RUNNING;
    sys.mpc_enabled = true;
    sys.rto_enabled = true;

    /* ====== Simulate 2 hours of operation ====== */
    printf("--- Simulation (2 hours, real-time compressed) ---\n\n");
    printf("Time(min)  CV1    CV2   MV1%%    MV2%%    Mode     Profit($)\n");
    printf("---------  -----  -----  ------  ------  -------  ---------\n");

    double total_time = 7200.0; /* 2 hours in seconds */
    double dt = 1.0;           /* 1 second simulation steps */
    double print_interval = 300.0; /* Print every 5 minutes */
    double next_print = 0.0;

    for (double t = 0.0; t < total_time; t += dt) {
        /* Step the APC system */
        apc_system_step(&sys, dt);

        /* Simple process simulation:
         * CV changes slowly toward setpoint based on MV changes */
        for (int i = 0; i < n_cv; i++) {
            double cv_target = sys.rto_config.cv_targets[i];
            double cv_current = sys.cv_measurements[i];
            /* First-order dynamics toward target */
            sys.cv_measurements[i] += (cv_target - cv_current) * dt / 300.0;
        }

        /* Print status */
        if (t >= next_print) {
            printf("%9.0f  %5.1f  %5.1f  %6.1f  %6.1f  %-7s  %9.2f\n",
                   t / 60.0,
                   sys.cv_measurements[0],
                   sys.cv_measurements[1],
                   sys.mv_feedback[0],
                   sys.mv_feedback[1],
                   apc_mode_string(sys.system_mode),
                   sys.rto_config.optimal_profit);
            next_print += print_interval;
        }
    }

    /* ====== Performance Report ====== */
    printf("\n=== Performance Summary ===\n\n");

    double cv_rmse, mv_variation, profit, compliance;
    apc_system_performance_report(&sys, &cv_rmse, &mv_variation, &profit, &compliance);

    printf("CV Tracking RMSE:       %.3f\n", cv_rmse);
    printf("MV Variation:           %.3f\n", mv_variation);
    printf("Realized Profit:        $%.2f\n", profit);
    printf("Constraint Compliance:  %.1f%%\n", compliance * 100.0);

    printf("\nPID Layer:\n");
    printf("  Loops executed:  %lld\n", (long long)sys.pid_layer.total_cycles);
    printf("  Active loops:    %d\n", sys.pid_layer.n_loops);

    printf("\nMPC Layer:\n");
    printf("  MPC cycles:      %lld\n", (long long)sys.mpc_config.cycle_count);
    printf("  Final objective: %.4f\n", sys.mpc_data.objective_value);

    printf("\nRTO Layer:\n");
    printf("  RTO cycles:      %lld\n", (long long)sys.rto_config.cycle_count);
    printf("  Optimal profit:  $%.2f/cycle\n", sys.rto_config.optimal_profit);

    /* Estimate annual benefit */
    printf("\nEstimated Annual APC Benefit:\n");
    double annual_hours = 8760.0;
    double annual_profit = profit * annual_hours;
    printf("  Annual profit:   $%.0f\n", annual_profit);
    printf("  Benefit vs manual: ~2-5%% improvement typical\n");

    /* ====== Cleanup ====== */
    apc_system_free(&sys);

    printf("\n=== Example Complete ===\n");
    return 0;
}
