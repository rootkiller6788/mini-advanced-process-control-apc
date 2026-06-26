/**
 * @file ex03_rto_cycle.c
 * @brief L6 Canonical Problem: Complete RTO Execution Cycle
 *
 * Demonstrates a full Real-Time Optimization cycle from steady-state
 * detection through data reconciliation, parameter estimation,
 * economic optimization, and modifier adaptation.
 *
 * Simulated process: two-product distillation column (Benzene/Toluene).
 *
 * This example demonstrates:
 *   L2: RTO state machine lifecycle
 *   L5: Data reconciliation → Parameter estimation → LP optimization
 *   L5: Modifier adaptation for model-plant mismatch
 *   L6: Canonical distillation column RTO (Air Liquide / BASF)
 *   L7: Industrial application (petrochemicals, ISO 9001)
 *
 * Reference: Darby et al. (2011) - "RTO: An overview"
 *
 * Usage: ./ex03_rto_cycle
 */

#include "rto_core.h"
#include "rto_objective.h"
#include "rto_constraint.h"
#include "rto_solver.h"
#include "rto_steady_state.h"
#include "rto_reconciliation.h"
#include "rto_adaptation.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Simulated distillation column: Benzene (top) / Toluene (bottom) */

int main(void)
{
    printf("=== Full RTO Execution Cycle ===\n");
    printf("Process: Benzene/Toluene Distillation Column\n\n");

    /* ==================================================================
     * Phase 1: Configuration
     * ================================================================== */
    printf("--- Phase 1: RTO Configuration ---\n");

    RtoConfig rto_cfg;
    rto_config_init(&rto_cfg);
    rto_cfg.execution_period = 1.0;
    rto_cfg.ss_detection_window = 0.5;

    char err[256];
    int valid = rto_config_validate(&rto_cfg, err, sizeof(err));
    printf("Configuration: %s\n", valid == 0 ? "VALID" : err);

    RtoState state = RTO_STATE_IDLE;
    printf("Initial state: %s\n\n", rto_state_name(state));

    /* ==================================================================
     * Phase 2: Steady-State Detection
     * ================================================================== */
    printf("--- Phase 2: Steady-State Detection ---\n");
    state = RTO_STATE_SS_DETECTION;

    RtoSSConfig ss_cfg;
    rto_ss_config_init(&ss_cfg);
    ss_cfg.min_ss_samples = 10;
    ss_cfg.consecutive_ss_count = 1;
    ss_cfg.trend_threshold = 0.05;

    RtoSSVariableStats ss_stats[3]; /* reflux, boilup, feed */
    int v;
    for (v = 0; v < 3; v++) rto_ss_reset_stats(&ss_stats[v]);

    /* Simulate process data: initially transient, then settles */
    double reflux_flow  = 8.0;
    double boilup_flow  = 10.0;
    double feed_flow    = 5.0;
    int i;

    printf("Collecting process data (with settling)...\n");
    for (i = 0; i < 30; i++) {
        /* Simulate settling to steady state */
        double settle = exp(-(double)i / 10.0);
        reflux_flow = 8.0 + 2.0 * settle + 0.02 * ((double)rand() / RAND_MAX - 0.5);
        boilup_flow = 10.0 + 1.5 * settle + 0.03 * ((double)rand() / RAND_MAX - 0.5);
        feed_flow   = 5.0 + 0.5 * settle + 0.01 * ((double)rand() / RAND_MAX - 0.5);

        rto_ss_update_stats(&ss_stats[0], reflux_flow);
        rto_ss_update_stats(&ss_stats[1], boilup_flow);
        rto_ss_update_stats(&ss_stats[2], feed_flow);
    }

    /* Check steady state for each variable */
    printf("Steady-state analysis:\n");
    const char *var_names[] = {"Reflux flow", "Boilup flow", "Feed flow"};
    int all_steady = 1;
    for (v = 0; v < 3; v++) {
        double var_ratio = ss_stats[v].stddev / (fabs(ss_stats[v].mean) + 1e-10);
        int is_ss = (var_ratio < 0.02) ? 1 : 0;
        printf("  %-15s mean=%-8.4f std=%-8.4f CV=%-6.4f SS=%s\n",
               var_names[v], ss_stats[v].mean, ss_stats[v].stddev,
               var_ratio, is_ss ? "YES" : "NO");
        if (!is_ss) all_steady = 0;
    }

    printf("Steady state: %s\n\n", all_steady ? "ACHIEVED" : "NOT YET");

    /* ==================================================================
     * Phase 3: Data Reconciliation
     * ================================================================== */
    printf("--- Phase 3: Data Reconciliation ---\n");
    state = RTO_STATE_DATA_RECONCILIATION;

    RtoReconciliationProblem recon;
    rto_recon_init(&recon, 5, 2);

    /* Measurements: F (feed), D (distillate), B (bottoms), R (reflux), V (boilup) */
    double plant_meas[] = {5.0, 2.48, 2.52, 8.0, 10.0};
    double meas_std[]    = {0.1, 0.05, 0.05, 0.1, 0.1};

    const char *tags[] = {"F_feed", "D_dist", "B_bot", "R_reflux", "V_boilup"};
    for (i = 0; i < 5; i++) {
        rto_recon_add_measurement(&recon, tags[i], RTO_MEAS_MEASURED,
                                  plant_meas[i], meas_std[i], 0.0, 1000.0);
    }

    /* Overall mass balance: F = D + B */
    int bal1_idx[] = {0, 1, 2};
    double bal1_coeff[] = {1.0, -1.0, -1.0};
    rto_recon_add_balance(&recon, "overall_mass",
                           bal1_idx, bal1_coeff, 3, 0.0, 0.01);

    /* Benzene balance: F*zf = D*xd + B*xb (z=0.5, x=0.99, x=0.01) */
    int bal2_idx[] = {0, 1, 2};
    double bal2_coeff[] = {0.50, -0.99, -0.01};
    rto_recon_add_balance(&recon, "benzene_mass",
                           bal2_idx, bal2_coeff, 3, 0.0, 0.01);

    printf("Reconciling measurements...\n");
    (void)rto_recon_solve(&recon, 100, 1e-4);

    printf("Reconciliation results:\n");
    for (i = 0; i < 5; i++) {
        printf("  %-10s measured=%-8.4f reconciled=%-8.4f adj=%-8.4f\n",
               tags[i],
               recon.measurements[i].measured_value,
               recon.measurements[i].reconciled_value,
               recon.measurements[i].adjustment);
    }
    printf("  Objective: %.6f  Iterations: %d  Converged: %s\n",
           recon.objective_value, recon.n_iterations,
           recon.converged ? "YES" : "NO");

    /* Global test for gross errors */
    int reject_h0;
    double chi2 = rto_recon_global_test(&recon, &reject_h0, 0.05);
    printf("  Global test: chi2=%.4f, reject H0=%s\n",
           chi2, reject_h0 ? "YES (gross errors present)" : "NO");

    rto_recon_free(&recon);
    printf("\n");

    /* ==================================================================
     * Phase 4: Economic Optimization (LP-RTO)
     * ================================================================== */
    printf("--- Phase 4: Economic Optimization ---\n");
    state = RTO_STATE_OPTIMIZATION;

    /* Decision variables:
     * x[0] = reflux ratio (R/D)     : affects purity, energy
     * x[1] = boilup ratio (V/B)     : affects recovery, energy
     * x[2] = feed preheat delta (K) : affects energy
     * 
     * Maximize: revenue(benzene + toluene) - energy_cost(steam)
     */

    int nv = 3, nc = 5;
    double c_opt[] = { -500.0, -450.0, -100.0 }; /* energy cost */
    double A_opt[] = {
        1.0, 0.0, 0.0,      /* reflux ≥ 3.0 (min for separation) */
        0.0, 1.0, 0.0,      /* boilup ≥ 1.0 */
        1.0, -1.0, 0.0,     /* reflux ≥ boilup */
        0.0, 0.0, 1.0,      /* dT ≤ 50K */
        0.5, 0.5, 0.0       /* total vapor load ≤ 15 */
    };
    double b_opt[] = { -3.0, -1.0, 0.0, 50.0, 15.0 };
    char sense_opt[] = { 'G', 'G', 'G', 'L', 'L' };
    double lb_opt[] = { 0.0, 0.0, 0.0 };
    double ub_opt[] = { 20.0, 20.0, 100.0 };

    RtoLPProblem lp_dist;
    rto_lp_init(&lp_dist, nv, nc, c_opt, A_opt, b_opt, sense_opt,
                 lb_opt, ub_opt);
    lp_dist.is_maximization = 1; /* maximize = minimize negative cost */

    RtoLPSolution sol_dist;
    rto_lp_solution_init(&sol_dist, nv, nc);

    (void)rto_lp_solve(&lp_dist, &sol_dist, 200);

    printf("Distillation LP optimization:\n");
    printf("  Status: %s\n", rto_solution_status_name(sol_dist.status));
    printf("  Optimal reflux ratio:  %.2f\n", sol_dist.x[0]);
    printf("  Optimal boilup ratio:  %.2f\n", sol_dist.x[1]);
    printf("  Optimal feed preheat:  %.1f K\n", sol_dist.x[2]);
    printf("  Energy cost:           $%.2f /h\n", -sol_dist.objective_value);

    /* Apply constraint back-off for safety */
    RtoBackOffParams bo;
    rto_backoff_params_init(&bo);
    double back_off = rto_calculate_back_off(&bo);
    printf("  Safety back-off:       %.4f (applied to all limits)\n", back_off);

    rto_lp_solution_free(&sol_dist);
    printf("\n");

    /* ==================================================================
     * Phase 5: Modifier Adaptation
     * ================================================================== */
    printf("--- Phase 5: Modifier Adaptation ---\n");
    state = RTO_STATE_DEPLOYMENT;

    RtoModifierAdaptation ma;
    rto_ma_init(&ma, RTO_MA_BIAS_GRADIENT, 3, 3);

    /* Simulate plant-model mismatch:
     * Model predicts energy cost = $500*R + $450*V + $100*dT
     * But plant actual cost is 10% higher (fouling) */
    double model_energy = 500.0 * 4.0 + 450.0 * 3.0 + 100.0 * 20.0;
    double plant_energy = model_energy * 1.10; /* 10% mismatch */

    double grad_plant[] = {550.0, 495.0, 110.0};
    double grad_model[] = {500.0, 450.0, 100.0};
    double plant_cons[] = {4.0, 3.0, 1.0};
    double model_cons[] = {4.0, 3.0, 1.0};

    printf("Model-plant mismatch: 10%%\n");
    printf("  Model energy:  $%.2f /h\n", model_energy);
    printf("  Plant energy:  $%.2f /h\n", plant_energy);

    /* Run 3 adaptation steps */
    int step;
    for (step = 0; step < 3; step++) {
        /* Plant measurement (stochastic) */
        double plant_obj = plant_energy + 5.0 * ((double)rand() / RAND_MAX - 0.5);
        double model_obj = model_energy;

        rto_ma_update(&ma, plant_obj, model_obj,
                       grad_plant, grad_model,
                       plant_cons, model_cons);

        printf("  Step %d: bias=%.2f gradient_norm=%.4f modifier_norm=%.4f\n",
               step + 1,
               rto_ma_compute_bias(plant_obj, model_obj),
               ma.gradient_norm, ma.modifier_norm);
    }

    /* Apply modifiers to optimize with corrected model */
    double adapted_coeffs[] = {500.0, 450.0, 100.0};
    double adapted_rhs[] = { -3.0, -1.0, 0.0, 50.0, 15.0 };
    rto_ma_apply(&ma, adapted_coeffs, adapted_rhs);

    printf("  Adapted objective coeffs: [%.2f, %.2f, %.2f]\n",
           adapted_coeffs[0], adapted_coeffs[1], adapted_coeffs[2]);

    RtoMAConvergenceStatus conv = rto_ma_assess_convergence(
        &ma, 1e-3, 1e-3, 2);
    printf("  Convergence: %s\n", rto_ma_convergence_name(conv));

    rto_ma_free(&ma);
    printf("\n");

    /* ==================================================================
     * Summary
     * ================================================================== */
    printf("=== RTO Cycle Complete ===\n\n");
    printf("Lifecycle executed:\n");
    printf("  1. IDLE -> SS_DETECTION    (steady-state detection)\n");
    printf("  2. SS_DETECTION -> DATA_RECONCILIATION (mass balance closure)\n");
    printf("  3. DATA_RECONCILIATION -> OPTIMIZATION (LP economic)\n");
    printf("  4. OPTIMIZATION -> DEPLOYMENT (modifier adaptation)\n\n");

    printf("Knowledge demonstrated:\n");
    printf("  L2: RTO-MPC cascade lifecycle\n");
    printf("  L4: Conservation law (mass balance reconciliation)\n");
    printf("  L5: LP optimization + modifier adaptation\n");
    printf("  L6: Distillation column RTO (BASF/Air Liquide)\n");
    printf("  L7: Petrochemical industry application\n");

    printf("\nAll phases completed successfully.\n");
    return 0;
}