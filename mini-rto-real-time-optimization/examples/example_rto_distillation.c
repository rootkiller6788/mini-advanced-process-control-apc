/**
 * @file example_rto_distillation.c
 * @brief End-to-End RTO Example: Distillation Column Economic Optimization
 *
 * Canonical Problem (L6): A binary distillation column separates benzene
 * from toluene. RTO adjusts the reflux ratio and reboiler duty to maximize
 * profit while respecting product purity constraints and equipment limits.
 *
 * This is the classic RTO problem structure:
 *   max  Profit = Revenue(product) - Cost(feed, energy)
 *   s.t. Purity constraints, equipment capacity, hydraulic limits
 *
 * Knowledge Coverage:
 *   L6 - Canonical: Distillation column economic optimization
 *   L5 - Algorithms: LP/QP formulation, economic objective, constraint back-off
 *   L2 - Core Concepts: RTO-MPC cascade, economic trade-off
 *
 * References:
 *   - Shinskey (1984) Distillation Control
 *   - Luyben (2006) Distillation Design and Control Using Aspen Simulation
 */

#include "rto_core.h"
#include "rto_objective.h"
#include "rto_constraint.h"
#include "rto_solver.h"
#include "rto_steady_state.h"
#include "rto_reconciliation.h"
#include "rto_adaptation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* --------------------------------------------------------------------------
 * Distillation column model (simplified Fenske-Underwood-Gilliland)
 *
 * Feed: 100 kmol/h, 50% benzene, 50% toluene (saturated liquid)
 * Product: distillate D [kmol/h], bottoms B [kmol/h]
 * Key variables: reflux ratio R, reboiler duty Q [MW]
 *
 * Separation: x_D = purity of benzene in distillate
 * Recovery: eta = benzene recovered / benzene in feed
 *
 * Simplified model:
 *   R_min = 1.0 / (alpha - 1) / (x_F / (1 - x_F))
 *   R = R_min * factor  (typically 1.1-1.5)
 *   N = (ln(x_D/(1-x_D) * (1-x_B)/x_B)) / ln(alpha)   [Fenske]
 *   D ~= F * x_F / x_D  [mass balance]
 *   Q ~= (R+1) * D * deltaH_vap
 * ------------------------------------------------------------------------- */

#define ALPHA 2.5     /* relative volatility benzene/toluene */
#define X_F    0.50   /* feed benzene mole fraction */
#define F_FEED 100.0  /* feed rate [kmol/h] */
#define DH_VAP 30.0   /* heat of vaporization [MJ/kmol] */

typedef struct {
    double reflux_ratio;      /* R */
    double distillate_rate;   /* D [kmol/h] */
    double reboiler_duty;     /* Q [MW] */
    double purity;            /* x_D */
    double recovery;          /* benzene recovery */
    double profit;            /* $/hr */
} DistillationState;

/* Compute distillation state from decision variables D and R */
static void distill_model(double D, double R, DistillationState *st)
{
    st->distillate_rate = D;
    st->reflux_ratio = R;

    /* Minimum reflux ratio (Underwood approximation for binary) */
    double R_min = 1.0 / (ALPHA - 1.0) * X_F / (1.0 - X_F);
    if (R_min < 0.5) R_min = 0.5;
    double R_factor = R / (R_min > 0.01 ? R_min : 1.0);

    /* Purity increases with reflux ratio (diminishing returns) */
    st->purity = 0.90 + 0.099 * (1.0 - exp(-0.5 * (R_factor - 0.8)));
    if (st->purity > 0.999) st->purity = 0.999;
    if (st->purity < 0.90) st->purity = 0.90;

    /* Recovery from mass balance: D*x_D = F*x_F*eta */
    st->recovery = D * st->purity / (F_FEED * X_F);
    if (st->recovery > 0.999) st->recovery = 0.999;
    if (st->recovery < 0.5) st->recovery = 0.5;

    /* Reboiler duty: Q = (R+1)*D*deltaH_vap / 3600 [MW] */
    st->reboiler_duty = (R + 1.0) * D * DH_VAP / 3600.0;
}

/* Economic evaluation for the distillation column */
static double distill_profit(double D, double R)
{
    DistillationState st;
    distill_model(D, R, &st);

    double product_price = 800.0;   /* $/kmol benzene */
    double feed_cost      = 400.0;  /* $/kmol feed */
    double energy_cost    = 80.0;   /* $/MWh */

    double benzene_produced = D * st.purity;
    double revenue = benzene_produced * product_price;
    double cost_feed = F_FEED * feed_cost;
    double cost_energy = st.reboiler_duty * energy_cost;

    st.profit = revenue - cost_feed - cost_energy;
    return st.profit;
}

int main(void)
{
    printf("============================================================\n");
    printf("  RTO Example 1: Distillation Column Economic Optimization\n");
    printf("  L6 Canonical -- Binary Benzene/Toluene Separation\n");
    printf("============================================================\n\n");

    /* Step 1: RTO Configuration */
    RtoConfig cfg;
    rto_config_init(&cfg);
    cfg.execution_period = 2.0;
    cfg.max_optimization_iter = 200;
    printf("[1] RTO Config: period=%.1f hr, max_iter=%d\n",
           cfg.execution_period, cfg.max_optimization_iter);

    /* Step 2: Steady-State Detection */
    printf("[2] Steady-State Detection\n");
    RtoSSConfig ss_cfg;
    rto_ss_config_init(&ss_cfg);
    ss_cfg.min_ss_samples = 10;

    RtoSSVariableStats ss_stats;
    rto_ss_reset_stats(&ss_stats);
    int i;
    for (i = 0; i < 20; i++) {
        double measured = 0.995 + 0.002 * sin((double)i * 0.5);
        rto_ss_update_stats(&ss_stats, measured);
    }
    printf("    Samples: %d, Mean: %.4f, StdDev: %.4f\n",
           ss_stats.n_samples, ss_stats.mean, ss_stats.stddev);

    double r_stat;
    double data_win[30];
    int use_n = ss_stats.n_samples < 30 ? ss_stats.n_samples : 30;
    for (i = 0; i < use_n; i++)
        data_win[i] = 0.995 + 0.002 * sin((double)i * 0.5);
    rto_ss_r_test(data_win, use_n, 0.2, &r_stat);
    printf("    R-statistic: %.4f (SS if > %.2f)\n",
           r_stat, ss_cfg.r_test_threshold);

    /* Step 3: Economic Objective Function */
    printf("[3] Economic Objective (LP)\n");
    RtoObjective obj;
    rto_objective_init(&obj, RTO_OBJ_PROFIT, 2, 2, 0);
    RtoEconomicData econ;
    rto_econ_data_init(&econ);
    econ.product_price = 800.0;
    econ.feed_cost = 400.0;
    econ.energy_cost = 80.0;
    econ.is_maximization = 1;
    obj.econ_data = econ;
    rto_objective_add_linear(&obj, 0, 400.0, "distillate_benefit");
    rto_objective_add_linear(&obj, 1, -150.0, "reflux_energy_cost");
    printf("    Profit coeffs: c0=%.0f, c1=%.0f\n", 400.0, -150.0);

    /* Step 4: Constraint Management */
    printf("[4] Constraint Management with Back-Off\n");
    RtoConstraintSet cons;
    rto_constraint_set_init(&cons, 8);
    rto_constraint_add(&cons, "purity_min", RTO_CON_CAT_QUALITY,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_LINEAR_INEQ, 1, 0.99);
    rto_constraint_add(&cons, "D_max", RTO_CON_CAT_EQUIPMENT,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND, 2, 80.0);
    rto_constraint_add(&cons, "D_min", RTO_CON_CAT_EQUIPMENT,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND, 2, 10.0);
    rto_constraint_add(&cons, "R_max", RTO_CON_CAT_EQUIPMENT,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND, 2, 8.0);
    rto_constraint_add(&cons, "R_min", RTO_CON_CAT_OPERABILITY,
                       RTO_CON_HARDNESS_SOFT_BACKOFF, RTO_CONSTR_BOUND, 3, 0.5);
    rto_constraint_add(&cons, "Q_max", RTO_CON_CAT_SAFETY,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_LINEAR_INEQ, 1, 5.0);

    RtoBackOffParams bo_params;
    rto_backoff_params_init(&bo_params);
    double back_off = rto_calculate_back_off(&bo_params);
    rto_apply_back_off(&cons, &bo_params);
    printf("    Back-off: %.4f (confidence %.0f%%), %d constraints\n",
           back_off, (double)bo_params.confidence_level, cons.n_constraints);

    /* Step 5: RTO Optimization */
    printf("[5] RTO Optimization -- Simplex\n");
    int n_mv = 2;
    double c_coeff[] = {400.0, -150.0};
    double A[] = {-1.0, 1.0, 1.0, 0.0, -1.0, 0.0, 0.0, 1.0, 0.0, -1.0, 2.0, 3.0};
    double b_rhs[] = {-0.99, 80.0, -10.0, 8.0, -0.5, 5.0};
    char sense[] = {'G', 'L', 'G', 'L', 'G', 'L'};
    double lb[] = {10.0, 0.5};
    double ub[] = {80.0, 8.0};

    RtoLPProblem lp;
    rto_lp_init(&lp, n_mv, 6, c_coeff, A, b_rhs, sense, lb, ub);
    lp.is_maximization = 1;

    RtoLPSolution sol;
    rto_lp_solution_init(&sol, n_mv, 6);
    (void)rto_lp_solve(&lp, &sol, 200);
    printf("    Status: %s\n", rto_solution_status_name(sol.status));
    printf("    D*=%.2f kmol/h, R*=%.2f\n", sol.x[0], sol.x[1]);
    printf("    Objective: $%.0f/hr (linearized)\n", sol.objective_value);

    /* Step 6: Actual Profit */
    printf("[6] Actual (Nonlinear) Profit at Optimum\n");
    double actual_profit = distill_profit(sol.x[0], sol.x[1]);
    DistillationState st_opt;
    distill_model(sol.x[0], sol.x[1], &st_opt);
    printf("    Purity: %.3f, Recovery: %.3f\n",
           st_opt.purity, st_opt.recovery);
    printf("    Reboiler: %.3f MW, Profit: $%.0f/hr\n",
           st_opt.reboiler_duty, actual_profit);

    /* Step 7: Modifier Adaptation */
    printf("[7] Modifier Adaptation -- MPM Correction\n");
    RtoModifierAdaptation ma;
    rto_ma_init(&ma, RTO_MA_BIAS_GRADIENT, n_mv, 6);
    double plant_profit = actual_profit * 0.90;
    double bias = rto_ma_compute_bias(plant_profit, actual_profit);
    printf("    Plant profit: $%.0f/hr, Model: $%.0f/hr, Bias: %.0f\n",
           plant_profit, actual_profit, bias);
    double grad_plant[] = {360.0, -165.0};
    double grad_model[] = {400.0, -150.0};
    double grad_mod[2];
    rto_ma_compute_gradient(grad_plant, grad_model, n_mv, grad_mod);
    printf("    Gradient modifier: [%.1f, %.1f]\n", grad_mod[0], grad_mod[1]);

    /* Step 8: RTO-MPC Interface */
    printf("[8] RTO-MPC Cascade -- Deploy Setpoints\n");
    RtoMpcInterface mpc_iface;
    rto_mpc_interface_init(&mpc_iface, n_mv, 2);
    mpc_iface.mv_targets[0] = sol.x[0];
    mpc_iface.mv_targets[1] = sol.x[1];
    mpc_iface.cv_targets[0] = 0.995;
    mpc_iface.cv_targets[1] = 0.98;
    mpc_iface.valid = 1;
    printf("    MV->MPC: [%.1f, %.2f], CV->MPC: [%.3f, %.3f]\n",
           mpc_iface.mv_targets[0], mpc_iface.mv_targets[1],
           mpc_iface.cv_targets[0], mpc_iface.cv_targets[1]);

    /* Step 9: NPV Analysis */
    printf("[9] NPV Analysis\n");
    double annual_benefit = actual_profit * 24.0 * 350.0;
    double npv = rto_npv_benefit(500000.0, annual_benefit, 0.10, 5);
    double payback = rto_payback_period(500000.0, annual_benefit, 0.10);
    printf("    Annual: $%.0f, NPV(5yr): $%.0f, Payback: %.2f yr\n",
           annual_benefit, npv, payback);

    rto_lp_solution_free(&sol);
    rto_constraint_set_free(&cons);
    rto_objective_free(&obj);
    rto_ma_free(&ma);

    printf("\n=== Example 1 Complete ===\n");
    return 0;
}
