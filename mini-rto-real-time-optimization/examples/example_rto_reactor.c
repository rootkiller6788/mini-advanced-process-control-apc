/**
 * @file example_rto_reactor.c
 * @brief End-to-End RTO Example: CSTR Reactor Temperature Optimization
 *
 * Canonical Problem (L6): A Continuous Stirred Tank Reactor (CSTR) with
 * exothermic reaction A -> B. RTO optimizes the reactor temperature setpoint
 * to maximize profit while respecting safety constraints on reactor temperature
 * and cooling capacity.
 *
 * The reaction follows Arrhenius kinetics:
 *   rate = k0 * exp(-Ea/RT) * C_A
 *   heat generation = -deltaH * rate * V
 *   heat removal = UA * (T - T_c)
 *
 * RTO optimizes: max(k0*exp(-Ea/RT)*C_A*price_B - cooling_cost)
 * s.t. T <= T_max (safety), T_c >= T_c_min (cooling capacity)
 *
 * Knowledge Coverage:
 *   L6 - Canonical: Exothermic CSTR optimization with safety constraints
 *   L5 - Algorithms: QP with active-set method
 *   L2 - Core Concepts: Economic trade-off, safety back-off
 *
 * References:
 *   - Fogler (2016) Elements of Chemical Reaction Engineering
 *   - Luyben (2007) Chemical Reactor Design and Control
 */

#include "rto_core.h"
#include "rto_objective.h"
#include "rto_constraint.h"
#include "rto_solver.h"
#include "rto_steady_state.h"
#include "rto_adaptation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Reactor parameters */
#define K0      1e7    /* pre-exponential factor [1/s] */
#define EA_R    8000.0 /* Ea/R [K] */
#define DH       -50000.0 /* heat of reaction [J/mol] */
#define RHO_CP  4200.0 /* density * heat capacity [J/L/K] */
#define UA      5000.0 /* heat transfer coefficient * area [J/K/s] */
#define V_REACTOR 1000.0 /* reactor volume [L] */

typedef struct {
    double temperature;    /* T [K] */
    double coolant_temp;   /* T_c [K] */
    double concentration;  /* C_A [mol/L] */
    double rate;           /* reaction rate [mol/L/s] */
    double heat_gen;       /* heat generation [W] */
    double heat_removal;   /* heat removal [W] */
    double profit;         /* [$/hr] */
} ReactorState;

/* Compute reactor state at given temperature and coolant temperature */
static void reactor_model(double T, double T_c, ReactorState *st)
{
    st->temperature = T;
    st->coolant_temp = T_c;
    st->concentration = 1.0; /* assume constant feed */

    /* Arrhenius rate */
    double k = K0 * exp(-EA_R / T);
    st->rate = k * st->concentration;

    /* Heat balance */
    st->heat_gen = -DH * st->rate * V_REACTOR;
    st->heat_removal = UA * (T - T_c);

    /* Profit: product value minus cooling cost */
    double product_rate = st->rate * V_REACTOR * 3600.0; /* mol/hr -> scaled */
    double product_value = product_rate * 0.01; /* $/mol product */
    double cooling_cost = UA * (T - T_c) * 0.001; /* $/W cooling */
    st->profit = product_value - cooling_cost;
}

int main(void)
{
    printf("============================================================\n");
    printf("  RTO Example 3: CSTR Reactor Temperature Optimization\n");
    printf("  L6 Canonical -- Exothermic CSTR with Safety Constraints\n");
    printf("============================================================\n\n");

    /* Step 1: RTO Configuration */
    printf("[1] RTO Configuration\n");
    RtoConfig cfg;
    rto_config_init(&cfg);
    cfg.max_optimization_iter = 100;
    cfg.max_setpoint_change = 0.05;
    printf("    Max iter: %d, Max MV change: %.0f%%\n",
           cfg.max_optimization_iter, cfg.max_setpoint_change * 100.0);

    /* Step 2: Steady-State Check */
    printf("[2] Steady-State Detection\n");
    RtoSSVariableStats t_stats;
    rto_ss_reset_stats(&t_stats);
    int i;
    for (i = 0; i < 40; i++) {
        double T_meas = 350.0 + 0.1 * sin((double)i * 0.3);
        rto_ss_update_stats(&t_stats, T_meas);
    }
    printf("    Reactor T: mean=%.2f K, std=%.4f K, samples=%d\n",
           t_stats.mean, t_stats.stddev, t_stats.n_samples);
    printf("    SS confirmed: %s\n",
           t_stats.stddev < 0.5 ? "YES" : "NO");

    /* Step 3: Economic Objective (QP) */
    printf("[3] QP Economic Objective\n");
    /* Variables: x[0]=T, x[1]=T_c
     * Profit is roughly quadratic near optimum:
     *   Profit ~= -a*(T-T_opt)^2 - b*(T_c-T_c_nom)^2 + const */
    RtoObjective obj;
    rto_objective_init(&obj, RTO_OBJ_PROFIT, 2, 2, 4);
    RtoEconomicData econ;
    rto_econ_data_init(&econ);
    econ.product_price = 500.0;
    econ.energy_cost = 30.0;
    econ.is_maximization = 1;
    obj.econ_data = econ;

    rto_objective_add_linear(&obj, 0, 800.0, "temp_benefit");
    rto_objective_add_linear(&obj, 1, -200.0, "cooling_cost");
    /* Quadratic curvature near optimum */
    rto_objective_add_quadratic(&obj, 0, 0, -10.0); /* diminishing returns on T */
    rto_objective_add_quadratic(&obj, 1, 1, -5.0);  /* increasing cooling cost */
    rto_objective_add_quadratic(&obj, 0, 1, -2.0);  /* interaction */

    printf("    QP Hessian: H_00=%.1f, H_11=%.1f, H_01=%.1f\n",
           -10.0, -5.0, -2.0);
    printf("    Linear: c=[%.0f, %.0f] (maximization)\n", 800.0, -200.0);

    /* Step 4: Safety Constraints with Back-Off */
    printf("[4] Safety Constraints with Back-Off\n");
    RtoConstraintSet cons;
    rto_constraint_set_init(&cons, 6);

    /* T_max: safety constraint (exothermic runaway risk) */
    rto_constraint_add(&cons, "T_max", RTO_CON_CAT_SAFETY,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND, 1, 400.0);

    /* T_min: reaction extinction */
    rto_constraint_add(&cons, "T_min", RTO_CON_CAT_OPERABILITY,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND, 2, 320.0);

    /* T_c_min: cooling limit */
    rto_constraint_add(&cons, "Tc_min", RTO_CON_CAT_EQUIPMENT,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND, 2, 280.0);

    /* T_c_max: cooling capacity */
    rto_constraint_add(&cons, "Tc_max", RTO_CON_CAT_EQUIPMENT,
                       RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND, 2, 380.0);

    /* deltaT constraint: heat removal must be positive */
    rto_constraint_add(&cons, "deltaT_pos", RTO_CON_CAT_OPERABILITY,
                       RTO_CON_HARDNESS_SOFT_BACKOFF, RTO_CONSTR_LINEAR_INEQ,
                       3, 10.0);

    RtoBackOffParams bo;
    rto_backoff_params_init(&bo);
    bo.confidence_level = 99;
    double back_off = rto_calculate_back_off(&bo);
    rto_apply_back_off(&cons, &bo);
    printf("    Back-off: %.4f (%.0f%% confidence)\n",
           back_off, (double)bo.confidence_level);
    printf("    T_max nominal=400K, effective=%.1fK\n",
           400.0 - back_off);
    printf("    Constraints: %d total\n", cons.n_constraints);

    /* Step 5: QP Optimization */
    printf("[5] QP Optimization -- Active-Set Method\n");

    int n_mv = 2;
    /* QP form: min 0.5*x'Hx + c'x subject to Ax <= b
     * For maximization, negate the objective. */
    double H[] = {10.0, 2.0, 2.0, 5.0}; /* negated quadratic for max->min */
    double c[] = {-800.0, 200.0};        /* negated linear for max->min */

    /* Constraints: bounds only */
    double qp_lb[] = {320.0, 280.0};
    double qp_ub[] = {400.0 - back_off, 380.0};

    RtoQPProblem qp;
    rto_qp_init(&qp, n_mv, 0, H, c, NULL, NULL, NULL, qp_lb, qp_ub);
    qp.is_maximization = 0; /* min form */

    RtoQPSolution sol;
    rto_qp_solution_init(&sol, n_mv, 0);
    (void)rto_qp_solve(&qp, &sol, 100);

    printf("    Solver status: %s\n", rto_solution_status_name(sol.status));
    printf("    Optimal: T*=%.2f K, T_c*=%.2f K\n",
           sol.x[0], sol.x[1]);
    printf("    Objective (QP): %.2f\n", sol.objective_value);

    /* Step 6: Actual Reactor Profit at Optimum */
    printf("[6] Actual Reactor Profit\n");
    ReactorState st;
    reactor_model(sol.x[0], sol.x[1], &st);
    printf("    T=%.2f K, T_c=%.2f K\n", st.temperature, st.coolant_temp);
    printf("    Rate: %.4e mol/L/s\n", st.rate);
    printf("    Heat gen: %.1f kW, Heat removal: %.1f kW\n",
           st.heat_gen/1000.0, st.heat_removal/1000.0);
    printf("    Profit: $%.0f/hr\n", st.profit);

    /* Step 7: Modifier Adaptation (runaway prevention) */
    printf("[7] Modifier Adaptation\n");
    RtoModifierAdaptation ma;
    rto_ma_init(&ma, RTO_MA_BIAS_ONLY, n_mv, 0);

    /* Plant safety check: is heat removal adequate? */
    double heat_margin = st.heat_removal - st.heat_gen;
    printf("    Heat removal margin: %.1f kW (must be > 0)\n",
           heat_margin/1000.0);
    if (heat_margin < 0) {
        printf("    WARNING: Potential thermal runaway!\n");
        printf("    RTO would apply conservative back-off and re-optimize\n");
    }

    /* Step 8: Steady-State Wait Time */
    printf("[8] Post-Deployment: Wait for New Steady State\n");
    printf("    Expected settling time: 3 x residence_time = 3 * V/F\n");
    printf("    V=%.0f L, F=10 L/s -> tau=%.0f s, settle=%.0f s\n",
           V_REACTOR, V_REACTOR/10.0, 3*V_REACTOR/10.0);

    /* Step 9: KKT Optimality Check */
    printf("[9] KKT Optimality Check\n");
    double grad_obj[2];
    /* At unconstrained optimum of min 0.5*x'Hx + c'x:
     * gradient = H*x + c = 0 */
    grad_obj[0] = H[0]*sol.x[0] + H[1]*sol.x[1] + c[0];
    grad_obj[1] = H[2]*sol.x[0] + H[3]*sol.x[1] + c[1];
    printf("    Stationarity residual: ||%.4f, %.4f|| = %.6f\n",
           grad_obj[0], grad_obj[1],
           sqrt(grad_obj[0]*grad_obj[0] + grad_obj[1]*grad_obj[1]));

    rto_qp_solution_free(&sol);
    rto_constraint_set_free(&cons);
    rto_objective_free(&obj);
    rto_ma_free(&ma);

    printf("\n=== Example 3 Complete ===\n");
    return 0;
}
