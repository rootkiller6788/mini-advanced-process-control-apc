/**
 * @file ex02_nlp_reactor.c
 * @brief L6 Canonical Problem: CSTR Reactor Temperature Optimization via NLP-RTO
 *
 * Continuous Stirred Tank Reactor (CSTR) with exothermic reaction A -> B.
 * The RTO layer optimizes reactor temperature and feed rate to maximize
 * profit (product value - energy cost) while staying below the reactor
 * temperature safety limit and meeting conversion targets.
 *
 * This example demonstrates:
 *   L5: NLP solvers (SQP, GRG) for reactor optimization
 *   L6: Canonical reactor temperature control problem
 *   L7: Industrial application (chemical reactor, Fukushima-grade safety)
 *
 * Reaction: A -> B (first-order, Arrhenius kinetics)
 * Rate: r = k0 * exp(-Ea/(R*T)) * C_A
 *
 * Reference: Fogler (2016) Elements of Chemical Reaction Engineering
 *
 * Usage: ./ex02_nlp_reactor
 */

#include "rto_core.h"
#include "rto_solver.h"
#include "rto_objective.h"
#include "rto_steady_state.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Global parameters for the reactor model */
static const double k0  = 1.0e7;   /* pre-exponential factor [1/s] */
static const double Ea  = 80000.0; /* activation energy [J/mol] */
static const double Rg  = 8.314;   /* gas constant [J/(mol*K)] */
static const double V   = 10.0;    /* reactor volume [m^3] */
static const double CA0 = 1000.0;  /* inlet concentration [mol/m^3] */
static const double dH  = -75000.0; /* heat of reaction [J/mol] */
static const double Cp  = 4200.0;  /* heat capacity [J/(kg*K)] */
static const double rho = 1000.0;  /* density [kg/m^3] */
static const double T0  = 298.0;   /* inlet temperature [K] */

/* Product price and energy cost */
static const double product_price = 2.50;  /* $/mol B */
static const double energy_cost   = 0.15;  /* $/MJ */

/*
 * Reactor objective function (to be minimized by NLP solver).
 * Variables: x[0] = T (reactor temperature, K), x[1] = F (feed rate, m^3/s)
 *
 * f(x) = -profit = -(product_revenue - energy_cost - feed_cost)
 *       = -(p_B * F * (CA0 - CA) * M_B - c_E * Q_heat - c_F * F)
 *
 * where: k = k0 * exp(-Ea/(R*T))
 *        CA = CA0 * F / (F + k*V)  (CSTR steady state)
 *        X = 1 - CA/CA0 = k*V/(F + k*V)
 *        Q_heat = F*rho*Cp*(T - T0) - (-dH)*F*(CA0 - CA)
 */
static double reactor_obj(const double *x, void *user_data)
{
    (void)user_data;
    double T_reactor = x[0];
    double F_flow    = x[1];
    double T_feed    = T0;

    /* Arrhenius rate constant */
    double k = k0 * exp(-Ea / (Rg * T_reactor));

    /* CSTR steady-state concentration */
    double CA = CA0 * F_flow / (F_flow + k * V);

    /* Production rate of B [mol/s] */
    double prod_B = F_flow * (CA0 - CA);

    /* Revenue [$/s] */
    double revenue = product_price * prod_B;

    /* Energy cost for heating [$/s] */
    double Q_heat = F_flow * rho * Cp * (T_reactor - T_feed)
                  - dH * F_flow * (CA0 - CA);
    double heating_cost = energy_cost * Q_heat / 1.0e6; /* J to MJ */

    /* Feed cost [$/s] */
    double feed_cost = 0.10 * F_flow * CA0 / 1000.0; /* $/mol */

    /* Total cost */
    double total_cost = heating_cost + feed_cost;

    /* Profit = revenue - cost */
    double profit = revenue - total_cost;

    /* Return negative profit for minimization */
    return -profit;
}

/* Gradient of the reactor objective (finite-difference based) */
static void reactor_grad(const double *x, double *grad, void *user_data)
{
    rto_nlp_finite_diff_grad(reactor_obj, x, 2, grad, 1e-5, user_data);
}

/*
 * Reactor constraints:
 *   g[0]: T_req - T_max <= 0  (safety)
 *   g[1]: X_min - X_conv <= 0  (conversion >= 80%)
 */
static void reactor_con(const double *x, double *c, void *user_data)
{
    (void)user_data;
    double T_reactor = x[0];
    double F_flow    = x[1];

    /* Safety constraint: T <= 550 K */
    c[0] = T_reactor - 550.0;

    /* Conversion constraint: X >= 0.80 */
    double k = k0 * exp(-Ea / (Rg * T_reactor));
    double CA = CA0 * F_flow / (F_flow + k * V);
    double X_conv = 1.0 - CA / CA0;
    c[1] = 0.80 - X_conv;
}

int main(void)
{
    printf("=== RTO CSTR Reactor Optimization ===\n\n");

    RtoNLPProblem nlp;
    double lb[] = {350.0, 0.1};   /* T min 350K, F min 0.1 m^3/s */
    double ub[] = {600.0, 5.0};   /* T max 600K, F max 5.0 m^3/s */

    rto_nlp_init(&nlp, 2, 0, 2, lb, ub,
                  reactor_obj, reactor_grad,
                  reactor_con, NULL, NULL);

    RtoNLPSolution sol;
    rto_nlp_solution_init(&sol, 2, 0, 2, 50);

    /* Start from nominal operating point */
    sol.x[0] = 450.0;  /* 450 K */
    sol.x[1] = 0.5;    /* 0.5 m^3/s */

    printf("Initial point: T=%.1f K, F=%.3f m^3/s\n", sol.x[0], sol.x[1]);
    printf("Initial profit: $%.2f /s\n", -reactor_obj(sol.x, NULL));

    /* Solve with GRG (simpler, more robust) */
    printf("\nRunning GRG optimization...\n");
    int ret = rto_nlp_solve_grg(&nlp, &sol, 200, 1e-4);

    printf("\n=== Results ===\n");
    printf("Status: %s\n", rto_solution_status_name(sol.status));
    printf("Iterations: %d\n", sol.iterations);
    printf("Optimal temperature: %.1f K\n", sol.x[0]);
    printf("Optimal feed rate:   %.3f m^3/s\n", sol.x[1]);
    printf("Optimal profit:      $%.4f /s\n", -sol.objective_value);

    /* Steady-state analysis at operating point */
    printf("\n=== Steady-State Analysis ===" "\n");

    RtoSSVariableStats ss_stats;
    rto_ss_reset_stats(&ss_stats);

    /* Simulate process measurements around optimum */
    double k_opt = k0 * exp(-Ea / (Rg * sol.x[0]));
    double CA_opt = CA0 * sol.x[1] / (sol.x[1] + k_opt * V);
    int i;
    printf("Simulating 50 measurements around optimum...\n");
    for (i = 0; i < 50; i++) {
        double noise = 1.0 * ((double)rand() / RAND_MAX - 0.5);
        rto_ss_update_stats(&ss_stats, CA_opt + noise);
    }
    printf("  CA at optimum: %.2f mol/m^3\n", ss_stats.mean);
    printf("  std dev:       %.4f\n", ss_stats.stddev);
    printf("  R-test ready:  %s\n",
           ss_stats.stddev < 0.02 ? "YES" : "NO");

    /* Economic analysis */
    printf("\n=== Economic Evaluation ===\n");
    double annual_profit = -sol.objective_value * 3600.0 * 24.0 * 350.0;
    printf("  Annual profit (350 days): $%.0f /yr\n", annual_profit);
    printf("  Conversion at optimum: %.1f%%\n",
           100.0 * (1.0 - CA_opt / CA0));

    if (sol.x[0] > 540.0) {
        printf("  WARNING: Reactor approaching safety limit (550 K)!\n");
    }

    printf("\nReactor RTO demonstrates:\n");
    printf("  - NLP-GRG for reactor temperature optimization\n");
    printf("  - Arrhenius kinetic model in economic objective\n");
    printf("  - Safety constraint (Fukushima-grade temperature limit)\n");
    printf("  - Steady-state detection for RTO readiness\n");

    rto_nlp_solution_free(&sol);
    return ret;
}