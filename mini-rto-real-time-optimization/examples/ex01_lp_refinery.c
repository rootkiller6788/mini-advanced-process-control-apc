/**
 * @file ex01_lp_refinery.c
 * @brief L6 Canonical Problem: Refinery Blend Optimization via LP-RTO
 *
 * A refinery operates a crude distillation unit that produces
 * naphtha, kerosene, diesel, and fuel oil. The RTO layer computes
 * optimal cut-point temperatures to maximize profit while respecting
 * product specifications (sulfur, flash point, cetane number) and
 * market demand constraints.
 *
 * This example demonstrates:
 *   L5: LP Simplex solver for RTO blend optimization
 *   L6: Canonical refinery blending problem
 *   L7: Industrial application (crude oil refining, Detroit fuel spec)
 *
 * Reference: Edgar, Himmelblau, Lasdon (2001) - Optimization of Chemical Processes
 *
 * Usage: ./ex01_lp_refinery
 */

#include "rto_core.h"
#include "rto_objective.h"
#include "rto_solver.h"
#include "rto_constraint.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void)
{
    printf("=== RTO Refinery Blending Optimization ===\n\n");

    /* Decision variables:
     * x[0] = naphtha cut-point delta (C)
     * x[1] = kerosene cut-point delta (C)
     * x[2] = diesel cut-point delta (C)
     * x[3] = vacuum resid recycle (ton/h)
     */

    int n_vars = 4;
    int n_cons = 7;

    /* Maximize profit = revenue - cost
     * Profit coefficients: naphtha $80/ton, kerosene $95/ton,
     * diesel $90/ton, fuel oil $65/ton, minus energy cost */
    double c[] = {
         80.0 * 0.15,  /* naphtha revenue sensitivity */
         95.0 * 0.12,  /* kerosene revenue sensitivity */
         90.0 * 0.10,  /* diesel revenue sensitivity */
        -50.0 * 0.50   /* resid recycle cost */
    };
    double A[] = {
        /* Row 0: total distillate ≤ 500 ton/h */
        0.15, 0.12, 0.10, 0.25,
        /* Row 1: naphtha sulfur ≤ 50 ppm spec */
        0.60, -0.01, -0.01, 0.0,
        /* Row 2: kerosene flash point ≥ 38C (≥ constraint) */
        -0.2, -0.5, 0.0, 0.0,
        /* Row 3: diesel cetane ≥ 45 */
        -0.1, 0.1, -0.4, 0.0,
        /* Row 4: fuel oil viscosity ≤ 380 cSt */
        0.05, 0.05, 0.15, -0.3,
        /* Row 5: energy consumption ≤ 200 MW */
        2.0, 1.8, 1.5, 3.0,
        /* Row 6: hydrogen balance */
        0.3, 0.2, 0.1, -0.5
    };
    double b[]    = {500.0, 45.0, -38.0, -45.0, 350.0, 200.0, 0.0};
    char sense[]  = {'L', 'L', 'G', 'G', 'L', 'L', 'L'};
    double lb[]   = {0.0, 0.0, 0.0, 0.0};
    double ub[]   = {50.0, 50.0, 50.0, 20.0};

    RtoLPProblem lp;
    rto_lp_init(&lp, n_vars, n_cons, c, A, b, sense, lb, ub);
    lp.is_maximization = 1;

    RtoLPSolution sol;
    rto_lp_solution_init(&sol, n_vars, n_cons);

    printf("Solving 4-variable refinery blend LP (max profit)...\n");
    int ret = rto_lp_solve(&lp, &sol, 500);

    printf("\n=== Results ===\n");
    printf("Status: %s\n", rto_solution_status_name(sol.status));
    printf("Iterations: %d\n", sol.iterations);
    printf("\nOptimal cut-point deltas:\n");
    printf("  Naphtha cut:  %8.2f C\n", sol.x[0]);
    printf("  Kerosene cut: %8.2f C\n", sol.x[1]);
    printf("  Diesel cut:   %8.2f C\n", sol.x[2]);
    printf("  Resid recycle: %7.2f ton/h\n", sol.x[3]);

    if (ret == 0) {
        printf("\nEconomic Analysis:\n");

        /* Compute economic margin */
        RtoObjective obj;
        rto_objective_init(&obj, RTO_OBJ_MARGIN, n_vars, n_vars, 0);
        int i;
        for (i = 0; i < n_vars; i++) {
            rto_objective_add_linear(&obj, i,
                (lp.is_maximization ? c[i] : -c[i]),
                "product");
        }
        double J = rto_eval_linear_objective(&obj, sol.x);
        double base[] = {0.0, 0.0, 0.0, 0.0};
        double J_base = rto_eval_linear_objective(&obj, base);

        printf("  Baseline margin:   $%10.2f /h\n", J_base);
        printf("  Optimized margin:  $%10.2f /h\n", J);
        printf("  Improvement:       $%10.2f /h\n", J - J_base);
        printf("  Annual benefit:    $%10.0f /yr (8000 hrs)\n",
               (J - J_base) * 8000.0);

        /* NPV analysis */
        double npv = rto_npv_benefit(500000.0, (J - J_base) * 8000.0,
                                      0.10, 5);
        printf("  NPV (5yr, 10%%):    $%10.0f\n", npv);

        /* Constraint economics */
        printf("\nConstraint Analysis:\n");
        printf("  Shadow prices (economic value of relaxing):\n");
        const char *con_names[] = {
            "Total distillate cap",
            "Naphtha sulfur spec",
            "Kerosene flash point",
            "Diesel cetane",
            "Fuel oil viscosity",
            "Energy consumption",
            "Hydrogen balance"
        };
        for (i = 0; i < n_cons; i++) {
            if (fabs(sol.lambda[i]) > 1e-4) {
                printf("  %-30s  $%7.2f /unit\n",
                       con_names[i], fabs(sol.lambda[i]));
            }
        }

        rto_objective_free(&obj);
    }

    printf("\nRefinery RTO demonstrates:\n");
    printf("  - LP for cut-point optimization (ISA-95 Level 4)\n");
    printf("  - Constraint shadow pricing for economic decisions\n");
    printf("  - Detroit fuel grade compliance (sulfur, flash, cetane)\n");
    printf("  - Annualized benefit NPV analysis\n");

    rto_lp_solution_free(&sol);
    return ret;
}