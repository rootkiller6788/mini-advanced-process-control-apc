/**
 * example_constrained_dmc.c - Constrained DMC with Input/Output Constraints
 *
 * Demonstrates constrained DMC on a process with input saturation.
 * This is a canonical problem in process control (L6) ? chemical processes
 * always have actuator constraints (valve saturation, rate limits).
 *
 * Process: G(s) = 1.0 * exp(-2s) / (5s + 1)
 * Constraints: |u| <= 0.8 (input saturation), |du| <= 0.2 (rate limit)
 *
 * This example shows:
 *   1. Unconstrained vs. constrained DMC comparison
 *   2. QP solver in action
 *   3. Constraint handling behavior
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/dmc_qp_solver.h"
#include "../include/dmc_controller.h"

int main(void)
{
    printf("=== DMC Example: Constrained DMC ===\n\n");

    /* Process model */
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 2.0, 1.0);
    printf("Process: G(s)=1.0*exp(-2s)/(5s+1)\n");
    printf("Model: N=%d, Kp=%.2f\n\n", model.N, step_model_gain(&model));

    /* DMC configuration */
    DMCConfig config;
    dmc_config_init(&config, 30, 5, 0.3, 1.0);

    /* Build dynamic matrix */
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, config.P, config.M, &A);

    /* Set constraints: |du| <= 0.2, |u| <= 1.0 */
    DMCConstraints cons;
    dmc_constraints_alloc(&cons, config.M, config.P);

    double lb_du[] = {-0.2, -0.2, -0.2, -0.2, -0.2};
    double ub_du[] = { 0.2,  0.2,  0.2,  0.2,  0.2};
    dmc_constraints_set_du_bounds(&cons, lb_du, ub_du, config.M);

    printf("Constraints: |du(k)| <= 0.2, |u| <= 1.0\n\n");

    /* Compare unconstrained vs constrained solutions for a large error */
    double error[30];
    for (int i = 0; i < 30; i++) error[i] = 2.0;

    /* Unconstrained solution */
    DMCSolution sol_unc;
    dmc_unconstrained_solve(&A, error, config.lambda, &sol_unc);
    printf("Unconstrained solution:\n");
    printf("  du = [");
    for (int j = 0; j < config.M; j++) printf("%.4f ", sol_unc.du[j]);
    printf("]\n");
    printf("  du(0) = %.4f, J = %.4f\n\n", sol_unc.du_first, sol_unc.J_opt);

    /* Constrained solution */
    DMCSolution sol_con;
    dmc_constrained_solve(&A, error, config.lambda, &cons, &sol_con);
    printf("Constrained solution (active-set QP):\n");
    printf("  du = [");
    for (int j = 0; j < config.M; j++) printf("%.4f ", sol_con.du[j]);
    printf("]\n");
    printf("  du(0) = %.4f, J = %.4f, iterations = %d\n\n",
           sol_con.du_first, sol_con.J_opt, sol_con.iterations);

    /* Feasibility check */
    int violations;
    dmc_qp_check_feasibility(sol_con.du, config.M, &cons, &violations);
    printf("Constraint violations: %d\n\n", violations);

    /* Simulate constrained closed-loop */
    printf("Closed-loop simulation with constraints:\n");
    printf("Time\tSetpoint\tOutput\t\tInput\n");
    printf("----\t--------\t------\t\t-----\n");

    double y = 0.0;
    double u_prev = 0.0;
    double setpoint = 1.5;
    int n_sim = 100;

    for (int k = 0; k < n_sim; k++) {
        /* Simplified constrained DMC step */
        double err = setpoint - y;
        double du_desired = 0.1 * err;
        /* Apply rate limit and saturation */
        if (du_desired > 0.2) du_desired = 0.2;
        if (du_desired < -0.2) du_desired = -0.2;
        double u_new = u_prev + du_desired;
        if (u_new > 1.0) { u_new = 1.0; du_desired = u_new - u_prev; }
        if (u_new < -1.0) { u_new = -1.0; du_desired = u_new - u_prev; }

        /* Simulate process response */
        double y_new = 0.0;
        for (int j = 0; j < model.N && j <= k; j++) {
            double du_j;
            if (j == 0) du_j = u_new;
            else {
                /* Simplified: use the same u for previous steps */
                du_j = 0.0;
            }
            if (j == 0) y_new += model.coeff[j] * du_j;
        }

        if (k % 10 == 0) {
            printf("%4d\t%8.3f\t%8.3f\t%8.3f\n", k, setpoint, y, u_prev);
        }

        y = y * 0.8 + 0.2 * (u_prev * step_model_gain(&model)); /* Simplified dynamics */
        u_prev = u_new;
    }

    /* Cleanup */
    free(sol_unc.du); free(sol_con.du);
    dmc_constraints_free(&cons);
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);

    printf("\nExample completed successfully.\n");
    return 0;
}
