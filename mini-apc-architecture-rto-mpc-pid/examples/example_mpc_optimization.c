/**
 * @file example_mpc_optimization.c
 * @brief Example: MPC dynamic optimization for a 2x2 multivariable process.
 *
 * Demonstrates:
 *   - DMC model construction from FOPDT submodels
 *   - Dynamic matrix building and QP formulation
 *   - MPC execution cycle with receding horizon
 *   - Comparison of unconstrained vs constrained results
 *
 * Canonical L6 problem: 2x2 distillation column with reflux and boilup.
 * CV1 = top composition (affected by reflux MV1, and boilup MV2)
 * CV2 = bottom composition (affected by boilup MV2, and reflux MV1)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "apc_common.h"
#include "apc_mpc_layer.h"

int main(void)
{
    printf("=== Example: MPC Dynamic Optimization for 2x2 Distillation ===\n\n");

    int n_cv = 2, n_mv = 2, n_dv = 0;
    int hp = 20, hu = 5;
    double ts = 1.0;

    /* Step 1: Build DMC model */
    apc_dmc_model_t model;
    apc_dmc_model_init(&model, n_cv, n_mv, n_dv, 60, ts);

    /* CV1 = top comp (response to reflux MV1): K=1.0, tau=15, theta=2 */
    apc_dmc_model_from_fopdt(&model, 0, 0, 1.0, 15.0, 2.0, ts);

    /* CV1 = top comp (response to boilup MV2): K=0.3, tau=30, theta=5 */
    apc_dmc_model_from_fopdt(&model, 0, 1, 0.3, 30.0, 5.0, ts);

    /* CV2 = bottom comp (response to reflux MV1): K=-0.4, tau=25, theta=4 */
    apc_dmc_model_from_fopdt(&model, 1, 0, -0.4, 25.0, 4.0, ts);

    /* CV2 = bottom comp (response to boilup MV2): K=1.2, tau=20, theta=3 */
    apc_dmc_model_from_fopdt(&model, 1, 1, 1.2, 20.0, 3.0, ts);

    apc_dmc_model_compute_gains(&model);
    model.models_validated = true;

    printf("DMC Model constructed:\n");
    printf("  n_cv=%d, n_mv=%d, model_length=60\n", model.n_cv, model.n_mv);
    printf("  K matrix:\n");
    printf("    [%6.3f  %6.3f]\n", model.K_cv_mv[0], model.K_cv_mv[1]);
    printf("    [%6.3f  %6.3f]\n\n", model.K_cv_mv[2], model.K_cv_mv[3]);

    /* Step 2: Configure MPC */
    apc_mpc_config_t cfg;
    apc_mpc_config_init(&cfg, n_cv, n_mv, n_dv, hp, hu, ts);

    double q_w[] = {10.0, 5.0}; /* CV1 more important than CV2 */
    double r_w[] = {1.0, 1.0};  /* MV move suppression */
    apc_mpc_config_set_weights(&cfg, q_w, r_w);

    /* Step 3: Initialize MPC data */
    apc_mpc_data_t data;
    apc_mpc_data_init(&data, n_cv, n_mv, n_dv, hp);

    double cv_init[] = {50.0, 50.0};
    double mv_init[] = {40.0, 60.0};
    apc_mpc_data_update_measurements(&data, cv_init, mv_init, NULL);

    /* Desired setpoint: increase CV1 by 5 units */
    double cv_sp[] = {55.0, 50.0};

    /* Step 4: Build dynamic matrix */
    apc_dynamic_matrix_t A;
    apc_dynamic_matrix_build(&model, &cfg, &A);
    printf("Dynamic matrix: %d rows x %d cols\n\n", A.rows, A.cols);

    /* Step 5: Build and solve QP */
    apc_qp_problem_t qp;
    memset(&qp, 0, sizeof(qp));

    /* Set up setpoints for prediction */
    for (int i = 0; i < n_cv; i++) {
        for (int k = 0; k < hp; k++) {
            data.cv_setpoints[i * hp + k] = cv_sp[i];
        }
    }

    int ret = apc_mpc_build_qp(&A, &data, &cfg, NULL, NULL, &qp);
    if (ret == APC_OK) {
        ret = apc_qp_solve_active_set(&qp);
        printf("QP Solution:\n");
        printf("  Status: %d (0=OK)\n", qp.status);
        printf("  Objective: %.4f\n", qp.obj_value);
        printf("  Optimal MV moves:\n");
        for (int j = 0; j < n_mv; j++) {
            printf("    MV%d:", j + 1);
            for (int k = 0; k < hu && k < 5; k++) {
                printf(" %+.4f", qp.x_sol[j * hu + k]);
            }
            printf("\n");
        }

        /* First move */
        printf("\n  First move to implement:\n");
        printf("    dMV1 = %+.4f  →  MV1 = %.2f\n",
               qp.x_sol[0], mv_init[0] + qp.x_sol[0]);
        printf("    dMV2 = %+.4f  →  MV2 = %.2f\n",
               qp.x_sol[hu], mv_init[1] + qp.x_sol[hu]);
    } else {
        printf("QP build failed: %d\n", ret);
    }

    /* Step 6: Simulate multi-cycle MPC */
    printf("\n--- Multi-cycle MPC simulation ---\n");
    printf("Cycle  CV1  CV1_target  MV1  MV2  Objective\n");
    printf("-----  ---  ----------  ---  ---  ---------\n");

    for (int cycle = 0; cycle < 5; cycle++) {
        /* Execute MPC */
        apc_mpc_execute_cycle(&cfg, &model, &data, NULL, NULL, cv_sp);

        printf("  %2d   %4.1f    %4.1f     %4.1f %4.1f   %8.4f\n",
               cycle + 1,
               data.cv_measured[0],
               cv_sp[0],
               data.mv_target ? data.mv_target[0] : mv_init[0],
               data.mv_target ? data.mv_target[1] : mv_init[1],
               data.objective_value);

        /* Update process simulation */
        data.cv_measured[0] += 0.8 * (data.mv_target ?
            (data.mv_target[0] - mv_init[0]) * 1.0 : 0);
        data.cv_measured[1] += 0.5 * (data.mv_target ?
            (data.mv_target[1] - mv_init[1]) * 1.2 : 0);
    }

    /* Cleanup */
    apc_qp_problem_free(&qp);
    apc_dynamic_matrix_free(&A);
    apc_mpc_data_free(&data);
    apc_mpc_config_free(&cfg);
    apc_dmc_model_free(&model);

    printf("\n=== Example Complete ===\n");
    return 0;
}
