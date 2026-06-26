/**
 * example_subspace_id.c - Subspace Identification for Distillation Column
 *
 * Demonstrates:
 *   1. Simulate a 2x2 distillation column model (Wood-Berry type)
 *   2. Identify state-space model via N4SID subspace algorithm
 *   3. Analyze identified model (poles, DC gain, RGA)
 *   4. Compare true vs identified frequency response
 *
 * This represents a typical industrial model identification workflow
 * for APC (Advanced Process Control) projects.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/mvid_defs.h"
#include "../include/mvid_subspace.h"
#include "../include/mvid_validation.h"

#define MVID_IDX(i,j,ld) ((size_t)(i)+(size_t)(ld)*(size_t)(j))

int main(void) {
    printf("=== Subspace Identification: Distillation Column ===\n\n");

    /* Step 1: Create a 2x2 process model (simplified Wood-Berry column) */
    int n_true = 4; /* 4th-order truth model */
    int ny = 2, nu = 2;

    /* Discrete-time state-space at Ts=1 min */
    MVIDStateSpace true_model;
    mvid_ss_alloc(&true_model, n_true, ny, nu);
    true_model.Ts = 1.0;

    /* A matrix (stable dynamics) */
    double a_diag[] = {0.75, 0.65, 0.55, 0.45};
    for (int i = 0; i < n_true; i++)
        true_model.A[MVID_IDX(i,i,n_true)] = a_diag[i];
    true_model.A[MVID_IDX(0,1,n_true)] = 0.05;
    true_model.A[MVID_IDX(1,0,n_true)] = 0.03;

    /* B matrix */
    true_model.B[MVID_IDX(0,0,n_true)] = 0.5;  true_model.B[MVID_IDX(0,1,n_true)] = -0.3;
    true_model.B[MVID_IDX(1,0,n_true)] = 0.2;  true_model.B[MVID_IDX(1,1,n_true)] = 0.4;
    true_model.B[MVID_IDX(2,0,n_true)] = -0.1; true_model.B[MVID_IDX(2,1,n_true)] = 0.15;
    true_model.B[MVID_IDX(3,0,n_true)] = 0.05; true_model.B[MVID_IDX(3,1,n_true)] = -0.05;

    /* C matrix */
    true_model.C[MVID_IDX(0,0,ny)] = 1.0; true_model.C[MVID_IDX(0,1,ny)] = 0.5;
    true_model.C[MVID_IDX(0,2,ny)] = 0.0; true_model.C[MVID_IDX(0,3,ny)] = 0.0;
    true_model.C[MVID_IDX(1,0,ny)] = 0.0; true_model.C[MVID_IDX(1,1,ny)] = 0.0;
    true_model.C[MVID_IDX(1,2,ny)] = 1.0; true_model.C[MVID_IDX(1,3,ny)] = 0.3;

    /* D matrix (direct feedthrough) */
    true_model.D[MVID_IDX(0,0,ny)] = 0.02; true_model.D[MVID_IDX(0,1,ny)] = -0.01;
    true_model.D[MVID_IDX(1,0,ny)] = 0.01; true_model.D[MVID_IDX(1,1,ny)] = 0.03;

    printf("True model: %d states, %d outputs, %d inputs\n", n_true, ny, nu);
    printf("Poles:");
    double preal[4], pimag[4];
    mvid_ss_poles(&true_model, preal, pimag);
    for (int i = 0; i < n_true; i++)
        printf(" %.3f", preal[i]);
    printf("\n");

    /* Step 2: Generate excitation and simulation data */
    int N = 800;
    MVIDExcitation exc;
    mvid_excitation_alloc(&exc, N);
    exc.amplitude = 1.0;
    exc.type = MVID_EXCIT_PRBS;
    exc.reg_order = 8;
    exc.clock_period = 2.0;
    exc.Ts = 1.0;
    mvid_generate_excitation(&exc);

    MVIDDataset data;
    mvid_dataset_alloc(&data, N, ny, nu, "column_data");
    data.Ts = 1.0;

    /* Replicate excitation for both inputs */
    for (int k = 0; k < N; k++) {
        data.u[k][0] = (k % 31 < 16) ? 1.0 : -1.0;
        data.u[k][1] = (k % 47 < 24) ? 1.0 : -1.0;
    }

    mvid_simulate_system(&true_model, &exc, 40.0, &data);

    printf("Generated %d samples with PRBS excitation (SNR=40dB)\n", N);

    /* Step 3: Subspace identification */
    printf("\n--- N4SID Subspace Identification ---\n");
    MVIDSubspaceConfig cfg;
    cfg.algorithm = MVID_SUBSPACE_N4SID;
    cfg.i = 15; cfg.n_max = 6; cfg.use_W = 1;
    cfg.use_k = 0; cfg.sv_threshold = 0.01; cfg.max_iter = 100;

    MVIDStateSpace identified;
    MVIDStatus stat = mvid_n4sid(&data, &cfg, &identified);
    if (stat != MVID_OK) {
        printf("N4SID failed with status %d\n", stat);
        return 1;
    }
    printf("Identified model: %d states\n", identified.n);

    /* Step 4: Validate identified model */
    printf("\n--- Model Validation ---\n");
    /* Simulate identified model on test data */
    double *y_pred = (double *)malloc((size_t)N * (size_t)ny * sizeof(double));
    double *u_flat = (double *)malloc((size_t)N * (size_t)nu * sizeof(double));
    for (int k = 0; k < N; k++) {
        u_flat[k*nu+0] = data.u[k][0];
        u_flat[k*nu+1] = data.u[k][1];
    }
    mvid_ss_simulate(&identified, u_flat, N, y_pred, NULL);

    double *y_flat = (double *)malloc((size_t)N * (size_t)ny * sizeof(double));
    for (int k = 0; k < N; k++) {
        y_flat[k*ny+0] = data.y[k][0];
        y_flat[k*ny+1] = data.y[k][1];
    }

    MVIDValidation valid;
    mvid_compute_validation(y_flat, y_pred, u_flat, N, ny, nu,
                             identified.n*(ny+nu), &valid);
    printf("  NRMSE Fit: %.2f%%\n", valid.fit_nrmse);
    printf("  RMSE: %.4f, MAE: %.4f\n", valid.rmse, valid.mae);
    printf("  R-squared: %.4f, VAF: %.2f%%\n", valid.r_squared, valid.vaf);
    printf("  AIC: %.2f, BIC: %.2f\n", valid.aic, valid.bic);

    /* Step 5: RGA analysis of identified DC gain */
    printf("\n--- RGA Analysis (DC gain) ---\n");
    double *dc_gain = mvid_matrix_alloc(ny, nu);
    mvid_ss_dc_gain(&identified, dc_gain);

    MVIDRGA rga;
    mvid_compute_rga(dc_gain, ny, nu, &rga);
    printf("  K(DC) = [%.3f %.3f; %.3f %.3f]\n",
           dc_gain[MVID_IDX(0,0,ny)], dc_gain[MVID_IDX(0,1,ny)],
           dc_gain[MVID_IDX(1,0,ny)], dc_gain[MVID_IDX(1,1,ny)]);
    printf("  RGA   = [%.3f %.3f; %.3f %.3f]\n",
           rga.rga[MVID_IDX(0,0,ny)], rga.rga[MVID_IDX(0,1,ny)],
           rga.rga[MVID_IDX(1,0,ny)], rga.rga[MVID_IDX(1,1,ny)]);
    printf("  Condition number: %.2f\n", rga.cond_number);

    int pair[2];
    mvid_rga_pairing(&rga, pair);
    printf("  Recommended pairing: u1->y%d, u2->y%d\n", pair[0]+1, pair[1]+1);

    /* Step 6: Stability check */
    printf("\n--- Stability Analysis ---\n");
    printf("  Identified model stable: %s\n",
           mvid_ss_is_stable(&identified) ? "YES" : "NO");
    double poles_id[8];
    mvid_ss_poles(&identified, poles_id, pimag);
    printf("  Poles: ");
    for (int i = 0; i < identified.n && i < 8; i++)
        printf("%.3f ", poles_id[i]);
    printf("\n");

    /* Cleanup */
    free(y_pred); free(u_flat); free(y_flat);
    mvid_matrix_free(dc_gain);
    mvid_rga_free(&rga);
    mvid_ss_free(&true_model);
    mvid_ss_free(&identified);
    mvid_dataset_free(&data);
    mvid_excitation_free(&exc);

    printf("\n=== Subspace ID Example completed successfully ===\n");
    return 0;
}