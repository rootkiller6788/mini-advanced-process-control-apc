/**
 * example_arx_id.c - MIMO ARX Identification Demo
 *
 * Demonstrates:
 *   1. Generate synthetic MIMO data from a known system
 *   2. Identify ARX model via least squares and IV4
 *   3. Compare LS vs IV estimates
 *   4. Validate on fresh data
 *
 * This mirrors an industrial step-test identification workflow.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/mvid_defs.h"
#include "../include/mvid_mimo_arx.h"
#include "../include/mvid_validation.h"

int main(void) {
    printf("=== MIMO ARX Identification Example ===\n\n");

    /* Step 1: Generate synthetic data from a 2x2 system */
    int N = 600, ny = 2, nu = 2;
    MVIDDataset data;
    mvid_dataset_alloc(&data, N, ny, nu, "example");

    printf("Generating synthetic MIMO data (N=%d, ny=%d, nu=%d)...\n", N, ny, nu);

    /* True system (coupled 2x2):
     * y1(k) = 0.7*y1(k-1) + 0.2*y2(k-1) + 1.0*u1(k-1) + 0.1*u2(k-1)
     * y2(k) = 0.1*y1(k-1) + 0.8*y2(k-1) + 0.2*u1(k-1) + 0.8*u2(k-1) */
    for (int k = 1; k < N; k++) {
        /* PRBS-like excitation */
        data.u[k][0] = (k % 23 < 12) ? 1.0 : -1.0;
        data.u[k][1] = (k % 37 < 19) ? 1.0 : -1.0;
        data.y[k][0] = 0.7*data.y[k-1][0] + 0.2*data.y[k-1][1]
                     + 1.0*data.u[k-1][0] + 0.1*data.u[k-1][1]
                     + 0.02 * ((k*117)%1000 - 500)/500.0; /* Noise */
        data.y[k][1] = 0.1*data.y[k-1][0] + 0.8*data.y[k-1][1]
                     + 0.2*data.u[k-1][0] + 0.8*data.u[k-1][1]
                     + 0.02 * ((k*337)%1000 - 500)/500.0;
    }

    /* Step 2: Split data */
    MVIDDataset est, valid;
    mvid_dataset_split(&data, 0.7, &est, &valid);
    printf("Estimation set: %d samples, Validation set: %d samples\n", est.N, valid.N);

    /* Step 3: LS-ARX identification */
    printf("\n--- LS-ARX Identification ---\n");
    MVIDARX model_ls;
    MVIDStatus stat = mvid_arx_identify(&est, 1, 1, 1, &model_ls);
    if (stat != MVID_OK) {
        printf("LS-ARX failed with code %d\n", stat);
        return 1;
    }
    printf("LS-ARX: na=%d nb=%d nk=%d\n", model_ls.na, model_ls.nb, model_ls.nk);
    printf("  A1[0]: %+.3f (true: -0.7)\n", model_ls.A[0]);
    printf("  B1[0]: %+.3f (true: +1.0)\n", model_ls.B[0]);
    printf("  Fit: %.1f%%\n", model_ls.fit);

    /* Step 4: IV4 identification */
    printf("\n--- IV4 Instrumental Variable ---\n");
    MVIDARX model_iv;
    stat = mvid_iv4_identify(&est, 1, 1, 1, &model_iv);
    if (stat != MVID_OK) {
        printf("IV4 failed with code %d\n", stat);
    } else {
        printf("IV4-ARX: na=%d nb=%d nk=%d\n", model_iv.na, model_iv.nb, model_iv.nk);
        printf("  A1[0]: %+.3f\n", model_iv.A[0]);
        printf("  B1[0]: %+.3f\n", model_iv.B[0]);
        printf("  Fit: %.1f%%\n", model_iv.fit);
    }

    /* Step 5: Validation */
    printf("\n--- Validation ---\n");
    double *y_pred = (double *)malloc((size_t)valid.N * (size_t)valid.ny * sizeof(double));

    /* Build prediction using LS model */
    for (int k = 1; k < valid.N; k++) {
        y_pred[k*ny+0] = -model_ls.A[0]*valid.y[k-1][0] + model_ls.B[0]*valid.u[k-1][0];
        y_pred[k*ny+1] = -model_ls.A[0]*valid.y[k-1][1] + model_ls.B[0]*valid.u[k-1][1];
    }

    MVIDValidation v;
    double *y_flat = (double *)malloc((size_t)valid.N * (size_t)valid.ny * sizeof(double));
    double *u_flat = (double *)malloc((size_t)valid.N * (size_t)valid.nu * sizeof(double));
    for (int k = 0; k < valid.N; k++) {
        y_flat[k*ny+0] = valid.y[k][0]; y_flat[k*ny+1] = valid.y[k][1];
        u_flat[k*nu+0] = valid.u[k][0]; u_flat[k*nu+1] = valid.u[k][1];
    }
    mvid_compute_validation(y_flat, y_pred, u_flat,
                             valid.N, valid.ny, valid.nu, 4, &v);
    printf("  NRMSE Fit: %.2f%%\n", v.fit_nrmse);
    printf("  RMSE: %.4f\n", v.rmse);
    printf("  R-squared: %.4f\n", v.r_squared);
    printf("  AIC: %.2f, BIC: %.2f\n", v.aic, v.bic);

    /* Cleanup */
    free(y_pred); free(y_flat); free(u_flat);
    mvid_arx_free(&model_ls); mvid_arx_free(&model_iv);
    mvid_dataset_free(&est); mvid_dataset_free(&valid);
    mvid_dataset_free(&data);

    printf("\n=== Example completed successfully ===\n");
    return 0;
}