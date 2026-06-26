/**
 * example_pca_pls.c - PCA/PLS for Soft Sensor & Process Monitoring
 *
 * Demonstrates:
 *   1. PCA for dimensionality reduction and T2/SPE monitoring
 *   2. PLS for soft sensor (inferential measurement) development
 *   3. CCA for detecting dynamic relationships
 *
 * Industrial scenario: predict product quality (Y) from process
 * measurements (X) using a PLS model when lab analysis is delayed.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/mvid_defs.h"
#include "../include/mvid_pca_pls.h"

#define MVID_IDX(i,j,ld) ((size_t)(i)+(size_t)(ld)*(size_t)(j))

int main(void) {
    printf("=== PCA/PLS Soft Sensor & Monitoring Example ===\n\n");

    int N = 200, n_x = 5, n_y = 2;
    double *X = mvid_matrix_alloc(N, n_x);
    double *Y = mvid_matrix_alloc(N, n_y);

    /* Simulate process: X = process variables (temps, pressures, flows, etc.)
     * Y = quality variables (purity, viscosity, etc.) */
    printf("Generating process data: %d samples, %d process vars, %d quality vars\n", N, n_x, n_y);
    for (int k = 0; k < N; k++) {
        double t = (double)k * 0.1;
        X[MVID_IDX(k,0,N)] = 100.0 + 5.0*sin(t)   + 1.0*((k*137)%1000-500)/500.0;
        X[MVID_IDX(k,1,N)] = 50.0  + 3.0*cos(2*t)  + 0.8*((k*257)%1000-500)/500.0;
        X[MVID_IDX(k,2,N)] = X[MVID_IDX(k,0,N)] * 0.3 + X[MVID_IDX(k,1,N)] * 0.5
                           + 0.5*((k*73)%1000-500)/500.0;
        X[MVID_IDX(k,3,N)] = 30.0 + 1.0*sin(t+1.0);
        X[MVID_IDX(k,4,N)] = X[MVID_IDX(k,3,N)] + 0.3*((k*193)%1000-500)/500.0;

        /* Y depends on X through latent structure */
        Y[MVID_IDX(k,0,N)] = 0.4*X[MVID_IDX(k,0,N)] + 0.6*X[MVID_IDX(k,1,N)]
                           - 0.2*X[MVID_IDX(k,2,N)] + 0.1*((k*313)%1000-500)/500.0;
        Y[MVID_IDX(k,1,N)] = 0.3*X[MVID_IDX(k,0,N)] - 0.4*X[MVID_IDX(k,1,N)]
                           + 0.5*X[MVID_IDX(k,2,N)] + 0.1*((k*433)%1000-500)/500.0;
    }

    /* --- PCA for monitoring --- */
    printf("\n--- PCA Process Monitoring ---\n");
    MVIDPCA pca;
    mvid_pca_compute(X, N, n_x, 3, &pca);
    printf("Components: %d\n", pca.n_comp);
    printf("Variance explained by PC1: %.1f%%\n", pca.var_explained);
    printf("Eigenvalues: %.4f %.4f %.4f\n",
           pca.eigenvalues[0], pca.eigenvalues[1], pca.eigenvalues[2]);

    /* T2 and Q statistics */
    double *T2 = (double *)malloc((size_t)N * sizeof(double));
    double T2_limit;
    mvid_pca_compute_t2(&pca, T2, &T2_limit);
    int t2_alarms = 0;
    for (int k = 0; k < N; k++)
        if (T2[k] > T2_limit) t2_alarms++;
    printf("T2 limit: %.2f, alarms: %d/%d (%.1f%%)\n",
           T2_limit, t2_alarms, N, 100.0*(double)t2_alarms/(double)N);

    double *Q = (double *)malloc((size_t)N * sizeof(double));
    double Q_limit;
    mvid_pca_compute_q(&pca, Q, &Q_limit);
    int q_alarms = 0;
    for (int k = 0; k < N; k++)
        if (Q[k] > Q_limit) q_alarms++;
    printf("Q limit: %.4f, alarms: %d/%d (%.1f%%)\n",
           Q_limit, q_alarms, N, 100.0*(double)q_alarms/(double)N);

    mvid_pca_free(&pca);

    /* --- PLS soft sensor --- */
    printf("\n--- PLS Soft Sensor ---\n");
    MVIDPLS pls;
    mvid_pls_nipals(X, N, n_x, Y, n_y, 2, 1e-10, &pls);
    printf("PLS components: %d\n", pls.n_comp);

    /* Predict Y on training data */
    double *Y_pred = mvid_matrix_alloc(N, n_y);
    mvid_pls_predict(&pls, X, N, Y_pred);

    /* Compute R2 */
    double ss_res = 0.0, ss_tot = 0.0;
    double ymean[2] = {0};
    for (int k = 0; k < N; k++) {
        ymean[0] += Y[MVID_IDX(k,0,N)]; ymean[1] += Y[MVID_IDX(k,1,N)];
    }
    ymean[0] /= N; ymean[1] /= N;
    for (int k = 0; k < N; k++) {
        ss_res += (Y[MVID_IDX(k,0,N)]-Y_pred[MVID_IDX(k,0,N)]) *
                  (Y[MVID_IDX(k,0,N)]-Y_pred[MVID_IDX(k,0,N)]);
        ss_res += (Y[MVID_IDX(k,1,N)]-Y_pred[MVID_IDX(k,1,N)]) *
                  (Y[MVID_IDX(k,1,N)]-Y_pred[MVID_IDX(k,1,N)]);
        ss_tot += (Y[MVID_IDX(k,0,N)]-ymean[0])*(Y[MVID_IDX(k,0,N)]-ymean[0]);
        ss_tot += (Y[MVID_IDX(k,1,N)]-ymean[1])*(Y[MVID_IDX(k,1,N)]-ymean[1]);
    }
    double r2 = (ss_tot > 1e-10) ? 1.0 - ss_res / ss_tot : 0.0;
    printf("PLS R-squared (training): %.4f\n", r2);

    /* Cross-validation */
    double q2, r2y_cv;
    mvid_pls_cross_validate(X, N, n_x, Y, n_y, 2, 7, &q2, &r2y_cv);
    printf("Q2 (cross-validated): %.4f\n", q2);
    printf("R2Y (cumulative): %.4f\n", r2y_cv);

    mvid_pls_free(&pls);
    mvid_matrix_free(Y_pred);

    /* --- CCA: Relationship between X and Y --- */
    printf("\n--- CCA: Canonical Correlation ---\n");
    MVIDCCA cca;
    mvid_cca_via_svd(X, N, n_x, Y, n_y, 2, &cca);
    printf("Canonical correlations: %.4f %.4f\n",
           cca.canon_corr[0], cca.canon_corr[1]);
    mvid_cca_free(&cca);

    free(T2); free(Q);
    mvid_matrix_free(X); mvid_matrix_free(Y);

    printf("\n=== PCA/PLS Example completed ===\n");
    return 0;
}