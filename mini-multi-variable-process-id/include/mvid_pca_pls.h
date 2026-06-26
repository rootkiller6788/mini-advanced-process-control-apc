#ifndef MVID_PCA_PLS_H
#define MVID_PCA_PLS_H

/**
 * mvid_pca_pls.h — PCA, PLS, and CCA for Process Identification
 *
 * These multivariate statistical methods are essential for:
 *   1. Data pre-processing (outlier detection, collinearity handling)
 *   2. Dimensionality reduction (latent variable modeling)
 *   3. Soft sensor development (inferential measurements)
 *   4. Process monitoring (fault detection via T² and Q statistics)
 *
 * PCA: Principal Component Analysis
 *   Decomposes X = T P^T + E into scores T and loadings P.
 *   Captures directions of maximum variance.
 *
 * PLS: Partial Least Squares (Projection to Latent Structures)
 *   Decomposes X and Y simultaneously, maximizing covariance between
 *   the latent variables. Superior to PCA+regression for collinear data.
 *
 * CCA: Canonical Correlation Analysis
 *   Finds linear combinations of X and Y with maximum correlation.
 *   Used to detect dynamic relationships between variable groups.
 *
 * References:
 *   - Jolliffe (2002) "Principal Component Analysis", 2nd ed.
 *   - Wold et al. (2001) "PLS-regression: a basic tool of chemometrics"
 *   - Hotelling (1936) "Relations between two sets of variates"
 *   - Qin (2003) "Statistical process monitoring: basics and beyond",
 *     J. Chemometrics, 17(8-9):480-502.
 */

#include "mvid_defs.h"
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L5: PCA — Principal Component Analysis
 * =================================================================== */

/**
 * Compute PCA via SVD of mean-centered data matrix.
 *
 * Steps:
 *   1. Center: X_c = X - mean(X)
 *   2. SVD: X_c = U S V^T
 *   3. Scores: T = U S (first n_comp columns)
 *   4. Loadings: P = V (first n_comp columns)
 *   5. Eigenvalues: lambda = diag(S)^2 / (N-1)
 *
 * Complexity: O(N * n_var * min(N, n_var))
 */
MVIDStatus mvid_pca_compute(const double *X, int N, int n_var,
                             int n_comp, MVIDPCA *result);

/**
 * Determine number of components by cumulative variance threshold.
 *
 * n_comp = argmin_k { sum_{i=1}^k lambda_i / sum_{i=1}^p lambda_i >= threshold }
 */
MVIDStatus mvid_pca_select_components(const double *eigenvalues, int n_var,
                                       double threshold, int *n_comp);

/**
 * Compute Hotelling T² statistic for each observation.
 *
 * T²(k) = sum_{i=1}^{n_comp} t_{ki}^2 / lambda_i
 *
 * Control limit (95%):
 *   T²_limit = n_comp*(N-1)*(N+1) / (N*(N-n_comp)) * F_{alpha}(n_comp, N-n_comp)
 */
MVIDStatus mvid_pca_compute_t2(const MVIDPCA *pca,
                                double *T2, double *T2_limit);

/**
 * Compute Q statistic (Squared Prediction Error / SPE).
 *
 * Q(k) = || x_k - P t_k ||^2 = || (I - P P^T) x_k ||^2
 *
 * Control limit (95% approx, Jackson-Mudholkar):
 *   Q_alpha = theta_1 * [ 1 + c_alpha * sqrt(2*theta_2*h_0^2)/theta_1
 *                        + theta_2*h_0*(h_0-1)/theta_1^2 ]^(1/h_0)
 */
MVIDStatus mvid_pca_compute_q(const MVIDPCA *pca,
                               double *Q, double *Q_limit);

/**
 * Reconstruct data from PCA scores and loadings.
 * X_rec = T P^T + mean(X)
 */
MVIDStatus mvid_pca_reconstruct(const MVIDPCA *pca,
                                 const double *mean_x,
                                 double *X_rec);

/**
 * Contribution plot for fault diagnosis.
 *
 * For each variable j, its contribution to T² at sample k:
 *   contrib_T2(k,j) = sum_i t_{ki} * p_{ji} / lambda_i
 */
MVIDStatus mvid_pca_contribution_t2(const MVIDPCA *pca, int k,
                                     double *contrib);

MVIDStatus mvid_pca_alloc(MVIDPCA *pca, int N, int n_var, int n_comp);
void       mvid_pca_free(MVIDPCA *pca);

/* ===================================================================
 * L5: PLS — Partial Least Squares Regression
 * =================================================================== */

/**
 * NIPALS algorithm for PLS regression.
 *
 * For each latent variable a = 1..n_comp:
 *   1. Initialize u = column of Y
 *   2. w = X^T u / (u^T u),  w = w / ||w||
 *   3. t = X w
 *   4. q = Y^T t / (t^T t),  q = q / ||q||
 *   5. u = Y q
 *   6. Repeat 2-5 until convergence
 *   7. p = X^T t / (t^T t)
 *   8. b = u^T t / (t^T t)
 *   9. X = X - t p^T,  Y = Y - b t q^T
 *
 * Complexity: O(N * n_comp * (n_x + n_y))
 *
 * Ref: Wold (1975) "Soft modeling by latent variables"
 */
MVIDStatus mvid_pls_nipals(const double *X, int N, int n_x,
                            const double *Y, int n_y,
                            int n_comp, double tol,
                            MVIDPLS *result);

/**
 * SIMPLS algorithm — faster PLS variant.
 *
 * Computes all weights and loadings via SVD of covariance matrix
 * instead of iterative deflation.
 *
 * Ref: de Jong (1993) "SIMPLS: an alternative approach to partial
 *      least squares regression", Chemometrics Intell. Lab. Syst.
 */
MVIDStatus mvid_pls_simpls(const double *X, int N, int n_x,
                            const double *Y, int n_y,
                            int n_comp, MVIDPLS *result);

/**
 * Predict Y from X using PLS model.
 *
 * y_pred = X * beta
 * where beta = W (P^T W)^{-1} Q^T
 */
MVIDStatus mvid_pls_predict(const MVIDPLS *pls,
                             const double *X_new, int N_new,
                             double *Y_pred);

/**
 * Cross-validation for PLS component selection.
 *
 * Uses k-fold CV to compute Q² (predicted variance):
 *   Q²(h) = 1 - PRESS(h) / RSS(h-1)
 *
 * Select n_comp where Q² is maximized or levels off.
 */
MVIDStatus mvid_pls_cross_validate(const double *X, int N, int n_x,
                                    const double *Y, int n_y,
                                    int n_comp_max, int k_folds,
                                    double *q2, double *r2y);

MVIDStatus mvid_pls_alloc(MVIDPLS *pls, int N, int n_x, int n_y, int n_comp);
void       mvid_pls_free(MVIDPLS *pls);

/* ===================================================================
 * L5: CCA — Canonical Correlation Analysis
 * =================================================================== */

/**
 * Compute CCA between two data matrices X (nx x N) and Y (ny x N).
 *
 * Algorithm:
 *   1. Mean-center X and Y
 *   2. Compute covariance matrices: C_xx, C_yy, C_xy
 *   3. Solve generalized eigenvalue problem:
 *      C_xy C_yy^{-1} C_yx a = lambda^2 C_xx a
 *   4. Canonical vectors: A from eigenvectors of above
 *   5. Canonical variates: b = C_yy^{-1} C_yx a / lambda
 *
 * Complexity: O(N (nx^2 + ny^2) + nx^3 + ny^3)
 */
MVIDStatus mvid_cca_compute(const double *X, int nx,
                             const double *Y, int ny,
                             int N, int n_comp,
                             MVIDCCA *result);

/**
 * Compute canonical correlations from data matrices using SVD.
 *
 * Num stable: K = C_xx^{-1/2} C_xy C_yy^{-1/2} = U S V^T
 * Then canonical correlations = diag(S)
 * A = C_xx^{-1/2} U,  B = C_yy^{-1/2} V
 */
MVIDStatus mvid_cca_via_svd(const double *X, int N, int nx,
                             const double *Y, int ny,
                             int n_comp, MVIDCCA *result);

MVIDStatus mvid_cca_alloc(MVIDCCA *cca, int N, int nx, int ny, int n_comp);
void       mvid_cca_free(MVIDCCA *cca);

/* ===================================================================
 * L3: Statistical utilities for multivariate data
 * =================================================================== */

/**
 * Compute mean vector of a data matrix (column-major, n_var x N).
 */
MVIDStatus mvid_mean_vector(const double *X, int N, int n_var, double *mean);

/**
 * Mean-center a data matrix in place.
 */
MVIDStatus mvid_mean_center(double *X, int N, int n_var);

/**
 * Compute covariance matrix S = X_c^T X_c / (N-1).
 */
MVIDStatus mvid_covariance_matrix(const double *X, int N, int n_var,
                                   double *S);

/**
 * Compute cross-covariance C_xy = X_c^T Y_c / (N-1).
 */
MVIDStatus mvid_cross_covariance(const double *X, const double *Y,
                                  int N, int nx, int ny,
                                  double *C_xy);

/**
 * Standardize (auto-scale) data: x_std = (x - mean) / std.
 */
MVIDStatus mvid_auto_scale(double *X, int N, int n_var);

#ifdef __cplusplus
}
#endif
#endif /* MVID_PCA_PLS_H */
