#ifndef MVID_PRED_ERROR_H
#define MVID_PRED_ERROR_H

/**
 * mvid_pred_error.h — Prediction Error Methods (PEM) for MIMO Identification
 *
 * PEM estimates model parameters by minimizing the prediction error:
 *
 *   V_N(theta) = 1/N sum_{k=1}^N e(k,theta)^T Lambda^{-1} e(k,theta)
 *
 * where e(k,theta) = y(k) - y_hat(k|k-1, theta) is the one-step-ahead
 * prediction error and Lambda is the noise covariance.
 *
 * Model structures supported:
 *   ARX:     A(q) y = B(q) u + e
 *   ARMAX:   A(q) y = B(q) u + C(q) e
 *   OE:      y = B(q)/F(q) u + e
 *   BJ:      y = B(q)/F(q) u + C(q)/D(q) e
 *
 * Optimization: Gauss-Newton (Levenberg-Marquardt for robustness).
 *
 * References:
 *   - Ljung (1999) "System Identification: Theory for the User", Ch.7, 10.
 *   - Nocedal & Wright (2006) "Numerical Optimization", Ch.10.
 */

#include "mvid_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L5: MIMO PEM estimation with Gauss-Newton optimization
 * =================================================================== */

/**
 * Estimate MIMO ARX model via linear least squares.
 *
 * The ARX predictor is linear in parameters:
 *   y_hat(k|theta) = -sum_{i=1}^{na} A_i y(k-i) + sum_{j=1}^{nb} B_j u(k-j-nk+1)
 *
 * This reduces to multiple linear regressions (one per output).
 *
 * Complexity: O(na*ny^2 + nb*ny*nu) per regression, O(N*(na*ny+nb*nu)^2) total.
 */
MVIDStatus mvid_arx_identify(const MVIDDataset *data,
                              int na, int nb, int nk,
                              MVIDARX *model);

/**
 * Estimate MIMO ARMAX model via prediction error method.
 *
 * Since ARMAX is nonlinear in C-parameters, Gauss-Newton iteration is used.
 * Initial ARX estimate provides starting values.
 *
 * Gradient computation via filtering operations on prediction errors.
 */
MVIDStatus mvid_armax_identify(const MVIDDataset *data,
                                const MVIDPEMConfig *cfg,
                                MVIDARMAX *model);

/**
 * Estimate MIMO Output-Error model via PEM.
 *
 * The OE predictor is:
 *   y_hat(k|theta) = B(q)/F(q) u(k)
 *
 * This is nonlinear in F parameters; simulated output is used
 * instead of measured output in the regressor.
 *
 * Ref: Ljung (1999), Section 10.2.
 */
MVIDStatus mvid_oe_identify(const MVIDDataset *data,
                             const MVIDPEMConfig *cfg,
                             MVIDOE *model);

/**
 * Estimate MIMO Box-Jenkins model via PEM.
 *
 * Most general linear model structure. Both input and noise
 * channels have independent dynamics.
 *
 * Optimization decouples into:
 *   1. Estimate noise model from OE residuals
 *   2. Refine input model with whitening filter
 *   3. Joint refinement via Gauss-Newton
 */
MVIDStatus mvid_bj_identify(const MVIDDataset *data,
                             const MVIDPEMConfig *cfg,
                             MVIDBJ *model);

/* ===================================================================
 * L5: Optimization kernels for PEM
 * =================================================================== */

/**
 * Gauss-Newton step for nonlinear least squares.
 *
 * Given residual vector r(theta) and Jacobian J(theta),
 * the Gauss-Newton step solves:
 *   (J^T J) delta = -J^T r
 *
 * Levenberg-Marquardt modification:
 *   (J^T J + mu I) delta = -J^T r
 *
 * where mu is adaptively adjusted based on cost reduction.
 */
MVIDStatus mvid_gauss_newton_step(double (*residual)(const double *theta,
                                                      double *r, int m,
                                                      void *user),
                                   void *user,
                                   double *theta, int p, int m,
                                   int max_iter, double tol,
                                   double lambda_reg,
                                   double *J_opt, int *n_iter);

/**
 * Compute prediction errors for ARMAX model.
 *
 * e(k) = y(k) - y_hat(k|theta)
 *      = C^{-1}(q) [A(q) y(k) - B(q) u(k-nk)]
 *
 * Implemented via filtering with C-polynomial.
 */
MVIDStatus mvid_armax_compute_errors(const MVIDARMAX *model,
                                      const MVIDDataset *data,
                                      double *e, int *N_e);

/**
 * Compute prediction errors for OE model.
 *
 * e(k) = y(k) - B(q)/F(q) u(k-nk)
 *
 * Implemented via simulation with F-polynomial denominator.
 */
MVIDStatus mvid_oe_compute_errors(const MVIDOE *model,
                                   const MVIDDataset *data,
                                   double *e, int *N_e);

/**
 * Compute prediction errors for BJ model.
 *
 * e(k) = D(q)/C(q) [ y(k) - B(q)/F(q) u(k-nk) ]
 */
MVIDStatus mvid_bj_compute_errors(const MVIDBJ *model,
                                   const MVIDDataset *data,
                                   double *e, int *N_e);

/* ===================================================================
 * L3: Polynomial matrix operations for MIMO models
 * =================================================================== */

/**
 * Filter a signal through a MIMO polynomial matrix.
 *
 * y(k) = sum_{i=1}^{n} P_i * u(k-i+1)
 *
 * P_i are ny x nu matrices. Implements a FIR-like convolution.
 */
MVIDStatus mvid_polymat_filter(const double *P, int n,
                                int n_rows, int n_cols,
                                const double *u, int N,
                                double *y);

/**
 * Inverse filter (solve for u given y).
 *
 * u(k) = P_1^{-1} [ y(k) - sum_{i=2}^{n} P_i * u(k-i+1) ]
 *
 * Uses LU decomposition with partial pivoting for matrix inversion.
 */
MVIDStatus mvid_polymat_inverse_filter(const double *P, int n,
                                        int dim,
                                        const double *y, int N,
                                        double *u);

/* ===================================================================
 * L4: Numerical gradient computation for MIMO model structures
 * =================================================================== */

/**
 * Compute numerical gradient of prediction error w.r.t. parameters
 * using central differences.
 *
 * d e(k) / d theta_j ≈ [e(k, theta + h e_j) - e(k, theta - h e_j)] / (2h)
 */
MVIDStatus mvid_numerical_gradient(void (*error_fn)(const double *theta,
                                                     double *e, int N,
                                                     void *user),
                                    void *user,
                                    const double *theta, int p, int N,
                                    double h, double *J);

/* ===================================================================
 * L3: Model structure allocation / deallocation
 * =================================================================== */

MVIDStatus mvid_arx_alloc(MVIDARX *model, int na, int nb, int nk, int ny, int nu);
void       mvid_arx_free(MVIDARX *model);

MVIDStatus mvid_armax_alloc(MVIDARMAX *model, int na, int nb, int nc, int nk,
                             int ny, int nu);
void       mvid_armax_free(MVIDARMAX *model);

MVIDStatus mvid_oe_alloc(MVIDOE *model, int nb, int nf, int nk, int ny, int nu);
void       mvid_oe_free(MVIDOE *model);

MVIDStatus mvid_bj_alloc(MVIDBJ *model, int nb, int nf, int nc, int nd, int nk,
                          int ny, int nu);
void       mvid_bj_free(MVIDBJ *model);

#ifdef __cplusplus
}
#endif
#endif /* MVID_PRED_ERROR_H */
