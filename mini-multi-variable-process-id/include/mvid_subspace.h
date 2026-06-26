#ifndef MVID_SUBSPACE_H
#define MVID_SUBSPACE_H

/**
 * mvid_subspace.h — Subspace Identification Methods for MIMO Systems
 *
 * Subspace identification estimates state-space models directly from
 * I/O data without iterative optimization. Three main algorithms:
 *
 *   N4SID  - Uses oblique projection of future outputs onto past I/O
 *            along future inputs. Robust, widely used.
 *   MOESP  - Uses RQ factorization of Hankel matrices to extract the
 *            extended observability matrix. Numerically efficient.
 *   CVA    - Uses canonical correlation between past and future to
 *            determine the state sequence. Optimal for stochastic systems.
 *
 * References:
 *   - Van Overschee & De Moor (1996) "Subspace Identification for Linear Systems"
 *   - Qin (2006) "An overview of subspace identification", Comp. Chem. Eng.
 *   - Favoreel et al. (2000) "Subspace state space system identification
 *     for industrial processes", J. Process Control, 10(2-3):149-155.
 */

#include "mvid_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L5: Core subspace identification
 * =================================================================== */

/**
 * N4SID algorithm.
 *
 * Steps:
 *   1. Build block Hankel matrices from I/O data
 *   2. Oblique projection: O_i = Y_f /_{U_f} W_p
 *   3. SVD of weighted projection: W_1 O_i W_2 = U S V^T
 *   4. Determine order n from singular values
 *   5. Extended observability matrix: Gamma_i = W_1^{-1} U S^{1/2}
 *   6. Extract A, C from Gamma_i shift structure
 *   7. Estimate B, D by linear least squares
 *
 * Complexity: O(N i (ny+nu)) where i is block rows
 */
MVIDStatus mvid_n4sid(const MVIDDataset *data,
                       const MVIDSubspaceConfig *cfg,
                       MVIDStateSpace *model);

/**
 * MOESP algorithm (past-output variant).
 *
 * Steps:
 *   1. Build data equation LQ decomposition
 *   2. Extract column space of extended observability matrix
 *   3. SVD for order selection
 *   4. Estimate A, C, B, D sequentially
 *
 * Complexity: O(N i^2 (ny+nu))
 */
MVIDStatus mvid_moesp(const MVIDDataset *data,
                       const MVIDSubspaceConfig *cfg,
                       MVIDStateSpace *model);

/**
 * CVA algorithm.
 *
 * Steps:
 *   1. Compute covariance matrices from Hankel data
 *   2. Generalized SVD: Sigma_pp^{-1/2} Sigma_pf Sigma_ff^{-1/2} = U S V^T
 *   3. State sequence: X = S^{1/2} V^T Sigma_ff^{-1/2} F
 *   4. Estimate A, B, C, D by regression on state sequence
 */
MVIDStatus mvid_cva(const MVIDDataset *data,
                     const MVIDSubspaceConfig *cfg,
                     MVIDStateSpace *model);

/* ===================================================================
 * L5: Subspace identification helpers
 * =================================================================== */

/**
 * Build block Hankel matrix from a time series.
 *
 *   Y_{0|i-1} = [ y[0]   y[1]   ... y[j-1]   ]
 *               [ y[1]   y[2]   ... y[j]     ]
 *               [ ...                         ]
 *               [ y[i-1] y[i]   ... y[i+j-2] ]
 *
 * Returns (i*ny) x j matrix in column-major order.
 */
MVIDStatus mvid_build_hankel(const double *y, int ny, int N,
                              int i, int j,
                              double *H, int *ldH);

/**
 * Oblique projection: A /_B C
 * Projects the row space of A onto C along the row space of B.
 *
 * Formula: A /_B C = A [C^T B^T]^T pinv([C; B]) [C; 0]^T
 * Simplified: = A * [C^T, B^T] * pinv([C; B]) * [I, 0]^T
 */
MVIDStatus mvid_oblique_projection(const double *A, int ra,
                                    const double *B, int rb,
                                    const double *C, int rc,
                                    int ncols, double *O);

/**
 * Extract system matrices (A, C) from extended observability matrix.
 *
 * Gamma_i = [C; C A; C A^2; ...; C A^{i-1}]
 *
 * A is solved from: Gamma_i(1:end-p,:) * A = Gamma_i(p+1:end,:)
 * C is the first p rows of Gamma_i
 */
MVIDStatus mvid_extract_ac_from_gamma(const double *Gamma, int i,
                                       int ny, int n,
                                       double *A, double *C);

/**
 * Estimate B and D matrices by linear least squares given A, C.
 *
 * Minimize: || y - (D u + C * sum_{j=0}^{k-1} A^{k-1-j} B u[j]) ||^2
 *
 * Reformulated as linear regression with parameter vector theta = vec([B; D]).
 */
MVIDStatus mvid_estimate_bd_linear(const MVIDDataset *data,
                                    const double *A, const double *C,
                                    int n, double *B, double *D);

/**
 * Estimate Kalman gain K from innovations form.
 *
 * Given state sequence X, solve:
 *   x[k+1] = A x[k] + B u[k] + K e[k]
 *   y[k]   = C x[k] + D u[k] + e[k]
 *
 * K is estimated from the residual correlation.
 */
MVIDStatus mvid_estimate_kalman_gain(const double *X, int n,
                                      const MVIDDataset *data,
                                      const double *A, const double *B,
                                      const double *C, const double *D,
                                      double *K);

/* ===================================================================
 * L5: Order selection for subspace methods
 * =================================================================== */

/**
 * Compute singular values of the projection matrix for order selection.
 *
 * The "gap" in singular values indicates the system order:
 *   n = argmax_i log(sigma_i / sigma_{i+1})
 *
 * Returns singular values in descending order.
 */
MVIDStatus mvid_subspace_singular_values(const MVIDDataset *data,
                                          const MVIDSubspaceConfig *cfg,
                                          double *sv, int n_max,
                                          int *n_detected);

/**
 * Automatic order detection using SVD gap criterion.
 *
 * Ref: Bauer (2001) "Order estimation for subspace methods", Automatica.
 */
int mvid_detect_order_svd_gap(const double *sv, int n_max);

/**
 * AIC-based order selection for state-space models.
 *
 * AIC(n) = N * log(det(Sigma_e(n))) + 2 * n_params(n)
 * where n_params(n) = n*(ny+nu) + ny*(n+nu) for state-space.
 */
int mvid_select_order_aic(const MVIDDataset *data,
                           int n_min, int n_max,
                           MVIDCriterionType criterion);

/* ===================================================================
 * L3: State-space model utilities
 * =================================================================== */

MVIDStatus mvid_ss_alloc(MVIDStateSpace *model, int n, int ny, int nu);
void       mvid_ss_free(MVIDStateSpace *model);

/**
 * Simulate state-space model forward.
 *
 * x[0] = x0
 * x[k+1] = A x[k] + B u[k]
 * y[k]   = C x[k] + D u[k]
 */
MVIDStatus mvid_ss_simulate(const MVIDStateSpace *model,
                             const double *u, int N,
                             double *y, double *x_final);

/**
 * Predict k-step ahead output using state-space model.
 */
MVIDStatus mvid_ss_predict(const MVIDStateSpace *model,
                            const double *u, const double *y_meas,
                            int N, int k_step,
                            double *y_pred);

/**
 * Convert state-space to canonical observability form.
 *
 * T = [C; C A; ...; C A^{n-1}] — observability matrix
 * Then A_c = T \ (A * T), C_c = C * T where \ is pseudo-inverse.
 */
MVIDStatus mvid_ss_to_observability_form(MVIDStateSpace *model);

/**
 * Convert state-space to modal (diagonal) form via eigenvalue decomposition.
 *
 * A = V Lambda V^{-1}
 * A_m = Lambda, B_m = V^{-1} B, C_m = C V
 */
MVIDStatus mvid_ss_to_modal_form(MVIDStateSpace *model);

/**
 * Compute frequency response of state-space model.
 *
 * G(e^{jw}) = C (e^{jw} I - A)^{-1} B + D
 */
MVIDStatus mvid_ss_freq_response(const MVIDStateSpace *model,
                                  const double *omega, int n_freq,
                                  double *mag, double *phase);

/**
 * Compute poles (eigenvalues of A) for discrete-time state-space.
 */
MVIDStatus mvid_ss_poles(const MVIDStateSpace *model, double *poles_real,
                          double *poles_imag);

/**
 * Check stability of discrete-time state-space model.
 * Stable if all eigenvalues of A satisfy |lambda| < 1.
 */
int mvid_ss_is_stable(const MVIDStateSpace *model);

/**
 * Compute DC gain matrix: G(1) = C (I - A)^{-1} B + D.
 */
MVIDStatus mvid_ss_dc_gain(const MVIDStateSpace *model, double *gain);

#ifdef __cplusplus
}
#endif
#endif /* MVID_SUBSPACE_H */
