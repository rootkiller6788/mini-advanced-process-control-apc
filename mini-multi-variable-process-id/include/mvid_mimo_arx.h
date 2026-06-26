#ifndef MVID_MIMO_ARX_H
#define MVID_MIMO_ARX_H

/**
 * mvid_mimo_arx.h — MIMO ARX and Instrumental Variable Methods
 *
 * MIMO ARX is the workhorse of industrial process identification
 * due to its simplicity and robustness. The model is linear in
 * parameters, allowing direct least-squares solution.
 *
 * Extended capabilities:
 *   - High-order ARX (HOARX) for approximating complex dynamics
 *   - ARX → State-Space conversion (Kung's realization)
 *   - Instrumental Variable (IV) methods for closed-loop or
 *     colored-noise scenarios
 *   - Recursive Least Squares (RLS) for adaptive identification
 *   - Ridge regression (regularized LS) for ill-conditioned problems
 *
 * References:
 *   - Ljung (1999) "System Identification", Ch.4, 7, 10.
 *   - Zhu (2001) "Multivariable System Identification for Process Control"
 *   - Soderstrom & Stoica (1989) "System Identification", Ch.7-8.
 */

#include "mvid_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L5: High-Order ARX (HOARX) for initial model estimation
 * =================================================================== */

/**
 * High-order ARX estimation.
 *
 * A high-order ARX model (na >> true order) can approximate any
 * linear system arbitrarily well. This is used as:
 *   1. Initial estimate for PEM optimization
 *   2. Basis for model reduction (using Kung's algorithm)
 *   3. Pre-filter for instrumental variable methods
 *
 * The normal equations are solved via Cholesky decomposition.
 * For large na, a regularization term is added:
 *   theta = (Phi^T Phi + lambda R)^(-1) Phi^T Y
 *
 * with R = diag([1, 2, ..., na]) penalizing high-order terms.
 */
MVIDStatus mvid_hoarx_identify(const MVIDDataset *data,
                                int na, int nb, int nk,
                                double lambda_reg,
                                MVIDARX *model);

/**
 * Convert high-order ARX to state-space via Kung's realization.
 *
 * Steps:
 *   1. Form block Hankel matrix from Markov parameters
 *   2. SVD: H = U S V^T
 *   3. Truncate to order n: H_n = U_n S_n^{1/2} * S_n^{1/2} V_n^T
 *   4. Extended observability: Gamma = U_n S_n^{1/2}
 *   5. Extract A, C from Gamma
 *   6. Estimate B, D by LS
 *
 * Ref: Kung (1978) "A new identification and model reduction algorithm
 *      via singular value decomposition", Asilomar Conf.
 */
MVIDStatus mvid_arx_to_state_space(const MVIDARX *arx, int n,
                                    MVIDStateSpace *ss);

/**
 * Compute Markov parameters from ARX model.
 *
 * Markov parameters h_k are the impulse response coefficients:
 *   y(k) = sum_{j=0}^k h_j u(k-j)
 *
 * For ARX: A(q) y = B(q) u => y = A^{-1}(q) B(q) u
 * Computed via long division of matrix polynomials.
 */
MVIDStatus mvid_arx_markov_parameters(const MVIDARX *arx,
                                       int n_coeff,
                                       double *h);

/* ===================================================================
 * L5: Instrumental Variable (IV) Methods
 * =================================================================== */

/**
 * Four-stage instrumental variable method for MIMO ARX.
 *
 * The IV method provides consistent estimates even when the
 * equation error is colored (non-white), unlike basic LS.
 *
 * The IV estimate is:
 *   theta_IV = (Z^T Phi)^{-1} Z^T Y
 *
 * where Z is the instrument matrix (correlated with Phi but
 * uncorrelated with noise).
 *
 * Four-stage procedure:
 *   Stage 1: LS-ARX → initial model
 *   Stage 2: Generate instruments via simulated output
 *   Stage 3: IV estimation with instruments
 *   Stage 4: Refine using optimal instruments
 *
 * Ref: Young (2011) "Recursive Estimation and Time-Series Analysis",
 *      Ch.7 "The Instrumental Variable Method".
 */
MVIDStatus mvid_iv4_identify(const MVIDDataset *data,
                              int na, int nb, int nk,
                              MVIDARX *model);

/**
 * Optimal IV method using delayed inputs as instruments.
 *
 * Z(k) = [u(k-nk-1)^T, ..., u(k-nk-nz)^T]^T
 *
 * These are valid instruments because u is uncorrelated with
 * future noise e(k) in open-loop operation.
 */
MVIDStatus mvid_iv_input_instruments(const MVIDDataset *data,
                                      int na, int nb, int nk,
                                      int nz,
                                      MVIDARX *model);

/**
 * Refined IV (RIV) — iterates between noise model estimation
 * and IV parameter estimation.
 */
MVIDStatus mvid_riv_identify(const MVIDDataset *data,
                              int na, int nb, int nk,
                              int max_iter, double tol,
                              MVIDARX *model);

/* ===================================================================
 * L5: Recursive Least Squares (RLS) for MIMO
 * =================================================================== */

/**
 * Recursive Least Squares with forgetting factor.
 *
 * Update equations:
 *   e(k)      = y(k) - phi(k)^T theta(k-1)
 *   K(k)      = P(k-1) phi(k) / (lambda + phi(k)^T P(k-1) phi(k))
 *   theta(k)  = theta(k-1) + K(k) e(k)
 *   P(k)      = (I - K(k) phi(k)^T) P(k-1) / lambda
 *
 * where lambda ∈ (0,1] is the forgetting factor (1 = no forgetting).
 *
 * This enables online/adaptive identification for time-varying processes.
 *
 * Ref: Ljung & Soderstrom (1983) "Theory and Practice of Recursive
 *      Identification", Ch.2.
 */
typedef struct {
    double *P;       /* Covariance matrix [p*p] */
    double *theta;   /* Parameter vector [p] */
    double *K;       /* Kalman gain [p] */
    double *phi;     /* Current regressor [p] */
    int     p;       /* Number of parameters */
    double  lambda;  /* Forgetting factor */
    double  delta;   /* Initial covariance scaling */
} MVIDRLS;

MVIDStatus mvid_rls_init(MVIDRLS *rls, int na, int nb, int ny, int nu,
                          double lambda, double delta);
void       mvid_rls_free(MVIDRLS *rls);

/**
 * Single RLS update step with new I/O data.
 *
 * y: [ny] current output
 * u: [nu] current input
 * Uses past data stored in rls->phi.
 */
MVIDStatus mvid_rls_update(MVIDRLS *rls,
                            const double *y, const double *u,
                            double *y_pred);

/**
 * Extract current ARX model from RLS state.
 */
MVIDStatus mvid_rls_get_model(const MVIDRLS *rls,
                               int na, int nb, int ny, int nu,
                               MVIDARX *model);

/* ===================================================================
 * L5: Regularized identification (Ridge / Tikhonov)
 * =================================================================== */

/**
 * Ridge regression for MIMO ARX.
 *
 * theta_ridge = (Phi^T Phi + lambda I)^{-1} Phi^T Y
 *
 * Reduces variance at the cost of bias, useful when:
 *   - Data is short (N < 10 * n_params)
 *   - Input is not sufficiently exciting
 *   - Model order is high relative to data length
 *
 * The regularization parameter lambda is chosen by:
 *   - Cross-validation
 *   - Generalized Cross-Validation (GCV)
 *   - L-curve method
 */
MVIDStatus mvid_arx_ridge_identify(const MVIDDataset *data,
                                    int na, int nb, int nk,
                                    double lambda,
                                    MVIDARX *model);

/**
 * Generalized Cross-Validation for choosing ridge parameter.
 *
 * GCV(lambda) = ||(I - H(lambda)) y||^2 / (trace(I - H(lambda))/N)^2
 *
 * where H(lambda) = Phi (Phi^T Phi + lambda I)^{-1} Phi^T
 *
 * The optimal lambda minimizes GCV(lambda).
 */
MVIDStatus mvid_gcv_select_lambda(const MVIDDataset *data,
                                   int na, int nb, int nk,
                                   double lambda_min, double lambda_max,
                                   int n_lambda,
                                   double *lambda_opt, double *gcv_min);

#ifdef __cplusplus
}
#endif
#endif /* MVID_MIMO_ARX_H */
