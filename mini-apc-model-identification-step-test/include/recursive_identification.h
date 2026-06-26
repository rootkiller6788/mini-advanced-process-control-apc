/**
 * @file recursive_identification.h
 * @brief Recursive and Online Parameter Estimation Methods
 *
 * L1: RLS, RIV, RELS, RML, Kalman filter as parameter estimator
 * L2: Forgetting factor, tracking capability, adaptation gain
 * L3: Recursion structures, matrix inversion lemma, UD factorization
 * L4: Persistence of excitation for convergence, Ljung's ODE analysis
 * L5: RLS with exponential forgetting, directional forgetting,
 *     Kalman filter parameter estimation, ELS for colored noise
 * L6: Online FOPDT identification during step test
 * L7: Adaptive control identification in PLC/DCS (Siemens, Rockwell)
 * L8: Particle filter parameter estimation, recursive Bayesian
 * L9: Continual learning, lifelong model adaptation for digital twins
 *
 * Refs:
 *   Ljung & Soderstrom, Theory and Practice of Recursive Identification, 1983
 *   Astrom & Wittenmark, Adaptive Control, 2nd ed, 2008
 *   Sayed, Adaptive Filters, 2008
 */

#ifndef RECURSIVE_IDENTIFICATION_H
#define RECURSIVE_IDENTIFICATION_H

#include <stddef.h>

/* ---- RLS State Structure ---- */

typedef struct {
    int      n_params;    /**< Number of parameters to estimate */
    double   lambda;      /**< Forgetting factor in (0, 1] */
    double  *theta;       /**< Parameter estimates [n_params] */
    double  *P;           /**< Covariance matrix (n_params x n_params, row-major) */
    double  *phi;         /**< Current regressor vector [n_params] */
    double  *gain;        /**< Kalman gain vector [n_params] */
    int      initialized; /**< 1 after first data point processed */
    size_t   t;           /**< Time step counter */
} MIRLSState;

/* ---- RLS Methods ---- */

/** Allocate and initialize RLS state.
 *  @param n_params  Number of parameters
 *  @param lambda    Forgetting factor (0.90 <= lambda <= 1.0)
 *  @param P0_diag   Initial covariance diagonal (large = low confidence)
 *  @return          Allocated state or NULL
 *
 *  Complexity: O(p^2) memory, O(p^2) initialization
 */
MIRLSState *mi_rls_alloc(int n_params, double lambda, double P0_diag);

/** Free RLS state. NULL-safe. */
void mi_rls_free(MIRLSState *state);

/** Reset RLS state (keep dimensions, reinitialize P and theta). */
void mi_rls_reset(MIRLSState *state, double P0_diag);

/** Single RLS update step.
 *
 *  Algorithm (Ljung, 1999, Sec. 11.2):
 *    e[k] = y[k] - phi^T[k] * theta[k-1]
 *    L[k] = P[k-1] * phi[k] / (lambda + phi^T[k] * P[k-1] * phi[k])
 *    theta[k] = theta[k-1] + L[k] * e[k]
 *    P[k] = (I - L[k] * phi^T[k]) * P[k-1] / lambda
 *
 *  @param state  RLS state (updated in-place)
 *  @param y      Current output measurement
 *  @param phi    Regressor vector [n_params] (borrowed, not copied)
 *  @return       0 on success, -1 on error
 *
 *  Complexity: O(p^2) per step (p = n_params)
 */
int mi_rls_update(MIRLSState *state, double y, const double *phi);

/** Get current parameter estimates.
 *  @param state   RLS state
 *  @param theta   Output array [n_params]
 *  Complexity: O(p)
 */
void mi_rls_get_theta(const MIRLSState *state, double *theta);

/** Get current parameter covariance.
 *  @param state  RLS state
 *  @param P      Output matrix [n_params * n_params] (row-major)
 */
void mi_rls_get_covariance(const MIRLSState *state, double *P);

/** Prediction from RLS model.
 *  y_hat = phi^T * theta
 *  Complexity: O(p)
 */
double mi_rls_predict(const MIRLSState *state, const double *phi);

/* ---- Directional Forgetting ---- */

/** RLS update with directional forgetting (Kulhavy, 1987).
 *
 *  Standard exponential forgetting reduces all directions equally,
 *  causing estimator windup during low excitation.
 *  Directional forgetting only reduces information in directions
 *  with new information.
 *
 *  @param state  RLS state
 *  @param y      Current output
 *  @param phi    Regressor vector
 *  @param rho    Forgetting factor for unexcited directions
 *  @return 0 on success
 */
int mi_rls_update_directional(MIRLSState *state, double y,
                              const double *phi, double rho);

/* ---- EFRA (Exponential Forgetting and Resetting Algorithm) ---- */

/** RLS update with EFRA (Salgado, Goodwin, Middleton, 1988).
 *
 *  Prevents covariance blow-up and lock-up by adding
 *  alpha*I to P and subtracting beta*P^2.
 *
 *  dP/dt limitation ensures bounded covariance.
 */
int mi_rls_update_efra(MIRLSState *state, double y, const double *phi,
                       double alpha, double beta);

/* ---- Kalman Filter as Parameter Estimator ---- */

typedef struct {
    int      n_params;
    double  *theta;     /**< Parameter state estimate */
    double  *P;         /**< Parameter covariance */
    double   Rw;        /**< Parameter drift noise variance */
    double   Rv;        /**< Measurement noise variance */
    int      initialized;
} MIKalmanParamState;

/** Allocate Kalman parameter estimator. */
MIKalmanParamState *mi_kalman_param_alloc(int n_params, double Rw, double Rv,
                                          double P0_diag);

/** Free Kalman parameter estimator. */
void mi_kalman_param_free(MIKalmanParamState *state);

/** Single Kalman update for parameter estimation.
 *
 *  State model: theta[k+1] = theta[k] + w[k]  (w ~ N(0, Rw*I))
 *  Measurement: y[k] = phi^T[k] * theta[k] + v[k] (v ~ N(0, Rv))
 *
 *  This treats parameters as slowly varying (Rw > 0), unlike
 *  standard RLS which assumes constant parameters (Rw = 0).
 */
int mi_kalman_param_update(MIKalmanParamState *state, double y,
                           const double *phi);

/** Get parameter estimates from Kalman estimator. */
void mi_kalman_param_get_theta(const MIKalmanParamState *state, double *theta);

/* ---- Extended Least Squares (ELS) for Colored Noise ---- */

/** RELS / RML (Recursive Extended Least Squares / Maximum Likelihood).
 *
 *  For ARMAX model: A(q)*y = B(q)*u + C(q)*e
 *  where e is white. Uses extended regressor including past residuals.
 *
 *  ELS is RELS without the C-polynomial denominator iteration.
 */
int mi_rls_extended(MIRLSState *state, double y, const double *phi,
                    const double *psi, int n_extended);

/* ---- Online FOPDT Identification ---- */


typedef struct { double K; double tau; double theta; } MIFOPDT;
/** Online FOPDT identification from streaming step test data.
 *
 *  Maintains recursive LS model (ARX(1,1,delay+1)) and
 *  continuously updates FOPDT parameter estimates.
 *
 *  @param state   RLS state (must have 2 params)
 *  @param y       Current PV sample
 *  @param u       Current MV sample (for regressor construction)
 *  @param delay   Dead time in samples
 *  @param Ts      Sampling period
 *  @param fopdt   Output: updated FOPDT estimate
 *  @return 0 on success
 */
int mi_online_fopdt_update(MIRLSState *state, double y, double u,
                           int delay, double Ts, MIFOPDT *fopdt);

/* Forward declaration */

#endif /* RECURSIVE_IDENTIFICATION_H */
