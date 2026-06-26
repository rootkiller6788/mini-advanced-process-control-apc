/**
 * @file least_squares.h
 * @brief Least Squares Methods for Process Model Identification
 *
 * L1: OLS, WLS, IV, Ridge, Bayesian LS, ARX model
 * L2: Persistent excitation, identifiability, bias-variance tradeoff
 * L3: Design matrix, normal equations, Cholesky/QR decomposition
 * L4: Gauss-Markov theorem, Fisher information, Cramer-Rao bound
 * L5: OLS, WLS, IV, PEM, Bayesian LS, Ridge, Huber robust
 * L6: ARX identification from step test, FOPDT recovery from ARX
 * L7: Industrial preprocessing (scaling, filtering) for APC
 * L8: Bayesian identification, MCMC, regularized LS
 * L9: Robust regression (Huber), distributed LS for IIoT
 *
 * Refs:
 *   - Ljung, System Identification, 2nd ed, 1999
 *   - Seborg et al., Process Dynamics and Control, 4th ed, 2016
 *   - Gelman et al., Bayesian Data Analysis, 3rd ed, 2013
 *
 * Courses:
 *   - MIT 6.302: LS estimation theory
 *   - Stanford STATS315B: Modern Applied Statistics
 *   - CMU 24-677: System identification
 */

#ifndef LEAST_SQUARES_H
#define LEAST_SQUARES_H

#include <stddef.h>

/* ---- OLS: Ordinary Least Squares ---- */
int mi_ols_2param(const double *y, const double *phi0, const double *phi1,
                  size_t n, double beta[2], double *resid_var);

int mi_ols_3param(const double *y, const double *phi0, const double *phi1,
                  const double *phi2, size_t n, double beta[3], double *resid_var);

int mi_ols_general(const double *X, const double *y,
                   size_t n, size_t k, double *beta, double *resid_var);

/* ---- WLS: Weighted Least Squares ---- */
int mi_wls_general(const double *X, const double *y, const double *w,
                   size_t n, size_t k, double *beta, double *resid_var);

/* ---- IV: Instrumental Variables ---- */
int mi_iv_2param(const double *y, const double *phi0, const double *phi1,
                 const double *z0, const double *z1,
                 size_t n, double beta[2], double *resid_var);

/* ---- Ridge Regression (Tikhonov) ---- */
int mi_ridge_2param(const double *y, const double *phi0, const double *phi1,
                    size_t n, double lambda, double beta[2], double *resid_var);

/* ---- PEM: Prediction Error Method ---- */
double mi_pem_loss_arx(const double *y, const double *u, size_t N,
                       const double *a, int na, const double *b, int nb, int nk);

/* ---- ARX Identification ---- */
int mi_identify_arx_ls(const double *y, const double *u, size_t N,
                       int na, int nb, int nk,
                       double *a, double *b, double *resid_var);

/* ---- FOPDT from ARX ---- */
#ifndef MIFOPDT_TYPE_DEFINED
typedef struct { double K; double tau; double theta; } MIFOPDT;
#define MIFOPDT_TYPE_DEFINED
#endif
int mi_fopdt_from_arx(const double *y, const double *u, size_t N,
                      double Ts, int delay, MIFOPDT *fopdt, double *fit);

/* ---- Industrial Preprocessing ---- */
int mi_scale_step_response(double *y, size_t n, double y0, double step_amp);
int mi_exp_filter(const double *y_raw, size_t n, double alpha, double *y_filt);

/* ---- Bayesian LS ---- */
int mi_bayesian_ls_2param(const double *y, const double *phi0, const double *phi1,
                          size_t n, double sigma2,
                          double beta_prior[2], double Sigma_prior[4],
                          double beta_post[2], double Sigma_post[4]);

/* ---- Robust Huber Regression ---- */
int mi_huber_regression_2param(const double *y, const double *phi0,
                               const double *phi1, size_t n,
                               double delta, double beta[2],
                               double *resid_var, int max_iter);

#endif /* LEAST_SQUARES_H */
