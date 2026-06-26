#ifndef MVID_VALIDATION_H
#define MVID_VALIDATION_H

/**
 * mvid_validation.h — Model Validation, Order Selection, and Interaction
 *
 * Model validation ensures the identified model is fit for purpose:
 *   1. Residual analysis (whiteness, independence from input)
 *   2. Cross-validation on fresh data
 *   3. Information criteria for model order selection
 *   4. Interaction analysis (RGA, condition number, Niederlinski index)
 *
 * References:
 *   - Ljung (1999) "System Identification", Ch.16.
 *   - Bristol (1966) "On a new measure of interaction for multivariable
 *     process control", IEEE Trans. Auto. Control, AC-11:133-134.
 *   - Akaike (1974) "A new look at the statistical model identification",
 *     IEEE Trans. Auto. Control, AC-19:716-723.
 *   - Schwarz (1978) "Estimating the dimension of a model", Ann. Stat.
 */

#include "mvid_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ===================================================================
 * L4: Information criteria for model order selection
 * =================================================================== */

/**
 * Compute AIC (Akaike Information Criterion).
 *
 * AIC = N * log(V_N) + 2 * p
 *
 * where V_N = det(1/N sum_{k=1}^N e(k) e(k)^T), p = number of parameters.
 *
 * Lower AIC is better. Penalty 2p prevents overfitting.
 */
double mvid_compute_aic(const double *errors, int N, int ny,
                         int n_params);

/**
 * Compute corrected AIC (AICc) for small samples.
 *
 * AICc = AIC + 2p(p+1)/(N-p-1)
 *
 * Recommended when N/p < 40.
 *
 * Ref: Hurvich & Tsai (1989) "Regression and time series model selection
 *      in small samples", Biometrika, 76(2):297-307.
 */
double mvid_compute_aicc(const double *errors, int N, int ny,
                          int n_params);

/**
 * Compute BIC (Bayesian Information Criterion).
 *
 * BIC = N * log(V_N) + log(N) * p
 *
 * Stronger penalty than AIC → selects simpler models.
 * Consistent: as N → ∞, probability of selecting true model → 1.
 *
 * Ref: Schwarz (1978)
 */
double mvid_compute_bic(const double *errors, int N, int ny,
                         int n_params);

/**
 * Compute FPE (Final Prediction Error).
 *
 * FPE = V_N * (1 + p/N) / (1 - p/N)
 *
 * Akaike's original criterion for AR model order selection.
 *
 * Ref: Akaike (1969) "Fitting autoregressive models for prediction",
 *      Ann. Inst. Stat. Math., 21:243-247.
 */
double mvid_compute_fpe(const double *errors, int N, int ny,
                         int n_params);

/**
 * Compute MDL (Minimum Description Length).
 *
 * MDL = -log L(theta) + 0.5 * p * log(N)
 *
 * From coding theory perspective. Equivalent to BIC asymptotically.
 *
 * Ref: Rissanen (1978) "Modeling by shortest data description", Automatica.
 */
double mvid_compute_mdl(const double *errors, int N, int ny,
                         int n_params);

/* ===================================================================
 * L4: Residual analysis for model validation
 * =================================================================== */

/**
 * Residual whiteness test (Ljung-Box / Portmanteau test).
 *
 * H0: residuals are white noise
 *
 * Q = N * (N+2) * sum_{k=1}^K r_k^2 / (N-k)
 *
 * where r_k is the k-th autocorrelation. Q ~ chi^2(K-p) under H0.
 *
 * Returns p-value. If p < 0.05, reject whiteness (model inadequate).
 */
MVIDStatus mvid_residual_whiteness_test(const double *e, int N, int ny,
                                         int K, double *p_value);

/**
 * Cross-correlation test between residuals and inputs.
 *
 * H0: residuals are uncorrelated with past inputs (no unmodeled dynamics)
 *
 * Test statistic based on normalized cross-correlation:
 *   r_{eu}(tau) = crosscorr(e, u, tau) / sqrt(var(e) * var(u))
 *
 * Under H0: sqrt(N) * r_{eu}(tau) ~ N(0,1) asymptotically.
 *
 * Returns p-value for the joint hypothesis that all r_{eu}(tau) = 0
 * for tau = -K..K.
 */
MVIDStatus mvid_cross_correlation_test(const double *e, const double *u,
                                        int N, int ny, int nu,
                                        int K, double *p_value);

/**
 * Compute residual autocorrelation function.
 *
 * r_k = (1/N) sum_{t=1}^{N-k} (e_t - e_bar)(e_{t+k} - e_bar) / var(e)
 */
MVIDStatus mvid_residual_autocorr(const double *e, int N, int ny,
                                   int max_lag, double *acf);

/**
 * Compute cross-correlation between residuals and each input channel.
 */
MVIDStatus mvid_residual_crosscorr_input(const double *e, const double *u,
                                          int N, int ny, int nu,
                                          int max_lag, double *ccf);

/* ===================================================================
 * L2: Model fit metrics
 * =================================================================== */

/**
 * Compute NRMSE fit (Normalized Root Mean Square Error).
 *
 * fit = 100 * (1 - ||y - y_hat|| / ||y - mean(y)||)
 *
 * 100% = perfect fit, 0% = no better than constant mean.
 * Negative values possible if model is worse than mean.
 */
MVIDStatus mvid_compute_fit_nrmse(const double *y, const double *y_hat,
                                   int N, int ny, double *fit);

/**
 * Compute full validation metrics for a model.
 *
 * Includes: fit%, RMSE, MAE, R², VAF, AIC, BIC, FPE.
 */
MVIDStatus mvid_compute_validation(const double *y, const double *y_hat,
                                    const double *u, int N,
                                    int ny, int nu, int n_params,
                                    MVIDValidation *valid);

/**
 * Compare two models on validation data.
 *
 * Returns 1 if model1 is better, -1 if model2, 0 if equal.
 * Uses multiple criteria: primarily AIC and cross-validation fit.
 */
int mvid_compare_models(const MVIDValidation *v1, const MVIDValidation *v2);

/* ===================================================================
 * L4: Interaction Analysis and RGA
 * =================================================================== */

/**
 * Compute Relative Gain Array (RGA) from steady-state gain matrix.
 *
 * Lambda = K .* (K^{-1})^T   (element-wise product)
 *
 * Properties:
 *   - Each row and column sums to 1
 *   - lambda_ij ≈ 1: no interaction (pair i-j is a good choice)
 *   - 0 < lambda_ij < 1: moderate interaction
 *   - lambda_ij > 1: indicates that other loops reduce the effective gain
 *   - lambda_ij < 0: integrity problem (loop becomes unstable if other
 *                    loops are opened)
 *
 * Ref: Bristol (1966)
 */
MVIDStatus mvid_compute_rga(const double *K, int ny, int nu,
                             MVIDRGA *rga);

/**
 * Compute Niederlinski Index (NI) for stability of decentralized control.
 *
 * NI = det(K) / prod( k_ii )
 *
 * If NI < 0, the closed-loop system with integral action is unstable
 * for any tuning. Necessary but not sufficient condition.
 *
 * Ref: Niederlinski (1971) "A heuristic approach to the design of
 *      linear multivariable interacting control systems", Automatica.
 */
MVIDStatus mvid_niederlinski_index(const double *K, int n, double *ni);

/**
 * Compute Condition Number of gain matrix.
 *
 * kappa(K) = sigma_max(K) / sigma_min(K)
 *
 * Large kappa → nearly singular → strong directionality → difficult control.
 *
 * For control: kappa < 10 is good, kappa > 100 is problematic.
 */
MVIDStatus mvid_gain_condition_number(const double *K, int ny, int nu,
                                       double *cond_num);

/**
 * Compute Morari Resiliency Index (MRI).
 *
 * MRI = sigma_min(K)
 *
 * Minimum singular value indicates how much input effort is needed
 * in the worst direction. Larger is better.
 *
 * Ref: Morari (1983) "Design of resilient processing plants",
 *      Chemical Engineering Science.
 */
MVIDStatus mvid_morari_resiliency_index(const double *K, int ny, int nu,
                                         double *mri);

/**
 * Pair inputs and outputs using RGA.
 *
 * Greedy algorithm: select (i,j) with RGA element closest to 1,
 * remove row i and column j, repeat.
 *
 * Returns permutation vector pair[nu] where pair[j] = i means
 * output i is paired with input j.
 */
MVIDStatus mvid_rga_pairing(const MVIDRGA *rga, int *pair);

/**
 * Compute dynamic RGA at a specific frequency.
 *
 * Lambda(omega) = G(e^{j*omega*Ts}) .* (G(e^{j*omega*Ts})^{-1})^T
 *
 * Dynamic RGA reveals frequency-dependent interaction.
 */
MVIDStatus mvid_dynamic_rga(const MVIDStateSpace *model,
                             double omega, MVIDRGA *rga_dyn);

/* ===================================================================
 * L1-L3: Miscellaneous utilities
 * =================================================================== */

MVIDStatus mvid_dataset_alloc(MVIDDataset *data, int N, int ny, int nu,
                               const char *tag);
void       mvid_dataset_free(MVIDDataset *data);

/**
 * Split dataset into estimation and validation sets.
 *
 * If ratio = 0.7, first 70% for estimation, last 30% for validation.
 */
MVIDStatus mvid_dataset_split(const MVIDDataset *data, double ratio,
                               MVIDDataset *est, MVIDDataset *valid);

MVIDStatus mvid_excitation_alloc(MVIDExcitation *exc, int length);
void       mvid_excitation_free(MVIDExcitation *exc);

MVIDStatus mvid_validation_init(MVIDValidation *v);
void       mvid_rga_free(MVIDRGA *rga);
MVIDStatus mvid_rga_alloc(MVIDRGA *rga, int ny, int nu);

void       mvid_batch_result_free(MVIDBatchResult *br);

#ifdef __cplusplus
}
#endif
#endif /* MVID_VALIDATION_H */
