/**
 * @file model_validation.h
 * @brief Model Validation and Selection for Process Identification
 *
 * L1: R^2, RMSE, AIC, BIC, F-test, residual whiteness
 * L2: Overfitting, parsimony principle, cross-validation
 * L3: Residual analysis: autocorrelation, cross-correlation with inputs
 * L4: Akaike's FPE theorem, Schwarz's BIC consistency
 * L5: AIC/BIC computation, k-fold cross-validation, Ljung-Box test
 * L6: Model selection for FOPDT vs SOPDT, IPDT vs FOPDT+integrator
 * L7: Model quality metrics for APC (Honeywell, AspenTech)
 * L8: Bayesian model selection, WAIC, DIC, posterior predictive checks
 * L9: Automated model selection for digital twins
 *
 * Refs: Ljung (1999), Akaike (1974), Schwarz (1978), Gelman et al. (2013)
 */

#ifndef MODEL_VALIDATION_H
#define MODEL_VALIDATION_H

#include <stddef.h>

/** Compute R-squared: 1 - SS_res / SS_tot.
 *  Range: (-inf, 1]. 1 = perfect fit, 0 = no better than mean.
 *  Negative values indicate model worse than constant mean.
 *  Complexity: O(n)
 */
double mi_r_squared(const double *y, const double *y_hat, size_t n);

/** Compute RMSE: sqrt( sum((y-y_hat)^2) / n ).
 *  Same units as y. Lower is better. O(n).
 */
double mi_rmse(const double *y, const double *y_hat, size_t n);

/** Compute NRMSE fit percent: 100 * (1 - ||y-y_hat|| / ||y-mean(y)||).
 *  Standard metric in system identification (Ljung, 1999, Ch.16).
 *  Range: (-inf, 100]. 100 = perfect, 0 = no better than mean.
 */
double mi_fit_percent(const double *y, const double *y_hat, size_t n);

/** Akaike Information Criterion: AIC = n*ln(RSS/n) + 2*k.
 *  Lower is better. Penalizes complexity (k parameters).
 *  Derivation (Akaike, 1974): minimizes expected Kullback-Leibler divergence.
 */
double mi_aic(size_t n, double rss, int k);

/** Corrected AIC for small samples: AICc = AIC + 2k(k+1)/(n-k-1).
 *  Recommended when n/k < 40 (Burnham & Anderson, 2002).
 */
double mi_aicc(size_t n, double rss, int k);

/** Bayesian Information Criterion: BIC = n*ln(RSS/n) + k*ln(n).
 *  Consistent: selects true model as n -> inf (Schwarz, 1978).
 *  Heavier penalty than AIC for large n.
 */
double mi_bic(size_t n, double rss, int k);

/** F-test for nested model comparison.
 *  F = ((RSS_simple - RSS_complex) / (df_simple - df_complex))
 *      / (RSS_complex / df_complex)
 *  H0: simpler model is adequate (no significant improvement).
 *  Returns F-statistic value (>0).
 */
double mi_f_test_statistic(double rss_simple, int df_simple,
                           double rss_complex, int df_complex);

/** Autocorrelation of residuals at lag tau.
 *  r_tau = sum_{k=tau+1}^n (e_k * e_{k-tau}) / sum_{k=1}^n e_k^2
 *  White residuals have r_tau approx 0 for tau > 0.
 */
double mi_residual_autocorr(const double *e, size_t n, int lag);

/** Ljung-Box portmanteau test for residual whiteness.
 *  Q = n*(n+2) * sum_{tau=1}^h r_tau^2 / (n - tau)
 *  Under H0 (white noise): Q ~ chi^2(h) approximately.
 *  Returns Q statistic.
 */
double mi_ljung_box_q(const double *e, size_t n, int max_lag);

/** Cross-correlation between residuals and input at lag tau.
 *  r_ue(tau) = sum u_k * e_{k+tau} / sqrt(sum u_k^2 * sum e_k^2)
 *  For valid model, r_ue(tau) approx 0 for all tau.
 */
double mi_cross_corr_ue(const double *u, const double *e, size_t n, int lag);

/** k-fold cross-validation RMSE.
 *  Splits data into k folds, trains on k-1, tests on holdout.
 *  Returns average test RMSE across folds.
 *  O(k * n * p) where p = parameters.
 */
double mi_cross_validate_rmse(const double *y, const double *u, size_t n,
                              int k_folds, int na, int nb, int nk);

/** Model probability via AIC weights (Akaike weights).
 *  w_i = exp(-0.5 * delta_AIC_i) / sum_j exp(-0.5 * delta_AIC_j)
 *  where delta_AIC_i = AIC_i - min(AIC).
 *  Represents probability that model i is the best among candidates.
 */
int mi_aic_weights(const double *aic_values, int n_models, double *weights);

/** Compute Durbin-Watson statistic for first-order autocorrelation.
 *  DW = sum_{k=2}^n (e_k - e_{k-1})^2 / sum_{k=1}^n e_k^2
 *  DW approx 2 for no autocorrelation, < 2 for positive, > 2 for negative.
 */
double mi_durbin_watson(const double *e, size_t n);

/** Variance inflation factor for multicollinearity detection.
 *  VIF_j = 1 / (1 - R_j^2) where R_j^2 from regressing x_j on other x's.
 *  VIF > 10 indicates significant collinearity (rule of thumb).
 *  For 2-parameter model: VIF = 1 / (1 - r_12^2).
 */
double mi_vif(double r_squared_j);

/** Information criteria for model order selection.
 *  Evaluates AIC, AICc, BIC for ARX(na, nb) candidate and returns
 *  the recommended order based on minimum AICc.
 */
int mi_select_arx_order(const double *y, const double *u, size_t N,
                        int max_na, int max_nb, int nk,
                        int *best_na, int *best_nb);

/** Compute MDL (Minimum Description Length) criterion.
 *  MDL = -log(L_hat) + 0.5 * k * log(N)
 *  Equivalent to BIC/2 up to constants. Based on Rissanen (1978).
 */
double mi_mdl(size_t n, double rss, int k);

#endif /* MODEL_VALIDATION_H */
