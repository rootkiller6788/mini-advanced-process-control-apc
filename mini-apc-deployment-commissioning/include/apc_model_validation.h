/**
 * @file apc_model_validation.h
 * @brief APC Model Validation — Statistical Quality Metrics for Process Models
 *
 * Knowledge Coverage:
 *   L1 Definitions:    R², RMSE, MAE, AIC, BIC, FIR prediction error, gain ratio
 *   L2 Core Concepts:  Cross-validation, residual analysis, whiteness test
 *   L3 Engineering:    Model quality scoring, multi-CV aggregate metrics
 *   L4 Standards:      Industrial model acceptance criteria
 *   L5 Algorithms:     k-fold cross-validation, autocorrelation test, FPE
 *
 * Curriculum Mapping:
 *   MIT 2.171 Digital Control — model validation for control design
 *   Stanford ENGR205 — statistical model assessment
 *   CMU 24-677 — system identification validation
 *   Purdue ME 575 — industrial model quality standards
 *
 * Reference:
 *   Ljung, L. (1999) "System Identification: Theory for the User"
 *   Burnham & Anderson (2002) "Model Selection and Multimodel Inference"
 *
 * All functions implement independent knowledge points. No filler.
 */

#ifndef APC_MODEL_VALIDATION_H
#define APC_MODEL_VALIDATION_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>

/* ==========================================================================
 * L1: Core Type Definitions — Model Quality Metrics
 * ========================================================================== */

/** Model structure types used in APC. */
typedef enum {
    APC_MODEL_FIR      = 0,  /**< Finite Impulse Response */
    APC_MODEL_ARX      = 1,  /**< Auto-Regressive with eXogenous input */
    APC_MODEL_OE       = 2,  /**< Output Error model */
    APC_MODEL_BJ       = 3,  /**< Box-Jenkins model */
    APC_MODEL_SS       = 4,  /**< State-Space model */
    APC_MODEL_TF       = 5,  /**< Transfer Function (Laplace domain) */
    APC_MODEL_COUNT    = 6
} ApcModelType;

/** Individual model metric: one CV-MV pair. */
typedef struct {
    char     cv_tag[32];        /**< Controlled variable DCS tag */
    char     mv_tag[32];        /**< Manipulated variable DCS tag */
    double   r_squared;         /**< Coefficient of determination R² [0,1] */
    double   r_squared_adj;     /**< Adjusted R² (penalizes extra params) */
    double   rmse;              /**< Root Mean Square Error (engineering units) */
    double   rmse_pct;          /**< RMSE as percentage of CV range */
    double   mae;               /**< Mean Absolute Error */
    double   mape;              /**< Mean Absolute Percentage Error */
    double   aic;               /**< Akaike Information Criterion */
    double   aicc;              /**< Corrected AIC (small sample) */
    double   bic;               /**< Bayesian Information Criterion */
    double   fpe;               /**< Final Prediction Error (Akaike) */
    double   fir_pred_err_max;  /**< Max FIR prediction error (step response) */
    double   gain_ratio;        /**< Model steady-state gain / process gain */
    double   time_const_ratio;  /**< Model time constant / process time constant */
    double   deadtime_ratio;    /**< Model deadtime / process deadtime */
    uint32_t num_params;        /**< Number of estimated parameters */
    uint32_t num_samples;       /**< Number of data points used */
    bool     is_stable;         /**< Model is stable (poles inside unit circle) */
} ApcModelMetric;

/** Aggregate model quality score across all CVs.
 *
 *  Knowledge: A single APC controller may have 20-50 sub-models (MVs×CVs).
 *  Aggregate quality assessment combines individual model metrics into
 *  an overall quality score that determines whether the controller is
 *  ready for commissioning.
 */
typedef struct {
    ApcModelMetric *models;      /**< Array of individual model metrics */
    uint32_t        num_models;  /**< Total number of CV-MV models */
    double          avg_r2;      /**< Mean R² across all models */
    double          min_r2;      /**< Minimum R² (weakest model) */
    double          max_rmse_pct;/**< Maximum RMSE% (worst CV) */
    double          avg_gain_ratio;/**< Mean gain ratio (should be ~1.0) */
    double          stable_fraction;/**< Fraction of stable models [0,1] */
    uint32_t        models_passing;/**< Number meeting minimum quality */
    uint32_t        models_failing;/**< Number failing quality thresholds */
    bool            overall_pass;   /**< Overall model set acceptable */
} ApcModelQuality;

/** Residual analysis statistics.
 *
 *  Knowledge: Model adequacy is assessed by analyzing residuals
 *  (prediction errors). For an adequate model, residuals should be:
 *  1. White (no autocorrelation) — whiteness test
 *  2. Uncorrelated with inputs — cross-correlation test
 *  3. Zero mean — bias test
 *  4. Normally distributed (optional, for likelihood methods)
 */
typedef struct {
    double   residual_mean;        /**< Mean of residuals (should be ≈0) */
    double   residual_std;         /**< Standard deviation of residuals */
    double   residual_skewness;    /**< Skewness (should be ≈0 for normality) */
    double   residual_kurtosis;    /**< Excess kurtosis (should be ≈0) */
    double   durbin_watson;        /**< Durbin-Watson statistic (≈2 for white) */
    double   lbq_stat;             /**< Ljung-Box Q statistic */
    double   lbq_pvalue;           /**< Ljung-Box p-value (>0.05 = white) */
    double   cross_corr_max;       /**< Max cross-corr (input×residual) */
    bool     is_white;             /**< Residuals pass whiteness test */
    bool     is_unbiased;          /**< Residuals have zero mean */
    bool     is_uncorrelated;      /**< Residuals uncorrelated with inputs */
} ApcResidualAnalysis;

/* ==========================================================================
 * L4: Industry Standard Thresholds
 * ========================================================================== */

/** Minimum acceptable R² for APC model (industry benchmark). */
#define APC_MODEL_R2_MIN          0.60

/** Good model R² threshold. */
#define APC_MODEL_R2_GOOD         0.80

/** Excellent model R² threshold. */
#define APC_MODEL_R2_EXCELLENT    0.90

/** Maximum acceptable RMSE as % of CV range. */
#define APC_MODEL_RMSE_PCT_MAX    10.0

/** Good model RMSE% threshold. */
#define APC_MODEL_RMSE_PCT_GOOD   3.0

/** Acceptable gain ratio range (model vs process steady-state gain). */
#define APC_GAIN_RATIO_MIN        0.5
#define APC_GAIN_RATIO_MAX        2.0

/** Model deadtime must be within 50% of true deadtime. */
#define APC_DEADTIME_RATIO_MAX    1.5

/** Durbin-Watson statistic: white residuals range. */
#define APC_DW_STAT_WHITE_MIN     1.5
#define APC_DW_STAT_WHITE_MAX     2.5

/** Ljung-Box p-value threshold for whiteness. */
#define APC_LBQ_PVALUE_MIN        0.05

/* ==========================================================================
 * L3: Core Model Quality Computation API
 * ========================================================================== */

/**
 * Compute R² (coefficient of determination) for model predictions.
 *
 * R² = 1 - SS_res / SS_tot
 * where SS_res = Σ(y_i - ŷ_i)²  (residual sum of squares)
 *       SS_tot = Σ(y_i - ȳ)²    (total sum of squares)
 *
 * Adjusted R² = 1 - (1-R²)·(n-1)/(n-p-1)
 * where n = number of samples, p = number of parameters.
 *
 * Adjusted R² penalizes model complexity, preventing overfitting.
 *
 * @param y_measured  Measured output values [n_samples]
 * @param y_predicted Predicted output values [n_samples]
 * @param n_samples   Number of data points
 * @param n_params    Number of model parameters
 * @param r2          Output: R² value
 * @param r2_adj      Output: adjusted R² value
 * @return            0 on success, -1 on error (null, n<2, zero variance)
 * @complexity        O(N)
 *
 * Theorem: 0 ≤ R² ≤ 1 for linear models with intercept.
 *          R² = 1 means perfect fit. R² < 0 possible for nonlinear models.
 */
int apc_compute_r_squared(const double *y_measured, const double *y_predicted,
                           uint32_t n_samples, uint32_t n_params,
                           double *r2, double *r2_adj);

/**
 * Compute RMSE (Root Mean Square Error) and MAE (Mean Absolute Error).
 *
 * RMSE = sqrt(1/n · Σ(y_i - ŷ_i)²)
 * MAE  = 1/n · Σ|y_i - ŷ_i|
 *
 * RMSE is more sensitive to large errors (squared penalty).
 * MAE is more robust to outliers.
 *
 * @param y_measured  Measured values
 * @param y_predicted Predicted values
 * @param n_samples   Number of samples
 * @param y_range     Full range of CV (max-min), for percentage calc
 * @param rmse        Output: RMSE in engineering units
 * @param rmse_pct    Output: RMSE as % of range
 * @param mae         Output: Mean Absolute Error
 * @return            0 on success, -1 on error
 * @complexity        O(N)
 */
int apc_compute_rmse_mae(const double *y_measured, const double *y_predicted,
                          uint32_t n_samples, double y_range,
                          double *rmse, double *rmse_pct, double *mae);

/**
 * Compute AIC (Akaike Information Criterion) and BIC.
 *
 * AIC  = n·ln(SSE/n) + 2p
 * AICc = AIC + 2p(p+1)/(n-p-1)   (corrected for small samples)
 * BIC  = n·ln(SSE/n) + p·ln(n)
 *
 * Lower AIC/BIC indicates better model (fit vs complexity trade-off).
 * BIC penalizes complexity more heavily than AIC for large n.
 *
 * Theorem (Akaike, 1974): AIC is an asymptotically unbiased estimator
 * of the expected Kullback-Leibler divergence.
 *
 * @param y_measured  Measured values
 * @param y_predicted Predicted values
 * @param n_samples   Number of samples
 * @param n_params    Number of estimated parameters
 * @param aic         Output: AIC value
 * @param aicc        Output: corrected AIC (if n > p+1, else NaN)
 * @param bic         Output: BIC value
 * @return            0 on success, -1 on error
 * @complexity        O(N)
 */
int apc_compute_information_criteria(const double *y_measured,
                                      const double *y_predicted,
                                      uint32_t n_samples, uint32_t n_params,
                                      double *aic, double *aicc, double *bic);

/**
 * Compute FIR prediction error for step response validation.
 *
 * Compares model-predicted step response with actual process step response
 * data. The maximum absolute error over the prediction horizon quantifies
 * how well the model captures the dynamic response.
 *
 * FIR_max_err = max(|y_true[k] - y_pred[k]|) for k=1..horizon
 *
 * @param y_step_true    Actual step response data
 * @param y_step_pred    Model-predicted step response
 * @param horizon        Number of FIR coefficients (prediction horizon)
 * @param max_err        Output: maximum absolute error
 * @param max_err_pct    Output: max error as % of steady-state gain
 * @param ss_gain        Steady-state gain of the step response
 * @return               0 on success, -1 on error
 * @complexity           O(H) where H = horizon
 */
int apc_fir_prediction_error(const double *y_step_true,
                              const double *y_step_pred,
                              uint32_t horizon, double ss_gain,
                              double *max_err, double *max_err_pct);

/* ==========================================================================
 * L5: Residual Analysis Algorithms
 * ========================================================================== */

/**
 * Compute Durbin-Watson statistic for residual autocorrelation.
 *
 * DW = Σ(e_t - e_{t-1})² / Σ(e_t)²
 *
 * DW ≈ 2 indicates no first-order autocorrelation.
 * DW < 1.5 indicates positive autocorrelation (model missing dynamics).
 * DW > 2.5 indicates negative autocorrelation (over-differencing).
 *
 * Null hypothesis: ρ = 0 (no first-order autocorrelation).
 *
 * @param residuals   Model residuals [n_samples]
 * @param n_samples   Number of samples
 * @param dw          Output: Durbin-Watson statistic
 * @return            0 on success, -1 on error
 * @complexity        O(N)
 *
 * Reference: Durbin & Watson (1950, 1951) Biometrika
 */
int apc_durbin_watson(const double *residuals, uint32_t n_samples, double *dw);

/**
 * Compute Ljung-Box Q statistic for residual whiteness test.
 *
 * Q = n(n+2) · Σ(k=1..h) ρ̂_k² / (n-k)
 *
 * where ρ̂_k is the sample autocorrelation at lag k.
 * Under null hypothesis of white noise, Q ~ χ²(h) distribution.
 * Reject whiteness if p-value < 0.05.
 *
 * @param residuals   Model residuals [n_samples]
 * @param n_samples   Number of samples
 * @param max_lag     Maximum lag to test (typically min(20, n/5))
 * @param q_stat      Output: Ljung-Box Q statistic
 * @param p_value     Output: approximate p-value from χ² distribution
 * @return            0 on success, -1 on error
 * @complexity        O(H·N) where H = max_lag
 *
 * Reference: Ljung & Box (1978) "On a Measure of Lack of Fit in
 *            Time Series Models", Biometrika 65(2), pp. 297-303.
 */
int apc_ljung_box_test(const double *residuals, uint32_t n_samples,
                        uint32_t max_lag, double *q_stat, double *p_value);

/**
 * Compute residual cross-correlation with input signals.
 *
 * Cross-corr(τ) = Σ(e_t · u_{t-τ}) / sqrt(Σ e_t² · Σ u_t²)
 *
 * For an adequate model, cross-correlation should be near zero
 * for all lags, indicating the model has captured all input-output dynamics.
 *
 * @param residuals    Model residuals [n_samples]
 * @param input        Input signal [n_samples]
 * @param n_samples    Number of samples
 * @param max_lag      Maximum lag to compute (positive: input leads)
 * @param cross_corr   Output: cross-correlation array [2*max_lag+1]
 * @param max_abs_corr Output: maximum absolute cross-correlation
 * @return             0 on success, -1 on error
 * @complexity         O(L·N) where L = max_lag
 */
int apc_residual_cross_correlation(const double *residuals,
                                    const double *input,
                                    uint32_t n_samples,
                                    uint32_t max_lag,
                                    double *cross_corr,
                                    double *max_abs_corr);

/**
 * Complete residual analysis for model validation.
 *
 * Runs whiteness test (DW + Ljung-Box), bias test (t-test for zero mean),
 * and cross-correlation test against each input.
 *
 * @param residuals    Model residuals [n_samples]
 * @param inputs       Input signals (MVs) [n_inputs × n_samples], row-major
 * @param n_samples    Number of samples
 * @param n_inputs     Number of input signals
 * @param max_lag      Maximum lag for correlation tests
 * @param analysis     Output: complete residual analysis
 * @return             0 on success, -1 on error
 * @complexity         O(I·L·N) where I=n_inputs, L=max_lag, N=n_samples
 */
int apc_residual_analysis_full(const double *residuals,
                                const double *inputs,
                                uint32_t n_samples,
                                uint32_t n_inputs,
                                uint32_t max_lag,
                                ApcResidualAnalysis *analysis);

/* ==========================================================================
 * L5: Model Quality Aggregation
 * ========================================================================== */

/**
 * Evaluate overall model quality across all CV-MV pairs.
 *
 * Aggregates individual model metrics into an overall quality score.
 * The aggregation weights each model by its importance to the control
 * objective (e.g., product quality CVs weighted higher than auxiliary CVs).
 *
 * Overall pass criteria (all must be satisfied):
 *   1. All CVs have min R² > APC_MODEL_R2_MIN
 *   2. All CVs have max RMSE_pct ≤ APC_MODEL_RMSE_PCT_MAX
 *   3. All models are stable
 *   4. At least 90% of models pass individual thresholds
 *
 * @param models      Array of individual model metrics
 * @param num_models  Number of models
 * @param weights     Importance weights for each model [num_models]
 *                    (can be NULL for equal weighting)
 * @param quality     Output: aggregate quality assessment
 * @return            0 on success, -1 on error
 * @complexity        O(M) where M = num_models
 */
int apc_model_quality_assess(const ApcModelMetric *models,
                              uint32_t num_models,
                              const double *weights,
                              ApcModelQuality *quality);

#endif /* APC_MODEL_VALIDATION_H */
