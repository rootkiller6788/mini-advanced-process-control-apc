/**
 * @file gpc_model.h
 * @brief System identification and model structures for GPC
 *
 * Reference: Ljung, L. (1999) "System Identification: Theory for the User"
 *   Prentice Hall, 2nd Edition.
 *
 * Reference: Clarke, D.W. et al. (1987) "Generalized Predictive Control"
 *   Automatica, 23(2).
 *
 * Knowledge Coverage:
 *   L3: ARX, ARMAX, OE, BJ model structures
 *   L4: Recursive Least Squares (RLS) identification
 *   L5: Step-test data processing, model order selection
 *   L6: Process identification from plant step-test data
 *
 * Course Mapping:
 *   MIT 2.171: System Identification
 *   Stanford ENGR205: Process Model Identification
 *   Berkeley ME233: Recursive Parameter Estimation
 */

#ifndef GPC_MODEL_H
#define GPC_MODEL_H

#include "gpc_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================*
 * L3: Extended Model Structures                                             *
 *===========================================================================*/

/**
 * ARX model (Auto-Regressive with eXogenous input):
 *   A(z^-1) y(t) = B(z^-1) u(t-d-1) + e(t)
 *
 * This is the simplest input-output model. Used as the starting point
 * for GPC model identification.
 */
typedef struct {
    gpc_polynomial_t a;
    gpc_polynomial_t b;
    uint32_t         delay;
    double           ts;
} gpc_arx_model_t;

/**
 * ARMAX model (Auto-Regressive Moving-Average with eXogenous input):
 *   A(z^-1) y(t) = B(z^-1) u(t-d-1) + C(z^-1) e(t)
 *
 * Extends ARX with a moving-average noise model C(z^-1).
 * More flexible noise modeling than ARX.
 */
typedef struct {
    gpc_polynomial_t a;
    gpc_polynomial_t b;
    gpc_polynomial_t c;
    uint32_t         delay;
    double           ts;
} gpc_armax_model_t;

/**
 * Output Error (OE) model:
 *   y(t) = [B(z^-1)/F(z^-1)] u(t-d-1) + e(t)
 *
 * Separates deterministic dynamics (B/F) from noise. Useful when
 * noise characteristics differ from process dynamics.
 */
typedef struct {
    gpc_polynomial_t b;
    gpc_polynomial_t f;
    uint32_t         delay;
    double           ts;
} gpc_oe_model_t;

/**
 * Box-Jenkins (BJ) model:
 *   y(t) = [B(z^-1)/F(z^-1)] u(t-d-1) + [C(z^-1)/D(z^-1)] e(t)
 *
 * Most general linear SISO model structure. Separate parameterizations
 * for process dynamics and noise dynamics.
 */
typedef struct {
    gpc_polynomial_t b;
    gpc_polynomial_t f;
    gpc_polynomial_t c;
    gpc_polynomial_t d;
    uint32_t         delay;
    double           ts;
} gpc_bj_model_t;

/*===========================================================================*
 * L3: Step-Test Data Structure                                              *
 *===========================================================================*/

/**
 * Step-test data record.
 *
 * In industrial APC projects, a step test is performed to collect
 * input-output data for model identification. The process is excited
 * with step changes in the manipulated variable (MV), and the
 * controlled variable (CV) response is recorded.
 */
typedef struct {
    double*  time;          /**< Time stamps [seconds]                    */
    double*  u;             /**< Input signal (MV) values                 */
    double*  y;             /**< Output signal (CV) values                */
    uint32_t num_samples;   /**< Number of data points                    */
    double   ts;            /**< Sampling interval [seconds]              */
    double   u_init;        /**< Initial input value                      */
    double   y_init;        /**< Initial output value                     */
    uint32_t step_index;    /**< Sample index where step was applied      */
    double   step_magnitude; /**< Magnitude of the applied step           */
} gpc_step_test_data_t;

/*===========================================================================*
 * L3: Identification Result                                                 *
 *===========================================================================*/

/**
 * System identification result.
 * Contains the identified model parameters and quality metrics.
 */
typedef struct {
    gpc_carima_model_t model;    /**< Identified CARIMA model              */
    double             fit;      /**< Model fit percentage [0-100]         */
    double             rmse;     /**< Root Mean Square Error               */
    double             aic;      /**< Akaike Information Criterion         */
    double             bic;      /**< Bayesian Information Criterion       */
    double             fpe;      /**< Final Prediction Error               */
    double*            residuals; /**< Prediction residuals (y - y_hat)    */
    uint32_t           resid_len; /**< Length of residuals array           */
    uint32_t           na_order; /**< Identified A-polynomial order        */
    uint32_t           nb_order; /**< Identified B-polynomial order        */
} gpc_id_result_t;

/*===========================================================================*
 * L4: Recursive Least Squares (RLS) State                                   *
 *===========================================================================*/

/**
 * RLS estimator state with exponential forgetting factor.
 *
 * Algorithm (Ljung 1999, Ch. 11):
 *   theta(t) = theta(t-1) + K(t) * [y(t) - phi^T(t) * theta(t-1)]
 *   K(t)     = P(t-1) * phi(t) / [lambda + phi^T(t) * P(t-1) * phi(t)]
 *   P(t)     = [I - K(t) * phi^T(t)] * P(t-1) / lambda
 *
 * where:
 *   theta = parameter vector
 *   phi   = regression vector
 *   P     = covariance matrix
 *   lambda = forgetting factor (0 < lambda <= 1)
 */
typedef struct {
    double*  theta;         /**< Parameter estimates [n_params]           */
    double*  P;             /**< Covariance matrix [n_params x n_params]  */
    double*  phi;           /**< Regression vector [n_params]             */
    double*  K;             /**< Kalman gain vector [n_params]            */
    double*  temp;          /**< Workspace for P*phi [n_params]           */
    uint32_t n_params;      /**< Number of parameters to estimate         */
    double   lambda;        /**< Forgetting factor (typ. 0.95 - 0.999)    */
    double   y_hat;         /**< One-step-ahead prediction                */
    double   pred_error;    /**< Prediction error: y(t) - y_hat           */
    uint32_t iteration;     /**< Number of data points processed          */
} gpc_rls_state_t;

/*===========================================================================*
 * L5: Model Order Selection Criteria                                        *
 *===========================================================================*/

/**
 * Model order candidates for identification.
 * Used to search over (na, nb) pairs to find the optimal model order.
 */
typedef struct {
    uint32_t na;            /**< A-polynomial order candidate              */
    uint32_t nb;            /**< B-polynomial order candidate              */
    double   aic_val;       /**< AIC value for this order pair            */
    double   bic_val;       /**< BIC value for this order pair            */
    double   fit_val;       /**< Model fit percentage                     */
} gpc_order_candidate_t;

/**
 * Identification configuration.
 */
typedef struct {
    uint32_t na_min;        /**< Minimum A-polynomial order to try        */
    uint32_t na_max;        /**< Maximum A-polynomial order to try        */
    uint32_t nb_min;        /**< Minimum B-polynomial order to try        */
    uint32_t nb_max;        /**< Maximum B-polynomial order to try        */
    double   lambda;        /**< Forgetting factor for RLS                */
    double   delta;         /**< Initial covariance scaling P0 = delta*I  */
    bool     use_bic;       /**< Use BIC for order selection (else AIC)   */
    uint32_t validation_ratio; /**< Percentage of data for validation     */
} gpc_id_config_t;

/*===========================================================================*
 * L5: Extended Least Squares (ELS) for ARMAX                                *
 *===========================================================================*/

/**
 * Extended Least Squares state for ARMAX model identification.
 *
 * ELS extends RLS by including past prediction errors in the regression
 * vector to estimate the C-polynomial of ARMAX models.
 *
 * The regression vector includes:
 *   phi(t) = [-y(t-1), ..., -y(t-na), u(t-d-1), ..., u(t-d-nb-1),
 *              eps(t-1), ..., eps(t-nc)]
 *
 * where eps(t) = y(t) - phi^T(t) * theta(t-1) is the a-posteriori error.
 */
typedef struct {
    gpc_rls_state_t rls;       /**< Underlying RLS estimator               */
    double*         eps_history; /**< Past prediction errors buffer        */
    uint32_t        nc;        /**< C-polynomial order                     */
    uint32_t        na;        /**< A-polynomial order                     */
    uint32_t        nb;        /**< B-polynomial order                     */
    uint32_t        delay;     /**< System delay                           */
} gpc_els_state_t;

/*===========================================================================*
 * L6: Process Reaction Curve Method                                         *
 *===========================================================================*/

/**
 * Process Reaction Curve (PRC) fit result.
 *
 * The PRC method fits a First-Order-Plus-Dead-Time (FOPDT) model
 * to step-response data:
 *   G(s) = K * exp(-theta*s) / (tau*s + 1)
 *
 * where:
 *   K     = process gain
 *   tau   = time constant
 *   theta = dead time
 */
typedef struct {
    double K;           /**< Process static gain (Delta_y / Delta_u)       */
    double tau;         /**< Time constant [seconds]                       */
    double theta;       /**< Dead time [seconds]                           */
    double fit_quality; /**< R-squared of the fit                          */
} gpc_fopdt_model_t;

/**
 * Second-Order-Plus-Dead-Time (SOPDT) model:
 *   G(s) = K * exp(-theta*s) / [(tau1*s + 1)(tau2*s + 1)]
 */
typedef struct {
    double K;
    double tau1;
    double tau2;
    double theta;
    double fit_quality;
} gpc_sopdt_model_t;

/*===========================================================================*
 * Public API: Model Initialization                                          *
 *===========================================================================*/

void gpc_arx_init(gpc_arx_model_t* model);
void gpc_armax_init(gpc_armax_model_t* model);
void gpc_oe_init(gpc_oe_model_t* model);
void gpc_bj_init(gpc_bj_model_t* model);
void gpc_step_test_data_init(gpc_step_test_data_t* data);
void gpc_id_config_init(gpc_id_config_t* config);
void gpc_id_result_init(gpc_id_result_t* result);

/*===========================================================================*
 * Public API: System Identification                                         *
 *===========================================================================*/

/**
 * Identify ARX model from input-output data using Least Squares.
 *
 * Solves the normal equations:
 *   theta = (Phi^T * Phi)^(-1) * Phi^T * Y
 *
 * via QR decomposition for numerical stability.
 *
 * @param data   Input-output data
 * @param na     Order of A polynomial
 * @param nb     Order of B polynomial
 * @param delay  Input delay (samples)
 * @param result [out] Identification result
 * @return GPC_SUCCESS or error code
 *
 * O(N * (na+nb)^2) where N = number of samples.
 */
gpc_status_t
gpc_identify_arx_ls(const gpc_step_test_data_t* data,
                    uint32_t na, uint32_t nb, uint32_t delay,
                    gpc_id_result_t* result);

/**
 * Recursive Least Squares (RLS) single-step update.
 *
 * Processes one new data point (u, y) and updates parameter estimates.
 * Implements the RLS algorithm with exponential forgetting.
 *
 * @param state  RLS estimator state (updated in-place)
 * @param y_new  New output measurement
 * @param u_new  New input value
 * @return Prediction error e(t) = y(t) - y_hat(t)
 *
 * O(n_params^2) per call.
 */
double
gpc_rls_update(gpc_rls_state_t* state, double y_new, double u_new);

/**
 * Initialize RLS estimator for ARX model structure.
 *
 * @param state    [out] RLS state to initialize
 * @param na       A-polynomial order
 * @param nb       B-polynomial order
 * @param delay    Input delay
 * @param lambda   Forgetting factor
 * @param delta    Initial covariance: P(0) = delta * I
 *
 * O((na+nb)^3) for initial covariance setup.
 */
gpc_status_t
gpc_rls_init_arx(gpc_rls_state_t* state,
                 uint32_t na, uint32_t nb, uint32_t delay,
                 double lambda, double delta);

/**
 * Free RLS estimator memory.
 */
void
gpc_rls_free(gpc_rls_state_t* state);

/**
 * Extract CARIMA model from RLS parameter estimates.
 *
 * Converts the raw parameter vector theta into structured A and B
 * polynomials of a CARIMA model.
 *
 * @param state  Trained RLS state
 * @param model  [out] CARIMA model
 * @param na     A-polynomial order
 * @param nb     B-polynomial order
 * @param delay  Input delay
 */
void
gpc_rls_extract_model(const gpc_rls_state_t* state,
                      gpc_carima_model_t* model,
                      uint32_t na, uint32_t nb, uint32_t delay);

/**
 * Compute identification quality metrics.
 *
 * Calculates:
 *   - RMSE (Root Mean Square Error)
 *   - AIC = N * ln(RSS/N) + 2*k
 *   - BIC = N * ln(RSS/N) + k * ln(N)
 *   - FPE = RSS * (N+k) / (N-k)
 *   - Model fit = 100 * (1 - ||y - y_hat|| / ||y - mean(y)||)
 *
 * where RSS = residual sum of squares, N = samples, k = parameters.
 */
void
gpc_compute_id_metrics(const double* y, const double* y_hat,
                       uint32_t n_samples, uint32_t n_params,
                       gpc_id_result_t* result);

/**
 * Automatic order selection by scanning (na, nb) grid.
 *
 * Tests all orders in [na_min..na_max] x [nb_min..nb_max],
 * identifies each model via LS, evaluates via AIC/BIC,
 * and returns the best model.
 *
 * O(N * max_order^2 * n_pairs) for grid search.
 */
gpc_status_t
gpc_auto_order_select(const gpc_step_test_data_t* data,
                      const gpc_id_config_t* config,
                      gpc_id_result_t* result);

/*===========================================================================*
 * Public API: Step-Test Data Processing                                     *
 *===========================================================================*/

/**
 * Load step-test data from arrays.
 * O(num_samples).
 */
gpc_status_t
gpc_step_test_load(gpc_step_test_data_t* data,
                   const double* time, const double* u, const double* y,
                   uint32_t num_samples, double ts);

/**
 * Detect step changes in input signal.
 * Returns the number of detected steps; fills step_indices and magnitudes.
 * A step is detected when |u[i] - u[i-1]| > threshold.
 */
uint32_t
gpc_detect_steps(const gpc_step_test_data_t* data,
                 double threshold,
                 uint32_t* step_indices,
                 double* step_magnitudes,
                 uint32_t max_steps);

/**
 * Estimate dead-time from step-test data using cross-correlation.
 *
 * The dead-time is the lag at which the cross-correlation between
 * input and output (after mean removal) reaches its first peak
 * exceeding the significance threshold.
 *
 * O(N^2) naive, O(N log N) using FFT internally.
 */
uint32_t
gpc_estimate_delay_xcorr(const gpc_step_test_data_t* data);

/**
 * Remove mean and linear trend from a signal.
 * O(n).
 */
void
gpc_detrend(double* signal, uint32_t n);

/**
 * Apply low-pass Butterworth filter (2nd order) to signal.
 * O(n).
 */
void
gpc_butterworth_filter(const double* input, double* output, uint32_t n,
                       double cutoff_freq, double ts);

/*===========================================================================*
 * Public API: Process Reaction Curve                                        *
 *===========================================================================*/

/**
 * Fit FOPDT model to step response data using the two-point method.
 *
 * The two-point method finds the times t28 and t63 where the response
 * reaches 28.3% and 63.2% of the final value, then:
 *   tau   = 1.5 * (t63 - t28)
 *   theta = t63 - tau
 *
 * O(n).
 */
gpc_status_t
gpc_fit_fopdt_two_point(const gpc_step_test_data_t* data,
                        gpc_fopdt_model_t* model);

/**
 * Fit FOPDT model using nonlinear least-squares (Levenberg-Marquardt).
 *
 * Minimizes: sum (y_data - y_model(K, tau, theta))^2
 *
 * More accurate than two-point method but requires iterative optimization.
 * O(max_iter * n).
 */
gpc_status_t
gpc_fit_fopdt_lm(const gpc_step_test_data_t* data,
                 gpc_fopdt_model_t* initial_guess,
                 gpc_fopdt_model_t* model,
                 uint32_t max_iter, double tol);

/**
 * Fit SOPDT model to step response data using nonlinear least-squares.
 */
gpc_status_t
gpc_fit_sopdt_lm(const gpc_step_test_data_t* data,
                 gpc_sopdt_model_t* initial_guess,
                 gpc_sopdt_model_t* model,
                 uint32_t max_iter, double tol);

/**
 * Convert continuous FOPDT to discrete CARIMA model.
 *
 * Uses zero-order-hold discretization:
 *   G(z) = K * (1 - exp(-Ts/tau)) * z^{-d-1} / (1 - exp(-Ts/tau) * z^{-1})
 *
 * where d = floor(theta / Ts).
 */
gpc_status_t
gpc_fopdt_to_carima(const gpc_fopdt_model_t* fopdt,
                    double ts,
                    gpc_carima_model_t* carima);

/**
 * Convert continuous SOPDT to discrete CARIMA model.
 * Uses pole-zero matching and ZOH discretization.
 */
gpc_status_t
gpc_sopdt_to_carima(const gpc_sopdt_model_t* sopdt,
                    double ts,
                    gpc_carima_model_t* carima);

/*===========================================================================*
 * Public API: ELS for ARMAX                                                 *
 *===========================================================================*/

/** Initialize ELS state for ARMAX identification. */
gpc_status_t
gpc_els_init(gpc_els_state_t* state,
             uint32_t na, uint32_t nb, uint32_t nc, uint32_t delay,
             double lambda, double delta);

/** Single-step ELS update. Returns prediction error. */
double
gpc_els_update(gpc_els_state_t* state, double y_new, double u_new);

/** Extract ARMAX model from ELS estimates. */
void
gpc_els_extract_model(const gpc_els_state_t* state,
                      gpc_armax_model_t* model);

/** Free ELS state memory. */
void
gpc_els_free(gpc_els_state_t* state);

/*===========================================================================*
 * Public API: Data Validation & Preprocessing                               *
 *===========================================================================*/

/** Check data for NaN/Inf values. Returns count of bad samples. */
uint32_t
gpc_data_check_nan_inf(const double* data, uint32_t n);

/** Compute signal-to-noise ratio (SNR) in dB. */
double
gpc_compute_snr(const double* signal, uint32_t n);

/** Split data into estimation and validation sets. */
void
gpc_split_data(const gpc_step_test_data_t* data,
               uint32_t estimation_ratio_pct,
               gpc_step_test_data_t* estimation_set,
               gpc_step_test_data_t* validation_set);

/** Free step-test data memory. */
void
gpc_step_test_data_free(gpc_step_test_data_t* data);

/** Free identification result memory. */
void
gpc_id_result_free(gpc_id_result_t* result);

#ifdef __cplusplus
}
#endif

#endif /* GPC_MODEL_H */
