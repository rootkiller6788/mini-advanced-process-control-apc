/**
 * @file rto_reconciliation.h
 * @brief Data Reconciliation and Parameter Estimation for RTO
 *
 * Before optimization, process measurements must be reconciled to satisfy
 * material and energy balances (conservation laws). This module implements
 * weighted least-squares data reconciliation, gross error detection,
 * and model parameter estimation for updating the RTO model.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Measurement, reconciled value, gross error, redundancy
 *   L2 Core Concepts: Mass/energy balance closure, observable/unobservable
 *   L3 Engineering Structures: Measurement covariance, constraint Jacobian
 *   L4 Fundamental Laws: Conservation laws, maximum likelihood estimation
 *   L5 Algorithms: WLS reconciliation, gross error detection, parameter estimation
 *
 * @ref Narasimhan & Jordache (2000) - Data Reconciliation and Gross Error
 *      Detection: An Intelligent Use of Process Data
 * @ref Romagnoli & Sanchez (2000) - Data Processing and Reconciliation
 *      for Chemical Process Operations
 * @ref Crowe et al. (1983) - "Reconciliation of process flow rates by
 *      matrix projection" (AIChE J.)
 *
 * Nine-School Alignment:
 * - MIT 2.171: State estimation, Kalman filtering
 * - Stanford ENGR205: Data reconciliation in process industries
 * - Berkeley ME233: Estimation theory
 * - CMU 24-677: Process data analytics
 * - Georgia Tech AE 6530: Optimal estimation
 * - Purdue ME 575: Industrial data reconciliation
 * - RWTH Aachen: Datenvalidierung und -rekonziliation
 * - Tsinghua: 数据协调与参数估计
 * - ISA-95: Data quality for production operations
 */

#ifndef RTO_RECONCILIATION_H
#define RTO_RECONCILIATION_H

#include <stddef.h>
#include "rto_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Data Reconciliation Definitions
 * ========================================================================== */

/** Measurement status — is this value measured, unmeasured, or virtual? */
typedef enum {
    RTO_MEAS_MEASURED   = 0,
    RTO_MEAS_UNMEASURED = 1,
    RTO_MEAS_VIRTUAL    = 2, /**< computed from other measurements */
    RTO_MEAS_REDUNDANT  = 3, /**< measured but also calculable */
    RTO_MEAS_OBSERVABLE = 4  /**< unmeasured but determinable */
} RtoMeasurementType;

/** Gross error type classification. */
typedef enum {
    RTO_GE_NONE        = 0,
    RTO_GE_BIAS        = 1,   /**< systematic offset */
    RTO_GE_DRIFT       = 2,   /**< gradual change */
    RTO_GE_OUTLIER     = 3,   /**< single-point outlier */
    RTO_GE_LOST_SIGNAL = 4,   /**< frozen/stale value */
    RTO_GE_NOISE_SPIKE = 5    /**< temporary noise burst */
} RtoGrossErrorType;

/** A single measurement point with reconciliation metadata. */
typedef struct {
    char                tag[32];
    RtoMeasurementType  type;
    double              measured_value;
    double              reconciled_value;
    double              adjustment;        /**< reconciled - measured */
    double              std_dev;            /**< measurement standard deviation */
    double              weight;             /**< 1/σ² for WLS */
    double              normalized_residual; /**< (meas - rec)/σ */
    int                 has_gross_error;
    RtoGrossErrorType   ge_type;
    double              lower_limit;
    double              upper_limit;
    int                 index;
} RtoMeasurement;

/** Balance equation: a linear equality constraint on measurements.
 *  Form: a₁·m₁ + a₂·m₂ + ... + a_k·m_k = b */
typedef struct {
    char     name[48];
    int     *measurement_indices;
    double  *coefficients;
    int      n_terms;
    double   rhs;                  /**< RHS constant (typically 0 for mass balance) */
    double   tolerance;            /**< acceptable imbalance tolerance */
    int      index;
} RtoBalanceEquation;

/** Data reconciliation problem definition. */
typedef struct {
    RtoMeasurement     *measurements;
    int                 n_measurements;
    int                 capacity;
    RtoBalanceEquation *balances;
    int                 n_balances;
    int                 bal_capacity;
    double             *measurement_vector;    /**< current measured values */
    double             *reconciled_vector;     /**< reconciled values */
    double              objective_value;       /**< WLS objective at solution */
    int                 n_iterations;
    int                 converged;
} RtoReconciliationProblem;

/** Gross error detection test results. */
typedef struct {
    int      measurement_index;
    int      has_gross_error;
    double   test_statistic;       /**< measurement test statistic */
    double   critical_value;       /**< threshold at given confidence */
    double   p_value;
    RtoGrossErrorType error_type;
    double   estimated_bias;
    double   confidence_level;
} RtoGrossErrorResult;

/** Parameter estimation problem for model updating. */
typedef struct {
    int      n_params;             /**< number of model parameters to estimate */
    int      n_measurements;      /**< number of measurements for fitting */
    double  *params;              /**< current parameter estimates */
    double  *param_lb;            /**< parameter lower bounds */
    double  *param_ub;            /**< parameter upper bounds */
    double  *param_std_err;       /**< parameter standard errors */
    double  *sensitivity_matrix;  /**< n_meas × n_params Jacobian */
    double  *hessian_approx;      /**< n_params × n_params approx Hessian */
    double   residual_norm;       /**< ||y_meas - y_model||² */
    double   r_squared;           /**< goodness of fit */
    int      converged;
    int      n_iterations;
} RtoParameterEstimation;

/* ==========================================================================
 * L5: Data Reconciliation Algorithms
 * ========================================================================== */

/**
 * Initialize reconciliation problem with capacities.
 */
void rto_recon_init(RtoReconciliationProblem *prob,
                     int meas_capacity, int bal_capacity);

/** Free reconciliation problem allocations. */
void rto_recon_free(RtoReconciliationProblem *prob);

/**
 * Add a measurement to the reconciliation problem.
 * Returns index or -1 on failure.
 */
int rto_recon_add_measurement(RtoReconciliationProblem *prob,
                               const char *tag, RtoMeasurementType type,
                               double value, double std_dev,
                               double lo_limit, double hi_limit);

/**
 * Add a balance equation (material/energy balance).
 * Returns index or -1 on failure.
 */
int rto_recon_add_balance(RtoReconciliationProblem *prob,
                           const char *name,
                           const int *meas_indices,
                           const double *coefficients,
                           int n_terms, double rhs, double tolerance);

/**
 * Update all measurement values from current process data.
 * Complexity: O(n_measurements)
 */
void rto_recon_update_measurements(RtoReconciliationProblem *prob,
                                    const double *values);

/**
 * Solve data reconciliation using Weighted Least Squares.
 *
 * min (y - ŷ)ᵀ Σ⁻¹ (y - ŷ)
 * s.t. A·ŷ = b  (balance equations)
 *
 * Solution via QP formulation or direct matrix projection (Crowe's method):
 * ŷ = (I - Σ·Aᵀ·(A·Σ·Aᵀ)⁻¹·A)·y + Σ·Aᵀ·(A·Σ·Aᵀ)⁻¹·b
 *
 * Reference: Crowe et al. (1983) AIChE J. 29(6):881-890
 * Complexity: O(m³ + n·m²) where m = n_balances, n = n_measurements
 */
int rto_recon_solve(RtoReconciliationProblem *prob, int max_iter, double tol);

/**
 * Detect gross errors using the Measurement Test (MT).
 *
 * For each measurement i:
 *   z_i = (y_i - ŷ_i) / σ_{adjusted,i}
 *
 * If |z_i| > z_critical → gross error suspected.
 *
 * Reference: Narasimhan & Jordache (2000), Ch.4
 * Complexity: O(n_measurements)
 */
RtoGrossErrorResult rto_recon_gross_error_test(
    const RtoReconciliationProblem *prob,
    int measurement_index,
    double confidence_level);

/**
 * Global Test (GT) for overall data quality.
 * χ² = (y - ŷ)ᵀ Σ⁻¹ (y - ŷ)
 * Under H0 (no gross errors), χ² ∼ χ²(df) where df = n_balances.
 *
 * Returns the χ² statistic and whether H0 is rejected.
 * Complexity: O(n_measurements²)
 */
double rto_recon_global_test(const RtoReconciliationProblem *prob,
                              int *reject_h0, double alpha);

/**
 * Classify measurements as observable/unobservable based on balance structure.
 * Uses matrix analysis of the balance coefficient matrix.
 *
 * Complexity: O(n_balances³)
 */
void rto_recon_classify_observability(RtoReconciliationProblem *prob);

/**
 * Compute measurement redundancy level.
 * redundancy = number of measurements - rank(balance matrix)
 *
 * Complexity: O(n_balances · n_measurements)
 */
int rto_recon_redundancy(const RtoReconciliationProblem *prob);

/* ==========================================================================
 * L5: Parameter Estimation Algorithms
 * ========================================================================== */

/**
 * Initialize parameter estimation structure.
 */
void rto_param_est_init(RtoParameterEstimation *est,
                         int n_params, int n_meas);

/** Free parameter estimation allocations. */
void rto_param_est_free(RtoParameterEstimation *est);

/**
 * Estimate parameters using Gauss-Newton method.
 *
 * min ||y_meas - f(p)||²
 *
 * At each iteration:
 *   p_{k+1} = p_k + (JᵀJ)⁻¹ Jᵀ (y_meas - f(p_k))
 *
 * where J = sensitivity matrix ∂f/∂p.
 *
 * Reference: Björck (1996) - Numerical Methods for Least Squares Problems
 * Complexity: O(k·(n_params³ + n_params·n_meas)) for k iterations
 */
int rto_param_est_gauss_newton(RtoParameterEstimation *est,
                                double *params,
                                void (*model_func)(const double *params,
                                                    double *y_model,
                                                    void *user_data),
                                void (*sensitivity_func)(const double *params,
                                                          double *J,
                                                          void *user_data),
                                const double *y_measured,
                                void *user_data,
                                int max_iter, double tol);

/**
 * Compute R² goodness of fit.
 *
 * R² = 1 - SS_res / SS_tot
 *
 * Complexity: O(n)
 */
double rto_param_est_r_squared(const double *y_measured,
                                const double *y_predicted, int n);

/**
 * Compute AIC (Akaike Information Criterion) for model selection.
 * AIC = n·ln(RSS/n) + 2·k
 *
 * Complexity: O(n)
 */
double rto_param_est_aic(const double *y_measured,
                          const double *y_predicted,
                          int n, int n_params);

/**
 * Exponential filter for parameter smoothing across RTO cycles.
 * p_filtered = α·p_new + (1-α)·p_old
 *
 * Complexity: O(n_params)
 */
void rto_param_filter(double *p_filtered, const double *p_new,
                       int n_params, double alpha);

/**
 * Get measurement type name string.
 */
const char *rto_meas_type_name(RtoMeasurementType type);

/**
 * Get gross error type name string.
 */
const char *rto_ge_type_name(RtoGrossErrorType type);

#ifdef __cplusplus
}
#endif

#endif /* RTO_RECONCILIATION_H */
