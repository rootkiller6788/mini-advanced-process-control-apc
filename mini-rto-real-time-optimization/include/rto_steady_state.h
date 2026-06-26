/**
 * @file rto_steady_state.h
 * @brief Steady-State Detection for Real-Time Optimization
 *
 * Before RTO can execute, the process must be at (or near) steady state.
 * This module implements statistical tests to detect steady-state conditions
 * in noisy industrial process data.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Steady state, SS detection window, SS identifier
 *   L2 Core Concepts: Statistical hypothesis testing, variance ratio, mean stability
 *   L3 Engineering Structures: Moving window statistics, exponential filtering
 *   L4 Fundamental Laws: F-distribution, Student's t-distribution, R-statistic theory
 *   L5 Algorithms: F-test, t-test, R-test (Cao & Rhinehart), composite SS detection
 *
 * @ref Cao & Rhinehart (1995) - "An efficient method for on-line identification
 *      of steady state" (Journal of Process Control)
 * @ref Rhinehart (2013) - "Automated steady and transient state identification
 *      in noisy processes" (ACC 2013)
 * @ref Kelly & Hedengren (2013) - "A steady-state detection framework using
 *      hypothesis testing and wavelet analysis"
 *
 * Nine-School Alignment:
 * - MIT 2.171: Statistical signal processing for control
 * - Stanford ENGR205: Process monitoring and diagnostics
 * - Berkeley ME233: Statistical methods in control
 * - CMU 24-677: Advanced process monitoring
 * - Georgia Tech AE 6530: Estimation and detection theory
 * - Purdue ME 575: Industrial steady-state detection
 * - RWTH Aachen: Stationaritätserkennung für Prozessoptimierung
 * - Tsinghua: 过程稳态检测方法
 * - ISA-106: Procedure automation prerequisites
 */

#ifndef RTO_STEADY_STATE_H
#define RTO_STEADY_STATE_H

#include <stddef.h>
#include "rto_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Steady-State Detection Definitions
 * ========================================================================== */

/** Steady-state detection status. */
typedef enum {
    SS_STATUS_UNKNOWN    = 0,
    SS_STATUS_TRANSIENT  = 1,
    SS_STATUS_LIKELY_SS  = 2,
    SS_STATUS_CONFIRMED  = 3,
    SS_STATUS_INSUFFICIENT_DATA = 4
} RtoSSStatus;

/** Steady-state detection method identifiers. */
typedef enum {
    SS_METHOD_F_TEST     = 0,
    SS_METHOD_T_TEST     = 1,
    SS_METHOD_R_TEST     = 2,
    SS_METHOD_VARIANCE_RATIO = 3,
    SS_METHOD_COMPOSITE  = 4
} RtoSSMethod;

/** Statistics for a single process variable in a sliding window. */
typedef struct {
    double mean;           /**< sample mean */
    double variance;       /**< sample variance (unbiased) */
    double stddev;         /**< sample standard deviation */
    double min;            /**< minimum value in window */
    double max;            /**< maximum value in window */
    double range;          /**< max - min */
    double trend;          /**< linear regression slope */
    double r_squared;      /**< linear fit R² */
    int    n_samples;      /**< number of valid samples */
    double last_value;
    double filtered_value; /**< exponentially filtered value */
} RtoSSVariableStats;

/** Configuration for steady-state detection. */
typedef struct {
    RtoSSMethod  method;
    int          window_size;           /**< number of samples in sliding window */
    double       f_test_alpha;          /**< F-test significance level (typ 0.05) */
    double       t_test_alpha;          /**< t-test significance level (typ 0.05) */
    double       r_test_lambda;         /**< R-test filter factor (typ 0.1-0.3) */
    double       r_test_threshold;      /**< R-test SS threshold (typ 0.5-1.5) */
    double       variance_ratio_limit;  /**< max variance ratio for SS */
    double       mean_change_limit;     /**< max mean change for SS (fraction) */
    int          min_ss_samples;        /**< min samples to declare SS */
    int          consecutive_ss_count;  /**< consecutive SS windows to confirm */
    double       trend_threshold;       /**< max absolute trend slope */
    int          use_filtered_data;     /**< apply exponential filter before test */
    double       filter_gain;           /**< exponential filter gain [0,1] */
} RtoSSConfig;

/** Results from a single steady-state detection evaluation. */
typedef struct {
    RtoSSStatus  status;
    RtoSSMethod  method_used;
    double       f_statistic;           /**< computed F statistic */
    double       f_critical;            /**< critical F value at α */
    double       p_value;               /**< p-value for test */
    double       t_statistic;
    double       t_critical;
    double       r_statistic;           /**< Cao-Rhinehart R statistic */
    double       variance_ratio;
    double       mean_change;
    double       trend_slope;
    int          is_steady;
    int          consecutive_ss_count;
    int          total_samples_evaluated;
} RtoSSResult;

/* ==========================================================================
 * L5: Steady-State Detection Algorithms
 * ========================================================================== */

/**
 * Initialize steady-state detection configuration with defaults.
 * Sets method=R_TEST, window=30, alpha=0.05, lambda=0.2.
 */
void rto_ss_config_init(RtoSSConfig *cfg);

/**
 * Update sliding window statistics for a single variable.
 * Uses Welford's online algorithm for numerically stable variance.
 * Complexity: O(1) per call.
 */
void rto_ss_update_stats(RtoSSVariableStats *stats, double new_value);

/**
 * Reset statistics to initial state.
 */
void rto_ss_reset_stats(RtoSSVariableStats *stats);

/**
 * Compute F-test for steady state: H0 = process is at steady state.
 * Compares variance of two adjacent windows.
 *
 * F = σ²_recent / σ²_previous
 * Reject H0 if F > F_critical(α/2, df1, df2) or F < 1/F_critical(α/2, df2, df1)
 *
 * Reference: Montgomery & Runger (2014) Applied Statistics, Ch.10
 * Complexity: O(1)
 */
double rto_ss_f_test(double var_recent, int n_recent,
                      double var_previous, int n_previous,
                      double alpha, double *f_critical_out,
                      int *reject_h0_out);

/**
 * Compute two-sample t-test for steady state: H0 = means are equal.
 *
 * t = (mean1 - mean2) / √(s_p²(1/n1 + 1/n2))
 * where s_p² is pooled variance
 *
 * Reference: Montgomery & Runger (2014) Applied Statistics, Ch.10
 * Complexity: O(1)
 */
double rto_ss_t_test(double mean1, double var1, int n1,
                      double mean2, double var2, int n2,
                      double alpha, double *t_critical_out,
                      int *reject_h0_out);

/**
 * Compute Cao-Rhinehart R-statistic for steady-state detection.
 *
 * R = (2 - λ)σ²_f / (σ²_d)
 * where σ²_f = filtered variance, σ²_d = differenced variance,
 * λ = filter factor ∈ (0, 1]
 *
 * R ≈ 1 at steady state, R < 1 in transient regions.
 *
 * Reference: Cao & Rhinehart (1995) JPC 5(3):363-379
 * Complexity: O(n) where n is window size.
 */
double rto_ss_r_test(const double *data, int n, double lambda,
                      double *r_stat_out);

/**
 * Composite steady-state detection using multiple tests.
 * Returns CONFIRMED if all active tests indicate steady state.
 * The R-test is used for noise characterization, complemented by
 * F-test and t-test for statistical rigor.
 *
 * Complexity: O(n_vars * window_size)
 */
RtoSSResult rto_ss_detect_composite(
    RtoSSVariableStats *var_stats,
    int n_vars,
    const RtoSSConfig *cfg,
    double *data_window,
    int window_size);

/**
 * Check if process is ready for RTO execution based on SS status
 * and minimum steady-state duration.
 */
int rto_ss_ready_for_rto(const RtoSSResult *result, const RtoConfig *rto_cfg);

/**
 * Get F-distribution critical value (approximation using
 * Abramowitz-Stegun 26.6.15). For tabulated exact values, use
 * external statistical library.
 *
 * Complexity: O(1)
 */
double rto_ss_f_critical(double alpha, int df1, int df2);

/**
 * Get t-distribution critical value (two-tailed) approximation.
 * Uses the normal approximation with correction for degrees of freedom.
 *
 * Complexity: O(1)
 */
double rto_ss_t_critical(double alpha, int df);

/**
 * Compute linear regression slope within a data window.
 * Used for trend detection in steady-state analysis.
 *
 * slope = Σ(x_i - x̄)(y_i - ȳ) / Σ(x_i - x̄)²
 *
 * Complexity: O(n)
 */
double rto_ss_trend_slope(const double *y, int n, double *r_squared_out);

/**
 * Exponential moving average filter for noise reduction.
 * y_filtered[k] = α·y[k] + (1-α)·y_filtered[k-1]
 *
 * Complexity: O(1) per call
 */
double rto_ss_ema_filter(double current_value, double previous_filtered,
                          double alpha);

/**
 * Configure method name to string.
 */
const char *rto_ss_method_name(RtoSSMethod method);

/**
 * Configure status to string.
 */
const char *rto_ss_status_name(RtoSSStatus status);

#ifdef __cplusplus
}
#endif

#endif /* RTO_STEADY_STATE_H */
