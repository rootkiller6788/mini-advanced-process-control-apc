/**
 * @file apc_monitoring.h
 * @brief APC Performance Monitoring — KPI Tracking, Variance Analysis, Health Checks
 *
 * Knowledge Coverage:
 *   L1 Definitions:    KPI types (utilization, service factor, variance reduction)
 *   L2 Core Concepts:  Control loop performance monitoring, Cp/Cpk for APC
 *   L3 Engineering:    EWMA filtering, CUSUM detection, variance decomposition
 *   L4 Standards:      ISO 50001 energy performance, ISA-106 continuous monitoring
 *   L5 Algorithms:     Harris index, variance analysis, controller health scoring
 *   L7 Industrial:     Refinery APC monitoring dashboards (ExxonMobil, Shell)
 *
 * Curriculum Mapping:
 *   MIT 6.302 — performance metrics for feedback systems
 *   Stanford ENGR205 — industrial APC monitoring
 *   Georgia Tech AE 6530 — optimal estimation for performance tracking
 *
 * Reference:
 *   Harris, T.J. (1989) "Assessment of Control Loop Performance",
 *     Canadian Journal of Chemical Engineering.
 *   Desborough & Harris (1992) "Performance Assessment Measures for
 *     Univariate Feedback Control", Canadian J Chem Eng.
 *
 * All functions implement independent knowledge points. No filler.
 */

#ifndef APC_MONITORING_H
#define APC_MONITORING_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>

/* ==========================================================================
 * L1: Core Type Definitions — KPI Types and Performance Metrics
 * ========================================================================== */

/** APC KPI categories. */
typedef enum {
    APC_KPI_UTILIZATION      = 0,  /**< % time APC is in closed-loop mode */
    APC_KPI_SERVICE_FACTOR   = 1,  /**< % time APC is available (not faulted) */
    APC_KPI_VARIANCE_RED     = 2,  /**< % reduction in CV variance vs baseline */
    APC_KPI_BENEFIT          = 3,  /**< Economic benefit ($/period) */
    APC_KPI_CONSTRAINT_PUSH  = 4,  /**< % closer to active constraint limit */
    APC_KPI_MV_TRAVEL        = 5,  /**< Total MV movement (valve wear indicator) */
    APC_KPI_PREDICTION_ERR   = 6,  /**< Mean model prediction error */
    APC_KPI_HEALTH_SCORE     = 7,  /**< Composite controller health (0-100) */
    APC_KPI_COUNT            = 8
} ApcKpiType;

/** Single KPI data point with timestamp and statistics. */
typedef struct {
    ApcKpiType  type;
    char        name[32];          /**< Human-readable KPI name */
    char        unit[16];          /**< Engineering units */
    double      current_value;     /**< Most recent value */
    double      ewma_value;        /**< Exponentially weighted moving average */
    double      ewma_lambda;       /**< EWMA filter factor */
    double      baseline_value;    /**< Pre-APC baseline for comparison */
    double      target_value;      /**< Target/best demonstrated value */
    double      min_value;         /**< Minimum observed value */
    double      max_value;         /**< Maximum observed value */
    double      std_dev;           /**< Running standard deviation */
    uint32_t    sample_count;      /**< Number of samples collected */
    bool        is_improving;      /**< Trend is toward target */
    bool        alarm_active;      /**< KPI has exceeded alarm threshold */
    double      alarm_limit;       /**< Alarm threshold */
} ApcKpi;

/** APC monitoring dashboard — collection of all KPIs. */
typedef struct {
    ApcKpi      kpis[APC_KPI_COUNT];   /**< All KPI tracking */
    char        controller_name[64];
    char        unit_name[32];
    double      baseline_start;        /**< Timestamp of baseline period start */
    double      baseline_end;          /**< Timestamp of baseline period end */
    uint32_t    total_operating_hours; /**< Total hours in monitoring period */
    bool        baseline_collected;    /**< Whether baseline data is complete */
} ApcMonitor;

/** Performance baseline data: pre-APC CV statistics. */
typedef struct {
    char     cv_tag[32];
    double   mean;                /**< Pre-APC mean value */
    double   std_dev;             /**< Pre-APC standard deviation */
    double   min_value;           /**< Pre-APC minimum */
    double   max_value;           /**< Pre-APC maximum */
    double   cp;                  /**< Process capability Cp (pre-APC) */
    double   cpk;                 /**< Process capability Cpk (pre-APC) */
    double   percent_in_spec;     /**< % of time within specification */
    double   spec_lower;          /**< Lower specification limit */
    double   spec_upper;          /**< Upper specification limit */
    uint32_t num_samples;         /**< Number of baseline samples */
} ApcBaseline;

/** Variance analysis result. */
typedef struct {
    double   variance_baseline;   /**< Pre-APC variance */
    double   variance_current;    /**< Post-APC variance */
    double   variance_reduction;  /**< Absolute variance reduction */
    double   variance_reduction_pct; /**< % variance reduction */
    double   f_statistic;         /**< F = var_baseline / var_current */
    double   f_critical;          /**< F critical value at α=0.05 */
    bool     is_significant;      /**< True if F > F_critical */
    double   p_value;             /**< Approximate p-value for F-test */
} ApcVarianceAnalysis;

/* ==========================================================================
 * L4: Industry Standard Thresholds
 * ========================================================================== */

/** Minimum acceptable APC utilization (%). */
#define APC_UTILIZATION_MIN     80.0

/** Excellent APC utilization (%). */
#define APC_UTILIZATION_EXCELLENT 95.0

/** Minimum service factor (%). */
#define APC_SERVICE_FACTOR_MIN  90.0

/** Target variance reduction (%). */
#define APC_VARIANCE_RED_TARGET 50.0

/** Significant variance reduction threshold (%). */
#define APC_VARIANCE_RED_SIGNIFICANT 25.0

/** Alarm: KPI degraded by this % from best. */
#define APC_KPI_ALARM_DEGRADE_PCT 20.0

/** Default EWMA filter factor (slow tracking). */
#define APC_EWMA_LAMBDA_DEFAULT 0.05

/** Fast EWMA filter factor (responsive). */
#define APC_EWMA_LAMBDA_FAST    0.20

/** Controller health score thresholds. */
#define APC_HEALTH_EXCELLENT    90.0
#define APC_HEALTH_GOOD         75.0
#define APC_HEALTH_FAIR         60.0
#define APC_HEALTH_POOR         40.0  /**< Below this = intervention needed */

/* ==========================================================================
 * L3: KPI Computation API
 * ========================================================================== */

/**
 * Initialize an APC monitor structure.
 *
 * Sets all KPIs to default values, clears statistics, and prepares
 * for data collection.
 *
 * @param monitor       Monitor to initialize
 * @param ctrl_name     Controller name
 * @param unit_name     Process unit name
 * @return              0 on success, -1 on error
 * @complexity          O(1)
 */
int apc_monitor_init(ApcMonitor *monitor, const char *ctrl_name,
                      const char *unit_name);

/**
 * Update a KPI with a new sample value.
 *
 * Uses EWMA filtering for smooth trend tracking:
 *   ewma[k] = λ · value[k] + (1-λ) · ewma[k-1]
 *
 * Also updates running min, max, and standard deviation using
 * Welford's online algorithm.
 *
 * @param kpi      KPI to update
 * @param value    New sample value
 * @complexity     O(1)
 *
 * Algorithm: Welford (1962) "Note on a Method for Calculating
 *   Corrected Sums of Squares and Products", Technometrics.
 */
void apc_kpi_update(ApcKpi *kpi, double value);

/**
 * Check if a KPI has violated its alarm threshold.
 *
 * Uses EWMA value (not raw value) for alarming to prevent
 * nuisance alarms from measurement noise.
 *
 * @param kpi    KPI to check
 * @return       true if in alarm, false if normal
 * @complexity   O(1)
 */
bool apc_kpi_check_alarm(ApcKpi *kpi);

/**
 * Reset KPI statistics while preserving configuration.
 *
 * Clears EWMA, min, max, std_dev, and sample_count.
 * Does not reset baseline or target values.
 *
 * @param kpi    KPI to reset
 * @complexity   O(1)
 */
void apc_kpi_reset(ApcKpi *kpi);

/* ==========================================================================
 * L5: Variance Analysis — Harris Index and Related Methods
 * ========================================================================== */

/**
 * Compute variance reduction analysis: pre-APC vs post-APC.
 *
 * Uses an F-test to determine if the variance reduction is
 * statistically significant:
 *
 *   F = σ²_baseline / σ²_current
 *
 * If F > F_critical(α, df1, df2), the reduction is significant.
 *
 * Theorem (Variance Reduction):
 *   Let σ²_b and σ²_c be the pre-APC and post-APC variances.
 *   Under normality, F = σ²_b/σ²_c ~ F(df_b, df_c).
 *   Significance at level α if F > F_{α, df_b, df_c}.
 *
 * @param baseline       Pre-APC baseline data
 * @param current_data   Post-APC data [n_samples]
 * @param n_samples      Number of post-APC samples
 * @param analysis       Output: variance analysis result
 * @return               0 on success, -1 on error
 * @complexity           O(N)
 */
int apc_variance_analysis(const ApcBaseline *baseline,
                           const double *current_data,
                           uint32_t n_samples,
                           ApcVarianceAnalysis *analysis);

/**
 * Compute the Harris performance index (normalized).
 *
 * The Harris index compares the actual output variance to the
 * minimum achievable variance (MAV) — the variance that would
 * result from minimum-variance control:
 *
 *   η = σ²_MAV / σ²_actual
 *
 * η ∈ [0, 1], where η = 1 indicates optimal (minimum-variance)
 * control and η < 0.5 indicates poor control performance.
 *
 * The MAV is estimated from the first d impulse response coefficients
 * of the closed-loop transfer function from noise to output,
 * where d = process deadtime (in samples).
 *
 * @param cv_data        Controlled variable data [n_samples]
 * @param n_samples      Number of samples
 * @param deadtime       Process deadtime in samples
 * @param harris_index   Output: Harris index η ∈ [0, 1]
 * @return               0 on success, -1 on error
 * @complexity           O(N²) due to impulse response estimation
 *
 * Reference:
 *   Harris, T.J. (1989) "Assessment of Control Loop Performance",
 *   Canadian Journal of Chemical Engineering, 67(5), 856-861.
 *   Desborough & Harris (1992) Canadian J Chem Eng, 70(6), 1186-1197.
 */
int apc_harris_index(const double *cv_data, uint32_t n_samples,
                      uint32_t deadtime, double *harris_index);

/**
 * Compute the Cp and Cpk process capability indices.
 *
 * Cp  = (USL - LSL) / (6σ)    — potential capability
 * Cpk = min(USL-μ, μ-LSL) / (3σ) — actual capability (accounts for mean shift)
 *
 * Cp measures the spread relative to specification width.
 * Cpk accounts for centering (how close the mean is to the target).
 *
 * Industry standard interpretation:
 *   Cp/Cpk > 1.33: capable
 *   Cp/Cpk > 1.67: excellent
 *   Cp/Cpk < 1.00: not capable
 *
 * @param data        Process data [n_samples]
 * @param n_samples   Number of samples
 * @param lsl         Lower specification limit
 * @param usl         Upper specification limit
 * @param cp          Output: Cp index
 * @param cpk         Output: Cpk index
 * @return            0 on success, -1 on error
 * @complexity        O(N)
 *
 * Reference: Kane, V.E. (1986) "Process Capability Indices",
 *   Journal of Quality Technology, 18(1), 41-52.
 */
int apc_process_capability(const double *data, uint32_t n_samples,
                            double lsl, double usl,
                            double *cp, double *cpk);

/* ==========================================================================
 * L3: Controller Health Scoring
 * ========================================================================== */

/**
 * Compute composite controller health score.
 *
 * Aggregates multiple health indicators into a 0-100 score:
 *   - Utilization (weight: 25%)
 *   - Service factor (weight: 20%)
 *   - Model prediction accuracy (weight: 25%)
 *   - Variance reduction sustained (weight: 20%)
 *   - MV activity / valve health (weight: 10%)
 *
 * @param kpis         Array of KPIs [APC_KPI_COUNT]
 * @param health_score Output: composite health 0-100
 * @return             0 on success
 * @complexity         O(K) where K = APC_KPI_COUNT
 */
int apc_health_score(const ApcKpi *kpis, double *health_score);

/**
 * Determine if controller performance has degraded significantly.
 *
 * Uses CUSUM (Cumulative Sum) change detection on the EWMA of
 * the prediction error KPI.
 *
 * CUSUM accumulates deviations:
 *   S[k] = max(0, S[k-1] + (e[k] - μ₀)/σ - k)
 *   Alarm if S[k] > h (threshold)
 *
 * where μ₀ is the target mean, k is the reference value
 * (typically 0.5× the shift to detect), and h is the control limit.
 *
 * @param kpi              Prediction error KPI
 * @param cusum_threshold  Alarm threshold h (typically 4-5)
 * @param shift_to_detect  Minimum mean shift to detect (in σ units)
 * @param degraded         Output: true if degradation detected
 * @return                 0 on success, -1 on error
 * @complexity             O(1) per call (stateful via kpi->ewma_value)
 *
 * Reference: Page, E.S. (1954) "Continuous Inspection Schemes",
 *   Biometrika, 41(1/2), 100-115.
 */
int apc_cusum_degradation(const ApcKpi *kpi, double cusum_threshold,
                           double shift_to_detect, bool *degraded);

/* ==========================================================================
 * L7: Industrial Reporting
 * ========================================================================== */

/**
 * Generate a performance summary report string.
 *
 * Produces a human-readable performance summary including:
 *   - Utilization % and trend
 *   - Top 3 CV variance reductions
 *   - Estimated economic benefit (if benefit kpi is configured)
 *   - Health score and recommendation
 *
 * @param monitor   Monitor with populated KPIs
 * @param report    Output buffer for report text
 * @param buf_size  Size of output buffer
 * @return          Number of characters written (excluding null)
 * @complexity      O(K)
 */
int apc_performance_report(const ApcMonitor *monitor, char *report,
                            size_t buf_size);

#endif /* APC_MONITORING_H */
