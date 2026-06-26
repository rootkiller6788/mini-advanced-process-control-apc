/**
 * @file apc_sustainment.h
 * @brief APC Sustainment — Long-Term Benefit Tracking, Model Maintenance, Audit Trail
 *
 * Knowledge Coverage:
 *   L1 Definitions:    Benefit types, audit event types, model freshness metrics
 *   L2 Core Concepts:  APC lifecycle sustainment, benefit decay mechanisms
 *   L3 Engineering:    Audit trail logging, benefit accounting, degradation triggers
 *   L4 Standards:      ISO 50001 energy management, SOX compliance for automated control
 *   L5 Algorithms:     Benefit baseline correction, model update scheduling, trend detection
 *   L8 Advanced:       Bayesian change-point detection for model degradation
 *
 * Curriculum Mapping:
 *   Stanford ENGR205 — long-term APC asset management
 *   RWTH Aachen — industrial control system lifecycle
 *   ISA-106 — continuous process procedure automation maintenance
 *
 * Reference:
 *   Canney, W. (2003) "The Future of APC: Sustainment and Lifecycle Management",
 *     Hydrocarbon Processing.
 *   Kern, A. (2018) "APC Performance Monitoring and Sustainment Best Practices",
 *     ARC Advisory Group.
 *
 * All functions implement independent knowledge points. No filler.
 */

#ifndef APC_SUSTAINMENT_H
#define APC_SUSTAINMENT_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>

/* ==========================================================================
 * L1: Core Type Definitions
 * ========================================================================== */

/** Benefit type categories for APC applications. */
typedef enum {
    APC_BENEFIT_THROUGHPUT     = 0,  /**< Increased production rate */
    APC_BENEFIT_YIELD          = 1,  /**< Improved product yield */
    APC_BENEFIT_ENERGY         = 2,  /**< Reduced energy consumption */
    APC_BENEFIT_QUALITY        = 3,  /**< Reduced quality variability */
    APC_BENEFIT_RAW_MATERIAL   = 4,  /**< Reduced raw material usage */
    APC_BENEFIT_CATALYST       = 5,  /**< Extended catalyst life */
    APC_BENEFIT_EMISSIONS      = 6,  /**< Reduced emissions */
    APC_BENEFIT_MAINTENANCE    = 7,  /**< Reduced maintenance cost */
    APC_BENEFIT_OPERATOR       = 8,  /**< Reduced operator workload */
    APC_BENEFIT_COUNT          = 9
} ApcBenefitType;

/** Benefit quantification: one benefit category with tracking. */
typedef struct {
    ApcBenefitType type;
    char           name[48];          /**< Description */
    char           unit[16];          /**< Units (e.g., "bbl/day", "MMBtu/hr") */
    double         baseline_value;    /**< Pre-APC reference value */
    double         current_value;     /**< Post-APC current value */
    double         unit_value;        /**< Economic value per unit ($/unit) */
    double         annualized_benefit;/**< Annual economic benefit ($) */
    double         confidence;        /**< Statistical confidence [0,1] */
    bool           is_validated;      /**< Benefit validated by 3rd party */
    uint32_t       data_points;       /**< Samples used in calculation */
} ApcBenefit;

/** Audit event types for APC sustainment. */
typedef enum {
    APC_AUDIT_STATE_CHANGE   = 0,  /**< Controller state transition */
    APC_AUDIT_PARAM_CHANGE   = 1,  /**< Tuning parameter modification */
    APC_AUDIT_MODEL_UPDATE   = 2,  /**< Model coefficients updated */
    APC_AUDIT_CONSTRAINT_EDIT= 3,  /**< Constraint limit changed */
    APC_AUDIT_MANUAL_OVERRIDE= 4,  /**< Operator took manual control */
    APC_AUDIT_ALARM_EVENT    = 5,  /**< KPI alarm triggered */
    APC_AUDIT_BENEFIT_UPDATE = 6,  /**< Benefit calculation updated */
    APC_AUDIT_MAINTENANCE    = 7,  /**< Scheduled maintenance activity */
    APC_AUDIT_COUNT          = 8
} ApcAuditEventType;

/** Single audit trail entry. */
typedef struct {
    ApcAuditEventType event_type;
    uint64_t          timestamp;       /**< Unix timestamp */
    char              user_id[32];     /**< Who made the change */
    char              description[256];/**< What was changed */
    char              old_value[128];  /**< Previous value/state */
    char              new_value[128];  /**< New value/state */
    char              reason[256];     /**< Justification for change */
    uint32_t          event_id;        /**< Monotonically increasing ID */
} ApcAuditEntry;

/** Model freshness / staleness metrics.
 *
 *  Knowledge: APC models degrade over time due to:
 *   - Process changes (feedstock, catalyst, fouling)
 *   - Equipment changes (valve trim, heat exchanger fouling)
 *   - Operating point migration
 *  Model freshness quantifies how well the current model represents
 *  the actual process.
 */
typedef struct {
    double   prediction_error_trend;  /**< Slope of pred error vs time */
    double   model_age_days;          /**< Days since last model update */
    double   operating_point_shift;   /**< Distance from original design point */
    double   gain_mismatch_ratio;     /**< Current gain / original model gain */
    double   time_const_drift_ratio;  /**< Current τ / original model τ */
    double   freshness_score;         /**< Composite freshness [0, 100] */
    bool     needs_update;            /**< Model update recommended */
    uint32_t days_since_last_update;  /**< Days since model coefficients changed */
    char     recommendation[256];     /**< Human-readable recommendation */
} ApcModelFreshness;

/** APC sustainment tracker — overall lifecycle management. */
typedef struct {
    ApcBenefit      benefits[APC_BENEFIT_COUNT];  /**< All benefit categories */
    ApcAuditEntry  *audit_log;                     /**< Dynamic audit trail */
    uint32_t        audit_capacity;                /**< Max audit entries */
    uint32_t        audit_count;                   /**< Current audit entries */
    ApcModelFreshness model_health;                /**< Model degradation tracking */
    double          total_annual_benefit;          /**< Sum of all annual benefits */
    double          sustainment_cost_annual;       /**< Annual maintenance cost */
    double          net_benefit;                   /**< total - sustainment cost */
    uint64_t        last_benefit_update;           /**< Timestamp of last calc */
    char            controller_name[64];
    bool            sustainment_active;            /**< Sustainment program active */
} ApcSustainment;

/* ==========================================================================
 * L4: Industry Standard Parameters
 * ========================================================================== */

/** Maximum acceptable model age before update recommended (days). */
#define APC_MODEL_MAX_AGE_DAYS       365

/** Model update strongly recommended after this age. */
#define APC_MODEL_CRITICAL_AGE_DAYS  730

/** Maximum prediction error trend before model update needed. */
#define APC_PRED_ERR_TREND_MAX       0.01   /**< per day, normalized */

/** Maximum operating point shift (normalized distance). */
#define APC_OP_SHIFT_MAX             0.30

/** Maximum gain mismatch before model update. */
#define APC_GAIN_MISMATCH_MAX        0.20   /**< ±20% */

/** Freshness score: needs update threshold. */
#define APC_FRESHNESS_UPDATE_THRESH  60.0

/** Sustainment cost as % of initial project cost (annual). */
#define APC_SUSTAINMENT_COST_PCT     10.0

/** Benefit decay rate without sustainment (% per year). */
#define APC_BENEFIT_DECAY_RATE_PCT   15.0

/** Minimum benefit confidence for validated benefit. */
#define APC_BENEFIT_CONFIDENCE_MIN   0.90

/* ==========================================================================
 * L3: Audit Trail API
 * ========================================================================== */

/**
 * Initialize the APC sustainment tracker.
 *
 * @param sustain       Sustainment struct to initialize
 * @param ctrl_name     Controller name
 * @param audit_size    Maximum number of audit entries to store
 * @return              0 on success, -1 on allocation failure
 * @complexity          O(1)
 */
int apc_sustainment_init(ApcSustainment *sustain, const char *ctrl_name,
                          uint32_t audit_size);

/**
 * Free resources allocated by sustainment tracker.
 *
 * @param sustain    Sustainment struct to free
 * @complexity       O(1)
 */
void apc_sustainment_free(ApcSustainment *sustain);

/**
 * Add an audit trail entry.
 *
 * Records who made what change, when, and why. The audit trail
 * is essential for:
 *   - Troubleshooting controller issues
 *   - Regulatory compliance (SOX, FDA 21 CFR Part 11)
 *   - Knowledge transfer between engineers
 *   - Root cause analysis of performance degradation
 *
 * @param sustain     Sustainment tracker
 * @param event_type  Type of event
 * @param user_id     Person/system making the change
 * @param description What changed
 * @param old_value   Previous state
 * @param new_value   New state
 * @param reason      Justification
 * @return            0 on success, -1 if audit log full
 * @complexity        O(1)
 */
int apc_audit_log(ApcSustainment *sustain, ApcAuditEventType event_type,
                   const char *user_id, const char *description,
                   const char *old_value, const char *new_value,
                   const char *reason);

/**
 * Search audit trail for entries matching criteria.
 *
 * Filters audit entries by event type, user, or time range.
 *
 * @param sustain      Sustainment tracker
 * @param event_type   Event type to filter (APC_AUDIT_COUNT = all)
 * @param user_id      User to filter (NULL = all)
 * @param start_time   Start of time range (0 = no lower bound)
 * @param end_time     End of time range (UINT64_MAX = no upper bound)
 * @param results      Output: array of matching entry indices
 * @param max_results  Maximum results to return
 * @return             Number of matching entries
 * @complexity         O(N) where N = audit_count
 */
uint32_t apc_audit_search(const ApcSustainment *sustain,
                           ApcAuditEventType event_type,
                           const char *user_id,
                           uint64_t start_time, uint64_t end_time,
                           uint32_t *results, uint32_t max_results);

/* ==========================================================================
 * L2: Benefit Tracking API
 * ========================================================================== */

/**
 * Initialize a benefit category with baseline data.
 *
 * @param benefit        Benefit struct to initialize
 * @param type           Benefit category
 * @param baseline       Pre-APC reference value
 * @param unit_value     Economic value per unit ($/unit)
 * @return               0 on success, -1 on error
 * @complexity           O(1)
 */
int apc_benefit_init(ApcBenefit *benefit, ApcBenefitType type,
                      double baseline, double unit_value);

/**
 * Update a benefit calculation with new operating data.
 *
 * Computes the annualized economic benefit:
 *   delta = current_value - baseline_value
 *   annualized = delta × unit_value × operating_hours_per_year
 *
 * Benefit sign convention:
 *   Throughput increase:    positive delta → positive benefit
 *   Energy reduction:       negative delta → positive benefit
 *   (unit_value sign handles direction correctly)
 *
 * @param benefit              Benefit to update
 * @param current_value        Current operating value
 * @param confidence           Statistical confidence [0, 1]
 * @param operating_hours_yr   Annual operating hours
 * @return                     0 on success
 * @complexity                 O(1)
 */
int apc_benefit_update(ApcBenefit *benefit, double current_value,
                        double confidence, double operating_hours_yr);

/**
 * Compute total annualized benefit across all categories.
 *
 * @param benefits       Array of benefit structs
 * @param num_benefits   Number of benefit categories
 * @param total          Output: total annual benefit ($)
 * @return               0 on success
 * @complexity           O(B)
 */
int apc_benefit_total(const ApcBenefit *benefits, uint32_t num_benefits,
                       double *total);

/**
 * Calculate benefit with baseline correction for process changes.
 *
 * When the process baseline shifts (e.g., different feedstock, new catalyst),
 * the original baseline must be adjusted to avoid crediting/blaming the
 * APC for changes it didn't cause.
 *
 * adjusted_baseline = original_baseline × (1 + correction_factor)
 * where correction_factor accounts for known process changes.
 *
 * @param benefit           Benefit to recalculate
 * @param correction_factor Multiplier for baseline adjustment
 * @return                  0 on success
 * @complexity              O(1)
 */
int apc_benefit_baseline_correct(ApcBenefit *benefit,
                                  double correction_factor);

/* ==========================================================================
 * L5: Model Freshness Assessment
 * ========================================================================== */

/**
 * Assess model freshness based on prediction error trends.
 *
 * Analyzes the rate of change of model prediction error over time
 * to determine if the model is degrading and needs updating.
 *
 * Uses linear regression on recent prediction errors:
 *   error(t) = α + β·t + ε
 *   If |β| > APC_PRED_ERR_TREND_MAX, model is degrading.
 *
 * @param prediction_errors  Recent prediction errors [n_samples]
 * @param timestamps         Time values in days [n_samples]
 * @param n_samples          Number of recent samples
 * @param model_days         Days since model was created
 * @param freshness          Output: freshness assessment
 * @return                   0 on success, -1 on error
 * @complexity               O(N)
 */
int apc_model_freshness_assess(const double *prediction_errors,
                                const double *timestamps,
                                uint32_t n_samples,
                                double model_days,
                                ApcModelFreshness *freshness);

/**
 * Determine if a model update is warranted based on multiple criteria.
 *
 * Integrated decision function that considers:
 *   1. Prediction error trend
 *   2. Model age
 *   3. Operating point shift
 *   4. Gain/time constant mismatch
 *
 * Returns a recommendation: "update", "monitor", or "ok".
 *
 * @param freshness       Freshness assessment
 * @param recommendation  Output buffer for recommendation text
 * @param buf_size        Buffer size
 * @return                0 = ok, 1 = monitor, 2 = update strongly recommended
 * @complexity            O(1)
 */
int apc_model_update_decision(const ApcModelFreshness *freshness,
                               char *recommendation, size_t buf_size);

/* ==========================================================================
 * L8: Advanced — Bayesian Degradation Detection
 * ========================================================================== */

/**
 * Bayesian change-point detection for model degradation.
 *
 * Uses a Bayesian online change-point detection algorithm to identify
 * when the model prediction error distribution has shifted, indicating
 * model degradation. This is more sensitive than simple threshold
 * checking and produces fewer false alarms.
 *
 * The algorithm maintains a posterior distribution over run lengths
 * (time since last change-point) and detects changes when the
 * posterior probability of a recent change exceeds a threshold.
 *
 * Model: prediction error ~ Normal(μ₀, σ²) before change,
 *        prediction error ~ Normal(μ₁, σ²) after change.
 *
 * @param error              New prediction error observation
 * @param mu0                Mean before change (null hypothesis)
 * @param mu1                Expected mean after change (alternative)
 * @param sigma              Known standard deviation
 * @param hazard_rate        Hazard rate: P(change) per observation
 * @param run_length_prob    State: posterior run-length distribution
 * @param max_run_length     Maximum run length to track
 * @param change_detected    Output: true if change-point detected
 * @return                   0 on success, -1 on error
 * @complexity               O(L) where L = max_run_length
 *
 * Reference:
 *   Adams, R.P. & MacKay, D.J.C. (2007) "Bayesian Online Changepoint
 *   Detection", arXiv:0710.3742.
 *   Fearnhead, P. & Liu, Z. (2007) "On-line Inference for Multiple
 *   Changepoint Problems", JRSS-B, 69(4), 589-605.
 */
int apc_bayesian_change_detect(double error, double mu0, double mu1,
                                double sigma, double hazard_rate,
                                double *run_length_prob,
                                uint32_t max_run_length,
                                bool *change_detected);

/**
 * Initialize the run-length probability distribution for Bayesian
 * change-point detection.
 *
 * Sets all probability mass to run-length = 0 (just after a change),
 * meaning we start fresh with no change detected.
 *
 * @param run_length_prob  Array to initialize [max_run_length]
 * @param max_run_length   Size of array
 * @complexity             O(L)
 */
void apc_change_detect_init(double *run_length_prob, uint32_t max_run_length);

/* ==========================================================================
 * L7: Sustainment Reporting
 * ========================================================================== */

/**
 * Generate a sustainment health report.
 *
 * Comprehensive report including:
 *   - Total annualized benefit and trend
 *   - Net benefit (after sustainment costs)
 *   - Model freshness and update recommendation
 *   - Recent audit events summary
 *   - Sustainment program effectiveness rating
 *
 * @param sustain    Sustaintment tracker
 * @param report     Output buffer
 * @param buf_size   Buffer size
 * @return           Characters written
 * @complexity       O(A) where A = audit log size
 */
int apc_sustainment_report(const ApcSustainment *sustain, char *report,
                            size_t buf_size);

#endif /* APC_SUSTAINMENT_H */
