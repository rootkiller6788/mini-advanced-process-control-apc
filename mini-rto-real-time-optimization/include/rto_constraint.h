/**
 * @file rto_constraint.h
 * @brief Constraint Management and Back-Off for Real-Time Optimization
 *
 * Industrial RTO must handle multiple categories of constraints:
 * safety (hard, never violated), environmental (regulatory), process
 * (equipment limits), quality (product specs), and economic (soft targets).
 * This module manages constraint classification, prioritization,
 * back-off calculation, and feasibility restoration.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Hard/soft/rate constraints, constraint back-off
 *   L2 Core Concepts: Constraint prioritization, feasibility regions
 *   L3 Engineering Structures: Constraint set management, violation tracking
 *   L4 Fundamental Laws: Constraint qualification (LICQ, MFCQ)
 *   L5 Algorithms: Back-off calculation, feasibility restoration, constraint filtering
 *
 * @ref Darby et al. (2011) - "RTO: An overview" — constraint back-off discussion
 * @ref Loeblein & Perkins (1999) - "Structural design for on-line process
 *      optimization: I. Dynamic economics of constrained processes"
 * @ref Nocedal & Wright (2006) - Numerical Optimization, Ch.15 (constraint qualifications)
 * @ref Sahinidis (2004) - "Optimization under uncertainty"
 *
 * Nine-School Alignment:
 * - MIT 6.302: Constraint handling in feedback systems
 * - Stanford ENGR205: Process constraint management
 * - Berkeley ME233: Constrained optimal control
 * - CMU 24-677: Constraint prioritization
 * - Georgia Tech ECE 6550: Constraint satisfaction
 * - Purdue ME 575: Industrial constraint management
 * - RWTH Aachen: Prozessbeschränkungen
 * - Tsinghua: 过程约束管理
 * - IEC 61511: Safety constraint requirements
 */

#ifndef RTO_CONSTRAINT_H
#define RTO_CONSTRAINT_H

#include <stddef.h>
#include "rto_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Constraint Definitions
 * ========================================================================== */

/** Constraint category — determines handling priority and violation response. */
typedef enum {
    RTO_CON_CAT_SAFETY        = 0,
    RTO_CON_CAT_ENVIRONMENTAL = 1,
    RTO_CON_CAT_EQUIPMENT     = 2,
    RTO_CON_CAT_QUALITY       = 3,
    RTO_CON_CAT_ECONOMIC      = 4,
    RTO_CON_CAT_OPERABILITY   = 5
} RtoConstraintCategory;

/** Constraint hard/soft classification with back-off policy. */
typedef enum {
    RTO_CON_HARDNESS_HARD       = 0,  /**< never violate */
    RTO_CON_HARDNESS_SOFT_BACKOFF = 1, /**< allow violation with penalty */
    RTO_CON_HARDNESS_SOFT_TARGET = 2, /**< aspiration target */
    RTO_CON_HARDNESS_RAMPED     = 3   /**< hard but can approach gradually */
} RtoConstraintHardness;

/** Constraint status flags. */
typedef enum {
    RTO_CON_FLAG_NONE     = 0,
    RTO_CON_FLAG_INACTIVE = 1 << 0,
    RTO_CON_FLAG_ACTIVE   = 1 << 1,
    RTO_CON_FLAG_VIOLATED = 1 << 2,
    RTO_CON_FLAG_APPROACHING = 1 << 3,
    RTO_CON_FLAG_BACKED_OFF = 1 << 4
} RtoConstraintFlags;

/** Full constraint specification for RTO. */
typedef struct {
    int                   index;
    char                  name[48];
    RtoConstraintCategory category;
    RtoConstraintHardness hardness;
    int                   priority;        /**< 1 = highest */
    RtoConstraintType     type;            /**< linear eq, ineq, nonlinear, etc. */
    RtoConstraintFlags    flags;
    double                nominal_limit;    /**< original limit (equipment spec) */
    double                back_off;         /**< back-off distance from nominal */
    double                effective_limit;  /**< nominal - back_off = effective */
    double                current_value;
    double                predicted_value;
    double                violation_margin; /**< effective_limit - current_value */
    double                shadow_price;
    double                sensitivity;      /**< ∂constraint/∂MV for key MVs */
    int                   is_satisfied;
    int                   is_approaching;   /**< within warning zone */
    double                warning_fraction; /**< fraction of limit for warning [0,1] */
    int                   violation_count;
    double                cumulative_violation;
} RtoConstraintSpec;

/** Constraint back-off parameters — how much to tighten each constraint. */
typedef struct {
    double   measurement_noise_std;     /**< σ of measurement noise */
    double   model_uncertainty;         /**< max model prediction error */
    double   process_variability;       /**< σ of process variation */
    double   control_error_std;         /**< σ of control loop error */
    int      confidence_level;          /**< typically 95 (for 2σ) or 99 (for 3σ) */
    double   back_off_multiplier;       /**< multiplier on combined uncertainty */
    int      use_dynamic_back_off;      /**< adjust back-off based on conditions */
    double   min_back_off;              /**< minimum back-off to always apply */
    double   max_back_off;              /**< cap on back-off */
} RtoBackOffParams;

/** Constraint set for the full RTO problem. */
typedef struct {
    RtoConstraintSpec *constraints;
    int                n_constraints;
    int                n_active;
    int                n_violated;
    int                n_backed_off;
    int                capacity;
} RtoConstraintSet;

/** Feasibility restoration result. */
typedef struct {
    RtoSolutionStatus status;
    double   objective_after;
    double   max_violation_before;
    double   max_violation_after;
    int      n_adjustments;
    int      restored;
    double   objective_change;
} RtoFeasibilityResult;

/* ==========================================================================
 * L5: Constraint Management API
 * ========================================================================== */

/**
 * Initialize constraint set with given capacity.
 */
void rto_constraint_set_init(RtoConstraintSet *set, int capacity);

/** Free constraint set allocations. */
void rto_constraint_set_free(RtoConstraintSet *set);

/**
 * Add a constraint to the set. Returns index, or -1 on failure (full).
 */
int rto_constraint_add(RtoConstraintSet *set, const char *name,
                        RtoConstraintCategory cat, RtoConstraintHardness hardness,
                        RtoConstraintType type, int priority,
                        double nominal_limit);

/**
 * Find constraint by name. Returns index or -1.
 */
int rto_constraint_find(const RtoConstraintSet *set, const char *name);

/**
 * Update constraint current value and check for violation/approaching.
 * Complexity: O(1)
 */
void rto_constraint_update(RtoConstraintSpec *con, double current_value);

/**
 * Check all constraints and update set statistics.
 * Complexity: O(n_constraints)
 */
void rto_constraint_set_check(RtoConstraintSet *set);

/* ==========================================================================
 * L5: Constraint Back-Off Calculation
 * ========================================================================== */

/**
 * Initialize back-off parameters with sensible defaults.
 * Sets noise_std=0.02, model_uncertainty=0.05, variability=0.03,
 * control_error=0.01, confidence=95, multiplier=2.0, dynamic=0.
 */
void rto_backoff_params_init(RtoBackOffParams *params);

/**
 * Calculate back-off distance for a constraint.
 *
 * back_off = multiplier × √(σ²_noise + σ²_model + σ²_variability + σ²_ctrl)
 *
 * For confidence_level=95 → multiplier=2 (2σ ≈ 95%)
 * For confidence_level=99 → multiplier=3 (3σ ≈ 99%)
 *
 * Reference: Loeblein & Perkins (1999)
 * Complexity: O(1)
 */
double rto_calculate_back_off(const RtoBackOffParams *params);

/**
 * Apply back-off to all constraints in a set.
 * Updates effective_limit = nominal_limit - back_off for each constraint.
 *
 * Complexity: O(n_constraints)
 */
void rto_apply_back_off(RtoConstraintSet *set, const RtoBackOffParams *params);

/**
 * Calculate dynamic back-off based on current operating region.
 * Increases back-off when near constraints, decreases when far away.
 *
 * back_off_dynamic = base_back_off × (1 + β × max(0, 1 - margin/threshold))
 *
 * Complexity: O(1) per constraint
 */
double rto_dynamic_back_off(double base_back_off, double current_margin,
                             double threshold, double beta);

/* ==========================================================================
 * L5: Feasibility Restoration
 * ========================================================================== */

/**
 * Attempt to restore feasibility by adjusting MV values minimally.
 * Uses quadratic penalty method:
 *
 * min ||Δx||² subject to satisfying violated constraints
 *
 * This is a simple gradient projection method for feasibility.
 *
 * Complexity: O(k·n_constraints) for k iterations
 */
RtoFeasibilityResult rto_restore_feasibility(
    const RtoConstraintSet *set,
    double *x,
    int n_vars,
    const double *lb,
    const double *ub,
    int max_iter);

/**
 * Prioritize constraints: sort by category (safety > environmental >
 * equipment > quality > economic > operability) then by priority within category.
 *
 * Returns permutation indices.
 * Complexity: O(n·log n)
 */
void rto_constraint_prioritize(const RtoConstraintSet *set, int *order);

/**
 * Filter active constraints: keep only those near their limits.
 * Used to reduce QP/NLP problem size by removing clearly inactive constraints.
 *
 * An inactive constraint is one where predicted_value < effective_limit - margin.
 * Returns number of potentially active constraints.
 * Complexity: O(n_constraints)
 */
int rto_filter_active_constraints(const RtoConstraintSet *set,
                                   double margin,
                                   int *active_indices_out);

/**
 * Constraint aggregation: combine multiple similar constraints into one.
 * Useful for reducing problem dimensionality (e.g., many equipment
 * constraints into a single bottleneck constraint).
 *
 * Complexity: O(n²) worst case (pairwise comparison)
 */
int rto_aggregate_constraints(RtoConstraintSet *set, double similarity_threshold);

/**
 * Check Linear Independence Constraint Qualification (LICQ).
 * For active constraints: check that their gradients are linearly independent.
 * LICQ is required for KKT conditions to hold.
 *
 * Reference: Nocedal & Wright (2006), Definition 12.4
 * Complexity: O(m³) for m active constraints
 */
int rto_check_licq(const RtoConstraintSet *set, const double *jacobian,
                    int n_vars, int n_active, const int *active_indices);

/**
 * Get constraint category name string.
 */
const char *rto_constraint_category_name(RtoConstraintCategory cat);

/**
 * Get constraint hardness name string.
 */
const char *rto_constraint_hardness_name(RtoConstraintHardness h);

#ifdef __cplusplus
}
#endif

#endif /* RTO_CONSTRAINT_H */
