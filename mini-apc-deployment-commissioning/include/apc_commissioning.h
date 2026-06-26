/**
 * @file apc_commissioning.h
 * @brief APC Commissioning — Controller Deployment, Cutover, and Bumpless Transfer
 *
 * Knowledge Coverage:
 *   L1 Definitions:    Commissioning states, cutover modes, constraint types
 *   L2 Core Concepts:  Bumpless transfer, warm-up, open/closed loop transition
 *   L3 Engineering:    State machine for controller commissioning
 *   L4 Standards:      ISA-106 procedure automation, API RP-556 fired heaters
 *   L5 Algorithms:     Constraint management, MV tracking, optimizer warm-start
 *   L6 Canonical:      Distillation column APC cutover
 *
 * Curriculum Mapping:
 *   RWTH Aachen Industrial Control Systems — PLC/SCADA integration
 *   Purdue ME 575 — industrial controller deployment
 *   Georgia Tech ECE 6550 — constrained control implementation
 *
 * Reference:
 *   MacGregor, J.F. & Fogal, D.T. (2005) "Closed-Loop Identification:
 *   The Role of APC Commissioning", Journal of Process Control.
 *
 * All functions implement independent knowledge points. No filler.
 */

#ifndef APC_COMMISSIONING_H
#define APC_COMMISSIONING_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>

/* ==========================================================================
 * L1: Core Type Definitions — Commissioning States
 * ========================================================================== */

/** APC controller commissioning state machine.
 *
 *  Knowledge: An APC controller transitions through well-defined states
 *  during commissioning. Each state has specific entry/exit criteria
 *  and operational characteristics.
 *
 *  State progression:
 *    OFF → INITIALIZE → WARMUP → OPEN_LOOP → CLOSED_LOOP → OPTIMIZATION
 *
 *  At any point, EMERGENCY_SHUTDOWN returns to OFF.
 */
typedef enum {
    APC_COMM_OFF                 = 0,  /**< Controller not running */
    APC_COMM_INITIALIZE          = 1,  /**< Loading configuration, validation */
    APC_COMM_WARMUP              = 2,  /**< Collecting initial data, bias update */
    APC_COMM_OPEN_LOOP           = 3,  /**< Prediction only, no MV writes */
    APC_COMM_CLOSED_LOOP         = 4,  /**< Full closed-loop control active */
    APC_COMM_OPTIMIZATION        = 5,  /**< LP/QP optimization driving targets */
    APC_COMM_HOLD                = 6,  /**< Controller suspended, MVs frozen */
    APC_COMM_EMERGENCY_SHUTDOWN  = 7,  /**< Safety shutdown, immediate disengage */
    APC_COMM_COUNT               = 8
} ApcCommState;

/** Cutover mode for transitioning between control modes. */
typedef enum {
    APC_CUTOVER_IMMEDIATE   = 0,  /**< Immediate switch (may bump) */
    APC_CUTOVER_BUMPS       = 1,  /**< Track DCS for T seconds, then switch */
    APC_CUTOVER_RAMP        = 2,  /**< Ramp MV to target over specified time */
    APC_CUTOVER_STEP        = 3,  /**< Step MV changes (0.5× normal step) */
    APC_CUTOVER_COUNT       = 4
} ApcCutoverMode;

/** Constraint type for APC optimization. */
typedef enum {
    APC_CONSTRAINT_HARD_HIGH   = 0,  /**< Never exceed upper limit */
    APC_CONSTRAINT_HARD_LOW    = 1,  /**< Never exceed lower limit */
    APC_CONSTRAINT_SOFT_HIGH   = 2,  /**< Penalize exceeding upper limit */
    APC_CONSTRAINT_SOFT_LOW    = 3,  /**< Penalize exceeding lower limit */
    APC_CONSTRAINT_RATE_UP     = 4,  /**< Max rate of change (upward) */
    APC_CONSTRAINT_RATE_DOWN   = 5,  /**< Max rate of change (downward) */
    APC_CONSTRAINT_SETPOINT    = 6,  /**< Target setpoint (soft equality) */
    APC_CONSTRAINT_COUNT       = 7
} ApcConstraintType;

/** Constraint configuration for a single CV or MV. */
typedef struct {
    ApcConstraintType type;
    char              tag[32];      /**< DCS tag */
    double            limit_value;   /**< Constraint limit (engineering units) */
    double            penalty;       /**< Penalty weight for soft constraints */
    double            priority;      /**< Constraint priority (1=highest, 0=off) */
    bool              enabled;       /**< Whether constraint is active */
} ApcConstraint;

/** APC controller instance for commissioning. */
typedef struct {
    ApcCommState    state;             /**< Current commissioning state */
    ApcCommState    prev_state;        /**< Previous state (for rollback) */
    char            controller_name[64];
    char            unit_name[32];
    uint32_t        num_mvs;           /**< Number of manipulated variables */
    uint32_t        num_cvs;           /**< Number of controlled variables */
    uint32_t        num_dvs;           /**< Number of disturbance variables */

    /* MV tracking (for bumpless transfer) */
    double         *mv_current;        /**< Current MV values [num_mvs] */
    double         *mv_previous;       /**< Previous scan MV values [num_mvs] */
    double         *mv_target;         /**< APC-calculated MV targets [num_mvs] */
    double         *mv_dcs;            /**< DCS actual MV values [num_mvs] */
    double         *mv_lower_limit;    /**< MV lower constraints [num_mvs] */
    double         *mv_upper_limit;    /**< MV upper constraints [num_mvs] */
    double         *mv_rate_limit;     /**< Max MV rate of change [num_mvs] */

    /* CV tracking */
    double         *cv_current;        /**< Current CV values [num_cvs] */
    double         *cv_predicted;      /**< Model-predicted CV values [num_cvs] */
    double         *cv_setpoint;       /**< CV setpoints [num_cvs] */
    double         *cv_lower_limit;    /**< CV lower limits [num_cvs] */
    double         *cv_upper_limit;    /**< CV upper limits [num_cvs] */

    /* Commissioning parameters */
    ApcCutoverMode  cutover_mode;      /**< Cutover strategy */
    uint32_t        warmup_samples;    /**< Samples to collect before open-loop */
    uint32_t        openloop_samples;  /**< Open-loop observation period */
    double          mv_step_limit;     /**< Max MV step during commissioning */
    uint32_t        sample_count;      /**< Samples since state entry */
    uint32_t        scan_period_sec;   /**< Controller scan period */

    /* Status flags */
    bool            mv_bumpless_ready; /**< MVs tracking DCS for bumpless xfer */
    bool            model_valid;       /**< Model validation passed */
    bool            operator_approved; /**< Operator acknowledged transition */
    bool            safety_interlock;  /**< Safety interlock satisfied */
    uint32_t        fault_code;        /**< Non-zero if fault condition exists */
} ApcCommissioner;

/* ==========================================================================
 * L4: Commissioning Parameters (Industry Standard)
 * ========================================================================== */

/** Default warmup period in samples (collect stable data). */
#define APC_COMM_WARMUP_SAMPLES    60

/** Default open-loop observation period. */
#define APC_COMM_OPENLOOP_SAMPLES  120

/** Default MV tracking tolerance for bumpless cutover (%). */
#define APC_COMM_BUMPLESS_TOL_PCT  2.0

/** Maximum MV step during commissioning (% of MV range). */
#define APC_COMM_MAX_MV_STEP_PCT   10.0

/** Maximum CV prediction error to proceed to closed-loop (%). */
#define APC_COMM_CV_PRED_ERR_PCT   5.0

/** Minimum time in current state before state change allowed. */
#define APC_COMM_MIN_STATE_SAMPLES 10

/* ==========================================================================
 * L3: State Machine Operations
 * ========================================================================== */

/**
 * Initialize the APC commissioner structure.
 *
 * Allocates and initializes all internal arrays. Sets state to OFF.
 *
 * @param comm          Commissioner struct to initialize
 * @param name          Controller name
 * @param num_mvs       Number of MVs
 * @param num_cvs       Number of CVs
 * @param num_dvs       Number of DVs
 * @param scan_period   Execution interval in seconds
 * @return              0 on success, -1 on allocation failure
 * @complexity          O(M+C+D)
 */
int apc_commissioner_init(ApcCommissioner *comm, const char *name,
                           uint32_t num_mvs, uint32_t num_cvs,
                           uint32_t num_dvs, uint32_t scan_period);

/**
 * Free resources allocated by commissioner.
 *
 * @param comm    Commissioner to free
 * @complexity    O(1)
 */
void apc_commissioner_free(ApcCommissioner *comm);

/**
 * Transition the commissioner to a new state.
 *
 * Validates that the transition is legal according to the state machine.
 * Handles entry actions for the new state.
 *
 * Legal transitions:
 *   OFF → INITIALIZE (startup)
 *   INITIALIZE → WARMUP (config valid)
 *   WARMUP → OPEN_LOOP (warmup complete)
 *   OPEN_LOOP → CLOSED_LOOP (prediction accuracy ok)
 *   CLOSED_LOOP → OPTIMIZATION (stable control established)
 *   Any state → HOLD (operator suspend)
 *   Any state → EMERGENCY_SHUTDOWN (safety trigger)
 *   HOLD → previous_state (resume)
 *   EMERGENCY_SHUTDOWN → OFF (reset)
 *
 * @param comm      Commissioner
 * @param new_state Desired state
 * @return          0 on success, -1 if transition invalid
 * @complexity      O(1)
 */
int apc_commissioner_transition(ApcCommissioner *comm, ApcCommState new_state);

/**
 * Execute one cycle of the commissioning state machine.
 *
 * Performs the per-cycle logic for the current state:
 *   - WARMUP: collect data, update bias estimates
 *   - OPEN_LOOP: compute predictions, compare with actual CVs
 *   - CLOSED_LOOP: read DCS MVs, write APC targets with bumpless tracking
 *   - OPTIMIZATION: run LP/QP, apply optimal targets
 *
 * @param comm    Commissioner
 * @return        0 on success, non-zero fault code on error
 * @complexity    O(M+C) for standard operation
 */
int apc_commissioner_execute(ApcCommissioner *comm);

/**
 * Get a human-readable name for a commissioning state.
 *
 * @param state    Commissioning state
 * @return         Static string (do not free)
 * @complexity     O(1)
 */
const char *apc_comm_state_name(ApcCommState state);

/* ==========================================================================
 * L2: Bumpless Transfer Operations
 * ========================================================================== */

/**
 * Calculate bumpless transfer MV initialization.
 *
 * When switching from DCS to APC, the APC MV targets should match
 * the current DCS MV values to avoid disturbing the process.
 *
 * This function sets mv_target = mv_dcs (within rate limits),
 * ensuring a smooth transition.
 *
 * Theorem (Bumpless Transfer):
 *   If mv_target[k] = mv_dcs[k] and the APC controller is stable,
 *   then the transition from DCS to APC at time k produces
 *   zero MV change: Δu(k) = 0.
 *
 * @param comm    Commissioner (must have mv_dcs populated)
 * @return        0 on success, -1 if mv_dcs not populated
 * @complexity    O(M)
 */
int apc_bumpless_capture(ApcCommissioner *comm);

/**
 * Apply MV rate-of-change limiting for safe commissioning.
 *
 * Clips the computed MV change to respect rate limits:
 *   max_delta = rate_limit × scan_period
 *   mv_target = clamp(mv_previous - max_delta, mv_target, mv_previous + max_delta)
 *
 * @param comm    Commissioner
 * @return        Number of MVs that hit rate limits
 * @complexity    O(M)
 */
int apc_mv_rate_limit_check(ApcCommissioner *comm);

/**
 * Ramp MV targets to final values over a specified number of scans.
 *
 * For smooth transitions, MVs are ramped from current positions
 * to APC-calculated targets over `ramp_scans` controller cycles.
 *
 * mv_target[k] = mv_initial + (k/ramp_scans) × (mv_final - mv_initial)
 *
 * @param comm          Commissioner
 * @param mv_final      Final target MV values [num_mvs]
 * @param ramp_scans    Number of scans to complete the ramp
 * @return              0 on success, -1 on error
 * @complexity          O(M)
 */
int apc_mv_ramp(ApcCommissioner *comm, const double *mv_final,
                 uint32_t ramp_scans);

/* ==========================================================================
 * L5: Constraint Management
 * ========================================================================== */

/**
 * Check all constraints and return violation status.
 *
 * For each CV: check if within [cv_lower, cv_upper].
 * For each MV: check if within [mv_lower, mv_upper].
 *
 * Violations are reported as:
 *   < 0: below lower limit (magnitude = violation amount)
 *   = 0: within limits
 *   > 0: above upper limit (magnitude = violation amount)
 *
 * @param comm         Commissioner
 * @param cv_violations Output: CV violation amounts [num_cvs]
 * @param mv_violations Output: MV violation amounts [num_mvs]
 * @return             Number of constraints violated
 * @complexity         O(M+C)
 */
int apc_constraint_check(const ApcCommissioner *comm,
                          double *cv_violations, double *mv_violations);

/**
 * Determine which constraints are active and rank by priority.
 *
 * Active constraints are those where the CV/MV is at or near the limit.
 * Priority ranking determines which constraints the optimizer should
 * respect when not all can be satisfied simultaneously.
 *
 * @param comm            Commissioner
 * @param active_indices  Output: sorted indices of active constraints
 * @param max_count       Maximum number to return
 * @return                Number of active constraints found
 * @complexity            O((M+C)·log(M+C))
 */
int apc_active_constraints(ApcCommissioner *comm,
                            uint32_t *active_indices, uint32_t max_count);

/* ==========================================================================
 * L6: Canonical Commissioning Workflow
 * ========================================================================== */

/**
 * Estimate the model bias needed for open-loop to closed-loop transition.
 *
 * During open-loop operation, the APC computes CV predictions and
 * compares them to actual CV values. The bias is the filtered
 * difference, used to correct steady-state model offset:
 *
 *   bias[k] = λ · (cv_actual[k] - cv_predicted[k]) + (1-λ) · bias[k-1]
 *
 * where λ is an exponential filter factor.
 *
 * @param comm         Commissioner
 * @param lambda        Filter factor [0, 1] (larger = faster tracking)
 * @param bias          Output: estimated bias for each CV [num_cvs]
 * @return              0 on success, -1 on error
 * @complexity          O(C)
 */
int apc_bias_estimate(ApcCommissioner *comm, double lambda, double *bias);

/**
 * Check if conditions are safe for transition to closed-loop control.
 *
 * Safety checks:
 *   1. All CVs within operating limits
 *   2. Model prediction error ≤ APC_COMM_CV_PRED_ERR_PCT for all CVs
 *   3. No active safety interlock
 *   4. Operator has acknowledged transition
 *   5. Minimum open-loop observation period completed
 *
 * @param comm    Commissioner
 * @return        true if safe to transition, false otherwise
 * @complexity    O(C)
 */
bool apc_ready_for_closed_loop(const ApcCommissioner *comm);

/**
 * Compute controller utilization metric.
 *
 * Utilization = fraction of time the APC is in closed-loop or
 * optimization mode (not OFF, HOLD, or EMERGENCY_SHUTDOWN).
 *
 * uptime_ratio = (time in CLOSED_LOOP + time in OPTIMIZATION) / total_time
 *
 * @param comm          Commissioner
 * @param total_hours   Total operating hours in period
 * @param closed_loop_hours  Hours in closed-loop/optimization mode
 * @param utilization   Output: utilization ratio [0, 1]
 * @return              0 on success
 * @complexity          O(1)
 */
int apc_controller_utilization(const ApcCommissioner *comm,
                                double total_hours,
                                double closed_loop_hours,
                                double *utilization);

#endif /* APC_COMMISSIONING_H */
