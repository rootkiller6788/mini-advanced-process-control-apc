/**
 * @file apc_common.h
 * @brief Common types, enumerations, constants, and utilities for APC three-layer architecture.
 *
 * This header defines foundational data types shared across all three layers
 * (RTO-MPC-PID) of the Advanced Process Control hierarchy:
 *   Level 3: RTO  - Real-Time Optimization     (hours)
 *   Level 2: MPC  - Model Predictive Control    (minutes)
 *   Level 1: PID  - Regulatory Control           (seconds)
 *
 * @section L1_Definitions
 * - Process variable types: CV (Controlled Variable), MV (Manipulated Variable),
 *   DV (Disturbance Variable), FV (Feedforward Variable)
 * - APC layer hierarchy: PID_LAYER, MPC_LAYER, RTO_LAYER
 * - Execution timing and time-scale separation constants
 * - Error codes and status enums for cross-layer communication
 * - APC operational modes: OFF, IDLE, RUNNING, HOLD, FAULT
 *
 * @section L2_Core_Concepts
 * - Time-scale separation principle (singular perturbation theory)
 * - Degrees of Freedom (DoF): DoF = n_MV - n_active_constraints
 * - Cascade decomposition of control objectives
 * - Layer handshake protocol concepts
 *
 * @section L3_Engineering_Structures
 * - ISA-95 Level 2-4 functional hierarchy alignment
 * - Purdue Enterprise Reference Architecture (PERA) levels
 * - Real-time execution scheduling patterns
 *
 * @section L4_Engineering_Laws
 * - ISA-95.00.01 Enterprise-Control System Integration
 * - IEC 62264 (international adoption of ISA-95)
 * - ISA-106 Procedure Automation for Continuous Process Operations
 *
 * Reference: Rawlings, Mayne, Diehl (2017), Model Predictive Control: Theory, Computation, and Design
 *            Seborg, Edgar, Mellichamp (2016), Process Dynamics and Control, 4th ed.
 *            Darby & Nikolaou (2012), "MPC: Current practice and challenges", Control Engineering Practice
 *            Qin & Badgwell (2003), "A survey of industrial model predictive control technology"
 *            ISA-95.00.01-2010, Enterprise-Control System Integration Part 1
 */

#ifndef APC_COMMON_H
#define APC_COMMON_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>
#include <stdbool.h>
#include <float.h>
#include <string.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: Core Constants — Time Scales and Limits
 * ========================================================================= */

/** APC computational epsilon for steady-state and optimization tolerances */
#define APC_EPSILON              1e-10

/** Maximum number of CVs per APC application (industrial typical) */
#define APC_MAX_CV               64

/** Maximum number of MVs per APC application (industrial typical) */
#define APC_MAX_MV               32

/** Maximum number of DVs per APC application (measured disturbances) */
#define APC_MAX_DV               16

/** Maximum number of FVs (feedforward variables) */
#define APC_MAX_FV               16

/** Maximum prediction horizon steps (MPC) */
#define APC_MPC_MAX_HP           120

/** Maximum control horizon steps (MPC) */
#define APC_MPC_MAX_HU           20

/** Maximum constraints per variable type */
#define APC_MAX_CONSTRAINTS      256

/** Maximum number of linear constraints in RTO LP/QP */
#define APC_RTO_MAX_CONSTRAINTS  512

/** Time-scale separation ratios (industrial heuristics) */
#define APC_PID_CYCLE_SEC        0.1     /**< PID execution cycle: 100 ms (typical) */
#define APC_MPC_CYCLE_SEC        60.0    /**< MPC execution cycle: 1 minute (typical) */
#define APC_RTO_CYCLE_SEC        3600.0  /**< RTO execution cycle: 1 hour (typical) */

/** Minimum time-scale ratio between layers for valid separation */
#define APC_MIN_LAYER_RATIO      5.0

/** PID-to-MPC minimum execution ratio */
#define APC_MIN_PID_MPC_RATIO    100.0

/** MPC-to-RTO minimum execution ratio */
#define APC_MIN_MPC_RTO_RATIO    10.0

/** Maximum objective function value before overflow protection */
#define APC_OBJ_MAX              1e12

/** Minimum allowed prediction horizon */
#define APC_MPC_HP_MIN           3

/** Minimum allowed control horizon */
#define APC_MPC_HU_MIN           1

/** Default model time constant minimum (seconds, prevents ill-conditioning) */
#define APC_TAU_MIN              0.1

/** PI constant */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Core Definitions — Variable Classification
 * ========================================================================= */

/**
 * @brief Process variable type classification.
 *
 * In APC, every process variable is classified into one of four categories.
 * This classification determines how the variable is handled by each layer.
 *
 * CV (Controlled Variable):  The process output we want to control.
 *   - Target comes from RTO (or operator)
 *   - Setpoint tracking by MPC and PID
 *   - Examples: product composition, temperature, pressure, level
 *
 * MV (Manipulated Variable): The handle we can adjust to affect CVs.
 *   - Computed by MPC (dynamic optimization)
 *   - Implemented by PID as local setpoints
 *   - Examples: valve position, pump speed, feed rate
 *
 * DV (Disturbance Variable): External factor that affects CVs but is measured.
 *   - Used for feedforward in MPC
 *   - Cannot be manipulated
 *   - Examples: ambient temperature, feed composition, upstream pressure
 *
 * FV (Feedforward Variable): A measured disturbance used explicitly for
 *   feedforward compensation. Like DV but may go directly to PID level.
 *   - Examples: steam header pressure to a reboiler, cooling water temperature
 */
typedef enum {
    APC_VAR_CV = 0,  /**< Controlled Variable */
    APC_VAR_MV = 1,  /**< Manipulated Variable */
    APC_VAR_DV = 2,  /**< Disturbance Variable */
    APC_VAR_FV = 4   /**< Feedforward Variable */
} apc_var_type_t;

/**
 * @brief APC layer identification.
 *
 * Three-layer hierarchy: PID (regulatory) -> MPC (supervisory) -> RTO (optimizing).
 * Each layer has distinct objectives, models, and time scales.
 */
typedef enum {
    APC_LAYER_PID = 0,  /**< Regulatory control layer (seconds) */
    APC_LAYER_MPC = 1,  /**< Model Predictive Control layer (minutes) */
    APC_LAYER_RTO = 2,  /**< Real-Time Optimization layer (hours) */
    APC_LAYER_NONE = 3  /**< No layer / undefined */
} apc_layer_t;

/**
 * @brief APC application operational mode.
 *
 * Reflects the state machine of a typical industrial APC application.
 * Mirrors Honeywell Profit Suite / AspenTech DMCplus operational states.
 */
typedef enum {
    APC_MODE_OFF      = 0,  /**< APC application is inactive */
    APC_MODE_IDLE     = 1,  /**< APC initialized but not executing */
    APC_MODE_RUNNING  = 2,  /**< APC executing normally */
    APC_MODE_HOLD     = 3,  /**< APC holds last good values */
    APC_MODE_FAULT    = 4,  /**< APC in fault state (bad data, solver failure) */
    APC_MODE_WARMUP   = 5   /**< APC initializing, collecting data */
} apc_mode_t;

/**
 * @brief Steady-state detection status.
 *
 * Steady-state detection is CRITICAL for RTO — optimizing based on
 * transient data gives wrong economic targets.
 */
typedef enum {
    APC_SS_UNKNOWN     = 0,  /**< Not enough data to determine */
    APC_SS_TRANSIENT   = 1,  /**< Process is changing (dynamic) */
    APC_SS_APPROACHING = 2,  /**< Process is settling toward steady state */
    APC_SS_STEADY      = 3,  /**< Process is at steady state */
    APC_SS_DRIFTING    = 4   /**< Process appears steady but has slow drift */
} apc_ss_status_t;

/**
 * @brief Optimization solver status codes.
 */
typedef enum {
    APC_SOLVER_OK           = 0,   /**< Solution found (optimal or feasible) */
    APC_SOLVER_INFEASIBLE   = -1,  /**< No feasible solution exists */
    APC_SOLVER_UNBOUNDED    = -2,  /**< Objective is unbounded */
    APC_SOLVER_ITER_LIMIT   = -3,  /**< Maximum iterations reached */
    APC_SOLVER_NUMERIC_ERR  = -4,  /**< Numerical error in solver */
    APC_SOLVER_NOT_INIT     = -5,  /**< Solver not initialized */
    APC_SOLVER_TIMEOUT      = -6,  /**< Solver exceeded time limit */
    APC_SOLVER_FAILED       = -7   /**< Solver failed (generic) */
} apc_solver_status_t;

/**
 * @brief Comprehensive APC error codes.
 */
typedef enum {
    APC_OK                      = 0,
    APC_ERR_NULL_POINTER        = -1,
    APC_ERR_INVALID_PARAM       = -2,
    APC_ERR_OUT_OF_MEMORY       = -3,
    APC_ERR_DIM_MISMATCH        = -4,
    APC_ERR_SINGULAR_MATRIX     = -5,
    APC_ERR_NOT_INITIALIZED     = -6,
    APC_ERR_BAD_DATA_QUALITY    = -7,
    APC_ERR_STEADY_NOT_DETECTED = -8,
    APC_ERR_LAYER_MISMATCH      = -9,
    APC_ERR_CONSTRAINT_VIOLATION = -10,
    APC_ERR_SOLVER_FAILED       = -11,
    APC_ERR_TIME_SCALE_VIOLATION = -12,
    APC_ERR_CV_OUT_OF_RANGE     = -13,
    APC_ERR_MV_SATURATED        = -14,
    APC_ERR_MODEL_MISMATCH      = -15,
    APC_ERR_DOF_INSUFFICIENT    = -16,
    APC_ERR_FEASIBILITY_LOST    = -17
} apc_error_t;

/**
 * @brief Constraint type for optimization problems.
 */
typedef enum {
    APC_CONSTRAINT_NONE     = 0,  /**< No constraint on this variable */
    APC_CONSTRAINT_UPPER    = 1,  /**< Upper bound only: x <= hi */
    APC_CONSTRAINT_LOWER    = 2,  /**< Lower bound only: x >= lo */
    APC_CONSTRAINT_BOTH     = 3,  /**< Both bounds: lo <= x <= hi */
    APC_CONSTRAINT_EQUALITY = 4,  /**< Equality: x = target */
    APC_CONSTRAINT_RATE     = 5   /**< Rate-of-change: |dx/dt| <= max_rate */
} apc_constraint_type_t;

/**
 * @brief MPC model type used for dynamic prediction.
 */
typedef enum {
    APC_MODEL_FIR       = 0,  /**< Finite Impulse Response (DMC) */
    APC_MODEL_FOPDT     = 1,  /**< First-Order Plus Dead Time */
    APC_MODEL_SOPDT     = 2,  /**< Second-Order Plus Dead Time */
    APC_MODEL_STATE_SPACE = 3, /**< Linear State-Space */
    APC_MODEL_INTEGRATING = 4 /**< Integrating process model */
} apc_model_type_t;

/**
 * @brief RTO objective function type.
 */
typedef enum {
    APC_RTO_OBJ_MAX_PROFIT     = 0,  /**< Maximize economic profit */
    APC_RTO_OBJ_MIN_COST       = 1,  /**< Minimize operating cost */
    APC_RTO_OBJ_MAX_THROUGHPUT = 2,  /**< Maximize production throughput */
    APC_RTO_OBJ_MIN_ENERGY     = 3,  /**< Minimize energy consumption */
    APC_RTO_OBJ_TARGET_TRACKING = 4, /**< Minimize deviation from ideal targets */
    APC_RTO_OBJ_CUSTOM         = 5   /**< User-defined objective */
} apc_rto_obj_type_t;

/* =========================================================================
 * L1: Variable Definition Structures
 * ========================================================================= */

/**
 * @brief Process variable tag — identifies a measurement or actuator point.
 *
 * Every CV, MV, DV, FV is identified by a unique tag name following
 * ISA-5.1 instrumentation naming convention (e.g., "FIC101.PV").
 */
typedef struct {
    char name[32];         /**< Tag name (ISA-5.1 convention) */
    char description[64];  /**< Human-readable description */
    char eu[16];           /**< Engineering units (e.g., "degC", "kg/h", "%") */
    apc_var_type_t type;   /**< Variable classification */
    int32_t index;         /**< Zero-based index in variable arrays */
    bool enabled;          /**< Whether this variable is active in APC */
    bool bad_quality;      /**< Data quality flag (TRUE = bad) */
} apc_tag_t;

/**
 * @brief CV (Controlled Variable) configuration.
 *
 * A Controlled Variable is a process output that must be maintained
 * at a target value or within constraint limits.
 */
typedef struct {
    apc_tag_t tag;               /**< Variable identification */
    double value;                /**< Current measured value */
    double setpoint;             /**< Current setpoint (from MPC or operator) */
    double setpoint_lo;          /**< Lower setpoint limit (for constraint control) */
    double setpoint_hi;          /**< Upper setpoint limit (for constraint control) */
    double lo_limit;             /**< Hard low limit (violation = trip) */
    double hi_limit;             /**< Hard high limit (violation = trip) */
    double weight;               /**< Relative importance weight in MPC objective */
    double target;               /**< Ideal economic target (from RTO) */
    double linear_gain;          /**< Linear economic gain coefficient */
    double quadratic_gain;       /**< Quadratic economic gain coefficient */
    apc_constraint_type_t constraint; /**< Active constraint type */
    double noise_std;            /**< Measurement noise standard deviation */
    bool   is_integrating;       /**< TRUE if CV has integrating dynamics */
    double max_move;             /**< Maximum allowed CV change per MPC cycle */
} apc_cv_t;

/**
 * @brief MV (Manipulated Variable) configuration.
 *
 * A Manipulated Variable is an adjustable input (usually a PID setpoint
 * or directly a valve position) that affects one or more CVs.
 */
typedef struct {
    apc_tag_t tag;               /**< Variable identification */
    double value;                /**< Current value (feedback from PID layer) */
    double target;               /**< Target computed by MPC */
    double lo_limit;             /**< Lower physical/operational limit */
    double hi_limit;             /**< Upper physical/operational limit */
    double cost;                 /**< Linear cost coefficient in RTO objective */
    double move_cost;            /**< MV movement suppression weight (R matrix) */
    double max_move_up;          /**< Maximum increase per MPC cycle */
    double max_move_down;        /**< Maximum decrease per MPC cycle */
    double rate_limit;           /**< Maximum rate of change per second */
    apc_constraint_type_t constraint; /**< Active constraint type */
    bool   is_resolved;          /**< TRUE if MPC has computed a new target */
    double last_mpc_target;      /**< Previous MPC target (for move suppression) */
} apc_mv_t;

/**
 * @brief DV (Disturbance Variable) / FV (Feedforward Variable) configuration.
 *
 * Disturbance and feedforward variables affect CVs but cannot be manipulated.
 * DVs are used in MPC prediction for disturbance rejection.
 * FVs provide feedforward signals directly to PID or MPC.
 */
typedef struct {
    apc_tag_t tag;               /**< Variable identification */
    double value;                /**< Current measured value */
    double bias;                 /**< Nominal/design value */
    bool   is_feedforward;       /**< TRUE if used for feedforward compensation */
    double fwd_gain;             /**< Feedforward gain */
    double fwd_deadtime;         /**< Feedforward dead time (seconds) */
    double fwd_tau;              /**< Feedforward time constant (seconds) */
} apc_dv_fv_t;

/* =========================================================================
 * L2: Core Concept — Steady-State Gain Matrix
 * ========================================================================= */

/**
 * @brief Steady-state gain matrix (CV vs MV).
 *
 * K(i,j) = delta_CV_i / delta_MV_j at steady state.
 *
 * This is the most fundamental model in APC — it describes how each MV
 * affects each CV at steady state. The gain matrix is used for:
 *   - RTO: economic optimization (LP based on linear gains)
 *   - MPC: target calculation (steady-state target optimization)
 *   - Analysis: RGA (Relative Gain Array), condition number, DoF
 *
 * Dimensions: n_cv x n_mv
 */
typedef struct {
    int     n_cv;           /**< Number of controlled variables */
    int     n_mv;           /**< Number of manipulated variables */
    double *data;           /**< Gain matrix in row-major order: data[i*n_mv + j] */
} apc_gain_matrix_t;

/**
 * @brief Dynamic model for a single CV-MV pair.
 *
 * Supports multiple model structures used in industrial MPC.
 */
typedef struct {
    apc_model_type_t type;   /**< Model structure type */
    int    cv_index;         /**< Index of controlled variable */
    int    mv_index;         /**< Index of manipulated variable */
    double K;                /**< Process steady-state gain */
    double tau;              /**< Primary time constant (seconds) */
    double tau2;             /**< Secondary time constant (seconds, SOPDT) */
    double theta;            /**< Dead time (seconds) */
    int    theta_steps;      /**< Dead time in discrete steps */
    /* FIR model */
    double fir_coeffs[APC_MPC_MAX_HP]; /**< FIR step response coefficients */
    int    fir_n;             /**< Number of FIR coefficients */
    /* State-space */
    double A;                /**< State matrix element (SISO, 1st/2nd order only) */
    double B;                /**< Input matrix element */
    double C;                /**< Output matrix element */
    double delay_state;      /**< Internal delay state variable */
    bool   is_integrating;   /**< TRUE for integrating response */
} apc_submodel_t;

/* =========================================================================
 * L3: Engineering Structure — Execution Timing
 * ========================================================================= */

/**
 * @brief APC execution cycle timing structure.
 *
 * Encodes the time-scale separation between layers.
 * The ratio PID_cycle : MPC_cycle : RTO_cycle is typically 1 : 600 : 36000.
 *
 * Time-scale separation (singular perturbation theory):
 *   - PID layer dynamics are assumed at quasi-steady-state from MPC perspective
 *   - MPC layer dynamics are assumed at quasi-steady-state from RTO perspective
 *   - This separation enables independent layer design
 */
typedef struct {
    double pid_cycle_sec;    /**< PID execution cycle in seconds */
    double mpc_cycle_sec;    /**< MPC execution cycle in seconds */
    double rto_cycle_sec;    /**< RTO execution cycle in seconds */
    int    pid_per_mpc;      /**< Number of PID cycles per MPC cycle */
    int    mpc_per_rto;      /**< Number of MPC cycles per RTO cycle */
    bool   valid_separation; /**< TRUE if time scales are sufficiently separated */
} apc_timing_t;

/* =========================================================================
 * L3: Engineering Structure — Steady-State Detection
 * ========================================================================= */

/**
 * @brief Steady-state detection configuration.
 *
 * Steady-state detection uses statistical tests on process data
 * to determine whether the process is at equilibrium.
 *
 * Methods:
 *   1. Variance ratio test (F-test on windowed variance)
 *   2. Trend detection (linear regression slope ≈ 0)
 *   3. Mean stability (CUSUM or similar)
 *   4. Combined criteria (all must pass)
 */
typedef struct {
    int     window_size;     /**< Number of samples in analysis window */
    double  var_ratio_max;   /**< Maximum allowed variance ratio (v2/v1 < ratio) */
    double  slope_threshold; /**< Maximum allowed slope (EU/sec) */
    double  mean_threshold;  /**< Maximum allowed mean shift (EU) */
    bool    use_var_test;    /**< Enable variance ratio test */
    bool    use_trend_test;  /**< Enable trend test */
    bool    use_mean_test;   /**< Enable mean stability test */
    double  confirm_time;    /**< Time to confirm steady state after detection (sec) */
} apc_ss_config_t;

/**
 * @brief Steady-state detection state for a single variable.
 */
typedef struct {
    double *history;         /**< Circular buffer of recent values */
    double *times;           /**< Timestamps for history buffer */
    int     head;            /**< Circular buffer write position */
    int     count;           /**< Number of valid samples in buffer */
    double  var_window1;     /**< Variance of first half of window */
    double  var_window2;     /**< Variance of second half of window */
    double  slope;           /**< Estimated linear trend slope */
    double  mean_current;    /**< Current mean estimate */
    double  mean_previous;   /**< Previous mean estimate */
    apc_ss_status_t status;  /**< Current steady-state status */
    double  ss_since_time;   /**< Timestamp when steady state was first detected */
} apc_ss_state_t;

/* =========================================================================
 * L2: Core Concept — Degrees of Freedom Analysis
 * ========================================================================= */

/**
 * @brief Degrees of Freedom (DoF) analysis result.
 *
 * DoF = n_MV - n_active_constraints
 *
 * This is the number of independent optimization variables available.
 * If DoF < 0: over-specified, infeasible (need to relax constraints)
 * If DoF = 0: fully specified, unique solution (all MVs at constraints)
 * If DoF > 0: under-specified, infinite solutions (optimization required)
 *
 * For economic optimization (RTO), DoF > 0 is desirable.
 * For regulatory control (PID), DoF = 0 at constrained optimum.
 */
typedef struct {
    int     total_mv;        /**< Total number of manipulated variables */
    int     active_cv_lo;    /**< Number of active CV lower constraints */
    int     active_cv_hi;    /**< Number of active CV upper constraints */
    int     active_mv_lo;    /**< Number of active MV lower constraints */
    int     active_mv_hi;    /**< Number of active MV upper constraints */
    int     total_active;    /**< Total active constraints */
    int     dof;             /**< Available degrees of freedom */
    bool    is_feasible;     /**< TRUE if DoF >= 0 */
} apc_dof_analysis_t;

/* =========================================================================
 * L3: Engineering Structure — Data Reconciliation
 * ========================================================================= */

/**
 * @brief Data reconciliation configuration.
 *
 * Data reconciliation adjusts raw measurements to satisfy material/energy
 * balances (constraint equations). This improves data quality for RTO
 * and provides gross error detection for sensor faults.
 */
typedef struct {
    int     n_measured;      /**< Number of measured variables */
    int     n_constraints;   /**< Number of balance equations */
    double *weights;         /**< Measurement weights (1/sigma^2) */
    double *constraint_tol;  /**< Constraint satisfaction tolerance */
    bool    detect_gross_errors; /**< Enable gross error detection */
    double  gross_error_threshold; /**< Threshold for gross error flagging */
    int     max_iterations;  /**< Maximum reconciliation iterations */
} apc_data_recon_config_t;

/* =========================================================================
 * Utility Inline Functions
 * ========================================================================= */

/**
 * @brief Clamp a value between lower and upper bounds.
 *
 * @param x    Input value
 * @param lo   Lower bound
 * @param hi   Upper bound
 * @return     Clamped value in [lo, hi]
 */
static inline double apc_clamp(double x, double lo, double hi)
{
    if (x < lo) return lo;
    if (x > hi) return hi;
    return x;
}

/**
 * @brief Check if a value is effectively zero.
 *
 * @param x    Value to check
 * @param tol  Tolerance
 * @return     true if |x| <= tol
 */
static inline bool apc_is_zero(double x, double tol)
{
    return fabs(x) <= tol;
}

/**
 * @brief Safe division with zero protection.
 *
 * @param num    Numerator
 * @param den    Denominator
 * @param result Output pointer
 * @return       APC_OK or APC_ERR_SINGULAR_MATRIX
 */
static inline int apc_safe_divide(double num, double den, double *result)
{
    if (result == NULL) return APC_ERR_NULL_POINTER;
    if (apc_is_zero(den, APC_EPSILON)) {
        *result = 0.0;
        return APC_ERR_SINGULAR_MATRIX;
    }
    *result = num / den;
    return APC_OK;
}

/**
 * @brief Validate that two layer execution periods have sufficient separation.
 *
 * @param fast_period  Faster layer cycle time (seconds)
 * @param slow_period  Slower layer cycle time (seconds)
 * @param min_ratio    Minimum required ratio
 * @return             true if slow_period / fast_period >= min_ratio
 */
static inline bool apc_validate_time_separation(double fast_period,
                                                  double slow_period,
                                                  double min_ratio)
{
    if (fast_period <= 0.0 || slow_period <= 0.0) return false;
    return (slow_period / fast_period) >= min_ratio;
}

/**
 * @brief Convert layer enum to human-readable string.
 */
static inline const char *apc_layer_string(apc_layer_t layer)
{
    switch (layer) {
        case APC_LAYER_PID: return "PID (Regulatory)";
        case APC_LAYER_MPC: return "MPC (Supervisory)";
        case APC_LAYER_RTO: return "RTO (Optimization)";
        case APC_LAYER_NONE:return "NONE";
        default:            return "UNKNOWN";
    }
}

/**
 * @brief Convert mode enum to human-readable string.
 */
static inline const char *apc_mode_string(apc_mode_t mode)
{
    switch (mode) {
        case APC_MODE_OFF:      return "OFF";
        case APC_MODE_IDLE:     return "IDLE";
        case APC_MODE_RUNNING:  return "RUNNING";
        case APC_MODE_HOLD:     return "HOLD";
        case APC_MODE_FAULT:    return "FAULT";
        case APC_MODE_WARMUP:   return "WARMUP";
        default:                return "UNKNOWN";
    }
}

/**
 * @brief Convert steady-state status to string.
 */
static inline const char *apc_ss_string(apc_ss_status_t status)
{
    switch (status) {
        case APC_SS_UNKNOWN:     return "UNKNOWN";
        case APC_SS_TRANSIENT:   return "TRANSIENT";
        case APC_SS_APPROACHING: return "APPROACHING";
        case APC_SS_STEADY:      return "STEADY";
        case APC_SS_DRIFTING:    return "DRIFTING";
        default:                 return "ERROR";
    }
}

/**
 * @brief Convert error code to human-readable string.
 */
static inline const char *apc_error_string(int err)
{
    switch (err) {
        case APC_OK:                       return "APC: OK";
        case APC_ERR_NULL_POINTER:         return "APC: Null pointer";
        case APC_ERR_INVALID_PARAM:        return "APC: Invalid parameter";
        case APC_ERR_OUT_OF_MEMORY:        return "APC: Out of memory";
        case APC_ERR_DIM_MISMATCH:         return "APC: Dimension mismatch";
        case APC_ERR_SINGULAR_MATRIX:      return "APC: Singular matrix";
        case APC_ERR_NOT_INITIALIZED:      return "APC: Not initialized";
        case APC_ERR_BAD_DATA_QUALITY:     return "APC: Bad data quality";
        case APC_ERR_STEADY_NOT_DETECTED:  return "APC: Steady state not detected";
        case APC_ERR_LAYER_MISMATCH:       return "APC: Layer type mismatch";
        case APC_ERR_CONSTRAINT_VIOLATION: return "APC: Constraint violation";
        case APC_ERR_SOLVER_FAILED:        return "APC: Solver failed";
        case APC_ERR_TIME_SCALE_VIOLATION: return "APC: Time scale violation";
        case APC_ERR_CV_OUT_OF_RANGE:      return "APC: CV out of range";
        case APC_ERR_MV_SATURATED:         return "APC: MV saturated";
        case APC_ERR_MODEL_MISMATCH:       return "APC: Model mismatch";
        case APC_ERR_DOF_INSUFFICIENT:     return "APC: Insufficient DoF";
        case APC_ERR_FEASIBILITY_LOST:     return "APC: Feasibility lost";
        default:                           return "APC: Unknown error";
    }
}

/**
 * @brief Check if a pointer is NULL and return error.
 */
#define APC_CHECK_NULL(ptr) do { if ((ptr) == NULL) return APC_ERR_NULL_POINTER; } while(0)

/**
 * @brief Check if an index is within valid range.
 */
static inline bool apc_index_valid(int idx, int max)
{
    return idx >= 0 && idx < max;
}

#ifdef __cplusplus
}
#endif

#endif /* APC_COMMON_H */
