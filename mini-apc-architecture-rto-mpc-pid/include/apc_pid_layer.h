/**
 * @file apc_pid_layer.h
 * @brief PID Regulatory Control Layer — data structures for the base layer of APC hierarchy.
 *
 * The PID layer is the fastest layer (seconds) and provides:
 *   - Single-loop regulatory control (PID loops on CVs)
 *   - Setpoint tracking from MPC layer
 *   - MV output to physical actuators
 *   - Data acquisition and filtering for upper layers
 *   - Local constraint handling (output saturation, anti-windup)
 *
 * @section L1_Definitions
 * - PID loop structure: setpoint, PV, output, tuning parameters
 * - PID interaction types: SISO, MIMO pairing, decoupling
 * - CV-MV pairing via Relative Gain Array (RGA)
 *
 * @section L2_Core_Concepts
 * - Feedback control fundamentals applied to process regulation
 * - Cascade control: primary CV->secondary CV->MV chain
 * - Ratio control for blending/mixing applications
 * - Loop interaction analysis
 *
 * @section L3_Engineering_Structures
 * - PID loop database for n_CV loops
 * - Scan-cycle execution model (PLC compatible)
 * - Auto/Manual/Cascade mode switching with bumpless transfer
 *
 * @section L6_Canonical_Problems
 * - Distillation column temperature regulation
 * - Reactor temperature control
 * - Tank level averaging control
 *
 * Reference: Astrom & Hagglund (1995), PID Controllers
 *            Seborg et al. (2016), Process Dynamics and Control, Ch.8-12
 *            Shinskey (1996), Process Control Systems
 *            ISA-5.1 Instrumentation Symbols and Identification
 */

#ifndef APC_PID_LAYER_H
#define APC_PID_LAYER_H

#include "apc_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: PID Loop Definitions
 * ========================================================================= */

/**
 * @brief PID controller mode within the APC hierarchy.
 *
 * AUTO:    PID computes output from SP-PV error autonomously
 * MANUAL:  Operator directly sets output
 * CASCADE: SP comes from primary loop (outer) or MPC
 * TRACK:   Output tracks external signal (bumpless transfer prep)
 */
typedef enum {
    APC_PID_MODE_AUTO    = 0,
    APC_PID_MODE_MANUAL  = 1,
    APC_PID_MODE_CASCADE = 2,
    APC_PID_MODE_TRACK   = 3
} apc_pid_mode_t;

/**
 * @brief PID equation form for the regulatory layer.
 */
typedef enum {
    APC_PID_FORM_PARALLEL     = 0,  /**< u = Kp*e + Ki*∫e dt + Kd*de/dt */
    APC_PID_FORM_STANDARD_ISA = 1,  /**< u = Kc*(e + 1/Ti*∫e dt + Td*de/dt) */
    APC_PID_FORM_SERIES       = 2   /**< u = Kc*(1 + 1/(Ti*s))*(1 + Td*s)*e */
} apc_pid_form_t;

/**
 * @brief Anti-windup method for PID integral term.
 */
typedef enum {
    APC_PID_AW_NONE                 = 0,
    APC_PID_AW_CLAMPING             = 1,
    APC_PID_AW_BACK_CALCULATION     = 2,
    APC_PID_AW_CONDITIONAL_INTEGRATION = 3
} apc_pid_aw_t;

/**
 * @brief Single PID loop configuration and runtime state.
 *
 * Each CV has one associated PID controller in the regulatory layer.
 * In cascade control, one CV may have two PIDs (inner + outer).
 */
typedef struct {
    /* Identification */
    int     loop_id;          /**< Unique loop identifier */
    char    name[32];         /**< Loop tag name (ISA-5.1) */
    int     cv_index;         /**< Index of associated CV */
    int     mv_index;         /**< Index of associated MV */

    /* Tuning parameters */
    double  kc;               /**< Controller gain (ISA standard form) */
    double  ti;               /**< Integral time (seconds, INF = no integral) */
    double  td;               /**< Derivative time (seconds, 0 = no derivative) */
    double  filter_n;         /**< Derivative filter coefficient (2-20) */
    double  ts;               /**< Sample time (seconds) */
    apc_pid_form_t form;      /**< PID equation form */
    apc_pid_aw_t   aw_mode;   /**< Anti-windup strategy */
    double  tracking_time;    /**< Back-calculation tracking time constant */

    /* Setpoint management */
    double  sp_local;         /**< Local setpoint (from operator) */
    double  sp_remote;        /**< Remote setpoint (from MPC or cascade primary) */
    double  sp_active;        /**< Currently active setpoint */
    bool    use_remote_sp;    /**< TRUE when using remote setpoint */

    /* Operating limits */
    double  out_min;          /**< Minimum output (typically 0%) */
    double  out_max;          /**< Maximum output (typically 100%) */
    double  sp_min;           /**< Minimum allowed setpoint */
    double  sp_max;           /**< Maximum allowed setpoint */
    double  sp_rate_limit;    /**< Maximum setpoint rate of change (EU/sec) */

    /* Runtime state */
    double  pv;               /**< Current process value */
    double  output;           /**< Current controller output */
    double  integral;         /**< Accumulated integral term */
    double  last_error;       /**< Error from previous cycle */
    double  last_pv;          /**< PV from previous cycle (for ON_PV derivative) */
    double  deriv_filtered;   /**< Filtered derivative value */
    apc_pid_mode_t mode;      /**< Current controller mode */
    bool    initialized;      /**< TRUE after first compute cycle */
    int64_t cycle_count;      /**< Number of compute cycles executed */

    /* Performance metrics */
    double  error_abs_sum;    /**< Running sum of |error| for IAE */
    double  error_sq_sum;     /**< Running sum of error^2 for ISE */
    double  mv_moves_sum;     /**< Running sum of |delta_u| for total variation */
    double  last_perf_time;   /**< Timestamp of last performance reset */
} apc_pid_loop_t;

/**
 * @brief PID regulatory layer configuration.
 *
 * Manages the complete set of PID loops at the base of the APC hierarchy.
 * All loops execute at the same scan rate (APC_PID_CYCLE_SEC).
 */
typedef struct {
    int             n_loops;         /**< Number of active PID loops */
    apc_pid_loop_t *loops;          /**< Array of PID loop configurations */
    double          cycle_time;     /**< PID execution cycle time (seconds) */
    bool            layer_enabled;  /**< TRUE when layer is operational */
    int64_t         total_cycles;   /**< Total PID execution cycles */
    apc_mode_t      mode;           /**< Layer operational mode */
} apc_pid_layer_config_t;

/* =========================================================================
 * L2: Core Concept — CV-MV Pairing (RGA Analysis)
 * ========================================================================= */

/**
 * @brief Relative Gain Array (RGA) element computation result.
 *
 * RGA = K .* (K^{-1})^T  where .* is element-wise multiplication.
 *
 * Bristol's RGA (1966) is the standard tool for CV-MV pairing:
 *   - RGA_ij ≈ 1.0:  Good pairing (MV_j strongly affects CV_i)
 *   - RGA_ij ≈ 0.0:  No interaction
 *   - RGA_ij < 0:     Unstable pairing (avoid)
 *   - RGA_ij > 2.0:   Strong interaction, pairing may be problematic
 *
 * Reference: Bristol (1966), "On a New Measure of Interaction for
 *            Multivariable Process Control", IEEE Trans. Auto. Control
 */
typedef struct {
    int     n_cv;            /**< Number of CVs */
    int     n_mv;            /**< Number of MVs */
    double *rga;             /**< RGA matrix in row-major order (n_cv x n_mv) */
    int    *pairing;         /**< Optimal pairing: pairing[i] = j (CV_i paired with MV_j) */
    double  condition_number;/**< Gain matrix condition number */
    double  niederlinski_index; /**< Niederlinski index for integral controllability */
} apc_rga_t;

/**
 * @brief Decoupler configuration for 2x2 systems.
 *
 * When two CV-MV loops interact strongly (RGA >> 1), decoupling
 * can improve performance. The decoupler modifies the controller
 * output to cancel the effect of one MV on the other CV.
 *
 * Simplified 2x2 decoupler (off-diagonal):
 *   D12 = -K12/K11  (effect of MV1 on CV2, cancelled by MV2)
 *   D21 = -K21/K22  (effect of MV2 on CV1, cancelled by MV1)
 */
typedef struct {
    bool    enabled;         /**< TRUE if decoupling is active */
    double  d12;             /**< Decoupler: MV1 -> CV2 compensation */
    double  d21;             /**< Decoupler: MV2 -> CV1 compensation */
    double  filter_time;     /**< Decoupler dynamics filter time constant */
} apc_decoupler_2x2_t;

/* =========================================================================
 * L2: Core Concept — Cascade Control Configuration
 * ========================================================================= */

/**
 * @brief Cascade control loop pair.
 *
 * Cascade control uses two PID loops where the primary (outer) controller's
 * output becomes the setpoint for the secondary (inner) controller.
 *
 * Benefits:
 *   - Inner loop rejects disturbances before they affect the outer CV
 *   - Faster response to flow/pressure disturbances
 *   - Linearizes the inner loop for the outer controller
 *
 * Typical pairings:
 *   - Primary: composition/temperature   (slow, minutes)
 *   - Secondary: flow/pressure           (fast, seconds)
 *
 * Rule of thumb: secondary loop must be at least 3-5x faster than primary.
 */
typedef struct {
    int     primary_loop_id;  /**< Outer (primary) loop index */
    int     secondary_loop_id;/**< Inner (secondary) loop index */
    bool    cascade_active;   /**< TRUE when cascade is engaged */
    double  primary_output;   /**< Current primary controller output (secondary SP) */
    bool    secondary_saturated; /**< TRUE if secondary output is at limit */
    bool    anti_windup_freeze;  /**< Freeze primary integral when secondary saturates */
} apc_cascade_pair_t;

/* =========================================================================
 * L2: Core Concept — Ratio Control Configuration
 * ========================================================================= */

/**
 * @brief Ratio control configuration for blending/mixing.
 *
 * Ratio control maintains a fixed ratio between two flows:
 *   Flow_B / Flow_A = ratio
 *
 * Flow A is the "wild" (uncontrolled) flow; Flow B is adjusted
 * to maintain the desired ratio. Used extensively in:
 *   - Fuel/air ratio in combustion
 *   - Reagent/feed ratio in chemical reactors
 *   - Blending of product streams
 */
typedef struct {
    int     wild_mv_index;    /**< Index of "wild" (free-running) flow MV */
    int     ratio_mv_index;   /**< Index of controlled (ratio) flow MV */
    double  target_ratio;     /**< Desired ratio = ratio_flow / wild_flow */
    double  current_ratio;    /**< Current measured ratio */
    double  ratio_lo_limit;   /**< Minimum safe ratio */
    double  ratio_hi_limit;   /**< Maximum safe ratio */
    bool    ratio_active;     /**< TRUE when ratio control is active */
} apc_ratio_control_t;

/* =========================================================================
 * L3: Engineering Structure — Scan-Cycle Execution Model
 * ========================================================================= */

/**
 * @brief PID layer scan-cycle execution statistics.
 *
 * Monitors the real-time performance of the PID layer.
 * Each scan cycle must complete within the cycle_time.
 */
typedef struct {
    double  cycle_time;        /**< Target cycle time (seconds) */
    double  last_cycle_time;   /**< Actual last cycle execution time (seconds) */
    double  max_cycle_time;    /**< Maximum observed cycle time */
    double  avg_cycle_time;    /**< Average cycle time (running) */
    int64_t overrun_count;     /**< Number of cycle overruns */
    int64_t cycle_count;       /**< Total cycles executed */
    double  cpu_load_pct;      /**< Estimated CPU load percentage */
} apc_pid_scan_stats_t;

/* =========================================================================
 * L3: Engineering Structure — Loop Performance Monitoring
 * ========================================================================= */

/**
 * @brief PID loop performance metric bundle.
 *
 * Standard control loop performance assessment (CPA) metrics.
 * Used to detect degraded loop performance, valve stiction,
 * oscillation, and poor tuning.
 *
 * Reference: Harris (1989), "Assessment of Control Loop Performance"
 *            Desborough & Harris (1992), "Performance Assessment Measures"
 */
typedef struct {
    /* Time-domain metrics */
    double  iae;              /**< Integral of Absolute Error */
    double  ise;              /**< Integral of Squared Error */
    double  itae;             /**< Integral of Time-weighted Absolute Error */
    double  total_variation;  /**< Total variation of controller output */
    double  overshoot_pct;    /**< Percentage overshoot on setpoint change */
    double  settling_time;    /**< 2% settling time (seconds) */

    /* Statistical metrics */
    double  pv_mean;          /**< Mean of process variable */
    double  pv_std;           /**< Standard deviation of PV */
    double  error_mean;       /**< Mean of control error (should be ≈0) */
    double  error_std;        /**< Standard deviation of error */

    /* Advanced diagnostics */
    double  harris_index;     /**< Harris performance index (0-1, 1=optimal) */
    double  oscillation_index;/**< Oscillation detection index (0-1) */
    double  stiction_index;   /**< Valve stiction detection index (0-1) */
    bool    is_oscillating;   /**< TRUE if loop is oscillating */
    bool    is_sluggish;      /**< TRUE if loop response is too slow */
    int     auto_vs_manual_pct; /**< Percentage time in auto mode */
} apc_pid_performance_t;

/* =========================================================================
 * L6: Canonical Problem — Distillation Column Temperature Loop
 * ========================================================================= */

/**
 * @brief Distillation column temperature control configuration.
 *
 * Temperature control is the most common inferential control strategy
 * in distillation. Tray temperature correlates with composition and
 * provides much faster measurement than online analyzers (seconds vs minutes).
 *
 * Typical configuration:
 *   - Top temperature -> reflux flow (PID)
 *   - Bottom temperature -> reboil steam (PID)
 *   - Feed forward: feed rate -> both loops
 *
 * The nonlinear relationship between temperature and composition
 * requires careful tuning across the operating range.
 */
typedef struct {
    int     top_temp_loop;     /**< PID loop index for top temperature */
    int     bottom_temp_loop;  /**< PID loop index for bottom temperature */
    int     reflux_mv;         /**< MV index for reflux flow */
    int     reboil_mv;         /**< MV index for reboil steam/heat */
    int     feed_fwd;          /**< Feedforward variable index for feed rate */
    double  top_temp_sp;       /**< Top temperature setpoint (from RTO/MPC) */
    double  bottom_temp_sp;    /**< Bottom temperature setpoint (from RTO/MPC) */
    double  p_column;          /**< Column operating pressure (for pressure compensation) */
    bool    pressure_compensation; /**< TRUE to apply pressure compensation to temperatures */
} apc_distillation_pid_t;

/* =========================================================================
 * L6: Canonical Problem — Reactor Temperature Control
 * ========================================================================= */

/**
 * @brief Reactor temperature control configuration.
 *
 * Exothermic reactor temperature control is safety-critical.
 * Typical cascade: Reactor Temp (primary) -> Jacket Temp (secondary) -> Cooling Valve.
 *
 * Safety constraints:
 *   - High temperature limit (runaway prevention)
 *   - Maximum cooling rate (thermal shock prevention)
 *   - Temperature rate-of-rise alarm
 */
typedef struct {
    int     reactor_temp_loop;  /**< PID loop for reactor temperature */
    int     jacket_temp_loop;   /**< PID loop for jacket temperature */
    int     cooling_valve_mv;   /**< MV for cooling valve */
    int     feed_temp_dv;       /**< DV for feed temperature */
    double  temp_hi_limit;      /**< High temperature safety limit */
    double  temp_hihi_limit;    /**< High-high temperature trip limit */
    double  max_cooling_rate;   /**< Maximum cooling rate (negative, EU/sec) */
    double  max_heating_rate;   /**< Maximum heating rate (positive, EU/sec) */
    bool    cascade_active;     /**< TRUE if reactor->jacket cascade is active */
    bool    interlock_ok;       /**< TRUE if safety interlock permits operation */
} apc_reactor_pid_t;

/* =========================================================================
 * Function Declarations — PID Layer (defined in apc_pid_regulatory.c)
 * ========================================================================= */

/* PID loop initialization and configuration */
int  apc_pid_loop_init(apc_pid_loop_t *loop);
int  apc_pid_loop_configure_isa(apc_pid_loop_t *loop, double kc, double ti, double td,
                                 double ts, double out_min, double out_max);
int  apc_pid_loop_configure_parallel(apc_pid_loop_t *loop, double kp, double ki, double kd,
                                      double ts, double out_min, double out_max);
int  apc_pid_loop_set_mode(apc_pid_loop_t *loop, apc_pid_mode_t mode);
int  apc_pid_loop_set_setpoint(apc_pid_loop_t *loop, double sp);

/* PID computation */
double apc_pid_compute_isa(apc_pid_loop_t *loop, double pv);
double apc_pid_compute_parallel(apc_pid_loop_t *loop, double pv);
double apc_pid_compute_isa_velocity(apc_pid_loop_t *loop, double pv);
int    apc_pid_compute_with_feedforward(apc_pid_loop_t *loop, double pv,
                                         double ff_signal, double ff_gain,
                                         double *output);

/* PID anti-windup */
int    apc_pid_antiwindup_clamping(apc_pid_loop_t *loop);
int    apc_pid_antiwindup_back_calc(apc_pid_loop_t *loop);
int    apc_pid_bumpless_transfer(apc_pid_loop_t *loop, double manual_output);

/* PID layer management */
int    apc_pid_layer_init(apc_pid_layer_config_t *cfg, int n_loops);
int    apc_pid_layer_execute(apc_pid_layer_config_t *cfg, double *pv_array);
int    apc_pid_layer_set_remote_targets(apc_pid_layer_config_t *cfg,
                                         const double *mv_targets, int n_mv);
int    apc_pid_layer_get_outputs(const apc_pid_layer_config_t *cfg,
                                  double *outputs, int n_outputs);

/* CV-MV pairing */
int    apc_rga_compute(const apc_gain_matrix_t *K, apc_rga_t *rga);
int    apc_rga_find_pairing(apc_rga_t *rga);
double apc_rga_niederlinski_index(const apc_gain_matrix_t *K);
int    apc_rga_recommend_loops(const apc_rga_t *rga, int *cv_to_mv);

/* Decoupler design */
int    apc_decoupler_2x2_design(const apc_gain_matrix_t *K,
                                 apc_decoupler_2x2_t *decoupler);
int    apc_decoupler_apply(const apc_decoupler_2x2_t *decoupler,
                            double u1_raw, double u2_raw,
                            double *u1_decoupled, double *u2_decoupled);

/* Cascade control */
int    apc_cascade_init(apc_cascade_pair_t *cascade, int primary_id, int secondary_id);
int    apc_cascade_execute(apc_cascade_pair_t *cascade,
                            apc_pid_loop_t *primary, apc_pid_loop_t *secondary,
                            double pv_primary, double pv_secondary);
int    apc_cascade_engage(apc_cascade_pair_t *cascade, apc_pid_loop_t *primary,
                           apc_pid_loop_t *secondary);
int    apc_cascade_disengage(apc_cascade_pair_t *cascade, apc_pid_loop_t *primary);

/* Ratio control */
int    apc_ratio_init(apc_ratio_control_t *ratio, int wild_mv, int ratio_mv,
                       double target_ratio);
int    apc_ratio_compute_setpoint(const apc_ratio_control_t *ratio,
                                   double wild_flow, double *ratio_sp);

/* PID performance monitoring */
int    apc_pid_performance_update(apc_pid_performance_t *perf,
                                   const double *error_history,
                                   const double *mv_history,
                                   const double *time_history,
                                   int n_samples,
                                   double sp_change);
int    apc_pid_performance_reset(apc_pid_performance_t *perf);
double apc_pid_performance_harris_index(const double *error, int n,
                                         int time_delay);

/* PID loop tuning helpers */
double apc_pid_tune_imc(const apc_submodel_t *model, double lambda,
                         double *kc, double *ti, double *td);
double apc_pid_tune_skogestad(const apc_submodel_t *model, double tc,
                               double *kc, double *ti, double *td);
int    apc_pid_tune_ziegler_nichols_oscillation(double ku, double pu,
                                                  double *kc, double *ti, double *td);
int    apc_pid_tune_cohen_coon(const apc_submodel_t *model,
                                double *kc, double *ti, double *td);

/* Canonical problem solvers */
int    apc_pid_distillation_configure(apc_distillation_pid_t *dist,
                                       apc_pid_layer_config_t *pid_layer);
int    apc_pid_reactor_configure(apc_reactor_pid_t *reactor,
                                  apc_pid_layer_config_t *pid_layer);
int    apc_pid_level_averaging_configure(apc_pid_loop_t *loop,
                                          double tank_area, double max_inflow,
                                          double level_lo, double level_hi);

#ifdef __cplusplus
}
#endif

#endif /* APC_PID_LAYER_H */
