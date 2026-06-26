/**
 * @file apc_architecture.h
 * @brief Three-Layer APC Architecture Integration — RTO→MPC→PID hierarchy.
 *
 * This header defines the complete integrated APC system architecture:
 *
 *   Layer 3: RTO (Real-Time Optimization) — Economic optimization, hours
 *            Sets CV targets and MV limits for MPC
 *   Layer 2: MPC (Model Predictive Control) — Dynamic optimization, minutes
 *            Computes MV setpoint trajectories for PID
 *   Layer 1: PID (Regulatory Control) — Single-loop control, seconds
 *            Executes MV setpoints, closes the fast loops
 *
 * @section L2_Core_Concepts
 * - Hierarchical decomposition: separating time scales enables tractable optimization
 * - Cascade of objectives: economic (RTO) -> dynamic (MPC) -> regulatory (PID)
 * - Constraint propagation: upper layer constraints ripple down to lower layers
 * - Layer handshake: data flow up (measurements), commands flow down (targets)
 *
 * @section L3_Engineering_Structures
 * - ISA-95 Level 2-4: L2=PLC/SCADA (PID), L3=MES (MPC/RTO), L4=ERP (planning)
 * - Purdue Enterprise Reference Architecture (PERA) alignment
 * - Industrial APC implementation patterns (Honeywell, AspenTech, Shell)
 *
 * @section L4_Engineering_Laws
 * - ISA-95 functional hierarchy mapping to APC layers
 * - ISA-106 Procedure Automation for continuous processes
 * - Operator interface requirements for APC (abnormal situation management)
 *
 * @section L8_Advanced_Topics
 * - Robust APC: handling model uncertainty across layers
 * - Economic MPC: combining RTO and MPC objectives
 * - Autonomous operations: reducing operator intervention
 * - Digital twin integration for APC
 *
 * Reference: Darby & Nikolaou (2012), Control Engineering Practice
 *            Qin & Badgwell (2003), Control Engineering Practice
 *            Rawlings, Mayne, Diehl (2017), Model Predictive Control
 *            ISA-95.00.01-2010, Enterprise-Control System Integration
 *            Honeywell (2019), Profit Suite Technical Documentation
 */

#ifndef APC_ARCHITECTURE_H
#define APC_ARCHITECTURE_H

#include "apc_common.h"
#include "apc_pid_layer.h"
#include "apc_mpc_layer.h"
#include "apc_rto_layer.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L2: Core Concept — Integrated APC System
 * ========================================================================= */

/**
 * @brief Complete three-layer APC system.
 *
 * This is the top-level structure that integrates all three layers.
 * It manages:
 *   - Layer lifecycle (startup, running, shutdown, fault recovery)
 *   - Inter-layer communication (data up, commands down)
 *   - Execution scheduling (PID every Ts, MPC every N*Ts, RTO every M*Ts)
 *   - Operator interface (mode changes, constraint overrides)
 *   - Performance monitoring (layer-by-layer KPIs)
 */
typedef struct {
    /* Layer configurations */
    apc_pid_layer_config_t  pid_layer;   /**< PID regulatory layer */
    apc_mpc_config_t        mpc_config;  /**< MPC supervisory layer */
    apc_rto_config_t        rto_config;  /**< RTO optimization layer */

    /* Dynamic models */
    apc_dmc_model_t         dmc_model;   /**< DMC step response model */
    apc_ss_model_t          ss_model;    /**< State-space model (optional) */

    /* Runtime data */
    apc_mpc_data_t          mpc_data;    /**< Current MPC cycle data */
    apc_ss_target_t         ss_target;   /**< Steady-state target optimization */

    /* Integrated state */
    apc_mode_t              system_mode; /**< Overall APC system mode */
    apc_timing_t            timing;      /**< Layer timing configuration */
    bool                    all_layers_initialized;  /**< TRUE if all layers ready */
    bool                    rto_enabled; /**< TRUE if RTO is active */
    bool                    mpc_enabled; /**< TRUE if MPC is active */
    int64_t                 total_runtime; /**< Total runtime in seconds */

    /* Operator overrides */
    bool                    operator_hold;  /**< TRUE if operator has placed system in hold */
    double                 *operator_cv_targets; /**< Operator-set CV targets (n_cv) */
    double                 *operator_mv_limits_lo; /**< Operator-set MV lower limits */
    double                 *operator_mv_limits_hi; /**< Operator-set MV upper limits */

    /* Data interfaces */
    double                 *cv_measurements;  /**< Latest CV measurements (n_cv) */
    double                 *mv_feedback;      /**< Latest MV feedback values (n_mv) */
    double                 *dv_measurements;  /**< Latest DV measurements (n_dv) */

    /* Output to PID layer */
    double                 *mpc_mv_targets;   /**< MPC-computed MV targets for PID (n_mv) */

    /* Performance tracking */
    double                  mpc_obj_history[100]; /**< Recent MPC objective values */
    double                  rto_profit_history[50];/**< Recent RTO profit values */
    int                     mpc_obj_idx;      /**< Circular index for MPC history */
    int                     rto_profit_idx;   /**< Circular index for RTO history */
} apc_system_t;

/* =========================================================================
 * L2: Core Concept — Layer Communication Protocol
 * ========================================================================= */

/**
 * @brief Inter-layer message types.
 *
 * Defines the communication protocol between APC layers.
 * In industrial APC, this is typically implemented via OPC (OLE for Process Control)
 * or a shared memory database (real-time historian).
 */
typedef enum {
    APC_MSG_RTO_TARGETS      = 0,  /**< RTO -> MPC: optimal CV targets and MV limits */
    APC_MSG_MPC_TARGETS      = 1,  /**< MPC -> PID: MV setpoint targets */
    APC_MSG_PID_FEEDBACK     = 2,  /**< PID -> MPC: current MV values, CV values */
    APC_MSG_MPC_STATUS       = 3,  /**< MPC -> RTO: MPC status, data quality */
    APC_MSG_RTO_STATUS       = 4,  /**< RTO -> MPC: RTO status, optimization results */
    APC_MSG_OPERATOR_OVERRIDE = 5, /**< Operator -> any layer: manual intervention */
    APC_MSG_ALARM            = 6,  /**< Any layer: alarm condition detected */
    APC_MSG_HEARTBEAT        = 7   /**< Layer health monitoring */
} apc_msg_type_t;

/**
 * @brief Layer communication message.
 */
typedef struct {
    apc_msg_type_t  type;         /**< Message type */
    apc_layer_t     source;       /**< Sending layer */
    apc_layer_t     destination;  /**< Receiving layer */
    double          timestamp;    /**< Message timestamp (seconds since epoch) */
    int             data_len;     /**< Length of data payload */
    double         *data;         /**< Message payload */
    int             sequence_num; /**< Message sequence number */
    bool            acknowledged; /**< TRUE if message acknowledged */
} apc_layer_message_t;

/**
 * @brief Layer handshake state machine.
 *
 * Before RTO sends targets to MPC (and MPC to PID), a handshake ensures
 * the receiving layer is ready. This prevents setpoints from jumping
 * when a layer transitions between modes.
 */
typedef enum {
    APC_HANDSHAKE_IDLE       = 0,  /**< No handshake in progress */
    APC_HANDSHAKE_REQUESTED  = 1,  /**< Source has requested handshake */
    APC_HANDSHAKE_ACCEPTED   = 2,  /**< Destination has accepted */
    APC_HANDSHAKE_ACTIVE     = 3,  /**< Handshake complete, data flowing */
    APC_HANDSHAKE_REJECTED   = 4   /**< Destination rejected (e.g., bad data) */
} apc_handshake_state_t;

/**
 * @brief Layer-to-layer handshake context.
 */
typedef struct {
    apc_handshake_state_t state;    /**< Current handshake state */
    apc_layer_t           source;   /**< Upper layer (sender) */
    apc_layer_t           dest;     /**< Lower layer (receiver) */
    double                request_time;  /**< Timestamp of handshake request */
    double                accept_time;   /**< Timestamp of handshake acceptance */
    double                timeout;       /**< Handshake timeout duration */
    int                   retry_count;   /**< Number of retry attempts */
    bool                  data_in_transit; /**< TRUE if targets are being sent */
} apc_handshake_t;

/* =========================================================================
 * L2: Core Concept — Constraint Propagation
 * ========================================================================= */

/**
 * @brief Constraint propagation through APC layers.
 *
 * RTO computes optimal CV and MV targets considering economics.
 * These are translated to layer-specific constraints:
 *
 * RTO level:     maximize profit s.t. CV in spec, MV in range
 *                → produces CV_targets_opt, MV_limits_opt
 *
 * MPC level:     min ||CV - CV_target||^2_Q + ||dMV||^2_R
 *                s.t. CV in [lo, hi], MV in [lo, hi], |dMV| <= max_move
 *                → produces MV_targets_dyn (first move of optimal trajectory)
 *
 * PID level:     Track MV setpoints from MPC
 *                → produces actuator signals
 */
typedef struct {
    /* CV target cascade */
    double *rto_cv_targets;      /**< RTO optimal CV targets (economic) (n_cv) */
    double *mpc_cv_setpoints;    /**< MPC CV setpoints (feasible from RTO targets) (n_cv) */

    /* MV target cascade */
    double *rto_mv_targets;      /**< RTO steady-state MV targets (n_mv) */
    double *mpc_mv_targets;      /**< MPC dynamic MV targets (n_mv) */
    double *pid_mv_setpoints;    /**< PID remote setpoints (n_mv) */

    /* Constraint cascade */
    double *rto_cv_lo;           /**< RTO CV lower limits (n_cv) */
    double *rto_cv_hi;           /**< RTO CV upper limits (n_cv) */
    double *mpc_cv_lo;           /**< MPC CV lower limits (tightened) (n_cv) */
    double *mpc_cv_hi;           /**< MPC CV upper limits (tightened) (n_cv) */
    double *mpc_mv_lo;           /**< MPC MV lower limits (n_mv) */
    double *mpc_mv_hi;           /**< MPC MV upper limits (n_mv) */

    /* Tightening margins (compensate for PID tracking error) */
    double *cv_tightening_lo;    /**< Back-off from hard limit for PID error */
    double *cv_tightening_hi;

    /* Status */
    bool    targets_valid;       /**< TRUE if all targets are consistent */
    bool    constraints_consistent; /**< TRUE if constraints are feasible */
} apc_constraint_cascade_t;

/* =========================================================================
 * L3: Engineering Structure — Execution Scheduler
 * ========================================================================= */

/**
 * @brief APC execution scheduler.
 *
 * Manages the timing of all three layers with deterministic scheduling:
 *   - PID: every pid_cycle (e.g., 0.1s), highest priority
 *   - MPC: every mpc_cycle (e.g., 60s), triggered after PID completes
 *   - RTO: every rto_cycle (e.g., 3600s), requires steady-state detection
 *
 * Real-time scheduling is critical — missed deadlines cause degraded control.
 */
typedef struct {
    double  sim_time;            /**< Current simulation time (seconds) */
    double  next_pid_time;       /**< Next PID execution time */
    double  next_mpc_time;       /**< Next MPC execution time */
    double  next_rto_time;       /**< Next RTO execution time */
    double  run_duration;        /**< Total simulation duration */

    /* Execution counters */
    int64_t pid_exec_count;      /**< Number of PID executions */
    int64_t mpc_exec_count;      /**< Number of MPC executions */
    int64_t rto_exec_count;      /**< Number of RTO executions */

    /* Trigger flags */
    bool    pid_trigger;         /**< TRUE when PID should execute */
    bool    mpc_trigger;         /**< TRUE when MPC should execute */
    bool    rto_trigger;         /**< TRUE when RTO should execute */

    /* Performance */
    double  pid_overhead;        /**< PID execution time overhead (%) */
    double  mpc_overhead;        /**< MPC execution time overhead (%) */
    double  rto_overhead;        /**< RTO execution time overhead (%) */
} apc_scheduler_t;

/* =========================================================================
 * L3: Engineering Structure — Operator Interface
 * ========================================================================= */

/**
 * @brief APC operator interface structure (ISA-101 HMI compliant).
 *
 * Operators interact with APC through faceplates and trend displays.
 * Key operator actions:
 *   - Turn APC ON/OFF
 *   - Place individual loops in AUTO/MANUAL/CASCADE
 *   - Adjust CV targets and MV limits
 *   - Acknowledge alarms
 *   - View performance trends and KPI dashboards
 */
typedef struct {
    /* Operator visibility */
    bool    show_cv_trends;      /**< Display CV trends */
    bool    show_mv_trends;      /**< Display MV trends */
    bool    show_profit_trend;   /**< Display profit improvement trend */
    bool    show_constraint_status; /**< Display active constraints */

    /* Operator controls */
    bool    apc_on_button;       /**< APC ON/OFF toggle */
    bool    layer_hold_button;   /**< Hold all layers */
    bool    acknowledge_alarm;   /**< Acknowledge active alarm */

    /* Display values */
    double  current_profit;      /**< Current estimated profit */
    double  optimal_profit;      /**< RTO optimal profit */
    double  profit_gap;          /**< Gap to optimal profit */
    int     active_alarms;       /**< Number of active alarms */
    char    last_alarm_text[128];/**< Last alarm message */

    /* Trends data (circular buffers for HMI) */
    double  trend_cv[10][300];   /**< CV trends: max 10 CVs, 300 points each */
    double  trend_mv[10][300];   /**< MV trends: max 10 MVs, 300 points */
    double  trend_time[300];     /**< Time axis for trends */
    int     trend_head;          /**< Circular buffer write position */
    int     trend_max_points;    /**< Max trend points */
} apc_operator_hmi_t;

/* =========================================================================
 * L8: Advanced Topic — Robust APC
 * ========================================================================= */

/**
 * @brief Worst-case gain, time constant, and dead time variation.
 *
 * Robust APC accounts for model uncertainty by computing
 * worst-case scenarios. The MPC and RTO targets are computed
 * considering the range of possible process behaviour.
 *
 * Sources of uncertainty:
 *   - Gain changes due to nonlinearity (operating point dependent)
 *   - Dead time changes due to flow rate variation
 *   - Time constant changes due to fouling / catalyst deactivation
 */
typedef struct {
    /* Gain uncertainty ranges */
    double  K_nominal;           /**< Nominal gain */
    double  K_min;               /**< Minimum expected gain */
    double  K_max;               /**< Maximum expected gain */
    double  K_uncertainty_pct;   /**< Gain uncertainty as percentage */

    /* Time constant uncertainty */
    double  tau_nominal;         /**< Nominal time constant */
    double  tau_min;             /**< Minimum expected tau */
    double  tau_max;             /**< Maximum expected tau */

    /* Dead time uncertainty */
    double  theta_nominal;       /**< Nominal dead time */
    double  theta_min;           /**< Minimum expected dead time */
    double  theta_max;           /**< Maximum expected dead time */

    /* Robust tuning parameters */
    double  detuning_factor;     /**< MPC detuning factor for robustness (0-1) */
    bool    use_worst_case;      /**< TRUE to optimize for worst-case model */
} apc_robust_model_t;

/**
 * @brief Multi-scenario robust optimization result.
 *
 * Computes MPC/RTO solutions that are feasible for all
 * scenarios in the uncertainty set.
 */
typedef struct {
    int     n_scenarios;         /**< Number of uncertainty scenarios */
    double *scenario_profits;    /**< Profit for each scenario */
    double  worst_case_profit;   /**< Profit in worst scenario */
    double  expected_profit;     /**< Expected profit (average) */
    double  value_of_information;/**< E[profit|perfect info] - E[profit|imperfect] */
    double *robust_mv;           /**< Robust MV solution (n_mv) */
    bool    all_feasible;        /**< TRUE if solution feasible for all scenarios */
} apc_robust_solution_t;

/* =========================================================================
 * L8: Advanced Topic — Economic MPC (Combined RTO + MPC)
 * ========================================================================= */

/**
 * @brief Economic MPC configuration.
 *
 * Economic MPC (EMPC) embeds the economic objective directly into
 * the MPC dynamic optimization, collapsing the RTO and MPC layers.
 *
 * Advantages:
 *   - Faster response to economic changes (no waiting for RTO cycle)
 *   - Handles transient economics (e.g., electricity price fluctuations)
 *   - Dynamic constraint handling with economic trade-offs
 *
 * Disadvantages:
 *   - More complex formulation
 *   - Harder to tune and maintain
 *   - May produce non-steady-state optimal solutions
 */
typedef struct {
    bool    enabled;             /**< TRUE to use economic MPC */
    double  economics_weight;    /**< Weight on economic term (0=standard MPC, 1=pure economic) */
    double *linear_costs;        /**< Linear cost on CV/MV for economic objective */
    bool    enforce_ss_terminal; /**< TRUE to enforce terminal steady-state constraint */
    double  terminal_weight;     /**< Weight on terminal cost for stability */
} apc_economic_mpc_t;

/* =========================================================================
 * L3: Engineering Structure — Fault Detection and Recovery
 * ========================================================================= */

/**
 * @brief APC fault detection configuration.
 *
 * The APC system must detect and respond to faults:
 *   - Bad measurements (frozen, noisy, out of range)
 *   - MV saturation (PID output at limit)
 *   - Model mismatch (prediction error growing)
 *   - Solver failure (infeasible QP/LP)
 *   - Communication loss between layers
 *
 * Fault response: HOLD (keep last good values) -> operator notification.
 */
typedef enum {
    APC_FAULT_NONE           = 0,
    APC_FAULT_BAD_CV         = 1,
    APC_FAULT_BAD_MV         = 2,
    APC_FAULT_MV_SATURATED   = 3,
    APC_FAULT_MODEL_MISMATCH = 4,
    APC_FAULT_SOLVER_FAIL    = 5,
    APC_FAULT_COMM_LOSS      = 6,
    APC_FAULT_SS_NOT_REACHED = 7,
    APC_FAULT_OPERATOR_HOLD  = 8
} apc_fault_type_t;

/**
 * @brief APC fault status and recovery state.
 */
typedef struct {
    apc_fault_type_t  fault_type;      /**< Active fault type */
    bool              fault_active;    /**< TRUE if fault is currently active */
    double            fault_time;      /**< Timestamp of fault detection */
    int               cv_fault_index;  /**< Index of faulted CV (or -1) */
    int               mv_fault_index;  /**< Index of faulted MV (or -1) */
    int               recovery_attempts; /**< Number of recovery attempts */
    double            hold_time;       /**< Time in HOLD mode */
    bool              operator_notified; /**< TRUE if operator has been notified */
} apc_fault_status_t;

/* =========================================================================
 * Function Declarations — APC System Integration
 * ========================================================================= */

/* System initialization */
int     apc_system_init(apc_system_t *sys,
                         int n_cv, int n_mv, int n_dv,
                         int n_pid_loops,
                         int mpc_hp, int mpc_hu,
                         double pid_ts, double mpc_ts, double rto_ts);
int     apc_system_startup(apc_system_t *sys);
int     apc_system_shutdown(apc_system_t *sys);
int     apc_system_free(apc_system_t *sys);

/* System execution */
int     apc_system_step(apc_system_t *sys, double dt);
int     apc_system_execute_pid(apc_system_t *sys, const double *pv_array);
int     apc_system_execute_mpc(apc_system_t *sys);
int     apc_system_execute_rto(apc_system_t *sys);

/* Layer handshake */
int     apc_handshake_init(apc_handshake_t *hs, apc_layer_t source,
                            apc_layer_t dest, double timeout);
int     apc_handshake_request(apc_handshake_t *hs);
int     apc_handshake_accept(apc_handshake_t *hs);
int     apc_handshake_complete(apc_handshake_t *hs, apc_layer_message_t *msg);

/* Constraint propagation */
int     apc_constraint_cascade_init(apc_constraint_cascade_t *cc,
                                      int n_cv, int n_mv);
int     apc_constraint_propagate_rto_to_mpc(apc_constraint_cascade_t *cc,
                                              const double *rto_cv_targets,
                                              const double *rto_cv_lo,
                                              const double *rto_cv_hi);
int     apc_constraint_propagate_mpc_to_pid(apc_constraint_cascade_t *cc,
                                              const double *mpc_mv_targets);
int     apc_constraint_check_feasibility(const apc_constraint_cascade_t *cc,
                                          const apc_gain_matrix_t *K);
int     apc_constraint_cascade_free(apc_constraint_cascade_t *cc);

/* Scheduler */
int     apc_scheduler_init(apc_scheduler_t *sched,
                            double pid_cycle, double mpc_cycle, double rto_cycle);
int     apc_scheduler_advance(apc_scheduler_t *sched, double dt);
int     apc_scheduler_get_triggers(const apc_scheduler_t *sched,
                                    bool *pid_trig, bool *mpc_trig, bool *rto_trig);

/* Operator interface */
int     apc_hmi_init(apc_operator_hmi_t *hmi);
int     apc_hmi_update(apc_operator_hmi_t *hmi, const apc_system_t *sys);
int     apc_hmi_operator_command(apc_operator_hmi_t *hmi, int command,
                                  double value);

/* Fault management */
int     apc_fault_detect(const apc_system_t *sys, apc_fault_status_t *fault);
int     apc_fault_respond(apc_system_t *sys, const apc_fault_status_t *fault);
int     apc_fault_recover(apc_system_t *sys, apc_fault_status_t *fault);

/* Robust APC */
int     apc_robust_model_define(apc_robust_model_t *rm,
                                 double K_nom, double K_min, double K_max,
                                 double tau_nom, double tau_min, double tau_max,
                                 double theta_nom, double theta_min, double theta_max);
int     apc_robust_mpc_targets(const apc_mpc_config_t *mpc,
                                const apc_dmc_model_t *model_nominal,
                                const apc_robust_model_t *robust_models,
                                int n_robust, double *robust_mv_targets);
int     apc_robust_feasibility_check(const apc_robust_solution_t *sol,
                                      double *feasibility_margin);
int     apc_robust_rto_optimize(const apc_lp_problem_t *lp_nominal,
                                 const apc_robust_model_t *robust_models,
                                 int n_robust, apc_robust_solution_t *sol);

/* Economic MPC */
int     apc_economic_mpc_init(apc_economic_mpc_t *empc,
                               double economics_weight,
                               const double *linear_costs);
int     apc_economic_mpc_optimize(const apc_economic_mpc_t *empc,
                                   const apc_mpc_config_t *mpc,
                                   const apc_mpc_data_t *data,
                                   double *mv_targets,
                                   double *economic_profit);
int     apc_economic_mpc_stability_check(const apc_economic_mpc_t *empc,
                                          const apc_ss_target_t *ssto,
                                          double *stability_margin);

/* Steady-state detection (from apc_steady_state.c) */
int     apc_ss_state_init_single(apc_ss_state_t *state, int window_size);
double  apc_ewma_filter(double new_value, double old_ewma, double alpha);
int     apc_data_reconciliation(const double *y_measured, int n_measured,
                                 const double *weights, int n_weights,
                                 const double *A, int n_rows, int n_cols,
                                 const double *b, int n_b,
                                 double *y_reconciled,
                                 int max_iterations);
int     apc_gross_error_detection(const double *y_measured, int n,
                                   const double *expected_values,
                                   double threshold,
                                   int *suspected_indices, int *n_suspected);
double  apc_measurement_noise_variance(const double *data, int n);
int     apc_ss_evaluate(apc_ss_state_t *state, const apc_ss_config_t *config);
int     apc_ss_add_measurement(apc_ss_state_t *state, double value, double timestamp);
int     apc_ss_confirm(apc_ss_state_t *state, const apc_ss_config_t *config,
                        double current_time);
int     apc_ss_evaluate_all(const apc_ss_state_t *states, int n_vars,
                             const apc_ss_config_t *config,
                             apc_ss_status_t *overall_status);
double  apc_estimate_settling_time(const double *step_response, int n, double ts);

/* Hierarchy analysis (from apc_hierarchy_analysis.c) */
double  apc_time_scale_separation_score(const apc_timing_t *timing);
int     apc_layer_bandwidth_analysis(double pid_ts, double mpc_ts, double rto_ts,
                                      double *pid_bw, double *mpc_bw, double *rto_bw);
double  apc_benefit_estimate(double cv_std_before, double cv_std_after,
                              double constraint_margin, double product_value_per_unit,
                              double production_rate);
double  apc_project_npv(double capex, double annual_benefit,
                         double discount_rate, int project_lifetime);
double  apc_payback_period(double capex, double annual_benefit);
double  apc_gain_condition_number(const apc_gain_matrix_t *K);
double  apc_minimum_singular_value(const apc_gain_matrix_t *K);
int     apc_time_varying_detect(const double *prediction_error, int n,
                                 double threshold, bool *time_varying);

/* System-wide performance reporting */
int     apc_system_performance_report(const apc_system_t *sys,
                                       double *cv_rmse,
                                       double *mv_variation,
                                       double *profit_realized,
                                       double *constraint_compliance);
int     apc_performance_benchmark(int n_cv, int n_mv,
                                   const double *benchmark_cv_std,
                                   const double *actual_cv_std,
                                   double *improvement);

#ifdef __cplusplus
}
#endif

#endif /* APC_ARCHITECTURE_H */
