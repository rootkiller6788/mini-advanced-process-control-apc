/**
 * @file rto_core.h
 * @brief Real-Time Optimization (RTO) Core Definitions
 *
 * Defines the fundamental data structures for Real-Time Optimization:
 * the steady-state economic optimization layer that sits above MPC in the
 * APC hierarchy, computing optimal setpoints for lower-level controllers.
 *
 * Knowledge Coverage:
 *   L1 Definitions: RTO states, DOF, optimization problem structure, convergence
 *   L2 Core Concepts: RTO-MPC cascade, steady-state wait time, model update cycle
 *   L3 Engineering Structures: RTO state machine, KKT condition structs
 *   L4 Fundamental Laws: KKT first-order necessary conditions, Fritz John conditions
 *
 * @ref Darby, Nikolaou, Jones, Nicholson (2011) - "RTO: An overview of how to
 *      combine models and data to improve process operations"
 * @ref Marlin & Hrymak (1997) - "Real-Time Operations Optimization of
 *      Continuous Processes"
 * @ref Chen & Joseph (1987) - "On-line optimization using a two-phase approach"
 * @ref Nocedal & Wright (2006) - Numerical Optimization, Ch.12
 *
 * Nine-School Alignment:
 * - MIT 6.302: Feedback optimization, KKT conditions
 * - Stanford ENGR205: Real-time economic optimization
 * - Berkeley ME233: Numerical optimization in control
 * - CMU 24-677: Advanced process control optimization
 * - Georgia Tech AE 6530: Optimal estimation and control
 * - Purdue ME 575: Industrial RTO applications
 * - RWTH Aachen: Prozessoptimierung in Echtzeit
 * - Tsinghua: 实时优化理论与实践
 * - ISA-95/ISA-106: Procedure automation, performance metrics
 */

#ifndef RTO_CORE_H
#define RTO_CORE_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: RTO Lifecycle State Machine
 * ========================================================================== */

/** RTO execution lifecycle states.
 *
 *  The RTO engine cycles through these states on a periodic schedule:
 *  IDLE → STEADY_STATE_DETECTION → DATA_RECONCILIATION →
 *  PARAMETER_ESTIMATION → OPTIMIZATION → RESULT_VALIDATION →
 *  DEPLOYMENT → MONITORING → (back to IDLE or repeat).
 */
typedef enum {
    RTO_STATE_IDLE                  = 0,
    RTO_STATE_SS_DETECTION         = 1,
    RTO_STATE_DATA_RECONCILIATION  = 2,
    RTO_STATE_PARAMETER_ESTIMATION = 3,
    RTO_STATE_OPTIMIZATION         = 4,
    RTO_STATE_RESULT_VALIDATION    = 5,
    RTO_STATE_DEPLOYMENT           = 6,
    RTO_STATE_MONITORING           = 7,
    RTO_STATE_FAULT                = 8,
    RTO_STATE_HOLD                 = 9
} RtoState;

/** RTO trigger source — what initiated the current RTO cycle. */
typedef enum {
    RTO_TRIGGER_TIMER       = 0,
    RTO_TRIGGER_OPERATOR    = 1,
    RTO_TRIGGER_DISTURBANCE = 2,
    RTO_TRIGGER_GRADE_CHANGE = 3,
    RTO_TRIGGER_SS_ACHIEVED  = 4,
    RTO_TRIGGER_MPC_REQUEST  = 5
} RtoTrigger;

/** Deployment mode for RTO results to lower-level controllers. */
typedef enum {
    RTO_DEPLOY_DIRECT    = 0,
    RTO_DEPLOY_RAMPED    = 1,
    RTO_DEPLOY_OPERATOR_APPROVAL = 2,
    RTO_DEPLOY_ADVISORY  = 3
} RtoDeployMode;

/* ==========================================================================
 * L1: Degrees of Freedom and Variable Classification
 * ========================================================================== */

/** Variable role in the RTO optimization problem.
 *  Classification follows the standard APC variable taxonomy. */
typedef enum {
    RTO_VAR_MANIPULATED    = 0,
    RTO_VAR_CONTROLLED     = 1,
    RTO_VAR_DISTURBANCE    = 2,
    RTO_VAR_FEEDFORWARD    = 3,
    RTO_VAR_STATE          = 4,
    RTO_VAR_AUXILIARY      = 5
} RtoVariableRole;

/** Variable definition for the RTO optimization problem. */
typedef struct {
    char              name[48];
    RtoVariableRole   role;
    double            nominal_value;
    double            lower_bound;
    double            upper_bound;
    double            rate_limit;        /**< max Δ per RTO cycle */
    double            current_value;
    double            optimal_value;
    double            previous_optimal;
    double            unit_cost;         /**< economic cost coefficient */
    double            unit_revenue;      /**< economic revenue coefficient */
    int               is_active;
    int               index;             /**< position in variable vector */
} RtoVariable;

/* ==========================================================================
 * L1: Optimization Problem Structure
 * ========================================================================== */

/** Optimization problem type classification. */
typedef enum {
    RTO_PROBLEM_LP  = 0,
    RTO_PROBLEM_QP  = 1,
    RTO_PROBLEM_NLP = 2,
    RTO_PROBLEM_MILP = 3,
    RTO_PROBLEM_MIQP = 4,
    RTO_PROBLEM_MINLP = 5
} RtoProblemType;

/** Constraint type for the RTO problem. */
typedef enum {
    RTO_CONSTR_LINEAR_EQ   = 0,
    RTO_CONSTR_LINEAR_INEQ = 1,
    RTO_CONSTR_NONLINEAR_EQ = 2,
    RTO_CONSTR_NONLINEAR_INEQ = 3,
    RTO_CONSTR_BOUND       = 4,
    RTO_CONSTR_RATE        = 5,
    RTO_CONSTR_SOFT        = 6
} RtoConstraintType;

/** A single constraint in the RTO problem. */
typedef struct {
    char               name[48];
    RtoConstraintType  type;
    double             lower_bound;
    double             upper_bound;
    double             current_value;
    double             shadow_price;     /**< Lagrange multiplier */
    double             penalty_weight;   /**< for soft constraints */
    int                is_active;
    int                priority;         /**< 1=highest priority */
    int                index;
} RtoConstraint;

/** Optimization solution status codes. */
typedef enum {
    RTO_SOL_OPTIMAL          = 0,
    RTO_SOL_FEASIBLE         = 1,
    RTO_SOL_INFEASIBLE       = 2,
    RTO_SOL_UNBOUNDED        = 3,
    RTO_SOL_MAX_ITER         = 4,
    RTO_SOL_NUMERICAL_ERROR  = 5,
    RTO_SOL_NOT_SOLVED       = 6,
    RTO_SOL_LOCAL_OPTIMAL    = 7,
    RTO_SOL_GLOBAL_OPTIMAL   = 8
} RtoSolutionStatus;

/* ==========================================================================
 * L1: KKT Optimality Conditions Structure
 * ========================================================================== */

/** Lagrange multiplier information for a single constraint.
 *  Together with stationarity and complementarity, forms KKT system. */
typedef struct {
    double multiplier;         /**< λ: Lagrange multiplier value */
    double constraint_value;   /**< g(x) or h(x) */
    double slack;              /**< s ≥ 0 for inequality: g(x) + s = 0 */
    double complementarity;    /**< λ·s ≈ 0 (complementary slackness residual) */
    int    is_active;          /**< constraint is at bound */
} RtoKKTMultiplier;

/** KKT first-order necessary condition residuals for convergence check. */
typedef struct {
    double stationarity_residual;     /**< ||∇L(x,λ,μ)|| */
    double feasibility_primal;        /**< max primal infeasibility */
    double feasibility_dual;          /**< max dual infeasibility */
    double complementarity_residual;  /**< max complementarity violation */
    double total_optimality_gap;      /**< ||(stat, feas_p, feas_d, comp)||∞ */
} RtoKKTResidual;

/* ==========================================================================
 * L1: RTO Configuration and Results
 * ========================================================================== */

/** RTO engine configuration parameters. */
typedef struct {
    double   execution_period;        /**< RTO cycle time [hours] */
    double   ss_detection_window;     /**< steady-state detection window [hours] */
    double   ss_confidence_threshold;  /**< confidence for SS declaration [0,1] */
    double   ss_f_test_alpha;         /**< F-test significance level */
    double   ss_t_test_alpha;         /**< t-test significance level */
    int      max_ss_samples;          /**< max samples for SS detection */
    int      max_optimization_iter;   /**< max iterations for NLP solver */
    double   opt_tolerance;           /**< convergence tolerance */
    double   constraint_tolerance;    /**< constraint violation tolerance */
    double   min_improvement;         /**< min obj improvement to deploy */
    double   max_setpoint_change;     /**< max allowed MV change per cycle */
    double   result_filter_gain;      /**< exponential filter for results [0,1] */
    RtoDeployMode deploy_mode;
    int      enable_modifier_adaptation;
    int      enable_data_reconciliation;
    int      enable_result_validation;
} RtoConfig;

/** RTO cycle results — produced after each successful optimization. */
typedef struct {
    RtoSolutionStatus  status;
    double             objective_value;
    double             previous_objective;
    double             objective_improvement;  /**< ΔJ = J_prev - J_new (positive is better for maximization) */
    double             objective_improvement_pct;
    int                iterations;
    double             solve_time_ms;
    RtoKKTResidual     kkt_residual;
    double            *optimal_mvs;       /**< optimal manipulated variables */
    double            *optimal_cvs;       /**< predicted controlled variables */
    double            *shadow_prices;     /**< constraint shadow prices */
    int                num_mvs;
    int                num_cvs;
    int                num_active_constraints;
    int                cycle_number;
} RtoResults;

/* ==========================================================================
 * L2: RTO-MPC Cascade Structure
 * ========================================================================== */

/** RTO-MPC interface: the setpoints/lp-optima that RTO passes to MPC.
 *  This defines the cascade communication protocol. */
typedef struct {
    double  *mv_targets;           /**< MV setpoints for MPC */
    double  *cv_targets;           /**< CV setpoints for MPC */
    double  *mv_lower_limits;      /**< MV lower bounds for MPC */
    double  *mv_upper_limits;      /**< MV upper bounds for MPC */
    double  *cv_lower_limits;      /**< CV lower bounds for MPC */
    double  *cv_upper_limits;      /**< CV upper bounds for MPC */
    double  *lp_optimum_costs;     /**< LP optimum cost coefficients */
    int      num_mvs;
    int      num_cvs;
    int      valid;
    int      rto_cycle;
} RtoMpcInterface;

/* ==========================================================================
 * L4: KKT Condition Verification Functions
 * ========================================================================== */

/**
 * Verify KKT stationarity condition: ∇f(x*) + Σ λ_i ∇g_i(x*) + Σ μ_j ∇h_j(x*) = 0
 * Reference: Nocedal & Wright (2006), Theorem 12.1
 * Complexity: O(n_cons * n_vars)
 */
double rto_kkt_stationarity(
    const double *grad_obj,
    const double *jacobian_eq,
    const double *jacobian_ineq,
    const double *lambda_eq,
    const double *lambda_ineq,
    int n_vars, int n_eq, int n_ineq);

/**
 * Verify KKT complementary slackness: λ_i · g_i(x*) = 0 for all i
 * Reference: Nocedal & Wright (2006), Theorem 12.1
 * Complexity: O(n_ineq)
 */
double rto_kkt_complementarity(
    const double *constraint_values,
    const double *multipliers,
    int n_ineq);

/**
 * Comprehensive KKT residual calculation.
 * Returns a filled RtoKKTResidual struct with all four components.
 * Complexity: O(n_vars * (n_eq + n_ineq))
 */
RtoKKTResidual rto_kkt_full_residual(
    const double *grad_obj,
    const double *jacobian_eq,
    const double *jacobian_ineq,
    const double *eq_values,
    const double *ineq_values,
    const double *lambda_eq,
    const double *lambda_ineq,
    int n_vars, int n_eq, int n_ineq);

/**
 * Check if KKT residuals are within tolerance.
 * Reference: Wächter & Biegler (2006) IPOPT convergence criteria
 */
int rto_kkt_converged(const RtoKKTResidual *res, double tol);

/* ==========================================================================
 * L2: RTO State Machine API
 * ========================================================================== */

/** Initialize RTO configuration with sensible defaults. */
void rto_config_init(RtoConfig *cfg);

/** Initialize RTO results structure (caller allocates). */
void rto_results_init(RtoResults *res, int num_mvs, int num_cvs);

/** Free memory allocated in RTO results. */
void rto_results_free(RtoResults *res);

/** Initialize RTO-MPC interface. */
void rto_mpc_interface_init(RtoMpcInterface *iface, int num_mvs, int num_cvs);

/** Validate RTO configuration parameters. Returns 0 if valid, -1 with explanation. */
int rto_config_validate(const RtoConfig *cfg, char *err_msg, size_t err_msg_len);

/** State transition: validate if a transition from current state is legal.
 *  Returns 1 if legal, 0 otherwise. */
int rto_state_transition_valid(RtoState from, RtoState to);

/** Get human-readable name for RTO state. */
const char *rto_state_name(RtoState state);

/** Get human-readable name for solution status. */
const char *rto_solution_status_name(RtoSolutionStatus status);

/**
 * Compute degrees of freedom for RTO problem.
 * DOF = n_mv - n_active_eq_constraints
 * For a well-posed RTO: DOF ≥ 1
 */
int rto_degrees_of_freedom(int n_mvs, int n_active_eq_constraints);

#ifdef __cplusplus
}
#endif

#endif /* RTO_CORE_H */
