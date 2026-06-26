/**
 * @file apc_mpc_layer.h
 * @brief Model Predictive Control (MPC) Layer — data structures for dynamic optimization.
 *
 * The MPC layer is the middle layer (minutes) of the APC hierarchy:
 *   - Receives CV targets and economic weights from RTO layer
 *   - Computes optimal MV trajectories using dynamic process models
 *   - Sends MV setpoints to PID regulatory layer
 *   - Handles multivariable interactions and constraints explicitly
 *
 * @section L1_Definitions
 * - Prediction horizon (Hp): number of future steps to predict
 * - Control horizon (Hu): number of future MV moves to optimize
 * - Move suppression: penalty on MV changes for robustness
 * - DMC (Dynamic Matrix Control): FIR-based MPC formulation
 *
 * @section L2_Core_Concepts
 * - Receding horizon: solve optimization, apply first move, repeat
 * - Constraint handling: hard constraints on CV, MV, and dMV
 * - Feasibility vs optimality trade-off
 *
 * @section L5_Algorithms
 * - DMC algorithm (Cutler & Ramaker, 1979): FIR step-response model
 * - GPC algorithm (Clarke et al., 1987): CARIMA model
 * - QP (Quadratic Programming) solver for constrained MPC
 * - Steady-state target optimization (pre-step to dynamic MPC)
 *
 * Reference: Rawlings, Mayne, Diehl (2017), Model Predictive Control: Theory, Computation, and Design
 *            Maciejowski (2002), Predictive Control with Constraints
 *            Camacho & Bordons (2007), Model Predictive Control, 2nd ed.
 *            Cutler & Ramaker (1979), "Dynamic Matrix Control — A Computer Control Algorithm"
 *            Qin & Badgwell (2003), "A survey of industrial model predictive control technology"
 */

#ifndef APC_MPC_LAYER_H
#define APC_MPC_LAYER_H

#include "apc_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: MPC Core Definition — Dynamic Matrix Control (DMC)
 * ========================================================================= */

/**
 * @brief MPC configuration parameters.
 *
 * Hp: Prediction horizon — how many steps ahead the controller predicts.
 *     Longer Hp = more foresight but more computation.
 *     Must cover the process settling time (Hp*Ts >= 5*tau_max).
 *
 * Hu: Control horizon — how many future MV moves are optimized.
 *      Hu < Hp (typically Hu = Hp/5 to Hp/3).
 *      After Hu steps, MV is held constant for remaining prediction.
 *
 * Ts: MPC sampling period (seconds). Typically 1-5 minutes.
 *     Must be longer than PID cycle for time-scale separation.
 */
typedef struct {
    int     hp;              /**< Prediction horizon (steps) */
    int     hu;              /**< Control horizon (steps) */
    double  ts;              /**< MPC sampling period (seconds) */
    int     n_cv;            /**< Number of controlled variables */
    int     n_mv;            /**< Number of manipulated variables */
    int     n_dv;            /**< Number of disturbance variables */

    /* Tuning weights */
    double *q_weights;       /**< CV tracking error weights (n_cv, diagonal) */
    double *r_weights;       /**< MV move suppression weights (n_mv, diagonal) */
    double *s_weights;       /**< MV target deviation penalty (n_mv, diagonal, optional) */

    /* Constraint relaxation */
    double *cv_lo_soften;    /**< Softening weight for CV lower constraints */
    double *cv_hi_soften;    /**< Softening weight for CV upper constraints */
    double  soft_constraint_penalty; /**< Global penalty for soft constraint violation */

    /* Steady-state target mode */
    bool    optimize_ss_targets; /**< TRUE to run LP/QP for SS targets before dynamic */
    bool    use_qp_for_targets;  /**< TRUE for QP, FALSE for LP in target calculation */

    /* Execution */
    bool    layer_enabled;   /**< TRUE when MPC layer is active */
    apc_mode_t mode;         /**< Current operational mode */
    int64_t cycle_count;     /**< Number of MPC cycles executed */
} apc_mpc_config_t;

/**
 * @brief MPC runtime data for one control cycle.
 *
 * Contains the current state, predictions, and optimization results
 * for a single MPC execution cycle.
 */
typedef struct {
    /* Current measurements (at time k) */
    double *cv_measured;     /**< Current CV values (n_cv) */
    double *mv_current;      /**< Current MV values (n_mv) */
    double *dv_current;      /**< Current DV values (n_dv) */

    /* Prediction paths */
    double *cv_predicted;    /**< Predicted CV trajectory (n_cv x hp, row-major) */
    double *cv_setpoints;    /**< CV setpoint trajectory (n_cv x hp) */

    /* Optimization result */
    double *mv_optimal;      /**< Optimal MV moves (n_mv x hu) */
    double *mv_target;       /**< First MV move to implement (n_mv) */
    double  objective_value; /**< Optimal objective function value */

    /* Constraint status */
    double *cv_lo_slack;     /**< Lower constraint slack variables (n_cv) */
    double *cv_hi_slack;     /**< Upper constraint slack variables (n_cv) */

    /* Solution quality */
    apc_solver_status_t solver_status; /**< QP solver status */
    int     qp_iterations;   /**< Number of QP iterations */
    double  solution_time;   /**< Time to compute solution (seconds) */

    /* Disturbance model */
    double *dv_predicted;    /**< Predicted DV trajectory (n_dv x hp) */
    bool    use_bias_update; /**< TRUE to add model bias correction */
    double *bias;            /**< Model bias = CV_measured - CV_predicted (n_cv) */
} apc_mpc_data_t;

/**
 * @brief MPC step response model (DMC formulation).
 *
 * The DMC model is a collection of Finite Impulse Response (FIR) models
 * for each (CV, MV) pair. The step response coefficients S_ij(k) represent
 * the response of CV_i at time step k to a unit step in MV_j.
 *
 * Prediction equation:
 *   y_hat(k+l|k) = y_free(k+l|k) + sum_{j=1}^{Hp} S(l-j+1) * delta_u(k+j-1)
 *
 * This is the most widely used MPC model in industry (>50% of applications).
 * Advantages: no state estimation, handles dead time naturally, intuitive.
 */
typedef struct {
    int     n_cv;            /**< Number of controlled variables */
    int     n_mv;            /**< Number of manipulated variables */
    int     n_dv;            /**< Number of disturbance variables */
    int     model_length;    /**< Number of step response coefficients per submodel */
    double  ts;              /**< Model sampling period (must match MPC ts) */

    /* Step response coefficients for each (CV, MV) pair */
    double *S_cv_mv;         /**< S_cv_mv[cv*n_mv*model_length + mv*model_length + k] */
    double *S_cv_dv;         /**< S_cv_dv[cv*n_dv*model_length + dv*model_length + k] */

    /* Steady-state gains (computed from step response) */
    double *K_cv_mv;         /**< Steady-state gain matrix CV vs MV (n_cv x n_mv) */
    double *K_cv_dv;         /**< Steady-state gain matrix CV vs DV (n_cv x n_dv) */

    /* Model accuracy metrics */
    double *model_fit;       /**< Model fit R^2 for each CV-MV pair */
    bool    models_validated; /**< TRUE if all models have been validated */
} apc_dmc_model_t;

/**
 * @brief State-space MPC model.
 *
 * Linear time-invariant state-space model:
 *   x(k+1) = A*x(k) + B*u(k) + Bd*d(k)
 *   y(k)   = C*x(k) + D*u(k)
 *
 * Used for MPC when a first-principles linearized model is available.
 * Provides better extrapolation than FIR and handles integrating modes.
 */
typedef struct {
    int     nx;              /**< Number of states */
    int     nu;              /**< Number of inputs (MVs) */
    int     ny;              /**< Number of outputs (CVs) */
    int     nd;              /**< Number of disturbances (DVs) */
    double  ts;              /**< Sampling period */

    /* System matrices */
    double *A;               /**< State transition matrix (nx x nx, row-major) */
    double *B;               /**< Input matrix (nx x nu, row-major) */
    double *C;               /**< Output matrix (ny x nx, row-major) */
    double *D;               /**< Feedthrough matrix (ny x nu, row-major) */
    double *Bd;              /**< Disturbance input matrix (nx x nd, row-major) */

    /* Current state estimate */
    double *x_hat;           /**< Estimated state vector (nx) */
    bool    use_kalman;      /**< TRUE to use Kalman filter for state estimation */
} apc_ss_model_t;

/* =========================================================================
 * L5: Algorithm — Dynamic Matrix Control Solver Structures
 * ========================================================================= */

/**
 * @brief DMC dynamic matrix (prediction matrix).
 *
 * The dynamic matrix A_dmc maps future MV moves to future CV predictions.
 * It is a lower-block-triangular matrix constructed from step response coefficients.
 *
 * Structure (for n_cv=1, n_mv=1, hp=4, hu=2):
 *   A_dmc = [S(1)    0    ]  <- effect on CV at step 1
 *           [S(2)  S(1)   ]  <- effect on CV at step 2
 *           [S(3)  S(2)   ]  <- effect on CV at step 3
 *           [S(4)  S(3)   ]  <- effect on CV at step 4
 *
 * The QP problem minimizes:
 *   J = ||A_dmc * dU - E||^2_Q + ||dU||^2_R
 * subject to MV and CV constraints.
 */
typedef struct {
    int     rows;            /**< Total rows = n_cv * hp */
    int     cols;            /**< Total columns = n_mv * hu */
    double *data;            /**< Dynamic matrix in row-major order */
} apc_dynamic_matrix_t;

/**
 * @brief QP problem formulation for constrained MPC.
 *
 * Standard QP form:
 *   min  0.5 * x' * H * x + f' * x
 *   s.t. A_ineq * x <= b_ineq
 *        A_eq * x == b_eq
 *        lb <= x <= ub
 *
 * where x = [dU; epsilon] (MV moves + slack variables),
 *       H = A_dmc' * Q * A_dmc + R  (Hessian, symmetric positive definite),
 *       f = -A_dmc' * Q * E         (gradient).
 */
typedef struct {
    int     n_vars;          /**< Number of decision variables */
    int     n_ineq;          /**< Number of inequality constraints */
    int     n_eq;            /**< Number of equality constraints */

    /* QP matrices */
    double *H;               /**< Hessian matrix (n_vars x n_vars, row-major) */
    double *f;               /**< Gradient vector (n_vars) */
    double *A_ineq;          /**< Inequality constraint matrix (n_ineq x n_vars) */
    double *b_ineq;          /**< Inequality constraint RHS (n_ineq) */
    double *A_eq;            /**< Equality constraint matrix (n_eq x n_vars) */
    double *b_eq;            /**< Equality constraint RHS (n_eq) */
    double *lb;              /**< Variable lower bounds (n_vars) */
    double *ub;              /**< Variable upper bounds (n_vars) */

    /* Solution */
    double *x_sol;           /**< Optimal solution (n_vars) */
    double  obj_value;       /**< Optimal objective value */
    apc_solver_status_t status; /**< Solver status */
    int     iterations;      /**< Iterations used */
} apc_qp_problem_t;

/* =========================================================================
 * L5: Algorithm — Steady-State Target Optimization
 * ========================================================================= */

/**
 * @brief Steady-state target calculation problem.
 *
 * Before running dynamic MPC, compute the optimal steady-state that the
 * controller should drive toward. This is a LP or QP that uses the
 * steady-state gain matrix from the process model.
 *
 * LP formulation:
 *   min  c' * u_ss
 *   s.t. y_lo <= K*u_ss + y_bias <= y_hi
 *        u_lo <= u_ss <= u_hi
 *
 * This is the bridge between RTO (economic optimization) and MPC (dynamic).
 * RTO sends CV targets and economic costs; SSTO computes feasible steady-state.
 */
typedef struct {
    int     n_cv;            /**< Number of controlled variables */
    int     n_mv;            /**< Number of manipulated variables */

    /* Cost function: min c' * u (LP) or min u' * W * u + c' * u (QP) */
    double *cost_cv;         /**< CV cost vector (n_cv, from RTO economic gradients) */
    double *cost_mv;         /**< MV cost vector (n_mv) */
    double *quad_weight_mv;  /**< QP quadratic weight for MVs (n_mv, NULL for LP) */

    /* Constraints */
    double *cv_lo;           /**< CV lower limits (n_cv) */
    double *cv_hi;           /**< CV upper limits (n_cv) */
    double *mv_lo;           /**< MV lower limits (n_mv) */
    double *mv_hi;           /**< MV upper limits (n_mv) */

    /* Model */
    double *K;               /**< Steady-state gain matrix (n_cv x n_mv, row-major) */
    double *y_bias;          /**< Current bias correction (n_cv) */

    /* Solution */
    double *u_opt;           /**< Optimal steady-state MV targets (n_mv) */
    double *y_opt;           /**< Resulting CV values at optimum (n_cv) */
    double  obj_value;       /**< Optimal objective value */
    apc_solver_status_t status;
} apc_ss_target_t;

/* =========================================================================
 * L5: Algorithm — Constraint Management
 * ========================================================================= */

/**
 * @brief CV constraint limits for MPC optimization.
 *
 * CV constraints are typically soft constraints — violation is penalized
 * but allowed if necessary for feasibility. Hard constraints can cause
 * infeasibility with model mismatch.
 *
 * Each CV has:
 *   - lo_limit: lower constraint (soft)
 *   - hi_limit: upper constraint (soft)
 *   - lo_hard:  absolute lower bound (can never be violated)
 *   - hi_hard:  absolute upper bound (can never be violated)
 *   - setpoint: desired target value (or range)
 */
typedef struct {
    int     cv_index;        /**< CV index */
    double  setpoint;        /**< CV setpoint (from RTO or operator) */
    double  setpoint_lo;     /**< Lower end of acceptable range */
    double  setpoint_hi;     /**< Upper end of acceptable range */
    double  lo_limit;        /**< Soft lower constraint */
    double  hi_limit;        /**< Soft upper constraint */
    double  lo_hard;         /**< Hard lower constraint (never violated) */
    double  hi_hard;         /**< Hard upper constraint (never violated) */
    bool    setpoint_range;  /**< TRUE if setpoint is a range, not a point */
    double  weight;          /**< Constraint violation penalty weight */
    bool    enabled;         /**< TRUE if this constraint is active */
} apc_cv_constraint_t;

/**
 * @brief MV constraint limits for MPC optimization.
 *
 * MV constraints are typically hard constraints — the MV simply cannot
 * exceed its physical limits. MV rate-of-change limits are also critical
 * for actuator protection.
 */
typedef struct {
    int     mv_index;        /**< MV index */
    double  lo_limit;        /**< Lower MV limit (hard) */
    double  hi_limit;        /**< Upper MV limit (hard) */
    double  max_move_up;     /**< Maximum increase per MPC cycle */
    double  max_move_down;   /**< Maximum decrease per MPC cycle */
    double  rate_limit;      /**< Maximum rate of change per second */
    double  target;          /**< Current target value */
    double  cost;            /**< MV cost (for objective function) */
    bool    enabled;         /**< TRUE if this constraint is active */
} apc_mv_constraint_t;

/* =========================================================================
 * L5: Algorithm — Observer / State Estimator
 * ========================================================================= */

/**
 * @brief Kalman filter configuration for state estimation.
 *
 * When using a state-space model for MPC, a Kalman filter estimates
 * the current state x(k|k) from noisy measurements y(k).
 *
 * Prediction:  x(k|k-1) = A*x(k-1|k-1) + B*u(k-1)
 *              P(k|k-1) = A*P(k-1|k-1)*A' + Q
 * Update:      K = P(k|k-1)*C'*(C*P(k|k-1)*C' + R)^{-1}
 *              x(k|k) = x(k|k-1) + K*(y(k) - C*x(k|k-1))
 *              P(k|k) = (I - K*C)*P(k|k-1)
 */
typedef struct {
    int     nx;              /**< Number of states */
    int     ny;              /**< Number of measurements */
    bool    is_steady_state; /**< TRUE if filter has converged */

    /* State estimate */
    double *x_hat;           /**< Current state estimate (nx) */
    double *P;               /**< Error covariance matrix (nx x nx, row-major) */

    /* Tuning */
    double *Q;               /**< Process noise covariance (nx x nx) */
    double *R;               /**< Measurement noise covariance (ny x ny) */

    /* Last update */
    bool    initialized;     /**< TRUE after first update */
} apc_kalman_filter_t;

/* =========================================================================
 * Function Declarations — MPC Layer (defined in apc_mpc_dynamic.c)
 * ========================================================================= */

/* MPC configuration */
int     apc_mpc_config_init(apc_mpc_config_t *cfg, int n_cv, int n_mv, int n_dv,
                              int hp, int hu, double ts);
int     apc_mpc_config_set_weights(apc_mpc_config_t *cfg,
                                    const double *q, const double *r);
int     apc_mpc_config_free(apc_mpc_config_t *cfg);

/* MPC data management */
int     apc_mpc_data_init(apc_mpc_data_t *data, int n_cv, int n_mv, int n_dv, int hp);
int     apc_mpc_data_update_measurements(apc_mpc_data_t *data,
                                           const double *cv, const double *mv,
                                           const double *dv);
int     apc_mpc_data_free(apc_mpc_data_t *data);

/* DMC model construction */
int     apc_dmc_model_init(apc_dmc_model_t *model, int n_cv, int n_mv,
                            int n_dv, int model_length, double ts);
int     apc_dmc_model_set_submodel(apc_dmc_model_t *model, int cv_idx, int mv_idx,
                                    const double *step_coeffs);
int     apc_dmc_model_from_fopdt(apc_dmc_model_t *model, int cv_idx, int mv_idx,
                                  double K, double tau, double theta, double ts);
int     apc_dmc_model_compute_gains(apc_dmc_model_t *model);
int     apc_dmc_model_validate(apc_dmc_model_t *model,
                                const double *mv_test, const double *cv_test, int n);
int     apc_dmc_model_free(apc_dmc_model_t *model);

/* Dynamic matrix construction */
int     apc_dynamic_matrix_build(const apc_dmc_model_t *model,
                                  const apc_mpc_config_t *cfg,
                                  apc_dynamic_matrix_t *A);
int     apc_dynamic_matrix_free(apc_dynamic_matrix_t *A);

/* Free response calculation */
int     apc_dmc_free_response(const apc_dmc_model_t *model,
                               const apc_mpc_data_t *data,
                               const apc_mpc_config_t *cfg,
                               double *y_free);

/* QP problem setup for MPC */
int     apc_mpc_build_qp(const apc_dynamic_matrix_t *A,
                          const apc_mpc_data_t *data,
                          const apc_mpc_config_t *cfg,
                          const apc_cv_constraint_t *cv_con,
                          const apc_mv_constraint_t *mv_con,
                          apc_qp_problem_t *qp);

/* QP solver (Active Set Method) */
int     apc_qp_solve_active_set(apc_qp_problem_t *qp);
int     apc_qp_solve_interior_point(apc_qp_problem_t *qp);
int     apc_qp_problem_free(apc_qp_problem_t *qp);

/* Steady-state target optimization */
int     apc_ss_target_init(apc_ss_target_t *ssto, int n_cv, int n_mv);
int     apc_ss_target_solve_lp(apc_ss_target_t *ssto);
int     apc_ss_target_solve_qp(apc_ss_target_t *ssto);
int     apc_ss_target_free(apc_ss_target_t *ssto);

/* MPC execution cycle */
int     apc_mpc_execute_cycle(apc_mpc_config_t *cfg,
                               apc_dmc_model_t *model,
                               apc_mpc_data_t *data,
                               const apc_cv_constraint_t *cv_con,
                               const apc_mv_constraint_t *mv_con,
                               const double *cv_setpoints);
int     apc_mpc_get_mv_targets(const apc_mpc_data_t *data,
                                double *mv_targets, int n_mv);

/* State-space MPC */
int     apc_ss_model_init(apc_ss_model_t *model, int nx, int nu, int ny, int nd, double ts);
int     apc_ss_model_predict(const apc_ss_model_t *model, int steps,
                              const double *u_seq, double *y_pred);
int     apc_ss_model_free(apc_ss_model_t *model);

/* Kalman filter */
int     apc_kalman_init(apc_kalman_filter_t *kf, int nx, int ny);
int     apc_kalman_update(apc_kalman_filter_t *kf, const apc_ss_model_t *model,
                           const double *u, const double *y);
int     apc_kalman_get_state(const apc_kalman_filter_t *kf, double *x_hat);
int     apc_kalman_free(apc_kalman_filter_t *kf);

/* MPC performance analysis */
int     apc_mpc_performance_metrics(const apc_mpc_data_t *data, int n_cycles,
                                     double *rmse, double *mv_variation,
                                     double *constraint_violation);
double  apc_mpc_model_mismatch_metric(const apc_dmc_model_t *model,
                                       const double *cv_measured,
                                       const double *cv_predicted, int n);
int     apc_mpc_online_tuning_sensitivity(const apc_mpc_config_t *cfg,
                                            double q_scale, double r_scale,
                                            double *robustness, double *aggressiveness);

#ifdef __cplusplus
}
#endif

#endif /* APC_MPC_LAYER_H */
