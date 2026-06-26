/**
 * @file apc_rto_layer.h
 * @brief Real-Time Optimization (RTO) Layer — data structures for economic optimization.
 *
 * The RTO layer is the top layer (hours) of the APC hierarchy:
 *   - Maximizes economic profit or minimizes operating cost
 *   - Uses steady-state process models (with data reconciliation)
 *   - Computes optimal CV setpoints and MV targets for MPC layer
 *   - Accounts for process constraints, product specs, utility costs
 *
 * @section L1_Definitions
 * - Economic objective function: profit, cost, throughput, energy
 * - Decision variables: active MVs at steady state
 * - Constraint types: product quality, equipment limits, environmental
 * - Shadow price: marginal value of relaxing a constraint
 *
 * @section L2_Core_Concepts
 * - Economic optimization under process constraints
 * - LP (Linear Programming) for linear process economics
 * - QP (Quadratic Programming) for nonlinear objectives
 * - NLP (Nonlinear Programming) for nonlinear process models
 *
 * @section L5_Algorithms
 * - Simplex method for LP (industrial standard)
 * - Active Set method for QP
 * - Sequential LP (SLP) for NLP approximation
 * - Reduced gradient method
 *
 * @section L7_Applications
 * - Honeywell Profit Suite (Profit Controller, Profit Optimizer)
 * - AspenTech DMC3 with Aspen Optimizer
 * - Shell DMCplus with real-time optimization
 *
 * Reference: Darby & Nikolaou (2012), "MPC: Current practice and challenges"
 *            Marlin & Hrymak (1997), "Real-Time Operations Optimization"
 *            Biegler (2010), Nonlinear Programming: Concepts, Algorithms, and Applications
 *            Cutler & Perry (1983), "Real Time Optimization with Multivariable Control"
 */

#ifndef APC_RTO_LAYER_H
#define APC_RTO_LAYER_H

#include "apc_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * L1: RTO Core Definitions — Economic Model
 * ========================================================================= */

/**
 * @brief Economic objective function definition.
 *
 * The RTO economic objective quantifies the business value of the
 * operating point. Common forms:
 *
 * Profit maximization:
 *   J = sum(price_i * flow_i * quality_i) - sum(cost_j * utility_j)
 *     - sum(feedstock_cost_k * feed_k)
 *
 * Cost minimization:
 *   J = sum(energy_cost_j * energy_j) + sum(feed_cost_k * feed_k)
 *
 * Simplified linear form:
 *   J = c' * x   where c is cost/profit vector, x is decision variables
 */
typedef struct {
    apc_rto_obj_type_t type;       /**< Objective function type */
    char    name[64];              /**< Descriptive name */
    double  base_profit;           /**< Profit at current operating point (baseline) */
    double  optimal_profit;        /**< Profit at optimal solution */
    double  profit_improvement;    /**< delta_profit = optimal - base */
    double  profit_improvement_pct;/**< Percentage improvement */

    /* Price vectors */
    double *product_prices;        /**< Product prices per unit (n_products) */
    double *feedstock_prices;      /**< Feedstock costs per unit (n_feeds) */
    double *utility_costs;         /**< Utility costs per unit (n_utilities) */
    double *cv_linear_costs;       /**< Linear cost coefficients for each CV (n_cv) */
    double *mv_linear_costs;       /**< Linear cost coefficients for each MV (n_mv) */

    /* Quadratic cost (for QP formulation) */
    double *cv_quad_costs;         /**< Quadratic cost for CVs (n_cv) */
    double *mv_quad_costs;         /**< Quadratic cost for MVs (n_mv) */

    /* Product specification values */
    double *spec_lo;               /**< Lower product specification limits */
    double *spec_hi;               /**< Upper product specification limits */
    double *spec_incentive;        /**< Incentive for being within spec ($ per unit) */
} apc_rto_objective_t;

/**
 * @brief RTO configuration and runtime state.
 *
 * The RTO layer runs at the slowest frequency (hours).
 * It requires steady-state detection before optimization.
 * Results are sent to MPC layer as CV targets and MV limits.
 */
typedef struct {
    int     n_cv;                  /**< Number of controlled variables */
    int     n_mv;                  /**< Number of manipulated variables */
    int     n_dv;                  /**< Number of disturbance variables */
    double  cycle_time;            /**< RTO cycle time (seconds, typically 3600) */
    double  steady_state_wait;     /**< Minimum steady-state duration before optimize */

    /* Optimization configuration */
    int     max_iterations;        /**< Maximum LP/QP iterations */
    double  optimality_tol;        /**< Optimality tolerance for convergence */
    double  constraint_tol;        /**< Constraint satisfaction tolerance */
    bool    use_reconciled_data;   /**< TRUE to use data reconciliation results */
    bool    auto_implement;        /**< TRUE to automatically implement RTO results */

    /* Model */
    apc_gain_matrix_t K;           /**< Steady-state gain matrix (CV vs MV) */
    apc_rto_objective_t objective; /**< Economic objective function */

    /* Results */
    double *cv_targets;            /**< Optimal CV targets (n_cv) */
    double *mv_targets;            /**< Optimal MV targets (n_mv) */
    double  optimal_profit;        /**< Profit at optimal solution */
    apc_solver_status_t status;    /**< Last optimization status */

    /* Runtime state */
    bool    layer_enabled;         /**< TRUE when RTO layer is active */
    apc_mode_t mode;               /**< Current operational mode */
    apc_ss_status_t ss_status;     /**< Current steady-state status */
    int64_t cycle_count;           /**< Number of RTO cycles executed */
} apc_rto_config_t;

/* =========================================================================
 * L5: Algorithm — Linear Programming (LP) Problem
 * ========================================================================= */

/**
 * @brief Standard-form Linear Programming problem.
 *
 * Standard form:
 *   min  c' * x
 *   s.t. A * x = b
 *        x >= 0
 *
 * General form (used in RTO):
 *   min  c' * x
 *   s.t. A_ineq * x <= b_ineq
 *        A_eq * x == b_eq
 *        lb <= x <= ub
 *
 * The RTO LP typically has 20-50 variables and 40-100 constraints.
 * The Simplex method is the industrial standard for LP because:
 *   - Efficient for sparse constraint matrices
 *   - Always finds a vertex solution (active constraints = variables)
 *   - Provides sensitivity analysis (shadow prices, reduced costs)
 */
typedef struct {
    int     n_vars;          /**< Number of decision variables (n_mv typically) */
    int     n_ineq;          /**< Number of inequality constraints */
    int     n_eq;            /**< Number of equality constraints */

    /* Objective: min c' * x */
    double *c;               /**< Cost vector (n_vars) */

    /* Inequality: A_ineq * x <= b_ineq */
    double *A_ineq;          /**< Inequality matrix (n_ineq x n_vars, row-major) */
    double *b_ineq;          /**< Inequality RHS (n_ineq) */

    /* Equality: A_eq * x == b_eq */
    double *A_eq;            /**< Equality matrix (n_eq x n_vars, row-major) */
    double *b_eq;            /**< Equality RHS (n_eq) */

    /* Bounds: lb <= x <= ub */
    double *lb;              /**< Lower bounds (n_vars) */
    double *ub;              /**< Upper bounds (n_vars) */

    /* Solution */
    double *x_opt;           /**< Optimal solution (n_vars) */
    double  obj_value;       /**< Optimal objective value */
    apc_solver_status_t status;
    int     iterations;      /**< Simplex iterations used */

    /* Sensitivity analysis */
    double *shadow_prices;   /**< Shadow prices of constraints (n_ineq + n_eq) */
    double *reduced_costs;   /**< Reduced costs of variables (n_vars) */
    double *slacks;          /**< Slack variables at optimum (n_ineq) */

    /* Tolerances */
    double  optimality_tol;  /**< Optimality tolerance */
    double  constraint_tol;  /**< Constraint satisfaction tolerance */
} apc_lp_problem_t;

/* =========================================================================
 * L5: Algorithm — Sequential Linear Programming (SLP)
 * ========================================================================= */

/**
 * @brief Sequential LP for handling nonlinear RTO models.
 *
 * When process gains are nonlinear (vary with operating point), a single LP
 * is insufficient. SLP iteratively solves a series of LPs using local linear
 * models updated at each iteration.
 *
 * Algorithm:
 *   1. Start from current operating point x0
 *   2. Compute local gain matrix K(x_k) and base values y0(x_k)
 *   3. Solve LP with linearized model: y = y0 + K * (x - x_k)
 *   4. Apply trust region: |x - x_k| <= delta
 *   5. If converged, stop. Else x_{k+1} = x_k + alpha * dx, go to 2.
 *
 * This is the workhorse of industrial RTO when rigorous nonlinear models
 * are available (AspenPlus, HYSYS, etc.).
 */
typedef struct {
    int     max_iterations;  /**< Maximum SLP iterations */
    int     current_iter;    /**< Current iteration count */
    double  trust_region;    /**< Trust region radius (MV units) */
    double  step_size_min;   /**< Minimum step size for convergence */
    double  convergence_tol; /**< Objective convergence tolerance */
    double  alpha;           /**< Step damping factor (0 < alpha <= 1) */

    /* Convergence tracking */
    double  obj_history[20]; /**< Objective function history */
    double  step_history[20];/**< Step size history */
    bool    converged;       /**< TRUE if SLP has converged */
    int     convergence_iter;/**< Iteration when convergence achieved */
} apc_slp_config_t;

/* =========================================================================
 * L2: Core Concept — Degrees of Freedom Control
 * ========================================================================= */

/**
 * @brief Active constraint set identification.
 *
 * At the economic optimum, the number of active constraints equals
 * the number of degrees of freedom (MVs) — this is the "vertex" property
 * of LP solutions. Identifying which constraints are active is crucial
 * for control structure design.
 *
 * An active constraint means the variable is at its limit and the
 * constraint is "holding back" the objective. Shadow price > 0 means
 * relaxing the constraint would improve the objective.
 */
typedef struct {
    int     n_constraints;    /**< Total number of constraints */
    int     n_active;         /**< Number of active constraints */
    int    *active_indices;   /**< Indices of active constraints */
    double *active_values;    /**< Constraint values at active point */
    bool    all_mvs_at_bounds; /**< TRUE if all MVs at constraints (fully constrained) */
    int     free_mvs;         /**< Number of MVs not at bounds */
} apc_active_constraints_t;

/* =========================================================================
 * L5: Algorithm — Sensitivity Analysis (Shadow Prices)
 * ========================================================================= */

/**
 * @brief Economic sensitivity analysis results.
 *
 * Shadow prices quantify the marginal value of relaxing a constraint:
 *   shadow_price[i] = dJ / db[i]
 *
 * Where J is the optimal profit and b[i] is the RHS of constraint i.
 * A shadow price of $100/unit means relaxing the constraint by 1 unit
 * would increase profit by $100.
 *
 * This information guides:
 *   - Debottlenecking decisions (which constraint to relax first)
 *   - Equipment upgrade justification (cost vs. benefit)
 *   - Operating strategy (which limits to push against)
 */
typedef struct {
    double *shadow_cv_lo;    /**< Shadow price for CV lower bounds */
    double *shadow_cv_hi;    /**< Shadow price for CV upper bounds */
    double *shadow_mv_lo;    /**< Shadow price for MV lower bounds */
    double *shadow_mv_hi;    /**< Shadow price for MV upper bounds */
    double *shadow_eq;       /**< Shadow price for equality constraints */
    double *reduced_cost_mv; /**< Reduced cost for each MV */
    double  total_constraint_value; /**< Sum of shadow_price * constraint_slack */
} apc_sensitivity_t;

/* =========================================================================
 * L6: Canonical Problem — Economic Optimization of a Refinery Unit
 * ========================================================================= */

/**
 * @brief Fluid Catalytic Cracking Unit (FCCU) RTO model.
 *
 * The FCCU converts heavy gas oil into gasoline and lighter products.
 * It is one of the most profitable units in a refinery and a classic
 * APC/RTO application.
 *
 * Key MVs: reactor temperature, catalyst circulation rate, feed rate
 * Key CVs: conversion, gasoline yield, wet gas production
 * Constraints: regenerator temperature, air blower capacity, wet gas compressor
 *
 * Economic objective: maximize (product value - feed cost - utility cost)
 * Delta profit from RTO: typically $0.05-$0.50/bbl, millions $/year
 */
typedef struct {
    /* Feed characteristics */
    double  feed_rate;           /**< Fresh feed rate (bbl/day) */
    double  feed_api;            /**< Feed API gravity */
    double  feed_sulfur;         /**< Feed sulfur content (wt%) */
    double  feed_concarbon;      /**< Conradson carbon residue (wt%) */

    /* Operating variables (MVs) */
    double  reactor_temp;        /**< Reactor riser temperature (degF) */
    double  reactor_temp_min;    /**< Min reactor temp (metallurgy limit) */
    double  reactor_temp_max;    /**< Max reactor temp (catalyst deactivation) */
    double  cat_to_oil;          /**< Catalyst-to-oil ratio (lb/lb) */
    double  cat_to_oil_max;      /**< Max C/O (slide valve limit) */
    double  regen_temp;          /**< Regenerator dense bed temperature (degF) */
    double  regen_temp_max;      /**< Max regen temp (catalyst sintering) */
    double  air_rate;            /**< Combustion air rate (MSCFH) */
    double  air_rate_max;        /**< Air blower capacity */

    /* Product yields (CVs) */
    double  conversion;          /**< Conversion (wt% of feed converted to 430F-) */
    double  gasoline_yield;      /**< Gasoline yield (vol% of feed) */
    double  lpg_yield;           /**< LPG yield (vol%) */
    double  lco_yield;           /**< Light cycle oil yield (vol%) */
    double  slurry_yield;        /**< Slurry (decant) oil yield (vol%) */
    double  dry_gas_yield;       /**< Dry gas yield (wt%) */
    double  coke_yield;          /**< Coke yield (wt%) */

    /* Product prices */
    double  gasoline_price;      /**< Gasoline price ($/bbl) */
    double  lpg_price;           /**< LPG price ($/bbl) */
    double  lco_price;           /**< LCO price ($/bbl) */
    double  slurry_price;        /**< Slurry price ($/bbl) */

    /* Constraints */
    double  wet_gas_comp_load;   /**< Wet gas compressor load (%) */
    double  wet_gas_comp_max;    /**< WGC capacity limit (%) */
    double  air_blower_load;     /**< Air blower load (%) */
    double  air_blower_max;      /**< Air blower capacity (%) */

    /* RTO results */
    double  optimal_profit;      /**< Optimal profit ($/day) */
    double  base_profit;         /**< Base case profit ($/day) */
    double  delta_profit;        /**< Profit improvement ($/day) */
} apc_rto_fccu_t;

/* =========================================================================
 * L6: Canonical Problem — Ethylene Cracker RTO
 * ========================================================================= */

/**
 * @brief Ethylene cracker RTO model.
 *
 * Ethylene crackers convert naphtha/ethane into ethylene, propylene,
 * and other olefins. They are the largest energy consumers in a
 * petrochemical complex.
 *
 * APC/RTO on crackers typically yields 2-5% improvement in
 * ethylene yield, worth $10-50M/year for a world-scale plant.
 */
typedef struct {
    /* Feed */
    double  feed_rate;           /**< Feed rate (tons/hr) */
    int     feed_type;           /**< 0=naphtha, 1=ethane, 2=propane, 3=LPG mix */
    double  steam_to_oil;        /**< Steam-to-hydrocarbon ratio (kg/kg) */

    /* Operating variables (MVs) */
    double  coil_outlet_temp;    /**< Coil outlet temperature (degC) */
    double  cot_min;             /**< Min COT */
    double  cot_max;             /**< Max COT (tube metallurgy) */
    double  furnace_firing;      /**< Furnace firing rate (MW) */
    double  furnace_max;         /**< Max firing rate */
    double  transfer_line_press; /**< Transfer line exchanger outlet pressure (bar) */

    /* Yields (CVs) */
    double  ethylene_yield;      /**< Ethylene yield (wt%) */
    double  propylene_yield;     /**< Propylene yield (wt%) */
    double  butadiene_yield;     /**< Butadiene yield (wt%) */
    double  methane_yield;       /**< Methane yield (wt%) */
    double  ethane_recycle;      /**< Ethane recycle (fraction of feed) */

    /* Prices */
    double  ethylene_price;      /**< Ethylene price ($/ton) */
    double  propylene_price;     /**< Propylene price ($/ton) */
    double  butadiene_price;     /**< Butadiene price ($/ton) */
    double  feed_price;          /**< Feedstock price ($/ton) */
    double  energy_cost;         /**< Energy cost ($/ton feed) */

    /* Constraints */
    double  max_coking_rate;     /**< Maximum coking rate (run length constraint) */
    double  min_run_length;      /**< Minimum run length between decoking (days) */
} apc_rto_ethylene_t;

/* =========================================================================
 * Function Declarations — RTO Layer (defined in apc_rto_optimization.c)
 * ========================================================================= */

/* RTO configuration */
int     apc_rto_config_init(apc_rto_config_t *rto, int n_cv, int n_mv, int n_dv,
                             double cycle_time);
int     apc_rto_objective_init(apc_rto_objective_t *obj, apc_rto_obj_type_t type,
                                int n_cv, int n_mv);
int     apc_rto_config_free(apc_rto_config_t *rto);

/* LP solver (Simplex method) */
int     apc_lp_init(apc_lp_problem_t *lp, int n_vars, int n_ineq, int n_eq);
int     apc_lp_solve_simplex(apc_lp_problem_t *lp);
int     apc_lp_shadow_prices(apc_lp_problem_t *lp, apc_sensitivity_t *sens);
int     apc_lp_shadow_prices_internal(apc_lp_problem_t *lp, apc_sensitivity_t *sens);
int     apc_lp_free(apc_lp_problem_t *lp);

/* RTO optimization cycle */
int     apc_rto_execute_cycle(apc_rto_config_t *rto,
                               const double *cv_values,
                               const double *mv_values,
                               const double *dv_values);
int     apc_rto_get_targets(const apc_rto_config_t *rto,
                             double *cv_targets, double *mv_targets);
int     apc_rto_check_implementation(apc_rto_config_t *rto,
                                      const double *actual_cv,
                                      const double *actual_mv,
                                      double *implementation_error);

/* SLP for nonlinear RTO */
int     apc_slp_init(apc_slp_config_t *slp, double trust_region, double tol);
int     apc_slp_iteration(apc_slp_config_t *slp, apc_lp_problem_t *lp,
                           const double *x0, double *x_new, double *obj_new);
bool    apc_slp_converged(const apc_slp_config_t *slp);

/* Economic analysis */
double  apc_rto_profit_calculation(const apc_rto_objective_t *obj,
                                    const double *cv, const double *mv,
                                    const double *dv, const double *prices);
int     apc_rto_marginal_analysis(const apc_lp_problem_t *lp,
                                   const apc_rto_objective_t *obj,
                                   apc_sensitivity_t *sens);
int     apc_rto_bottleneck_ranking(const apc_sensitivity_t *sens,
                                    int n_cv, int n_mv,
                                    int *constraint_ranking,
                                    double *improvement_potential);

/* Degrees of freedom analysis */
int     apc_rto_dof_analyze(const apc_gain_matrix_t *K,
                             const double *cv_lo, const double *cv_hi,
                             const double *mv_lo, const double *mv_hi,
                             const double *mv_values,
                             apc_dof_analysis_t *dof_result);
int     apc_rto_find_active_constraints(const apc_lp_problem_t *lp,
                                         apc_active_constraints_t *active);
int     apc_rto_constraint_tradeoff(const apc_lp_problem_t *lp,
                                     int constraint_a, int constraint_b,
                                     double *tradeoff);
double  apc_rto_opportunity_cost(const apc_lp_problem_t *lp, int var_idx);

/* FCCU economic optimization */
int     apc_rto_fccu_optimize(apc_rto_fccu_t *fccu);
int     apc_rto_fccu_profit_model(const apc_rto_fccu_t *fccu,
                                   const double *mv, double *profit);
int     apc_rto_fccu_sensitivity(const apc_rto_fccu_t *fccu,
                                  const double *mv_base, int n_mv,
                                  double *profit_gradient);

/* Ethylene cracker economic optimization */
int     apc_rto_ethylene_optimize(apc_rto_ethylene_t *cracker);
int     apc_rto_ethylene_yield_model(const apc_rto_ethylene_t *cracker,
                                      const double *mv, double *yields);
int     apc_rto_ethylene_run_length(const apc_rto_ethylene_t *cracker,
                                     double cot, double *run_length);

/* RTO validation and performance */
int     apc_rto_validate_solution(const apc_lp_problem_t *lp,
                                   const apc_rto_config_t *rto,
                                   double *validation_score);
double  apc_rto_profit_realized(const apc_rto_config_t *rto,
                                 const double *actual_cv, int n_cycles,
                                 double *profit_profile);

#ifdef __cplusplus
}
#endif

#endif /* APC_RTO_LAYER_H */
