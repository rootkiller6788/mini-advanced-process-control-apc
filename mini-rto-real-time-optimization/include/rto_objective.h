/**
 * @file rto_objective.h
 * @brief Economic Objective Functions for Real-Time Optimization
 *
 * Defines and evaluates economic objective functions that drive RTO
 * decisions. The objective function translates operating conditions
 * into monetary value, accounting for product revenue, feed costs,
 * energy consumption, and constraint violations.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Profit, cost, margin objective types; price/cost structures
 *   L2 Core Concepts: Economic trade-off, marginal profit, breakeven analysis
 *   L3 Engineering Structures: LP objective vector, QP Hessian, NLP general form
 *   L4 Fundamental Laws: First-order optimality, sensitivity derivatives
 *   L5 Algorithms: LP objective assembly, QP Hessian construction, NLP evaluation
 *
 * @ref Darby et al. (2011) - "RTO: An overview" (JPC)
 * @ref Rawlings, Mayne, Diehl (2017) - Model Predictive Control, Ch.8
 * @ref Edgar, Himmelblau, Lasdon (2001) - Optimization of Chemical Processes
 * @ref Biegler (2010) - Nonlinear Programming: Concepts, Algorithms, Applications
 *
 * Nine-School Alignment:
 * - MIT 6.251: Mathematical programming, objective formulation
 * - Stanford ENGR205: Economic optimization objectives
 * - Berkeley IEOR 262: Linear and nonlinear objective functions
 * - CMU 24-677: Economic MPC objectives
 * - Georgia Tech ISYE 6669: Optimization modeling
 * - Purdue ME 575: Industrial cost models
 * - RWTH Aachen: Wirtschaftliche Zielfunktionen
 * - Tsinghua: 经济目标函数设计
 * - ISA-95: Production performance metrics
 */

#ifndef RTO_OBJECTIVE_H
#define RTO_OBJECTIVE_H

#include <stddef.h>
#include "rto_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Economic Objective Function Types and Structures
 * ========================================================================== */

/** Economic objective function type — what RTO optimizes. */
typedef enum {
    RTO_OBJ_PROFIT         = 0,
    RTO_OBJ_COST           = 1,
    RTO_OBJ_MARGIN         = 2,
    RTO_OBJ_ENERGY         = 3,
    RTO_OBJ_YIELD          = 4,
    RTO_OBJ_QUALITY_COST   = 5,
    RTO_OBJ_EMISSIONS      = 6,
    RTO_OBJ_MULTI_WEIGHTED = 7,
    RTO_OBJ_LEXICOGRAPHIC  = 8,
    RTO_OBJ_UTILITY_COST   = 9
} RtoObjectiveType;

/** Linear objective term: contributes c_i * x_i to total. */
typedef struct {
    int     var_index;
    double  coefficient;       /**< cost (-) or profit (+) per unit */
    char    description[64];
} RtoLinearTerm;

/** Quadratic objective term: contributes 0.5·x_i·H_ij·x_j */
typedef struct {
    int     var_i;
    int     var_j;
    double  coefficient;
} RtoQuadraticTerm;

/** Economic input data for building the objective function. */
typedef struct {
    double   product_price;          /**< $/unit of main product */
    double   feed_cost;              /**< $/unit of feedstock */
    double   energy_cost;            /**< $/kWh or $/MMBTU */
    double   utility_cost;           /**< $/unit of utility (steam, water, etc.) */
    double   catalyst_cost;          /**< $/kg catalyst consumed per unit time */
    double   waste_disposal_cost;    /**< $/unit of waste */
    double   emissions_cost;         /**< $/ton CO2 equivalent */
    double   quality_penalty;        /**< $/unit of off-spec product */
    double   operating_cost_fixed;   /**< $/hr fixed operating cost */
    double   discount_rate;          /**< annual discount rate for NPV */
    double   tax_rate;               /**< effective tax rate [0,1] */
    int      is_maximization;        /**< 1=maximize, 0=minimize */
} RtoEconomicData;

/** Complete economic objective function definition. */
typedef struct {
    RtoObjectiveType  type;
    RtoEconomicData   econ_data;
    RtoLinearTerm    *linear_terms;
    int               n_linear_terms;
    RtoQuadraticTerm *quadratic_terms;
    int               n_quadratic_terms;
    double            constant;      /**< constant offset in objective */
    double           *gradient_buffer; /**< precomputed gradient workspace */
    double           *hessian_buffer;  /**< precomputed Hessian workspace */
    int               n_vars;
} RtoObjective;

/** Multi-objective component for weighted-sum or lexicographic optimization. */
typedef struct {
    RtoObjectiveType type;
    double           weight;
    double           target;       /**< target value for goal programming */
    double           current_value;
    int              priority;     /**< lower number = higher priority */
} RtoMultiObjectiveComponent;

/* ==========================================================================
 * L2: Economic Evaluation Functions
 * ========================================================================== */

/**
 * Initialize RTO economic data with typical petrochemical defaults.
 * Sets product_price=500, feed_cost=300, energy_cost=50, tax_rate=0.25.
 */
void rto_econ_data_init(RtoEconomicData *econ);

/**
 * Initialize objective function structure. Allocates internal buffers.
 * Caller must call rto_objective_free() when done.
 */
void rto_objective_init(RtoObjective *obj, RtoObjectiveType type,
                         int n_vars, int max_linear, int max_quadratic);

/** Free memory allocated in RtoObjective. */
void rto_objective_free(RtoObjective *obj);

/**
 * Add a linear term to the objective function.
 * Returns 0 on success, -1 if capacity exceeded.
 */
int rto_objective_add_linear(RtoObjective *obj, int var_index,
                              double coefficient, const char *description);

/**
 * Add a quadratic term to the objective function.
 * Returns 0 on success, -1 if capacity exceeded.
 * Only meaningful for QP and NLP problem types.
 */
int rto_objective_add_quadratic(RtoObjective *obj, int var_i, int var_j,
                                 double coefficient);

/* ==========================================================================
 * L5: Objective Function Evaluation
 * ========================================================================== */

/**
 * Evaluate linear objective: J = Σ c_i·x_i + constant
 * Complexity: O(n_linear_terms)
 */
double rto_eval_linear_objective(const RtoObjective *obj, const double *x);

/**
 * Evaluate quadratic objective: J = cᵀx + 0.5·xᵀHx + constant
 * Complexity: O(n_linear_terms + n_quadratic_terms)
 */
double rto_eval_quadratic_objective(const RtoObjective *obj, const double *x);

/**
 * Evaluate arbitrary objective by type dispatch.
 * Complexity: depends on objective type.
 */
double rto_eval_objective(const RtoObjective *obj, const double *x);

/**
 * Compute objective gradient ∇J(x) at point x.
 * For linear: ∇J = c (constant, returns precomputed)
 * For quadratic: ∇J = c + H·x
 * Complexity: O(n_vars + n_quadratic_terms)
 */
void rto_eval_gradient(const RtoObjective *obj, const double *x,
                        double *grad);

/**
 * Compute Hessian H (constant for QP, zero for LP).
 * For NLP, the Hessian of the Lagrangian is problem-dependent.
 * Complexity: O(n_quadratic_terms) to assemble.
 */
void rto_get_hessian(const RtoObjective *obj, double *hess);

/* ==========================================================================
 * L5: Economic Analysis Functions
 * ========================================================================== */

/**
 * Compute marginal profit of variable i: ∂J/∂x_i at current x.
 * For LP: equals coefficient c_i.
 * For QP/NLP: requires gradient evaluation.
 * Complexity: O(n_vars)
 */
double rto_marginal_profit(const RtoObjective *obj, const double *x,
                            int var_index);

/**
 * Compute breakeven point for a variable: x such that ∂J/∂x = 0.
 * Only meaningful for QP: solves c_i + Σ H_ij·x_j = 0 for x_i.
 *
 * Returns x_i_breakeven, or signals no breakeven exists (infinity).
 * Complexity: O(n_vars)
 */
double rto_breakeven(const RtoObjective *obj, const double *x,
                      int var_index);

/**
 * Compute the economic value of removing a constraint.
 * Uses shadow price (Lagrange multiplier) from KKT solution.
 *
 * Value = λ_i × allowable constraint relaxation
 *
 * Complexity: O(1)
 */
double rto_constraint_economic_value(double shadow_price,
                                      double relaxation_amount);

/**
 * Compute total objective improvement from current to proposed solution.
 * improvement = J_proposed - J_current (sign depends on min/max)
 *
 * Complexity: O(1)
 */
double rto_improvement(const RtoObjective *obj, const double *x_current,
                        const double *x_proposed);

/**
 * Compute multi-objective weighted sum: J = Σ w_k·J_k(x)/J_k_norm
 * where J_k_norm normalizes each objective to similar scale.
 *
 * Complexity: O(K · n_vars) where K = number of objectives.
 */
double rto_eval_multi_objective(const RtoMultiObjectiveComponent *components,
                                 int n_components,
                                 double (*eval_funcs[])(const double*),
                                 const double *x);

/**
 * Compute Net Present Value (NPV) of RTO benefit improvement.
 *
 * NPV = -CAPEX + Σ_{t=1}^T CF_t/(1+r)^t
 *
 * where CF_t is the annual cash flow from RTO benefit.
 *
 * Reference: Brealey, Myers, Allen (2019) - Principles of Corporate Finance
 * Complexity: O(T)
 */
double rto_npv_benefit(double capex, double annual_benefit, double discount_rate,
                        int years);

/**
 * Compute payback period for RTO investment.
 * Number of years until cumulative cash flow exceeds CAPEX.
 * Complexity: O(T)
 */
double rto_payback_period(double capex, double annual_benefit,
                           double discount_rate);

/**
 * Get objective type name string.
 */
const char *rto_objective_type_name(RtoObjectiveType type);

#ifdef __cplusplus
}
#endif

#endif /* RTO_OBJECTIVE_H */
