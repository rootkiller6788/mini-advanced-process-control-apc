/**
 * @file economic_objective.h
 * @brief Economic Objective Function - Core Definitions for APC/RTO
 *
 * This header defines the fundamental data structures and APIs for
 * economic objective functions used in Advanced Process Control (APC)
 * and Real-Time Optimization (RTO).
 *
 * Knowledge Coverage: L1 Definitions, L2 Core Concepts
 *
 * @ref Seborg, Edgar, Mellichamp (2016) - Process Dynamics and Control, Ch.20
 * @ref Rawlings, Mayne, Diehl (2017) - Model Predictive Control, Ch.8 (Economic MPC)
 * @ref Darby, Nikolaou, Jones, Nicholson (2011) - RTO: An overview
 *
 * Nine-School Alignment:
 * - MIT 6.302: Optimization-based control design
 * - Stanford ENGR205: Economic optimization in process control
 * - CMU 24-677: Advanced control with economic objectives
 * - Purdue ME 575: Industrial process economics
 * - RWTH Aachen: Betriebswirtschaftliche Optimierung
 */

#ifndef ECONOMIC_OBJECTIVE_H
#define ECONOMIC_OBJECTIVE_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Core Definitions - Economic Objective Function Types
 * ========================================================================== */

/** Economic objective function type classification.
 *  ISA-95 Activity Model maps these to production performance metrics. */
typedef enum {
    ECOBJ_PROFIT_MAXIMIZE = 0,
    ECOBJ_COST_MINIMIZE  = 1,
    ECOBJ_ENERGY_MINIMIZE = 2,
    ECOBJ_YIELD_MAXIMIZE  = 3,
    ECOBJ_QUALITY_TARGET  = 4,
    ECOBJ_THROUGHPUT_MAX  = 5,
    ECOBJ_MARGIN_MAXIMIZE = 6,
    ECOBJ_WASTE_MINIMIZE  = 7,
    ECOBJ_UTILITY_COST_MIN = 8,
    ECOBJ_MULTI_OBJECTIVE = 9
} EconomicObjectiveType;

/** Numerical formulation of the economic objective.
 *  Maps to Kuhn-Tucker optimality conditions (L4). */
typedef enum {
    ECOBJ_FORM_LINEAR      = 0,
    ECOBJ_FORM_QUADRATIC   = 1,
    ECOBJ_FORM_NONLINEAR   = 2,
    ECOBJ_FORM_PIECEWISE   = 3,
    ECOBJ_FORM_LOG_BARRIER = 4
} EconomicObjectiveForm;

/* ==========================================================================
 * L1: Product & Feed Valuation Structures
 * ========================================================================== */

/** Product specification for economic valuation. */
typedef struct {
    char     name[32];
    double   unit_price;
    double   min_purity;
    double   max_sulfur;
    double   energy_content;
    double   demand_limit;
    double   contract_min;
    int      is_spot;
} ProductSpec;

/** Feedstock specification for economic valuation. */
typedef struct {
    char     name[32];
    double   unit_cost;
    double   sulfur_content;
    double   api_gravity;
    double   yield_vector[12];
    double   availability;
    int      n_cuts;
} FeedstockSpec;

/* ==========================================================================
 * L2: Core Economic Objective Structure
 * ========================================================================== */

/** Utility cost model - steam, electricity, fuel, cooling water.
 *  Ref: Ulrich & Vasudevan, Chemical Engineering Process Design */
typedef struct {
    double   hp_steam_cost;
    double   mp_steam_cost;
    double   lp_steam_cost;
    double   electricity_cost;
    double   fuel_gas_cost;
    double   cooling_water_cost;
    double   nitrogen_cost;
    double   hydrogen_cost;
    double   carbon_tax;
    double   water_treatment;
} UtilityCostModel;

/** Operating point - the decision variables for economic optimization.
 *  Maps to ISA-95 Production Performance segment. */
typedef struct {
    double   feed_rates[16];
    double   product_flows[16];
    double   reactor_temp;
    double   reactor_pressure;
    double   recycle_ratio;
    double   conversion;
    double   selectivity[8];
    double   utility_usage[8];
    int      n_feeds;
    int      n_products;
    int      n_utilities;
} OperatingPoint;

/** Economic objective function - the complete profit/cost function.
 *
 *  General form:
 *    J(x) = sum(p_i * Fp_i) - sum(c_j * Ff_j) - sum(u_k * U_k) - phi(x)
 */
typedef struct {
    EconomicObjectiveType type;
    EconomicObjectiveForm form;

    double   price_coeffs[16];
    double   cost_coeffs[16];
    double   utility_coeffs[8];

    double   quadratic_diag[40];
    double   quadratic_offdiag[40];
    int      qp_dim;

    double   quality_penalty;
    double   constraint_penalty;
    double   smoothness_weight;
    double   risk_aversion;

    double   setpoint_value[8];
    double   setpoint_target[8];

    int      n_price_coeffs;
    int      n_cost_coeffs;
    int      n_utility_coeffs;
} EconomicObjective;

/* ==========================================================================
 * L2: Multi-Objective & Pareto Structures
 * ========================================================================== */

/** Weighted-sum multi-objective configuration. */
typedef struct {
    double   profit_weight;
    double   energy_weight;
    double   quality_weight;
    double   yield_weight;
    double   smoothness_weight;
    int      n_active;
} MultiObjectiveWeights;

/** Pareto-optimal point in multi-objective space. */
typedef struct {
    double   objectives[8];
    double   weights[8];
    double   operating_point[48];
    int      n_objectives;
    int      dominated;
} ParetoPoint;

/* ==========================================================================
 * L3: Marginal Analysis (Shadow Prices & Reduced Costs)
 * ========================================================================== */

/** Sensitivity analysis results from LP/QP solution. */
typedef struct {
    double   shadow_prices[32];
    double   reduced_costs[48];
    double   objective_gradient[48];
    double   allowable_increase[32];
    double   allowable_decrease[32];
    int      n_constraints;
    int      n_variables;
} SensitivityReport;

/* ==========================================================================
 * L3: Dynamic Economic Performance Metrics
 * ========================================================================== */

/** Economic performance tracking over time (ISA-95 KPI). */
typedef struct {
    double   actual_profit;
    double   optimal_profit;
    double   profit_gap;
    double   cumulative_gap;
    double   margin_per_feed;
    double   energy_intensity;
    double   co2_per_product;
    double   oee_equivalent;
    int      days_tracked;
} EconomicPerformance;

/* ==========================================================================
 * L1: Break-Even & Margin Analysis
 * ========================================================================== */

/** Break-even analysis for process economics.
 *  Ref: Turton et al., Analysis, Synthesis and Design of Chemical Processes */
typedef struct {
    double   fixed_cost;
    double   variable_cost_per_unit;
    double   revenue_per_unit;
    double   break_even_rate;
    double   shutdown_threshold;
    double   contribution_margin;
    int      is_profitable;
} BreakEvenAnalysis;

/* ==========================================================================
 * L5: Core API - Economic Objective Function Evaluation
 * ========================================================================== */

/**
 * @brief Evaluate the economic objective function J(x).
 * Complexity: O(n_feeds + n_products + n_utilities).
 */
double economic_objective_eval(const EconomicObjective *obj,
                               const OperatingPoint *op,
                               const UtilityCostModel *utility);

/**
 * @brief Compute the gradient of the economic objective.
 * For linear: grad[i] = price_coeffs[i] - cost_coeffs[i].
 * For quadratic: grad = Q*x + c.
 * For nonlinear: central finite differences.
 */
int economic_objective_gradient(const EconomicObjective *obj,
                                const OperatingPoint *op,
                                const UtilityCostModel *utility,
                                double *grad,
                                int n_vars);

/**
 * @brief Compute the Hessian of the economic objective.
 * For quadratic: exact Hessian = Q (constant).
 * For nonlinear: central finite difference approximation.
 */
int economic_objective_hessian(const EconomicObjective *obj,
                               const OperatingPoint *op,
                               const UtilityCostModel *utility,
                               double *hessian,
                               int n_vars);

/**
 * @brief Calculate marginal profit of increasing a specific feed/product.
 */
double marginal_profit(const EconomicObjective *obj,
                       const OperatingPoint *op,
                       const UtilityCostModel *utility,
                       int variable_index);

/**
 * @brief Perform break-even analysis for the process.
 */
BreakEvenAnalysis break_even_analyze(double fixed_cost,
                                     double var_cost_per_unit,
                                     double revenue_per_unit,
                                     double current_rate);

/**
 * @brief Compute Pareto frontier between two economic objectives.
 */
int compute_pareto_frontier(const EconomicObjective *obj,
                            const OperatingPoint *op,
                            const UtilityCostModel *utility,
                            ParetoPoint *pareto_out,
                            int max_points,
                            int n_steps);

/**
 * @brief Initialize an economic objective for profit maximization.
 */
int economic_objective_init_profit(EconomicObjective *obj,
                                   const ProductSpec *products,
                                   int n_products,
                                   const FeedstockSpec *feeds,
                                   int n_feeds,
                                   const UtilityCostModel *utility);

/**
 * @brief Initialize multi-objective from weighted sum.
 */
int economic_objective_init_multi(EconomicObjective *obj,
                                  const EconomicObjective *sub_objectives,
                                  const MultiObjectiveWeights *weights,
                                  int n_sub);

/**
 * @brief Compute optimal economic back-off from active constraints.
 */
int economic_backoff_compute(const EconomicObjective *obj,
                             const OperatingPoint *op,
                             const UtilityCostModel *utility,
                             double sigma,
                             double confidence,
                             double *backoff,
                             int n_constraints);

/**
 * @brief Evaluate economic impact of constraint change.
 */
double constraint_value(const EconomicObjective *obj,
                        const OperatingPoint *op,
                        const UtilityCostModel *utility,
                        int constraint_index,
                        double new_limit);

/**
 * @brief Compute contribution margin for product slate optimization.
 * Contribution margin = revenue - variable cost for each product.
 */
int product_margin_analysis(const ProductSpec *products,
                            int n_products,
                            const FeedstockSpec *feed,
                            const UtilityCostModel *utility,
                            double *margins);

/**
 * @brief Estimate the economic value of improved control.
 * Quantifies how much variance reduction translates to profit increase.
 * Ref: Bauer & Craig (2008) - Economic assessment of APC.
 */
double control_performance_value(double current_variance,
                                 double target_variance,
                                 double marginal_profit_per_sigma,
                                 double constraint_distance);

/**
 * @brief Compute net present value (NPV) of an APC project.
 */
double apc_npv_calculation(double initial_investment,
                           double annual_benefit,
                           double discount_rate,
                           int project_life_years);

/**
 * @brief Compute internal rate of return (IRR) via Newton method.
 */
double apc_irr_calculation(const double *cash_flows,
                           int n_periods,
                           double initial_guess);

/**
 * @brief Steady-state economic optimization objective assembly.
 * Assembles the full economic objective from process model outputs.
 */
int assemble_economic_objective(const double *process_gains,
                                const double *process_costs,
                                const double *process_prices,
                                int n_streams,
                                EconomicObjective *obj);

/**
 * @brief Validate economic objective consistency.
 * Checks: non-negative quadratic diagonal (convexity), valid prices/costs.
 */
int economic_objective_validate(const EconomicObjective *obj);

/**
 * @brief Print economic objective summary for operator display.
 */
void economic_objective_print(const EconomicObjective *obj);

/**
 * @brief Copy economic objective (deep copy).
 */
int economic_objective_copy(EconomicObjective *dest,
                            const EconomicObjective *src);

/**
 * @brief Compute the economic optimal point using line search along gradient.
 * Simple steepest ascent with Armijo backtracking for unconstrained case.
 */
int economic_line_search(const EconomicObjective *obj,
                         const OperatingPoint *start,
                         const UtilityCostModel *utility,
                         OperatingPoint *optimum,
                         int n_vars,
                         int max_iterations);

#ifdef __cplusplus
}
#endif

#endif /* ECONOMIC_OBJECTIVE_H */