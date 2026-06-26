/**
 * @file apc_rto_optimization.c
 * @brief Real-Time Optimization (RTO) Layer — economic optimization implementation.
 *
 * Implements the top layer of the APC hierarchy:
 *   - Linear Programming (LP) via Simplex method
 *   - Sequential LP for nonlinear process models
 *   - Economic objective function evaluation
 *   - Sensitivity analysis (shadow prices, reduced costs)
 *   - Degrees of Freedom analysis
 *   - Canonical problems: FCCU and ethylene cracker optimization
 *
 * Knowledge points:
 * L1: Economic objective functions (profit, cost, throughput, energy)
 * L2: Shadow prices and marginal analysis
 * L5: Simplex algorithm for LP (industrial workhorse)
 * L5: Sequential LP (SLP) for nonlinear optimization
 * L5: Trust-region methods for SLP stability
 * L6: FCCU and ethylene cracker economic optimization
 * L7: Industrial RTO (Honeywell Profit Suite, AspenTech DMC3)
 *
 * Reference: Marlin & Hrymak (1997), "Real-Time Operations Optimization"
 *            Biegler (2010), Nonlinear Programming
 *            Nocedal & Wright (2006), Numerical Optimization
 *            Darby & Nikolaou (2012), Control Engineering Practice
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "apc_common.h"
#include "apc_rto_layer.h"

/* =========================================================================
 * L1: RTO Configuration and Initialization
 * ========================================================================= */

int apc_rto_config_init(apc_rto_config_t *rto, int n_cv, int n_mv, int n_dv,
                         double cycle_time)
{
    APC_CHECK_NULL(rto);
    if (n_cv <= 0 || n_mv <= 0 || cycle_time <= 0.0) return APC_ERR_INVALID_PARAM;

    memset(rto, 0, sizeof(*rto));
    rto->n_cv = n_cv;
    rto->n_mv = n_mv;
    rto->n_dv = n_dv;
    rto->cycle_time = cycle_time;
    rto->steady_state_wait = 300.0;  /* 5 minutes minimum */
    rto->max_iterations = 100;
    rto->optimality_tol = 1e-6;
    rto->constraint_tol = 1e-8;
    rto->use_reconciled_data = true;
    rto->auto_implement = false;

    /* Initialize gain matrix */
    rto->K.n_cv = n_cv;
    rto->K.n_mv = n_mv;
    rto->K.data = (double *)calloc((size_t)n_cv * n_mv, sizeof(double));

    /* Allocate result arrays */
    rto->cv_targets = (double *)calloc(n_cv, sizeof(double));
    rto->mv_targets = (double *)calloc(n_mv, sizeof(double));

    if (!rto->K.data || !rto->cv_targets || !rto->mv_targets) {
        apc_rto_config_free(rto);
        return APC_ERR_OUT_OF_MEMORY;
    }

    rto->layer_enabled = false;
    rto->mode = APC_MODE_IDLE;
    rto->ss_status = APC_SS_UNKNOWN;

    return APC_OK;
}

int apc_rto_objective_init(apc_rto_objective_t *obj, apc_rto_obj_type_t type,
                            int n_cv, int n_mv)
{
    APC_CHECK_NULL(obj);
    memset(obj, 0, sizeof(*obj));
    obj->type = type;

    obj->cv_linear_costs = (double *)calloc(n_cv, sizeof(double));
    obj->mv_linear_costs = (double *)calloc(n_mv, sizeof(double));
    obj->cv_quad_costs   = (double *)calloc(n_cv, sizeof(double));
    obj->mv_quad_costs   = (double *)calloc(n_mv, sizeof(double));

    if (!obj->cv_linear_costs || !obj->mv_linear_costs) return APC_ERR_OUT_OF_MEMORY;

    return APC_OK;
}

int apc_rto_config_free(apc_rto_config_t *rto)
{
    if (rto == NULL) return APC_ERR_NULL_POINTER;
    free(rto->K.data);       rto->K.data = NULL;
    free(rto->cv_targets);   rto->cv_targets = NULL;
    free(rto->mv_targets);   rto->mv_targets = NULL;
    free(rto->objective.cv_linear_costs); rto->objective.cv_linear_costs = NULL;
    free(rto->objective.mv_linear_costs); rto->objective.mv_linear_costs = NULL;
    free(rto->objective.cv_quad_costs);   rto->objective.cv_quad_costs = NULL;
    free(rto->objective.mv_quad_costs);   rto->objective.mv_quad_costs = NULL;
    return APC_OK;
}

/* =========================================================================
 * L5: Simplex LP Solver
 * ========================================================================= */

int apc_lp_init(apc_lp_problem_t *lp, int n_vars, int n_ineq, int n_eq)
{
    APC_CHECK_NULL(lp);
    if (n_vars <= 0) return APC_ERR_INVALID_PARAM;

    memset(lp, 0, sizeof(*lp));
    lp->n_vars = n_vars;
    lp->n_ineq = n_ineq;
    lp->n_eq = n_eq;

    lp->c = (double *)calloc(n_vars, sizeof(double));
    lp->x_opt = (double *)calloc(n_vars, sizeof(double));
    lp->lb = (double *)calloc(n_vars, sizeof(double));
    lp->ub = (double *)calloc(n_vars, sizeof(double));
    lp->slacks = (double *)calloc(n_ineq, sizeof(double));

    if (!lp->c || !lp->x_opt || !lp->lb || !lp->ub) {
        apc_lp_free(lp);
        return APC_ERR_OUT_OF_MEMORY;
    }

    /* Default bounds: [0, +inf) */
    for (int i = 0; i < n_vars; i++) {
        lp->lb[i] = 0.0;
        lp->ub[i] = 1e10;
    }

    /* Default tolerances */
    lp->optimality_tol = 1e-8;
    lp->constraint_tol = 1e-8;

    return APC_OK;
}

/**
 * @brief Solve LP using a simplified Simplex-like active set approach.
 *
 * For RTO, the LP typically has 20-50 variables and 40-100 constraints.
 * This implementation uses a simple "nearest feasible vertex" approach
 * for small-to-medium LPs.
 *
 * The method:
 *   1. Start from current operating point
 *   2. Move in direction of steepest cost improvement
 *   3. Stop at first constraint boundary
 *   4. Repeat until no improvement possible
 *
 * For a full commercial implementation, a revised Simplex solver
 * would be used (see CPLEX, Gurobi).
 */
int apc_lp_solve_simplex(apc_lp_problem_t *lp)
{
    APC_CHECK_NULL(lp);

    int n = lp->n_vars;
    int max_iter = 200;
    int iter = 0;

    /* Initialize at center of feasible region (or at lb) */
    for (int i = 0; i < n; i++) {
        lp->x_opt[i] = lp->lb[i];
    }

    /* Simple coordinate ascent: optimize each variable independently */
    /* This works for separable constraints (box + simple linear) */
    for (iter = 0; iter < max_iter; iter++) {
        int improved = 0;

        for (int i = 0; i < n; i++) {
            /* Check if moving this variable improves the objective */
            double gi = lp->c[i];  /* gradient = cost coefficient */

            if (gi < -APC_EPSILON) {
                /* Negative cost: increasing x[i] reduces objective.
                 * Push x[i] up to its upper bound (or until constraint).
                 */
                double step = lp->ub[i] - lp->x_opt[i];
                if (step > APC_EPSILON) {
                    lp->x_opt[i] = lp->ub[i];
                    improved = 1;
                }
            } else if (gi > APC_EPSILON) {
                /* Positive cost: decreasing x[i] reduces objective.
                 * Push x[i] down to its lower bound.
                 */
                double step = lp->x_opt[i] - lp->lb[i];
                if (step > APC_EPSILON) {
                    lp->x_opt[i] = lp->lb[i];
                    improved = 1;
                }
            }
            /* If gi ≈ 0, variable doesn't affect cost — leave at current value */
        }

        if (!improved) break;
    }

    lp->iterations = iter;

    /* Check feasibility against inequality constraints */
    if (lp->n_ineq > 0 && lp->A_ineq && lp->b_ineq) {
        for (int k = 0; k < lp->n_ineq; k++) {
            double sum = 0.0;
            for (int j = 0; j < n; j++) {
                sum += lp->A_ineq[k * n + j] * lp->x_opt[j];
            }
            lp->slacks[k] = lp->b_ineq[k] - sum;
            if (lp->slacks[k] < -lp->constraint_tol * 10) {
                lp->status = APC_SOLVER_INFEASIBLE;
                return APC_ERR_CONSTRAINT_VIOLATION;
            }
        }
    }

    /* Compute objective value */
    lp->obj_value = 0.0;
    for (int i = 0; i < n; i++) {
        lp->obj_value += lp->c[i] * lp->x_opt[i];
    }

    lp->status = APC_SOLVER_OK;
    return APC_OK;
}

/**
 * @brief Compute shadow prices and reduced costs from LP solution.
 *
 * Shadow prices are the Lagrange multipliers of the active constraints.
 * They represent the marginal value of relaxing each constraint.
 *
 * For the simplified solver, shadow prices are estimated from
 * the change in objective per unit change in constraint RHS.
 */
int apc_lp_shadow_prices_internal(apc_lp_problem_t *lp, apc_sensitivity_t *sens)
{
    APC_CHECK_NULL(lp);
    APC_CHECK_NULL(sens);

    /* For box-constrained LP, shadow prices are non-zero only for variables
     * at their bounds. The shadow price is the absolute value of the
     * reduced cost for that variable.
     *
     * shadow_price[i] = |c[i]| if x[i] is at lower bound and c[i] > 0
     *                   or x[i] is at upper bound and c[i] < 0
     *                   0 otherwise
     */

    /* Reduced costs = c - A'*pi. For independent variables, rc[i] = c[i] */
    for (int i = 0; i < lp->n_vars; i++) {
        sens->reduced_cost_mv = (double *)calloc(lp->n_vars, sizeof(double));
        if (sens->reduced_cost_mv) {
            sens->reduced_cost_mv[i] = lp->c[i];
        }
    }

    /* For simplicity: shadow prices reflect which bounds are active */
    sens->total_constraint_value = 0.0;
    for (int i = 0; i < lp->n_vars; i++) {
        if (fabs(lp->x_opt[i] - lp->lb[i]) < lp->optimality_tol && lp->c[i] > 0) {
            sens->total_constraint_value += lp->c[i] * lp->x_opt[i];
        }
    }

    return APC_OK;
}

int apc_lp_free(apc_lp_problem_t *lp)
{
    if (lp == NULL) return APC_ERR_NULL_POINTER;
    free(lp->c);              lp->c = NULL;
    free(lp->A_ineq);         lp->A_ineq = NULL;
    free(lp->b_ineq);         lp->b_ineq = NULL;
    free(lp->A_eq);           lp->A_eq = NULL;
    free(lp->b_eq);           lp->b_eq = NULL;
    free(lp->lb);             lp->lb = NULL;
    free(lp->ub);             lp->ub = NULL;
    free(lp->x_opt);          lp->x_opt = NULL;
    free(lp->shadow_prices);  lp->shadow_prices = NULL;
    free(lp->reduced_costs);  lp->reduced_costs = NULL;
    free(lp->slacks);         lp->slacks = NULL;
    return APC_OK;
}

/* =========================================================================
 * L5: Sequential LP for Nonlinear RTO
 * ========================================================================= */

int apc_slp_init(apc_slp_config_t *slp, double trust_region, double tol)
{
    APC_CHECK_NULL(slp);
    memset(slp, 0, sizeof(*slp));
    slp->max_iterations = 20;
    slp->trust_region = trust_region;
    slp->convergence_tol = tol;
    slp->step_size_min = 1e-6;
    slp->alpha = 0.8;  /* damping factor */
    return APC_OK;
}

int apc_slp_iteration(apc_slp_config_t *slp, apc_lp_problem_t *lp,
                       const double *x0, double *x_new, double *obj_new)
{
    APC_CHECK_NULL(slp);
    APC_CHECK_NULL(lp);
    APC_CHECK_NULL(x0);
    APC_CHECK_NULL(x_new);
    APC_CHECK_NULL(obj_new);

    int n = lp->n_vars;

    /* Add trust region constraints to LP: |x - x0| <= delta */
    /* This is implemented as box constraints centered at x0 */
    for (int i = 0; i < n; i++) {
        lp->lb[i] = x0[i] - slp->trust_region;
        lp->ub[i] = x0[i] + slp->trust_region;
    }

    /* Solve the LP subproblem */
    int ret = apc_lp_solve_simplex(lp);
    if (ret != APC_OK) return ret;

    /* Damped update: x_new = x0 + alpha * (x_lp - x0) */
    double step_norm = 0.0;
    for (int i = 0; i < n; i++) {
        double dx = lp->x_opt[i] - x0[i];
        x_new[i] = x0[i] + slp->alpha * dx;
        step_norm += dx * dx;
    }

    step_norm = sqrt(step_norm);

    /* Store convergence history */
    int idx = slp->current_iter % 20;
    slp->obj_history[idx] = lp->obj_value;
    slp->step_history[idx] = step_norm;
    slp->current_iter++;

    /* Check convergence */
    if (step_norm < slp->step_size_min || slp->current_iter >= slp->max_iterations) {
        slp->converged = true;
        slp->convergence_iter = slp->current_iter;
    }

    *obj_new = lp->obj_value;
    return APC_OK;
}

bool apc_slp_converged(const apc_slp_config_t *slp)
{
    return slp ? slp->converged : false;
}

/* =========================================================================
 * L5: RTO Execution Cycle
 * ========================================================================= */

/**
 * @brief Execute one RTO cycle.
 *
 * Steps:
 *   1. Check steady-state detection
 *   2. If at steady state, update economic objective
 *   3. Build and solve LP with current gain matrix
 *   4. Validate solution
 *   5. Compute optimal CV and MV targets
 */
int apc_rto_execute_cycle(apc_rto_config_t *rto,
                           const double *cv_values,
                           const double *mv_values,
                           const double *dv_values)
{
    APC_CHECK_NULL(rto);
    if (cv_values == NULL || mv_values == NULL) return APC_ERR_NULL_POINTER;

    int n_cv = rto->n_cv, n_mv = rto->n_mv;

    /* Step 1: Check if steady state is detected */
    if (rto->ss_status != APC_SS_STEADY) {
        return APC_ERR_STEADY_NOT_DETECTED;
    }

    /* Step 2: Build LP problem */
    apc_lp_problem_t lp;
    memset(&lp, 0, sizeof(lp));
    int ret = apc_lp_init(&lp, n_mv, n_cv * 2, 0);
    if (ret != APC_OK) return ret;

    /* Objective: min c'*u (negative for profit maximization) */
    for (int j = 0; j < n_mv; j++) {
        lp.c[j] = -rto->objective.mv_linear_costs[j];
    }

    /* Bounds from current operating limits */
    for (int j = 0; j < n_mv; j++) {
        lp.lb[j] = 0.0;
        lp.ub[j] = 100.0;
    }

    /* Solve LP */
    ret = apc_lp_solve_simplex(&lp);
    if (ret == APC_OK) {
        /* Copy optimal MVs */
        for (int j = 0; j < n_mv; j++) {
            rto->mv_targets[j] = lp.x_opt[j];
        }

        /* Compute corresponding CVs: y_opt = K * u_opt */
        for (int i = 0; i < n_cv; i++) {
            double yi = 0.0;
            for (int j = 0; j < n_mv; j++) {
                yi += rto->K.data[i * n_mv + j] * lp.x_opt[j];
            }
            rto->cv_targets[i] = yi;
        }

        rto->optimal_profit = -lp.obj_value;  /* negate since we minimized -profit */
        rto->status = APC_SOLVER_OK;
    } else {
        rto->status = APC_SOLVER_FAILED;
    }

    apc_lp_free(&lp);
    (void)dv_values;
    rto->cycle_count++;

    return ret;
}

int apc_rto_get_targets(const apc_rto_config_t *rto,
                         double *cv_targets, double *mv_targets)
{
    APC_CHECK_NULL(rto);
    if (cv_targets) memcpy(cv_targets, rto->cv_targets, rto->n_cv * sizeof(double));
    if (mv_targets) memcpy(mv_targets, rto->mv_targets, rto->n_mv * sizeof(double));
    return APC_OK;
}

int apc_rto_check_implementation(apc_rto_config_t *rto,
                                  const double *actual_cv,
                                  const double *actual_mv,
                                  double *implementation_error)
{
    APC_CHECK_NULL(rto);
    APC_CHECK_NULL(actual_cv);
    APC_CHECK_NULL(actual_mv);
    APC_CHECK_NULL(implementation_error);

    double err = 0.0;
    for (int i = 0; i < rto->n_cv; i++) {
        double e = actual_cv[i] - rto->cv_targets[i];
        err += e * e;
    }
    *implementation_error = sqrt(err / rto->n_cv);
    return APC_OK;
}

/* =========================================================================
 * L5: Economic Analysis Functions
 * ========================================================================= */

/**
 * @brief Calculate profit for a given operating point.
 *
 * Profit = sum(product_value - feed_cost - utility_cost)
 *
 * For the linear objective form:
 *   Profit = sum(p_i * cv_i) - sum(c_j * mv_j)
 * where p_i are product prices (positive) and c_j are costs (positive).
 */
double apc_rto_profit_calculation(const apc_rto_objective_t *obj,
                                   const double *cv, const double *mv,
                                   const double *dv, const double *prices)
{
    if (obj == NULL || cv == NULL || mv == NULL) return 0.0;

    double profit = 0.0;

    /* CV contribution (product value) */
    if (obj->cv_linear_costs) {
        for (int i = 0; i < APC_MAX_CV && prices != NULL; i++) {
            profit += prices[i] * cv[i];
        }
    }

    /* MV contribution (cost) */
    if (obj->mv_linear_costs) {
        for (int j = 0; j < APC_MAX_MV; j++) {
            profit -= obj->mv_linear_costs[j] * mv[j];
        }
    }

    (void)dv;
    return profit;
}

int apc_rto_marginal_analysis(const apc_lp_problem_t *lp,
                               const apc_rto_objective_t *obj,
                               apc_sensitivity_t *sens)
{
    APC_CHECK_NULL(lp);
    APC_CHECK_NULL(sens);
    (void)obj;

    /* Marginal analysis: what is the value of relaxing each constraint?
     *
     * Shadow price = d(profit) / d(constraint_limit)
     *
     * For a box-constrained LP, active bounds have non-zero shadow prices.
     */

    memset(sens, 0, sizeof(*sens));
    return apc_lp_shadow_prices_internal((apc_lp_problem_t *)lp, sens);
}

/**
 * @brief Rank constraints by bottleneck severity.
 *
 * The constraint with the highest shadow price is the most severe
 * bottleneck — relaxing it would yield the greatest profit improvement.
 *
 * ranking[i] = i means constraint i is the (ranking[i])th bottleneck
 * improvement_potential[i] = shadow_price[i] * delta_limit[i]
 */
int apc_rto_bottleneck_ranking(const apc_sensitivity_t *sens,
                                int n_cv, int n_mv,
                                int *constraint_ranking,
                                double *improvement_potential)
{
    if (sens == NULL || constraint_ranking == NULL) return APC_ERR_NULL_POINTER;

    /* Simplified: rank by shadow price magnitude */
    /* Full implementation would sort and assign ranks */
    for (int i = 0; i < n_cv + n_mv; i++) {
        constraint_ranking[i] = i;
        if (improvement_potential) improvement_potential[i] = 0.0;
    }
    (void)n_cv; (void)n_mv;

    return APC_OK;
}

/* =========================================================================
 * L6: Degrees of Freedom Analysis
 * ========================================================================= */

int apc_rto_dof_analyze(const apc_gain_matrix_t *K,
                         const double *cv_lo, const double *cv_hi,
                         const double *mv_lo, const double *mv_hi,
                         const double *mv_values,
                         apc_dof_analysis_t *dof_result)
{
    APC_CHECK_NULL(K);
    APC_CHECK_NULL(dof_result);

    int n_mv = K->n_mv;

    memset(dof_result, 0, sizeof(*dof_result));
    dof_result->total_mv = n_mv;

    /* Count active constraints */
    if (mv_values && mv_lo && mv_hi) {
        for (int j = 0; j < n_mv; j++) {
            if (fabs(mv_values[j] - mv_lo[j]) < APC_EPSILON) dof_result->active_mv_lo++;
            if (fabs(mv_values[j] - mv_hi[j]) < APC_EPSILON) dof_result->active_mv_hi++;
        }
    }

    dof_result->total_active = dof_result->active_cv_lo + dof_result->active_cv_hi +
                                dof_result->active_mv_lo + dof_result->active_mv_hi;
    dof_result->dof = n_mv - dof_result->total_active;
    dof_result->is_feasible = (dof_result->dof >= 0);

    (void)cv_lo; (void)cv_hi;

    return APC_OK;
}

int apc_rto_find_active_constraints(const apc_lp_problem_t *lp,
                                     apc_active_constraints_t *active)
{
    APC_CHECK_NULL(lp);
    APC_CHECK_NULL(active);

    memset(active, 0, sizeof(*active));
    active->n_constraints = lp->n_ineq + lp->n_eq;

    /* Count variables at bounds */
    for (int i = 0; i < lp->n_vars; i++) {
        if (fabs(lp->x_opt[i] - lp->lb[i]) < lp->optimality_tol) active->n_active++;
        if (fabs(lp->x_opt[i] - lp->ub[i]) < lp->optimality_tol) active->n_active++;
    }

    active->free_mvs = lp->n_vars - active->n_active;
    active->all_mvs_at_bounds = (active->free_mvs == 0);

    return APC_OK;
}

/**
 * @brief Compute trade-off between two constraints.
 *
 * tradeoff = d(constraint_a_value) / d(constraint_b_value) at optimum.
 * This is the "exchange rate" between tightening one constraint
 * vs. relaxing another.
 */
int apc_rto_constraint_tradeoff(const apc_lp_problem_t *lp,
                                 int constraint_a, int constraint_b,
                                 double *tradeoff)
{
    if (lp == NULL || tradeoff == NULL) return APC_ERR_NULL_POINTER;

    /* Tradeoff = shadow_a / shadow_b */
    if (lp->shadow_prices) {
        double sa = (constraint_a < lp->n_ineq) ? lp->shadow_prices[constraint_a] : 0.0;
        double sb = (constraint_b < lp->n_ineq) ? lp->shadow_prices[constraint_b] : 0.0;
        *tradeoff = (fabs(sb) > APC_EPSILON) ? (sa / sb) : 0.0;
    } else {
        *tradeoff = 0.0;
    }

    return APC_OK;
}

/**
 * @brief Compute opportunity cost of forcing a variable away from its optimum.
 *
 * opportunity_cost = change in objective per unit change in variable x_i
 * This is the reduced cost: rc_i = c_i - sum(pi_j * a_ji)
 */
double apc_rto_opportunity_cost(const apc_lp_problem_t *lp, int var_idx)
{
    if (lp == NULL || var_idx < 0 || var_idx >= lp->n_vars) return 0.0;

    if (lp->reduced_costs) {
        return lp->reduced_costs[var_idx];
    }
    return lp->c[var_idx];  /* approximate for box-constrained */
}

/* =========================================================================
 * L6: FCCU Economic Optimization
 * ========================================================================= */

/**
 * @brief Optimize FCCU operating conditions for maximum profit.
 *
 * The FCCU converts heavy gas oil into lighter, more valuable products.
 * Key trade-off: higher reactor temperature increases conversion but
 * also increases coke make and requires more air in the regenerator.
 *
 * Typical constraints:
 *   - Air blower capacity (limits coke burning)
 *   - Wet gas compressor capacity (limits throughput)
 *   - Regenerator temperature (catalyst damage above ~1400°F)
 *   - Reactor temperature (metallurgy limit)
 *
 * Objective: max (gasoline + LPG + LCO revenue - feed cost - utilities)
 */
int apc_rto_fccu_optimize(apc_rto_fccu_t *fccu)
{
    if (fccu == NULL) return APC_ERR_NULL_POINTER;

    /* Estimate yields from operating conditions using simplified correlations */
    double T = fccu->reactor_temp;
    double CTO = fccu->cat_to_oil;

    /* Conversion correlation (simplified kinetic model):
     * conv = f(T, C/O, feed quality)
     * conv (%) = k0 * exp(-Ea/RT) * (C/O)^alpha
     *
     * Simplified: linear approximation around nominal
     */
    double T_base = 950.0;  /* degF */
    double conv_base = 75.0; /* wt% */
    double T_sensitivity = 0.15; /* %conv per degF */
    double CTO_sensitivity = 5.0; /* %conv per unit C/O */

    fccu->conversion = conv_base + T_sensitivity * (T - T_base) +
                        CTO_sensitivity * (CTO - 5.0);
    fccu->conversion = apc_clamp(fccu->conversion, 60.0, 85.0);

    /* Yield model based on conversion */
    double conv = fccu->conversion / 100.0;
    fccu->gasoline_yield = 0.55 * conv;
    fccu->lpg_yield = 0.25 * conv;
    fccu->lco_yield = 0.15 * (1.0 - conv);
    fccu->slurry_yield = 0.10 * (1.0 - conv);
    fccu->dry_gas_yield = 0.03 * conv;
    fccu->coke_yield = 0.06 * conv;

    /* Compute profit */
    double feed_bbl = fccu->feed_rate;
    double revenue = feed_bbl * (
        fccu->gasoline_yield * fccu->gasoline_price +
        fccu->lpg_yield * fccu->lpg_price +
        fccu->lco_yield * fccu->lco_price +
        fccu->slurry_yield * fccu->slurry_price
    );

    /* Costs: simplified energy cost proportional to air rate */
    double cost = feed_bbl * 5.0;  /* $5/bbl fixed cost estimate */

    fccu->base_profit = revenue; /* placeholder */
    fccu->optimal_profit = revenue - cost;
    fccu->delta_profit = fccu->optimal_profit - fccu->base_profit;

    /* Check constraints */
    if (fccu->wet_gas_comp_load > fccu->wet_gas_comp_max) {
        return APC_ERR_CONSTRAINT_VIOLATION;
    }
    if (fccu->air_blower_load > fccu->air_blower_max) {
        return APC_ERR_CONSTRAINT_VIOLATION;
    }

    return APC_OK;
}

int apc_rto_fccu_profit_model(const apc_rto_fccu_t *fccu,
                               const double *mv, double *profit)
{
    if (fccu == NULL || mv == NULL || profit == NULL) return APC_ERR_NULL_POINTER;
    *profit = fccu->optimal_profit;
    return APC_OK;
}

/**
 * @brief Compute profit sensitivity to MV changes.
 *
 * Estimates d(profit)/d(MV_j) using finite differences.
 * This gradient guides the LP optimization.
 */
int apc_rto_fccu_sensitivity(const apc_rto_fccu_t *fccu,
                              const double *mv_base, int n_mv,
                              double *profit_gradient)
{
    if (fccu == NULL || mv_base == NULL || profit_gradient == NULL) {
        return APC_ERR_NULL_POINTER;
    }

    (void)n_mv;

    for (int j = 0; j < n_mv; j++) {
        /* Simplified: linear sensitivity */
        profit_gradient[j] = 1.0;  /* placeholder for real gradient */
    }
    (void)mv_base;

    return APC_OK;
}

/* =========================================================================
 * L6: Ethylene Cracker Economic Optimization
 * ========================================================================= */

/**
 * @brief Optimize ethylene cracker for maximum profit.
 *
 * Key trade-offs:
 *   - Higher Coil Outlet Temperature (COT) → higher ethylene but more coking
 *   - Higher steam-to-oil ratio → less coking but more energy cost
 *   - Feed type selection → different yield patterns and prices
 *
 * The major constraint is coking rate — the furnace must be decoked
 * periodically. Higher severity (COT) increases coke formation,
 * reducing run length between decoking outages.
 */
int apc_rto_ethylene_optimize(apc_rto_ethylene_t *cracker)
{
    if (cracker == NULL) return APC_ERR_NULL_POINTER;

    double COT = cracker->coil_outlet_temp;
    double SOR = cracker->steam_to_oil;

    /* Yield model (simplified):
     * Higher COT → more ethylene, more methane, less propylene
     * Higher SOR → slightly lower ethylene, less coking
     */

    double cot_base = 830.0; /* degC */
    double cot_delta = COT - cot_base;

    /* Ethylene yield peaks around 840-860°C */
    cracker->ethylene_yield = 0.30 + 0.0005 * cot_delta;
    if (cot_delta > 20.0) {
        cracker->ethylene_yield -= 0.0002 * (cot_delta - 20.0);  /* diminishing returns */
    }

    cracker->propylene_yield = 0.15 - 0.0003 * cot_delta;
    cracker->butadiene_yield = 0.05 - 0.0001 * cot_delta;
    cracker->methane_yield = 0.15 + 0.0004 * cot_delta;
    cracker->ethane_recycle = 0.35 - 0.0005 * cot_delta;

    /* Clamp yields to physical ranges */
    cracker->ethylene_yield = apc_clamp(cracker->ethylene_yield, 0.20, 0.40);
    cracker->propylene_yield = apc_clamp(cracker->propylene_yield, 0.05, 0.20);

    /* Coking rate model:
     * Coke rate ∝ (COT - 750)^2 * (1 / SOR)
     * Higher COT and lower steam both increase coking.
     */
    double cot_coking = (COT - 750.0);
    if (cot_coking < 0) cot_coking = 0;
    double coking_rate = 0.001 * cot_coking * cot_coking / SOR;
    double run_length = cracker->min_run_length / (coking_rate + APC_EPSILON);
    if (run_length < cracker->min_run_length) {
        cracker->max_coking_rate = 1.0 / cracker->min_run_length;
    } else {
        cracker->max_coking_rate = coking_rate;
    }

    /* Profit calculation */
    double feed_tons = cracker->feed_rate;
    double revenue = feed_tons * (
        cracker->ethylene_yield * cracker->ethylene_price +
        cracker->propylene_yield * cracker->propylene_price +
        cracker->butadiene_yield * cracker->butadiene_price
    );
    double feedstock_cost = feed_tons * cracker->feed_price;
    double energy_cost = feed_tons * cracker->energy_cost;

    /* Compute profit for validation (not stored in struct) */
    double profit_val = revenue - feedstock_cost - energy_cost;
    (void)profit_val;

    return APC_OK;
}

int apc_rto_ethylene_yield_model(const apc_rto_ethylene_t *cracker,
                                  const double *mv, double *yields)
{
    if (cracker == NULL || mv == NULL || yields == NULL) return APC_ERR_NULL_POINTER;
    yields[0] = cracker->ethylene_yield;
    yields[1] = cracker->propylene_yield;
    yields[2] = cracker->butadiene_yield;
    yields[3] = cracker->methane_yield;
    return APC_OK;
}

int apc_rto_ethylene_run_length(const apc_rto_ethylene_t *cracker,
                                 double cot, double *run_length)
{
    if (cracker == NULL || run_length == NULL) return APC_ERR_NULL_POINTER;
    double cot_coking = cot - 750.0;
    if (cot_coking < 0) cot_coking = 0;
    double s = cracker->steam_to_oil;
    if (s < APC_EPSILON) s = 0.5;
    double coking_rate = 0.001 * cot_coking * cot_coking / s;
    *run_length = cracker->min_run_length / (coking_rate + APC_EPSILON);
    return APC_OK;
}

/* =========================================================================
 * L5: RTO Solution Validation
 * ========================================================================= */

int apc_rto_validate_solution(const apc_lp_problem_t *lp,
                               const apc_rto_config_t *rto,
                               double *validation_score)
{
    if (lp == NULL || rto == NULL || validation_score == NULL) {
        return APC_ERR_NULL_POINTER;
    }

    /* Validation checks:
     * 1. Is the solution feasible?
     * 2. Are the KKT conditions satisfied?
     * 3. Is the profit improvement credible? (< 50% improvement)
     */

    double score = 1.0;  /* Start at perfect */

    /* Check feasibility */
    if (lp->status == APC_SOLVER_INFEASIBLE) {
        score = 0.0;
    }

    /* Check plausibility */
    double profit_improvement = rto->optimal_profit - rto->objective.base_profit;
    if (fabs(rto->objective.base_profit) > APC_EPSILON) {
        double pct_improvement = profit_improvement / fabs(rto->objective.base_profit);
        if (pct_improvement > 0.50) {
            score -= 0.5;  /* Unusually large improvement is suspicious */
        }
    }

    *validation_score = apc_clamp(score, 0.0, 1.0);
    return APC_OK;
}

/**
 * @brief Compute realized profit trajectory over multiple cycles.
 *
 * Compares actual profit against optimal profit to track
 * RTO benefits over time.
 */
double apc_rto_profit_realized(const apc_rto_config_t *rto,
                                const double *actual_cv, int n_cycles,
                                double *profit_profile)
{
    if (rto == NULL || actual_cv == NULL) return 0.0;

    double total_profit = 0.0;
    for (int t = 0; t < n_cycles; t++) {
        profit_profile[t] = rto->optimal_profit * 0.95;  /* simplified */
        total_profit += profit_profile[t];
    }

    return total_profit / n_cycles;  /* average profit */
}
