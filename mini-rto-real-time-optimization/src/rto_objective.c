/**
 * @file rto_objective.c
 * @brief Economic Objective Function Implementation for RTO
 *
 * Implementation of linear, quadratic, and general economic objective
 * function evaluation, gradient computation, and economic analysis.
 *
 * Knowledge Coverage: L1-L5 (see rto_objective.h)
 */

#include "rto_objective.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * Initialization
 * ========================================================================== */

void rto_econ_data_init(RtoEconomicData *econ)
{
    if (!econ) return;
    memset(econ, 0, sizeof(*econ));
    econ->product_price      = 500.0;   /* $/ton for typical petrochemical */
    econ->feed_cost          = 300.0;   /* $/ton feedstock */
    econ->energy_cost        = 50.0;    /* $/MWh */
    econ->utility_cost       = 10.0;    /* $/ton steam equivalent */
    econ->catalyst_cost      = 5.0;     /* $/hr */
    econ->waste_disposal_cost = 2.0;    /* $/ton */
    econ->emissions_cost     = 0.0;     /* $/ton CO2 */
    econ->quality_penalty    = 0.0;     /* no penalty by default */
    econ->operating_cost_fixed = 100.0; /* $/hr */
    econ->discount_rate      = 0.10;    /* 10% */
    econ->tax_rate           = 0.25;    /* 25% */
    econ->is_maximization    = 1;
}

void rto_objective_init(RtoObjective *obj, RtoObjectiveType type,
                         int n_vars, int max_linear, int max_quadratic)
{
    if (!obj) return;
    memset(obj, 0, sizeof(*obj));
    obj->type = type;
    obj->n_vars = n_vars;

    {
        int lin_cap = max_linear;
        if (n_vars > lin_cap) lin_cap = n_vars;
        if (lin_cap > 0) {
            obj->linear_terms = (RtoLinearTerm *)calloc((size_t)lin_cap,
                                                         sizeof(RtoLinearTerm));
            obj->n_linear_terms = 0;
        }
    }
    /* Quadratic terms capacity: use max of caller-specified and n_vars^2 */
    {
        int quad_cap = max_quadratic;
        if (n_vars > 0 && n_vars * n_vars > quad_cap) quad_cap = n_vars * n_vars;
        if (quad_cap > 0) {
            obj->quadratic_terms = (RtoQuadraticTerm *)calloc((size_t)quad_cap,
                                                               sizeof(RtoQuadraticTerm));
            obj->n_quadratic_terms = 0;
        }
    }
    /* Allocate workspace buffers */
    if (n_vars > 0) {
        obj->gradient_buffer = (double *)calloc((size_t)n_vars, sizeof(double));
        obj->hessian_buffer  = (double *)calloc((size_t)(n_vars * n_vars),
                                                 sizeof(double));
    }
}

void rto_objective_free(RtoObjective *obj)
{
    if (!obj) return;
    free(obj->linear_terms);
    free(obj->quadratic_terms);
    free(obj->gradient_buffer);
    free(obj->hessian_buffer);
    obj->linear_terms = NULL;
    obj->quadratic_terms = NULL;
    obj->gradient_buffer = NULL;
    obj->hessian_buffer = NULL;
}

int rto_objective_add_linear(RtoObjective *obj, int var_index,
                              double coefficient, const char *description)
{
    if (!obj || !obj->linear_terms) return -1;
    if (obj->n_linear_terms >= obj->n_vars * 2) return -1; /* heuristic cap */

    RtoLinearTerm *term = &obj->linear_terms[obj->n_linear_terms];
    term->var_index = var_index;
    term->coefficient = coefficient;
    if (description) {
        strncpy(term->description, description, sizeof(term->description) - 1);
        term->description[sizeof(term->description) - 1] = '\0';
    }
    obj->n_linear_terms++;
    return 0;
}

int rto_objective_add_quadratic(RtoObjective *obj, int var_i, int var_j,
                                 double coefficient)
{
    if (!obj || !obj->quadratic_terms) return -1;
    if (obj->n_quadratic_terms >= obj->n_vars * obj->n_vars) return -1;

    RtoQuadraticTerm *term = &obj->quadratic_terms[obj->n_quadratic_terms];
    term->var_i = var_i;
    term->var_j = var_j;
    term->coefficient = coefficient;
    obj->n_quadratic_terms++;
    return 0;
}

/* ==========================================================================
 * L5: Objective Function Evaluation
 * ========================================================================== */

double rto_eval_linear_objective(const RtoObjective *obj, const double *x)
{
    double total;
    int i;

    if (!obj || !x) return 0.0;

    total = obj->constant;
    for (i = 0; i < obj->n_linear_terms; i++) {
        int idx = obj->linear_terms[i].var_index;
        double coeff = obj->linear_terms[i].coefficient;
        total += coeff * x[idx];
    }
    return total;
}

double rto_eval_quadratic_objective(const RtoObjective *obj, const double *x)
{
    double linear_part, quadratic_part;
    int i;

    if (!obj || !x) return 0.0;

    linear_part = obj->constant;
    for (i = 0; i < obj->n_linear_terms; i++) {
        int idx = obj->linear_terms[i].var_index;
        linear_part += obj->linear_terms[i].coefficient * x[idx];
    }

    quadratic_part = 0.0;
    for (i = 0; i < obj->n_quadratic_terms; i++) {
        int vi = obj->quadratic_terms[i].var_i;
        int vj = obj->quadratic_terms[i].var_j;
        double coeff = obj->quadratic_terms[i].coefficient;
        /* Each off-diagonal quadratic term represents one entry H[vi][vj].
         * Since the QP form is 0.5·xᵀHx and H is symmetric (H[vi][vj]=H[vj][vi]=coeff),
         * the total contribution from this pair is coeff·x[vi]·x[vj].
         * We accumulate into quadratic_part then multiply by 0.5.
         * For off-diagonal terms, add twice so that 0.5·(2·coeff·x_i·x_j) = coeff·x_i·x_j. */
        quadratic_part += coeff * x[vi] * x[vj];
        if (vi != vj) {
            quadratic_part += coeff * x[vi] * x[vj];
        }
    }

    return linear_part + 0.5 * quadratic_part;
}

double rto_eval_objective(const RtoObjective *obj, const double *x)
{
    if (!obj) return 0.0;
    /* Dispatch based on type */
    switch (obj->type) {
    case RTO_OBJ_PROFIT:
    case RTO_OBJ_COST:
    case RTO_OBJ_MARGIN:
        if (obj->n_quadratic_terms > 0) {
            return rto_eval_quadratic_objective(obj, x);
        }
        return rto_eval_linear_objective(obj, x);
    case RTO_OBJ_ENERGY:
    case RTO_OBJ_YIELD:
    case RTO_OBJ_UTILITY_COST:
        return rto_eval_linear_objective(obj, x);
    default:
        return rto_eval_linear_objective(obj, x);
    }
}

/* ==========================================================================
 * L5: Gradient Computation
 * ========================================================================== */

void rto_eval_gradient(const RtoObjective *obj, const double *x,
                        double *grad)
{
    int i;

    if (!obj || !grad) return;

    /* Initialize gradient with zero */
    memset(grad, 0, (size_t)(obj->n_vars) * sizeof(double));

    /* Linear part: ∇(cᵀx) = c */
    for (i = 0; i < obj->n_linear_terms; i++) {
        int idx = obj->linear_terms[i].var_index;
        grad[idx] += obj->linear_terms[i].coefficient;
    }

    /* Quadratic part: ∇(0.5·xᵀHx) = H·x */
    if (x) {
        for (i = 0; i < obj->n_quadratic_terms; i++) {
            int vi = obj->quadratic_terms[i].var_i;
            int vj = obj->quadratic_terms[i].var_j;
            double coeff = obj->quadratic_terms[i].coefficient;

            /* For symmetric Hessian: H_ij contribution to grad[i] */
            grad[vi] += coeff * x[vj];
            /* If off-diagonal, also contribute to grad[j] */
            if (vi != vj) {
                grad[vj] += coeff * x[vi];
            }
        }
    }
}

void rto_get_hessian(const RtoObjective *obj, double *hess)
{
    int i, n;

    if (!obj || !hess) return;

    n = obj->n_vars;
    memset(hess, 0, (size_t)(n * n) * sizeof(double));

    for (i = 0; i < obj->n_quadratic_terms; i++) {
        int vi = obj->quadratic_terms[i].var_i;
        int vj = obj->quadratic_terms[i].var_j;
        double coeff = obj->quadratic_terms[i].coefficient;

        /* Symmetric: H[vi][vj] = H[vj][vi] = coeff */
        hess[vi * n + vj] += coeff;
        if (vi != vj) {
            hess[vj * n + vi] += coeff;
        }
    }
}

/* ==========================================================================
 * L5: Economic Analysis
 * ========================================================================== */

double rto_marginal_profit(const RtoObjective *obj, const double *x,
                            int var_index)
{
    double *grad;
    double mp;

    if (!obj || !x || var_index < 0 || var_index >= obj->n_vars) return 0.0;

    grad = (double *)calloc((size_t)(obj->n_vars), sizeof(double));
    if (!grad) return 0.0;

    rto_eval_gradient(obj, x, grad);
    mp = grad[var_index];
    free(grad);

    /* For maximization, marginal profit is positive gradient.
     * For minimization, marginal profit = -gradient (cost reduction). */
    return obj->econ_data.is_maximization ? mp : -mp;
}

double rto_breakeven(const RtoObjective *obj, const double *x,
                      int var_index)
{
    double *grad;
    double hess_ii;
    double mp, be;
    int n;

    if (!obj || !x || var_index < 0 || var_index >= obj->n_vars) return 0.0;
    n = obj->n_vars;

    /* Only meaningful for QP */
    if (obj->n_quadratic_terms == 0) return INFINITY;

    grad = (double *)calloc((size_t)n, sizeof(double));
    if (!grad) return 0.0;

    rto_eval_gradient(obj, x, grad);

    /* Find diagonal Hessian element H[i][i] */
    hess_ii = 0.0;
    int i;
    for (i = 0; i < obj->n_quadratic_terms; i++) {
        if (obj->quadratic_terms[i].var_i == var_index &&
            obj->quadratic_terms[i].var_j == var_index) {
            hess_ii += obj->quadratic_terms[i].coefficient;
        }
    }

    /* Solve: c_i + Σ_j H_ij·x_j = 0 for x_i
     * grad[i] = c_i + Σ_j H_ij·x_j
     * grad[i] + H_ii·(x_i_new - x_i_current) = 0
     * x_i_new = x_i_current - grad[i] / H_ii */
    if (fabs(hess_ii) < 1e-15) {
        free(grad);
        /* No quadratic term → no finite breakeven */
        return INFINITY;
    }

    mp = grad[var_index];
    be = x[var_index] - mp / hess_ii;
    free(grad);
    return be;
}

double rto_constraint_economic_value(double shadow_price,
                                      double relaxation_amount)
{
    return shadow_price * relaxation_amount;
}

double rto_improvement(const RtoObjective *obj, const double *x_current,
                        const double *x_proposed)
{
    double J_current, J_proposed;
    if (!obj || !x_current || !x_proposed) return 0.0;

    J_current  = rto_eval_objective(obj, x_current);
    J_proposed = rto_eval_objective(obj, x_proposed);

    return J_proposed - J_current;
}

double rto_eval_multi_objective(const RtoMultiObjectiveComponent *components,
                                 int n_components,
                                 double (*eval_funcs[])(const double*),
                                 const double *x)
{
    double total = 0.0;
    int i;

    if (!components || !eval_funcs || !x || n_components <= 0) return 0.0;

    for (i = 0; i < n_components; i++) {
        if (eval_funcs[i]) {
            double val = eval_funcs[i](x);
            total += components[i].weight * val;
        }
    }
    return total;
}

/* ==========================================================================
 * Financial Analysis
 * ========================================================================== */

double rto_npv_benefit(double capex, double annual_benefit, double discount_rate,
                        int years)
{
    double npv;
    int t;

    if (years <= 0) return -capex;

    npv = -capex;
    for (t = 1; t <= years; t++) {
        npv += annual_benefit / pow(1.0 + discount_rate, (double)t);
    }
    return npv;
}

double rto_payback_period(double capex, double annual_benefit,
                           double discount_rate)
{
    double cumulative;
    int t;

    if (annual_benefit <= 0.0 || capex <= 0.0) return INFINITY;

    cumulative = 0.0;
    for (t = 1; t <= 100; t++) {
        cumulative += annual_benefit / pow(1.0 + discount_rate, (double)t);
        if (cumulative >= capex) {
            /* Linear interpolation for fractional year */
            double prev = cumulative - annual_benefit / pow(1.0 + discount_rate, (double)t);
            return (double)(t - 1) + (capex - prev) /
                   (annual_benefit / pow(1.0 + discount_rate, (double)t));
        }
    }
    return INFINITY; /* never pays back within 100 years */
}

/* ==========================================================================
 * Name Functions
 * ========================================================================== */

const char *rto_objective_type_name(RtoObjectiveType type)
{
    switch (type) {
    case RTO_OBJ_PROFIT:         return "PROFIT_MAXIMIZE";
    case RTO_OBJ_COST:           return "COST_MINIMIZE";
    case RTO_OBJ_MARGIN:         return "MARGIN_MAXIMIZE";
    case RTO_OBJ_ENERGY:         return "ENERGY_MINIMIZE";
    case RTO_OBJ_YIELD:          return "YIELD_MAXIMIZE";
    case RTO_OBJ_QUALITY_COST:   return "QUALITY_COST";
    case RTO_OBJ_EMISSIONS:      return "EMISSIONS_MINIMIZE";
    case RTO_OBJ_MULTI_WEIGHTED: return "MULTI_WEIGHTED";
    case RTO_OBJ_LEXICOGRAPHIC:  return "LEXICOGRAPHIC";
    case RTO_OBJ_UTILITY_COST:   return "UTILITY_COST_MINIMIZE";
    default:                     return "UNKNOWN";
    }
}
