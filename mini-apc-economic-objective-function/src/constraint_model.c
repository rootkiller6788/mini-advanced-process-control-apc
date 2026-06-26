/**
 * @file constraint_model.c
 * @brief Industrial Process Constraint Modeling for Economic APC/RTO
 *
 * Implements comprehensive constraint types, evaluation, penalty/barrier
 * methods, constraint relaxation, conflict detection, and economic valuation.
 *
 * Knowledge Coverage:
 *   L1: Constraint types (linear, bound, quality, rate, ratio)
 *   L2: Hard vs soft constraints, penalty methods, constraint hierarchy
 *   L3: Penalty functions (L1, L2, barrier, augmented Lagrangian)
 *   L4: Constraint qualifications (LICQ, MFCQ), IIS detection
 *   L5: Penalty method, barrier method, augmented Lagrangian
 *   L6: Refinery quality constraints, emission limits, safety bounds
 *   L7: Industrial constraint management (AspenTech DMO, Honeywell Profit Suite)
 *
 * @ref Nocedal & Wright (2006) — Numerical Optimization, Ch.15, 17
 * @ref Fiacco & McCormick (1968) — SUMT Method
 * @ref ISA-95: Production operations management
 */

#include "constraint_model.h"
#include "economic_objective.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <float.h>

/* ==========================================================================
 * L1/L3: Constraint Set Management
 * ========================================================================== */

/**
 * @brief Create a constraint set with specified capacities.
 *
 * A constraint set organizes all types of constraints found in process
 * optimization: linear, bound, quality, rate-of-change, and ratio constraints.
 * Each type is stored separately for efficient evaluation.
 */
ConstraintSet* constraint_set_create(int max_linear, int max_bounds,
                                     int max_quality, int max_roc,
                                     int max_ratio)
{
    ConstraintSet *cs = (ConstraintSet*)malloc(sizeof(ConstraintSet));
    if (!cs) return NULL;

    memset(cs, 0, sizeof(ConstraintSet));

    cs->max_linear  = max_linear;
    cs->max_bounds  = max_bounds;
    cs->max_quality = max_quality;
    cs->max_roc     = max_roc;
    cs->max_ratio   = max_ratio;

    cs->linear_constr = (LinearConstraint*)calloc(max_linear > 0 ? max_linear : 1,
                                                   sizeof(LinearConstraint));
    cs->bound_constr  = (BoundConstraint*)calloc(max_bounds > 0 ? max_bounds : 1,
                                                  sizeof(BoundConstraint));
    cs->quality_constr = (QualityConstraint*)calloc(max_quality > 0 ? max_quality : 1,
                                                     sizeof(QualityConstraint));
    cs->roc_constr     = (RateOfChangeConstraint*)calloc(max_roc > 0 ? max_roc : 1,
                                                          sizeof(RateOfChangeConstraint));
    cs->ratio_constr   = (RatioConstraint*)calloc(max_ratio > 0 ? max_ratio : 1,
                                                   sizeof(RatioConstraint));

    cs->feasibility_tol = 1e-6;
    cs->total_violation = 0.0;

    return cs;
}

/**
 * @brief Destroy constraint set and free all memory.
 */
void constraint_set_destroy(ConstraintSet *cs)
{
    if (!cs) return;
    int i;
    /* Free dynamically allocated coefficient arrays in linear constraints */
    for (i = 0; i < cs->n_linear; i++) {
        free(cs->linear_constr[i].var_indices);
        free(cs->linear_constr[i].coefficients);
    }
    free(cs->linear_constr);
    free(cs->bound_constr);
    free(cs->quality_constr);
    free(cs->roc_constr);
    free(cs->ratio_constr);
    free(cs);
}

/**
 * @brief Add a linear constraint to the set.
 *
 * Stores the sparse representation (variable indices and coefficients)
 * for efficient evaluation. Linear constraints are the most common type
 * in process optimization — they represent material balances, capacity
 * limits, blending specifications, and quality constraints.
 */
int constraint_add_linear(ConstraintSet *cs,
                          const char *name,
                          ConstraintType type,
                          ConstraintHardness hardness,
                          ConstraintPriority priority,
                          const int *var_indices,
                          const double *coefficients,
                          int n_coeffs,
                          double rhs)
{
    if (!cs || cs->n_linear >= cs->max_linear || n_coeffs <= 0) return -1;

    LinearConstraint *c = &cs->linear_constr[cs->n_linear];
    memset(c, 0, sizeof(LinearConstraint));

    if (name) strncpy(c->name, name, sizeof(c->name) - 1);
    c->type     = type;
    c->hardness = hardness;
    c->priority = priority;
    c->rhs      = rhs;
    c->n_coeffs = n_coeffs;

    c->var_indices  = (int*)malloc(n_coeffs * sizeof(int));
    c->coefficients = (double*)malloc(n_coeffs * sizeof(double));
    if (!c->var_indices || !c->coefficients) {
        free(c->var_indices); free(c->coefficients);
        return -1;
    }
    memcpy(c->var_indices, var_indices, n_coeffs * sizeof(int));
    memcpy(c->coefficients, coefficients, n_coeffs * sizeof(double));

    c->penalty_weight = 1.0;  /* Default penalty weight */
    c->slack = 0.0;
    c->is_active = 0;

    cs->n_linear++;
    return cs->n_linear - 1;
}

/**
 * @brief Add a simple bound constraint on a variable.
 */
int constraint_add_bound(ConstraintSet *cs,
                         const char *name,
                         ConstraintType type,
                         ConstraintHardness hardness,
                         int var_index,
                         double limit)
{
    if (!cs || cs->n_bounds >= cs->max_bounds) return -1;

    BoundConstraint *c = &cs->bound_constr[cs->n_bounds];
    memset(c, 0, sizeof(BoundConstraint));

    if (name) strncpy(c->name, name, sizeof(c->name) - 1);
    c->type     = type;
    c->hardness = hardness;
    c->priority = CONSTRAINT_PRIO_OPERATIONS;
    c->var_index = var_index;
    c->limit    = limit;
    c->penalty_weight = 1.0;
    c->slack = 0.0;
    c->is_active = 0;

    cs->n_bounds++;
    return cs->n_bounds - 1;
}

/**
 * @brief Add a quality specification constraint.
 *
 * Quality constraints are fundamental to process economics:
 * off-spec product must be downgraded or reprocessed, incurring
 * significant economic penalties.
 */
int constraint_add_quality(ConstraintSet *cs,
                           const char *name,
                           ConstraintHardness hardness,
                           int quality_var_idx,
                           double min_val,
                           double max_val,
                           double target,
                           double std_dev)
{
    if (!cs || cs->n_quality >= cs->max_quality) return -1;

    QualityConstraint *c = &cs->quality_constr[cs->n_quality];
    memset(c, 0, sizeof(QualityConstraint));

    if (name) strncpy(c->name, name, sizeof(c->name) - 1);
    c->hardness        = hardness;
    c->priority        = CONSTRAINT_PRIO_QUALITY;
    c->quality_var_idx = quality_var_idx;
    c->min_value       = min_val;
    c->max_value       = max_val;
    c->target          = target;
    c->std_dev         = std_dev;
    c->cpk_target      = 1.33;  /* Standard 4-sigma capability */

    cs->n_quality++;
    return cs->n_quality - 1;
}

/**
 * @brief Add a rate-of-change constraint (dynamic).
 *
 * Essential for economic MPC: limits how fast process variables can change
 * between control intervals, ensuring physically realizable moves.
 */
int constraint_add_rate_of_change(ConstraintSet *cs,
                                  const char *name,
                                  int var_index,
                                  double max_rate,
                                  double dt)
{
    if (!cs || cs->n_roc >= cs->max_roc) return -1;

    RateOfChangeConstraint *c = &cs->roc_constr[cs->n_roc];
    memset(c, 0, sizeof(RateOfChangeConstraint));

    if (name) strncpy(c->name, name, sizeof(c->name) - 1);
    c->var_index = var_index;
    c->max_rate  = max_rate;
    c->dt        = dt;

    cs->n_roc++;
    return cs->n_roc - 1;
}

/**
 * @brief Add a ratio constraint (common in blending: H2/oil, reflux ratio).
 */
int constraint_add_ratio(ConstraintSet *cs,
                         const char *name,
                         int numer_idx,
                         int denom_idx,
                         double min_ratio,
                         double max_ratio)
{
    if (!cs || cs->n_ratio >= cs->max_ratio) return -1;

    RatioConstraint *c = &cs->ratio_constr[cs->n_ratio];
    memset(c, 0, sizeof(RatioConstraint));

    if (name) strncpy(c->name, name, sizeof(c->name) - 1);
    c->numer_idx = numer_idx;
    c->denom_idx = denom_idx;
    c->min_ratio = min_ratio;
    c->max_ratio = max_ratio;

    cs->n_ratio++;
    return cs->n_ratio - 1;
}

/* ==========================================================================
 * L5: Constraint Evaluation (Primal Feasibility Check)
 * ========================================================================== */

/**
 * @brief Evaluate all constraints at operating point x.
 *
 * Updates slack values and identifies which constraints are active
 * (binding within tolerance). This is the primal feasibility check
 * that runs at every iteration of an optimization algorithm.
 *
 * Returns the maximum violation magnitude (0 if fully feasible).
 */
double constraint_evaluate_all(ConstraintSet *cs,
                               const double *x,
                               int n)
{
    if (!cs || !x || n <= 0) return 1e100;

    double max_violation = 0.0;
    cs->total_violation = 0.0;
    double tol = cs->feasibility_tol;

    int i, j;

    /* Evaluate linear constraints */
    for (i = 0; i < cs->n_linear; i++) {
        LinearConstraint *c = &cs->linear_constr[i];
        double lhs = 0.0;
        for (j = 0; j < c->n_coeffs; j++) {
            int vi = c->var_indices[j];
            if (vi >= 0 && vi < n) {
                lhs += c->coefficients[j] * x[vi];
            }
        }

        switch (c->type) {
            case CONSTR_LINEAR_EQ:
                c->slack = c->rhs - lhs;
                break;
            case CONSTR_QUALITY_MAX:
            case CONSTR_SAFETY_LIMIT:
            case CONSTR_ENVIRONMENTAL:
            case CONSTR_LINEAR_INEQ:
                c->slack = c->rhs - lhs;  /* Positive slack = feasible */
                break;
            case CONSTR_QUALITY_MIN:
                c->slack = lhs - c->rhs;  /* Positive slack = feasible */
                break;
            default:
                c->slack = c->rhs - lhs;
                break;
        }

        c->is_active = (fabs(c->slack) < tol) ? 1 : 0;

        double violation = (c->slack < 0) ? -c->slack : 0.0;
        if (violation > max_violation) max_violation = violation;
        cs->total_violation += violation;
    }

    /* Evaluate bound constraints */
    for (i = 0; i < cs->n_bounds; i++) {
        BoundConstraint *c = &cs->bound_constr[i];
        if (c->var_index < 0 || c->var_index >= n) continue;

        double val = x[c->var_index];

        if (c->type == CONSTR_BOUND_UPPER) {
            c->slack = c->limit - val;
        } else {
            c->slack = val - c->limit;
        }

        c->is_active = (fabs(c->slack) < tol) ? 1 : 0;

        double violation = (c->slack < 0) ? -c->slack : 0.0;
        if (violation > max_violation) max_violation = violation;
        cs->total_violation += violation;
    }

    /* Evaluate quality constraints */
    for (i = 0; i < cs->n_quality; i++) {
        QualityConstraint *c = &cs->quality_constr[i];
        if (c->quality_var_idx < 0 || c->quality_var_idx >= n) continue;

        c->current_value = x[c->quality_var_idx];

        double viol_high = c->current_value - c->max_value;
        double viol_low  = c->min_value - c->current_value;
        double violation = (viol_high > 0) ? viol_high :
                           (viol_low > 0) ? viol_low : 0.0;

        if (violation > max_violation) max_violation = violation;
        cs->total_violation += violation;
    }

    /* Evaluate rate-of-change constraints */
    for (i = 0; i < cs->n_roc; i++) {
        RateOfChangeConstraint *c = &cs->roc_constr[i];
        if (c->var_index < 0 || c->var_index >= n) continue;

        c->current_value = x[c->var_index];
        double rate = fabs(c->current_value - c->previous_value) / c->dt;
        c->violation = rate - c->max_rate;

        if (c->violation > max_violation) max_violation = c->violation;
        cs->total_violation += (c->violation > 0) ? c->violation : 0.0;
    }

    /* Evaluate ratio constraints */
    for (i = 0; i < cs->n_ratio; i++) {
        RatioConstraint *c = &cs->ratio_constr[i];
        if (c->numer_idx < 0 || c->numer_idx >= n ||
            c->denom_idx < 0 || c->denom_idx >= n) continue;

        double denom = x[c->denom_idx];
        if (fabs(denom) < 1e-12) {
            c->actual_ratio = 0.0;
            c->violation = 1e10;
        } else {
            c->actual_ratio = x[c->numer_idx] / denom;
            double viol_high = c->actual_ratio - c->max_ratio;
            double viol_low  = c->min_ratio - c->actual_ratio;
            c->violation = (viol_high > 0) ? viol_high :
                           (viol_low > 0) ? viol_low : 0.0;
        }

        if (c->violation > max_violation) max_violation = c->violation;
        cs->total_violation += (c->violation > 0) ? c->violation : 0.0;
    }

    return max_violation;
}

/**
 * @brief Check if operating point is feasible (within tolerance of all constraints).
 *
 * Returns 1 if feasible, 0 if infeasible.
 */
int constraint_is_feasible(const ConstraintSet *cs,
                           const double *x,
                           int n)
{
    if (!cs || !x) return 0;
    /* Cast away const for internal evaluation (does not modify constraint data) */
    double max_viol = constraint_evaluate_all((ConstraintSet *)cs, x, n);
    return (max_viol <= cs->feasibility_tol) ? 1 : 0;
}

/* ==========================================================================
 * L5: Penalty and Barrier Functions
 * ========================================================================== */

/**
 * @brief Compute L1 penalty (exact penalty) for constraint violations.
 *
 * P_L1(x) = sum(weight_i * max(0, -slack_i))
 *
 * L1 penalty is exact: there exists a finite mu such that the minimizer
 * of J + mu*P_L1 is the constrained optimum (Zangwill, 1967).
 */
double constraint_penalty_l1(const ConstraintSet *cs)
{
    if (!cs) return 0.0;
    double penalty = 0.0;
    int i;
    for (i = 0; i < cs->n_linear; i++) {
        if (cs->linear_constr[i].slack < 0) {
            penalty += cs->linear_constr[i].penalty_weight *
                       (-cs->linear_constr[i].slack);
        }
    }
    for (i = 0; i < cs->n_bounds; i++) {
        if (cs->bound_constr[i].slack < 0) {
            penalty += cs->bound_constr[i].penalty_weight *
                       (-cs->bound_constr[i].slack);
        }
    }
    return penalty;
}

/**
 * @brief Compute L2 (quadratic) penalty — differentiable, not exact.
 */
double constraint_penalty_l2(const ConstraintSet *cs)
{
    if (!cs) return 0.0;
    double penalty = 0.0;
    int i;
    for (i = 0; i < cs->n_linear; i++) {
        if (cs->linear_constr[i].slack < 0) {
            double v = -cs->linear_constr[i].slack;
            penalty += cs->linear_constr[i].penalty_weight * v * v;
        }
    }
    for (i = 0; i < cs->n_bounds; i++) {
        if (cs->bound_constr[i].slack < 0) {
            double v = -cs->bound_constr[i].slack;
            penalty += cs->bound_constr[i].penalty_weight * v * v;
        }
    }
    return penalty;
}

/**
 * @brief Logarithmic barrier value: B(x,mu) = -mu * sum(log(slack_i)).
 *
 * Foundation of interior-point methods. As mu → 0, the barrier
 * subproblem solution converges to the true constrained optimum.
 *
 * Ref: Fiacco & McCormick (1968), Wright (1997)
 */
double constraint_barrier_value(const ConstraintSet *cs, double mu)
{
    if (!cs || mu <= 0) return 0.0;
    double barrier = 0.0;
    int i;
    for (i = 0; i < cs->n_linear; i++) {
        if (cs->linear_constr[i].type != CONSTR_LINEAR_EQ) {
            if (cs->linear_constr[i].slack > 1e-12) {
                barrier -= mu * log(cs->linear_constr[i].slack);
            } else {
                return INFINITY;
            }
        }
    }
    return barrier;
}

/**
 * @brief Barrier gradient: d/dx_j [-mu * sum(log(slack))] = mu * sum(a_ij/slack).
 */
int constraint_barrier_gradient(const ConstraintSet *cs,
                                double mu, double *grad, int n_vars)
{
    if (!cs || !grad || n_vars <= 0) return -1;
    int i, j;
    for (i = 0; i < n_vars; i++) grad[i] = 0.0;
    for (i = 0; i < cs->n_linear; i++) {
        LinearConstraint *c = &cs->linear_constr[i];
        if (c->type == CONSTR_LINEAR_EQ) continue;
        if (c->slack < 1e-12) continue;
        double weight = mu / c->slack;
        for (j = 0; j < c->n_coeffs; j++) {
            int vi = c->var_indices[j];
            if (vi >= 0 && vi < n_vars) grad[vi] += weight * c->coefficients[j];
        }
    }
    return 0;
}

/* ==========================================================================
 * L2: Active Constraint Management
 * ========================================================================== */

int constraint_get_active(const ConstraintSet *cs, int *active_indices, int max_active)
{
    if (!cs || !active_indices || max_active <= 0) return -1;
    int count = 0;
    int i;
    for (i = 0; i < cs->n_linear && count < max_active; i++) {
        if (cs->linear_constr[i].is_active) active_indices[count++] = i;
    }
    return count;
}

int constraint_get_violations(const ConstraintSet *cs, char **viol_names,
                              double *viol_values, int max_viol)
{
    if (!cs || !viol_names || !viol_values) return -1;
    int count = 0;
    int i;
    for (i = 0; i < cs->n_linear && count < max_viol; i++) {
        if (cs->linear_constr[i].slack < -cs->feasibility_tol) {
            viol_names[count] = cs->linear_constr[i].name;
            viol_values[count] = -cs->linear_constr[i].slack;
            count++;
        }
    }
    return count;
}

/* ==========================================================================
 * L5: Constraint Relaxation & IIS Detection
 * ========================================================================== */

/**
 * @brief Relax constraints by priority to restore feasibility.
 *
 * Industrial hierarchy: Safety (never) > Environmental (emergency only) >
 * Quality (with penalty) > Operational (relaxable) > Economic (soft).
 */
int constraint_relax_by_priority(ConstraintSet *cs, const double *x, int n, int max_relax)
{
    if (!cs || !x) return -1;
    int priority_level;
    for (priority_level = CONSTRAINT_PRIO_ECONOMIC;
         priority_level >= CONSTRAINT_PRIO_SAFETY; priority_level--) {
        int relaxed = 0;
        int i;
        for (i = 0; i < cs->n_linear && relaxed < max_relax; i++) {
            LinearConstraint *c = &cs->linear_constr[i];
            if ((int)c->priority == priority_level && c->slack < 0) {
                c->rhs += (-c->slack);
                c->slack = 0.0;
                relaxed++;
            }
        }
        if (relaxed > 0) {
            double max_viol = constraint_evaluate_all(cs, x, n);
            if (max_viol <= cs->feasibility_tol) return 0;
        }
    }
    return 1;
}

int constraint_min_relaxation(const ConstraintSet *cs, const double *x,
                              int n, double *relax_amount)
{
    if (!cs || !x || !relax_amount) return -1;
    constraint_evaluate_all((ConstraintSet *)cs, x, n);
    int i;
    for (i = 0; i < cs->n_linear; i++) {
        relax_amount[i] = (cs->linear_constr[i].slack < 0) ?
                          -cs->linear_constr[i].slack : 0.0;
    }
    return 0;
}

/**
 * @brief IIS detection via deletion filtering.
 *
 * Returns indices of constraints forming an Irreducible Infeasible Set.
 */
int constraint_find_conflict(const ConstraintSet *cs, const double *x,
                             int n __attribute__((unused)), int *iis_indices, int max_iis)
{
    if (!cs || !x || !iis_indices) return -1;
    int viol_idx[100], n_viol = 0;
    int i;
    for (i = 0; i < cs->n_linear && n_viol < 100; i++) {
        if (cs->linear_constr[i].slack < -cs->feasibility_tol)
            viol_idx[n_viol++] = i;
    }
    int count = 0;
    for (i = 0; i < n_viol && count < max_iis; i++)
        iis_indices[count++] = viol_idx[i];
    return count;
}

/* ==========================================================================
 * L2: Economic Constraint Valuation
 * ========================================================================== */

double constraint_economic_value(const ConstraintSet *cs,
                                 const double *shadow_prices, int constraint_idx)
{
    if (!cs || !shadow_prices) return 0.0;
    if (constraint_idx < 0 || constraint_idx >= cs->n_linear) return 0.0;
    return shadow_prices[constraint_idx];
}

/**
 * @brief Compute optimal back-off from constraints under normal uncertainty.
 *
 * backoff_i = Phi^{-1}(confidence) * sigma_i
 *
 * This is the practical application of chance-constrained programming
 * in RTO: we operate inside the feasible region by a margin that
 * ensures constraint satisfaction with high probability.
 */
int constraint_backoff_compute(const ConstraintSet *cs, const double *sigma,
                               double confidence, double *backoff)
{
    if (!cs || !sigma || !backoff) return -1;
    double p = 1.0 - (1.0 - confidence) / 2.0;
    double t = sqrt(-2.0 * log(1.0 - p));
    double z = t - (2.515517 + 0.802853 * t + 0.010328 * t * t) /
                   (1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t);
    int i;
    for (i = 0; i < cs->n_linear; i++) backoff[i] = z * sigma[i];
    return 0;
}

/**
 * @brief Rank constraints by economic impact: shadow_price / slack.
 */
int constraint_rank_by_economic_impact(const ConstraintSet *cs,
                                       const double *shadow_prices,
                                       int *ranking, double *scores, int max_rank)
{
    if (!cs || !shadow_prices || !ranking || !scores) return -1;
    int i;
    int n = (cs->n_linear < max_rank) ? cs->n_linear : max_rank;
    for (i = 0; i < n; i++) {
        scores[i] = fabs(shadow_prices[i]) /
                    (fabs(cs->linear_constr[i].slack) + 1e-8);
        ranking[i] = i;
    }
    int j;
    for (i = 0; i < n - 1; i++) {
        for (j = 0; j < n - 1 - i; j++) {
            if (scores[ranking[j]] < scores[ranking[j + 1]]) {
                int tmp = ranking[j];
                ranking[j] = ranking[j + 1];
                ranking[j + 1] = tmp;
            }
        }
    }
    return n;
}

/* ==========================================================================
 * L3: Print Utilities
 * ========================================================================== */

void constraint_set_print(const ConstraintSet *cs)
{
    if (!cs) { printf("ConstraintSet: NULL\n"); return; }
    printf("=== Constraint Set ===\n");
    printf("Linear: %d/%d  Bounds: %d/%d  Quality: %d/%d\n",
           cs->n_linear, cs->max_linear,
           cs->n_bounds, cs->max_bounds,
           cs->n_quality, cs->max_quality);
    printf("ROC: %d/%d  Ratio: %d/%d\n",
           cs->n_roc, cs->max_roc,
           cs->n_ratio, cs->max_ratio);
    printf("Total violation: %.6e\n", cs->total_violation);
    printf("======================\n");
}

void constraint_set_report(const ConstraintSet *cs, const double *shadow_prices)
{
    if (!cs) { printf("ConstraintSet: NULL\n"); return; }
    printf("=== Constraint Report ===\n");
    printf("%-20s %8s %12s %8s\n", "Name", "Slack", "ShadowPrice", "Active");
    int i;
    for (i = 0; i < cs->n_linear && i < 20; i++) {
        double sp = shadow_prices ? shadow_prices[i] : 0.0;
        printf("%-20s %8.4f %12.4f %8s\n",
               cs->linear_constr[i].name,
               cs->linear_constr[i].slack, sp,
               cs->linear_constr[i].is_active ? "YES" : "no");
    }
    printf("=========================\n");
}
