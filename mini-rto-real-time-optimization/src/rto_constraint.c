/**
 * @file rto_constraint.c
 * @brief Constraint Management Implementation for RTO
 *
 * Implements constraint classification, back-off calculation,
 * feasibility restoration, and constraint qualification checks.
 *
 * Knowledge Coverage: L1-L5 (see rto_constraint.h)
 */

#include "rto_constraint.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * Constraint Set Management
 * ========================================================================== */

void rto_constraint_set_init(RtoConstraintSet *set, int capacity)
{
    if (!set) return;
    memset(set, 0, sizeof(*set));
    set->capacity = capacity;
    set->n_constraints = 0;
    set->n_active = 0;
    set->n_violated = 0;
    set->n_backed_off = 0;

    if (capacity > 0) {
        set->constraints = (RtoConstraintSpec *)calloc((size_t)capacity,
                                                         sizeof(RtoConstraintSpec));
    }
}

void rto_constraint_set_free(RtoConstraintSet *set)
{
    if (!set) return;
    free(set->constraints);
    set->constraints = NULL;
    set->capacity = 0;
    set->n_constraints = 0;
}

int rto_constraint_add(RtoConstraintSet *set, const char *name,
                        RtoConstraintCategory cat, RtoConstraintHardness hardness,
                        RtoConstraintType type, int priority,
                        double nominal_limit)
{
    RtoConstraintSpec *con;

    if (!set || !set->constraints || set->n_constraints >= set->capacity) {
        return -1;
    }

    con = &set->constraints[set->n_constraints];
    memset(con, 0, sizeof(*con));

    con->index = set->n_constraints;
    if (name) {
        strncpy(con->name, name, sizeof(con->name) - 1);
        con->name[sizeof(con->name) - 1] = '\0';
    }
    con->category = cat;
    con->hardness = hardness;
    con->type = type;
    con->priority = priority;
    con->nominal_limit = nominal_limit;
    con->back_off = 0.0;
    con->effective_limit = nominal_limit;
    con->flags = RTO_CON_FLAG_NONE;
    con->is_satisfied = 1;
    con->is_approaching = 0;
    con->warning_fraction = 0.9; /* warn at 90% of limit */
    con->shadow_price = 0.0;
    con->sensitivity = 0.0;

    set->n_constraints++;
    return con->index;
}

int rto_constraint_find(const RtoConstraintSet *set, const char *name)
{
    int i;
    if (!set || !name) return -1;

    for (i = 0; i < set->n_constraints; i++) {
        if (strcmp(set->constraints[i].name, name) == 0) {
            return i;
        }
    }
    return -1;
}

void rto_constraint_update(RtoConstraintSpec *con, double current_value)
{
    if (!con) return;

    con->current_value = current_value;
    con->violation_margin = con->effective_limit - current_value;

    /* Check for violation */
    if (con->violation_margin < 0.0) {
        con->flags |= RTO_CON_FLAG_VIOLATED;
        con->is_satisfied = 0;
        con->violation_count++;
        con->cumulative_violation += fabs(con->violation_margin);
    } else {
        con->flags &= ~RTO_CON_FLAG_VIOLATED;
        con->is_satisfied = 1;
    }

    /* Check if approaching */
    double warning_threshold = con->effective_limit * con->warning_fraction;
    if (current_value >= warning_threshold && current_value < con->effective_limit) {
        con->flags |= RTO_CON_FLAG_APPROACHING;
        con->is_approaching = 1;
    } else {
        con->flags &= ~RTO_CON_FLAG_APPROACHING;
        con->is_approaching = 0;
    }

    /* Set active flag if at limit or violated */
    if (fabs(con->violation_margin) < 1e-6 || con->violation_margin < 0.0) {
        con->flags |= RTO_CON_FLAG_ACTIVE;
    } else {
        con->flags &= ~RTO_CON_FLAG_ACTIVE;
    }

    /* Set backed-off flag */
    if (con->back_off > 0.0) {
        con->flags |= RTO_CON_FLAG_BACKED_OFF;
    }
}

void rto_constraint_set_check(RtoConstraintSet *set)
{
    int i;
    if (!set) return;

    set->n_active = 0;
    set->n_violated = 0;
    set->n_backed_off = 0;

    for (i = 0; i < set->n_constraints; i++) {
        RtoConstraintSpec *con = &set->constraints[i];
        if (con->flags & RTO_CON_FLAG_ACTIVE) set->n_active++;
        if (con->flags & RTO_CON_FLAG_VIOLATED) set->n_violated++;
        if (con->flags & RTO_CON_FLAG_BACKED_OFF) set->n_backed_off++;
    }
}

/* ==========================================================================
 * L5: Constraint Back-Off
 * ========================================================================== */

void rto_backoff_params_init(RtoBackOffParams *params)
{
    if (!params) return;
    memset(params, 0, sizeof(*params));
    params->measurement_noise_std = 0.02;
    params->model_uncertainty     = 0.05;
    params->process_variability   = 0.03;
    params->control_error_std     = 0.01;
    params->confidence_level      = 95;
    params->back_off_multiplier   = 2.0;
    params->use_dynamic_back_off  = 0;
    params->min_back_off          = 0.001;
    params->max_back_off          = 0.5;
}

double rto_calculate_back_off(const RtoBackOffParams *params)
{
    double variance_sum;
    double multiplier;

    if (!params) return 0.0;

    /* Sum of variances: assume independent error sources */
    variance_sum = params->measurement_noise_std * params->measurement_noise_std +
                   params->model_uncertainty * params->model_uncertainty +
                   params->process_variability * params->process_variability +
                   params->control_error_std * params->control_error_std;

    /* Confidence-based multiplier */
    switch (params->confidence_level) {
    case 90: multiplier = 1.645; break;
    case 95: multiplier = 1.960; break;
    case 99: multiplier = 2.576; break;
    default: multiplier = 2.0; break;
    }

    multiplier *= params->back_off_multiplier;

    double back_off = multiplier * sqrt(variance_sum);

    /* Clamp */
    if (back_off < params->min_back_off) back_off = params->min_back_off;
    if (back_off > params->max_back_off) back_off = params->max_back_off;

    return back_off;
}

void rto_apply_back_off(RtoConstraintSet *set, const RtoBackOffParams *params)
{
    double back_off;
    int i;

    if (!set || !params) return;

    back_off = rto_calculate_back_off(params);

    for (i = 0; i < set->n_constraints; i++) {
        RtoConstraintSpec *con = &set->constraints[i];

        con->back_off = back_off;

        /* Effective limit depends on constraint direction */
        if (con->type == RTO_CONSTR_LINEAR_INEQ ||
            con->type == RTO_CONSTR_NONLINEAR_INEQ ||
            con->type == RTO_CONSTR_BOUND) {
            con->effective_limit = con->nominal_limit - back_off;
        } else {
            con->effective_limit = con->nominal_limit;
        }

        if (con->effective_limit < 0.0 && con->nominal_limit >= 0.0) {
            con->effective_limit = 0.0;
        }

        con->flags |= RTO_CON_FLAG_BACKED_OFF;
    }
}

double rto_dynamic_back_off(double base_back_off, double current_margin,
                             double threshold, double beta)
{
    if (current_margin >= threshold) {
        return base_back_off;
    }

    /* Increase back-off as we approach the constraint */
    double ratio = (threshold > 0.0) ?
                   (1.0 - current_margin / threshold) : 0.0;
    if (ratio < 0.0) ratio = 0.0;
    if (ratio > 1.0) ratio = 1.0;

    return base_back_off * (1.0 + beta * ratio);
}

/* ==========================================================================
 * L5: Feasibility Restoration
 * ========================================================================== */

RtoFeasibilityResult rto_restore_feasibility(
    const RtoConstraintSet *set,
    double *x,
    int n_vars,
    const double *lb,
    const double *ub,
    int max_iter)
{
    RtoFeasibilityResult result;
    int iter, i, j;
    double max_viol;
    int any_violated;

    (void)ub;
    memset(&result, 0, sizeof(result));
    result.status = RTO_SOL_NOT_SOLVED;

    if (!set || !x) return result;

    /* Initial max violation */
    max_viol = 0.0;
    for (i = 0; i < set->n_constraints; i++) {
        if (!set->constraints[i].is_satisfied) {
            double viol = -set->constraints[i].violation_margin;
            if (viol > max_viol) max_viol = viol;
        }
    }
    result.max_violation_before = max_viol;

    /* Gradient projection to restore feasibility */
    for (iter = 0; iter < max_iter; iter++) {
        any_violated = 0;

        for (i = 0; i < set->n_constraints; i++) {
            RtoConstraintSpec *con = &set->constraints[i];

            if (!con->is_satisfied && con->type == RTO_CONSTR_BOUND) {
                /* Bound constraint: directly project */
                if (con->current_value < con->effective_limit) {
                    /* Need to increase the variable to meet lower bound */
                    for (j = 0; j < n_vars; j++) {
                        double step = (con->effective_limit - con->current_value) * 0.1;
                        x[j] += step / (double)n_vars;
                        if (lb && x[j] > lb[j]) {}
                    }
                }
                any_violated = 1;
            }
        }

        /* Check all constraints after adjustment */
        for (i = 0; i < set->n_constraints; i++) {
            rto_constraint_update(&set->constraints[i],
                                   set->constraints[i].current_value);
        }
        rto_constraint_set_check((RtoConstraintSet *)set);

        if (set->n_violated == 0) {
            result.restored = 1;
            result.status = RTO_SOL_FEASIBLE;
            break;
        }

        if (!any_violated) break;
    }

    /* Final max violation */
    max_viol = 0.0;
    for (i = 0; i < set->n_constraints; i++) {
        if (!set->constraints[i].is_satisfied) {
            double viol = -set->constraints[i].violation_margin;
            if (viol > max_viol) max_viol = viol;
        }
    }
    result.max_violation_after = max_viol;
    result.n_adjustments = iter;

    return result;
}

/* ==========================================================================
 * L2: Constraint Prioritization and Filtering
 * ========================================================================== */

/* Category priority mapping: lower number = higher priority */
static int category_priority(RtoConstraintCategory cat)
{
    switch (cat) {
    case RTO_CON_CAT_SAFETY:        return 0;
    case RTO_CON_CAT_ENVIRONMENTAL: return 1;
    case RTO_CON_CAT_EQUIPMENT:     return 2;
    case RTO_CON_CAT_QUALITY:       return 3;
    case RTO_CON_CAT_ECONOMIC:      return 4;
    case RTO_CON_CAT_OPERABILITY:   return 5;
    default:                        return 10;
    }
}

/* Insertion sort for constraint ordering (n typically small) */
void rto_constraint_prioritize(const RtoConstraintSet *set, int *order)
{
    int i, j;

    if (!set || !order || set->n_constraints <= 0) return;

    for (i = 0; i < set->n_constraints; i++) order[i] = i;

    for (i = 1; i < set->n_constraints; i++) {
        int key = order[i];
        j = i - 1;
        while (j >= 0 &&
               category_priority(set->constraints[order[j]].category) * 1000 +
               set->constraints[order[j]].priority >
               category_priority(set->constraints[key].category) * 1000 +
               set->constraints[key].priority) {
            order[j + 1] = order[j];
            j--;
        }
        order[j + 1] = key;
    }
}

int rto_filter_active_constraints(const RtoConstraintSet *set,
                                   double margin,
                                   int *active_indices_out)
{
    int i, count;

    if (!set || !active_indices_out) return 0;

    count = 0;
    for (i = 0; i < set->n_constraints; i++) {
        const RtoConstraintSpec *con = &set->constraints[i];

        /* Active if: violated, at limit, or approaching within margin */
        if (!con->is_satisfied ||
            fabs(con->violation_margin) < margin ||
            con->is_approaching) {
            active_indices_out[count++] = i;
        }
    }
    return count;
}

int rto_aggregate_constraints(RtoConstraintSet *set, double similarity_threshold)
{
    int i, j, removed;
    if (!set || set->n_constraints < 2) return 0;

    removed = 0;
    for (i = 0; i < set->n_constraints; i++) {
        if (set->constraints[i].flags & RTO_CON_FLAG_INACTIVE) continue;

        for (j = i + 1; j < set->n_constraints; j++) {
            if (set->constraints[j].flags & RTO_CON_FLAG_INACTIVE) continue;

            /* Check similarity: same category, close limits */
            if (set->constraints[i].category == set->constraints[j].category &&
                fabs(set->constraints[i].nominal_limit -
                     set->constraints[j].nominal_limit) < similarity_threshold) {
                /* Mark j as inactive (aggregated into i) */
                set->constraints[j].flags |= RTO_CON_FLAG_INACTIVE;
                removed++;
            }
        }
    }
    return removed;
}

/* ==========================================================================
 * L4: LICQ Check
 * ========================================================================== */

int rto_check_licq(const RtoConstraintSet *set, const double *jacobian,
                    int n_vars, int n_active, const int *active_indices)
{
    int i, j;
    double *gradients;
    int is_licq = 1;

    if (!set || !jacobian || n_active <= 0) return 1;
    if (n_active > n_vars) return 0; /* More active constraints than variables */

    gradients = (double *)calloc((size_t)(n_active * n_vars), sizeof(double));
    if (!gradients) return -1;

    /* Extract active constraint gradients */
    for (i = 0; i < n_active; i++) {
        int con_idx = active_indices[i];
        for (j = 0; j < n_vars; j++) {
            gradients[i * n_vars + j] = jacobian[con_idx * n_vars + j];
        }
    }

    /* Check linear independence via rank computation.
     * Rank = number of non-zero singular values ≈ number of non-zero
     * pivots in Gaussian elimination. */

    /* QR-like: Gram-Schmidt orthogonalization */
    double *q = (double *)calloc((size_t)(n_active * n_vars), sizeof(double));
    if (!q) { free(gradients); return -1; }

    for (i = 0; i < n_active; i++) {
        /* Copy gradient i to q_i */
        for (j = 0; j < n_vars; j++) {
            q[i * n_vars + j] = gradients[i * n_vars + j];
        }

        /* Subtract projections onto previous q's */
        int k;
        for (k = 0; k < i; k++) {
            double dot = 0.0;
            double norm_qk_sq = 0.0;
            for (j = 0; j < n_vars; j++) {
                dot += gradients[i * n_vars + j] * q[k * n_vars + j];
                norm_qk_sq += q[k * n_vars + j] * q[k * n_vars + j];
            }
            if (norm_qk_sq > 1e-12) {
                for (j = 0; j < n_vars; j++) {
                    q[i * n_vars + j] -= (dot / norm_qk_sq) * q[k * n_vars + j];
                }
            }
        }

        /* Check if remaining vector has significant magnitude */
        double norm_sq = 0.0;
        for (j = 0; j < n_vars; j++) {
            norm_sq += q[i * n_vars + j] * q[i * n_vars + j];
        }

        if (norm_sq < 1e-10) {
            is_licq = 0; /* Linear dependence detected */
            break;
        }
    }

    free(gradients);
    free(q);
    return is_licq;
}

/* ==========================================================================
 * Name Functions
 * ========================================================================== */

const char *rto_constraint_category_name(RtoConstraintCategory cat)
{
    switch (cat) {
    case RTO_CON_CAT_SAFETY:        return "SAFETY";
    case RTO_CON_CAT_ENVIRONMENTAL: return "ENVIRONMENTAL";
    case RTO_CON_CAT_EQUIPMENT:     return "EQUIPMENT";
    case RTO_CON_CAT_QUALITY:       return "QUALITY";
    case RTO_CON_CAT_ECONOMIC:      return "ECONOMIC";
    case RTO_CON_CAT_OPERABILITY:   return "OPERABILITY";
    default:                        return "UNKNOWN";
    }
}

const char *rto_constraint_hardness_name(RtoConstraintHardness h)
{
    switch (h) {
    case RTO_CON_HARDNESS_HARD:         return "HARD";
    case RTO_CON_HARDNESS_SOFT_BACKOFF: return "SOFT_BACKOFF";
    case RTO_CON_HARDNESS_SOFT_TARGET:  return "SOFT_TARGET";
    case RTO_CON_HARDNESS_RAMPED:       return "RAMPED";
    default:                            return "UNKNOWN";
    }
}
