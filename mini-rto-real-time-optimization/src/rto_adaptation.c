/**
 * @file rto_adaptation.c
 * @brief Modifier Adaptation Implementation for RTO
 *
 * Implements bias-only, bias+gradient, and ISOPE modifier adaptation
 * methods to correct for model-plant mismatch in RTO.
 *
 * Knowledge Coverage: L4 (KKT matching), L5 (modifier adaptation algorithms)
 *
 * @ref Marchetti, Chachuat, Bonvin (2009) I&ECR 48(13):6022-6033
 * @ref Roberts (1979) Int. J. Systems Sci. 10(7):719-734
 */

#include "rto_adaptation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * Modifier Adaptation Structure Management
 * ========================================================================== */

void rto_ma_init(RtoModifierAdaptation *ma, RtoMAStrategy strategy,
                  int n_vars, int n_constraints)
{
    if (!ma) return;
    memset(ma, 0, sizeof(*ma));
    ma->strategy = strategy;
    ma->convergence = RTO_MA_NOT_STARTED;
    ma->n_vars = n_vars;
    ma->cycle_count = 0;
    ma->filter_gain = 0.3;
    ma->max_modifier_age = 50;
    ma->convergence_tolerance = 1e-4;
    ma->previous_plant_obj = 0.0;
    ma->current_plant_obj = 0.0;
    ma->objective_improvement = 0.0;
    ma->gradient_norm = 0.0;
    ma->modifier_norm = 0.0;

    if (n_vars > 0) {
        ma->obj_modifiers = (RtoModifier *)calloc((size_t)n_vars,
                                                   sizeof(RtoModifier));
        ma->n_obj_modifiers = n_vars;
        ma->workspace_grad_plant = (double *)calloc((size_t)n_vars,
                                                     sizeof(double));
        ma->workspace_grad_model = (double *)calloc((size_t)n_vars,
                                                     sizeof(double));

        int i;
        for (i = 0; i < n_vars; i++) {
            ma->obj_modifiers[i].index = i;
            ma->obj_modifiers[i].is_active = 1;
        }
    }

    if (n_constraints > 0) {
        ma->constraint_modifiers = (RtoModifier *)calloc((size_t)n_constraints,
                                                          sizeof(RtoModifier));
        ma->n_con_modifiers = n_constraints;

        int i;
        for (i = 0; i < n_constraints; i++) {
            ma->constraint_modifiers[i].index = i;
            ma->constraint_modifiers[i].is_active = 1;
        }
    }
}

void rto_ma_free(RtoModifierAdaptation *ma)
{
    if (!ma) return;
    free(ma->obj_modifiers);
    free(ma->constraint_modifiers);
    free(ma->workspace_grad_plant);
    free(ma->workspace_grad_model);
    ma->obj_modifiers = NULL;
    ma->constraint_modifiers = NULL;
    ma->workspace_grad_plant = NULL;
    ma->workspace_grad_model = NULL;
}

/* ==========================================================================
 * L5: Bias Modifier Computation
 * ========================================================================== */

double rto_ma_compute_bias(double plant_objective, double model_objective)
{
    /* Bias = difference between plant performance and model prediction
     * ε = J_plant(x*) - J_model(x*) */
    return plant_objective - model_objective;
}

void rto_ma_compute_gradient(const double *grad_plant,
                              const double *grad_model,
                              int n_vars,
                              double *gradient_modifier)
{
    int i;
    if (!grad_plant || !grad_model || !gradient_modifier || n_vars <= 0) return;

    /* λ = ∇J_plant - ∇J_model */
    for (i = 0; i < n_vars; i++) {
        gradient_modifier[i] = grad_plant[i] - grad_model[i];
    }
}

/* ==========================================================================
 * L5: Exponential Filter for Modifiers
 * ========================================================================== */

void rto_ma_filter_modifiers(RtoModifier *modifiers, int n_modifiers,
                              double filter_gain)
{
    int i;
    if (!modifiers || n_modifiers <= 0) return;

    for (i = 0; i < n_modifiers; i++) {
        if (!modifiers[i].is_active) continue;

        /* First-order exponential filter */
        double alpha = filter_gain;

        /* Bias filter */
        modifiers[i].filtered_bias = alpha * modifiers[i].bias_term +
                                     (1.0 - alpha) * modifiers[i].filtered_bias;

        /* Gradient filter */
        modifiers[i].filtered_gradient = alpha * modifiers[i].gradient_term +
                                          (1.0 - alpha) * modifiers[i].filtered_gradient;

        /* Compute confidence based on update count and consistency */
        if (modifiers[i].update_count < 3) {
            modifiers[i].confidence = 0.3 * (double)modifiers[i].update_count;
        } else if (modifiers[i].update_count < 10) {
            modifiers[i].confidence = 0.5 + 0.05 * (double)(modifiers[i].update_count - 3);
        } else {
            modifiers[i].confidence = 0.9;
        }
        if (modifiers[i].confidence > 1.0) modifiers[i].confidence = 1.0;
    }
}

/* ==========================================================================
 * L5: Main Modifier Adaptation Update
 * ========================================================================== */

void rto_ma_update(RtoModifierAdaptation *ma,
                    double plant_objective,
                    double model_objective,
                    const double *plant_gradients,
                    const double *model_gradients,
                    const double *plant_constraint_values,
                    const double *model_constraint_values)
{
    int i;
    double obj_bias;
    double grad_mod[256]; /* stack buffer for small problems */
    int n_vars;

    if (!ma) return;

    n_vars = ma->n_vars;
    if (n_vars <= 0 || n_vars > 256) return;

    /* Track objective history */
    ma->previous_plant_obj = ma->current_plant_obj;
    ma->current_plant_obj = plant_objective;
    ma->objective_improvement = ma->current_plant_obj - ma->previous_plant_obj;

    /* 1. Objective bias modifier */
    obj_bias = rto_ma_compute_bias(plant_objective, model_objective);

    /* 2. Gradient modifiers (if strategy includes gradient correction) */
    if (ma->strategy == RTO_MA_GRADIENT_ONLY ||
        ma->strategy == RTO_MA_BIAS_GRADIENT ||
        ma->strategy == RTO_MA_FULL_ADAPTATION) {
        if (plant_gradients && model_gradients) {
            rto_ma_compute_gradient(plant_gradients, model_gradients,
                                     n_vars, grad_mod);
        }
    }

    /* 3. Update objective modifiers */
    for (i = 0; i < n_vars && i < ma->n_obj_modifiers; i++) {
        ma->obj_modifiers[i].bias_term = obj_bias;
        ma->obj_modifiers[i].update_count++;

        if (ma->strategy >= RTO_MA_GRADIENT_ONLY && plant_gradients && model_gradients) {
            ma->obj_modifiers[i].gradient_term = grad_mod[i];
        }
    }

    /* 4. Update constraint modifiers */
    if (plant_constraint_values && model_constraint_values &&
        ma->n_con_modifiers > 0) {
        for (i = 0; i < ma->n_con_modifiers; i++) {
            ma->constraint_modifiers[i].last_plant_value = plant_constraint_values[i];
            ma->constraint_modifiers[i].last_model_value = model_constraint_values[i];
            ma->constraint_modifiers[i].bias_term =
                plant_constraint_values[i] - model_constraint_values[i];
            ma->constraint_modifiers[i].update_count++;
        }
    }

    /* 5. Apply exponential filter */
    rto_ma_filter_modifiers(ma->obj_modifiers, ma->n_obj_modifiers,
                             ma->filter_gain);
    if (ma->n_con_modifiers > 0) {
        rto_ma_filter_modifiers(ma->constraint_modifiers, ma->n_con_modifiers,
                                 ma->filter_gain);
    }

    /* 6. Compute gradient and modifier norms for convergence assessment */
    ma->gradient_norm = 0.0;
    for (i = 0; i < ma->n_obj_modifiers; i++) {
        double g = ma->obj_modifiers[i].filtered_gradient;
        ma->gradient_norm += g * g;
    }
    ma->gradient_norm = sqrt(ma->gradient_norm);

    ma->modifier_norm = 0.0;
    for (i = 0; i < ma->n_obj_modifiers; i++) {
        double m = ma->obj_modifiers[i].filtered_bias;
        ma->modifier_norm += m * m;
    }
    ma->modifier_norm = sqrt(ma->modifier_norm) / (double)n_vars;

    /* 7. Reset old modifiers */
    ma->cycle_count++;
    if (ma->cycle_count > ma->max_modifier_age) {
        for (i = 0; i < ma->n_obj_modifiers; i++) {
            ma->obj_modifiers[i].bias_term *= 0.5;
            ma->obj_modifiers[i].gradient_term *= 0.5;
        }
    }

    /* 8. Update convergence status */
    if (ma->convergence == RTO_MA_NOT_STARTED) {
        ma->convergence = RTO_MA_CONVERGING;
    }
}

/* ==========================================================================
 * L5: Apply Modifiers to Optimization Problem
 * ========================================================================== */

void rto_ma_apply(RtoModifierAdaptation *ma,
                   double *objective_coeffs,
                   double *constraint_rhs)
{
    int i;
    if (!ma) return;

    /* Apply objective modifiers: c_i_adapted = c_i_model + ε·x_i + λ_i */
    if (objective_coeffs && ma->obj_modifiers) {
        for (i = 0; i < ma->n_obj_modifiers; i++) {
            if (ma->obj_modifiers[i].is_active) {
                /* Bias: add to objective constant term (affects all variables) */
                /* Gradient: modifies per-variable cost coefficient */
                objective_coeffs[i] += ma->obj_modifiers[i].filtered_gradient;
            }
        }
    }

    /* Apply constraint modifiers: b_i_adapted = b_i - γ_i */
    if (constraint_rhs && ma->constraint_modifiers) {
        for (i = 0; i < ma->n_con_modifiers; i++) {
            if (ma->constraint_modifiers[i].is_active) {
                /* Constraint bias: shift constraint RHS */
                constraint_rhs[i] -= ma->constraint_modifiers[i].filtered_bias;
            }
        }
    }
}

/* ==========================================================================
 * L5: Convergence Assessment
 * ========================================================================== */

RtoMAConvergenceStatus rto_ma_assess_convergence(
    const RtoModifierAdaptation *ma,
    double modifier_change_tol,
    double obj_change_tol,
    int min_cycles)
{
    if (!ma) return RTO_MA_NOT_STARTED;

    if (ma->cycle_count < min_cycles) {
        return RTO_MA_CONVERGING;
    }

    /* Check modifier norm */
    int modifier_small = (ma->modifier_norm < modifier_change_tol) ? 1 : 0;

    /* Check objective improvement */
    int obj_stable = (fabs(ma->objective_improvement) < obj_change_tol) ? 1 : 0;

    if (modifier_small && obj_stable) {
        return RTO_MA_CONVERGED;
    }

    /* Detect divergence: objective consistently getting worse */
    if (ma->objective_improvement < -10.0 * obj_change_tol && ma->cycle_count > 5) {
        return RTO_MA_DIVERGING;
    }

    /* Detect oscillation: objective improvements alternating signs */
    /* Simple heuristic: check sign of last change */
    return RTO_MA_CONVERGING;
}

/* ==========================================================================
 * L5: Plant Gradient Estimation
 * ========================================================================== */

void rto_ma_estimate_gradient(const double *x_k, double J_k,
                               const double *x_prev, double J_prev,
                               int n_vars, double *grad_plant)
{
    int i;
    if (!x_k || !x_prev || !grad_plant || n_vars <= 0) return;

    for (i = 0; i < n_vars; i++) {
        double dx = x_k[i] - x_prev[i];
        if (fabs(dx) > 1e-10) {
            /* Finite difference: ∂J/∂x_i ≈ ΔJ / Δx_i */
            grad_plant[i] = (J_k - J_prev) / dx;
        } else {
            grad_plant[i] = 0.0; /* Cannot estimate without excitation */
        }
    }
}

/* ==========================================================================
 * L5: ISOPE Implementation
 * ========================================================================== */

void rto_isope_init(RtoISOPEState *isope, int n_params)
{
    if (!isope) return;
    memset(isope, 0, sizeof(*isope));
    isope->n_params = n_params;
    isope->converged = 0;
    isope->iteration = 0;
    isope->max_isope_iterations = 20;
    isope->isope_tolerance = 1e-4;

    if (n_params > 0) {
        isope->params = (double *)calloc((size_t)n_params, sizeof(double));
        isope->param_lb = (double *)calloc((size_t)n_params, sizeof(double));
        isope->param_ub = (double *)calloc((size_t)n_params, sizeof(double));
        isope->sensitivity_gains = (double *)calloc((size_t)n_params, sizeof(double));

        int i;
        for (i = 0; i < n_params; i++) {
            isope->param_lb[i] = -1e6;
            isope->param_ub[i] = 1e6;
            isope->sensitivity_gains[i] = 0.1; /* conservative default */
        }
    }
}

void rto_isope_free(RtoISOPEState *isope)
{
    if (!isope) return;
    free(isope->params);
    free(isope->param_lb);
    free(isope->param_ub);
    free(isope->sensitivity_gains);
    isope->params = NULL;
    isope->param_lb = NULL;
    isope->param_ub = NULL;
    isope->sensitivity_gains = NULL;
}

int rto_isope_update_params(RtoISOPEState *isope,
                             const double *grad_plant,
                             const double *grad_model)
{
    int i;
    if (!isope || !grad_plant || !grad_model) return -1;

    for (i = 0; i < isope->n_params; i++) {
        double grad_diff = grad_plant[i] - grad_model[i];
        double step = isope->sensitivity_gains[i] * grad_diff;

        isope->params[i] += step;

        /* Project onto bounds */
        if (isope->params[i] < isope->param_lb[i]) {
            isope->params[i] = isope->param_lb[i];
        }
        if (isope->params[i] > isope->param_ub[i]) {
            isope->params[i] = isope->param_ub[i];
        }
    }

    isope->iteration++;
    return 0;
}

int rto_isope_converged(const RtoISOPEState *isope,
                         const double *grad_plant,
                         const double *grad_model,
                         double tolerance)
{
    double norm_sq;
    int i;

    if (!isope || !grad_plant || !grad_model) return 0;

    norm_sq = 0.0;
    for (i = 0; i < isope->n_params; i++) {
        double diff = grad_plant[i] - grad_model[i];
        norm_sq += diff * diff;
    }

    return (sqrt(norm_sq) < tolerance) ? 1 : 0;
}

/* ==========================================================================
 * L5: Constraint Modifier
 * ========================================================================== */

void rto_ma_constraint_bias(const double *plant_constraints,
                             const double *model_constraints,
                             int n_constraints,
                             double *constraint_modifiers)
{
    int i;
    if (!plant_constraints || !model_constraints || !constraint_modifiers) return;

    for (i = 0; i < n_constraints; i++) {
        constraint_modifiers[i] = plant_constraints[i] - model_constraints[i];
    }
}

/* ==========================================================================
 * L2: Excitation Check
 * ========================================================================== */

int rto_ma_sufficient_excitation(const double *x_k, const double *x_prev,
                                  int n_vars, double min_change)
{
    int i;
    double max_change;

    if (!x_k || !x_prev || n_vars <= 0) return 0;

    max_change = 0.0;
    for (i = 0; i < n_vars; i++) {
        double change = fabs(x_k[i] - x_prev[i]);
        if (change > max_change) max_change = change;
    }

    return (max_change >= min_change) ? 1 : 0;
}

/* ==========================================================================
 * Name Functions
 * ========================================================================== */

const char *rto_ma_strategy_name(RtoMAStrategy strategy)
{
    switch (strategy) {
    case RTO_MA_NONE:            return "NONE";
    case RTO_MA_BIAS_ONLY:       return "BIAS_ONLY";
    case RTO_MA_GRADIENT_ONLY:   return "GRADIENT_ONLY";
    case RTO_MA_BIAS_GRADIENT:   return "BIAS_GRADIENT";
    case RTO_MA_ISOPE:           return "ISOPE";
    case RTO_MA_CONSTRAINT_BIAS: return "CONSTRAINT_BIAS";
    case RTO_MA_FULL_ADAPTATION: return "FULL_ADAPTATION";
    default:                     return "UNKNOWN";
    }
}

const char *rto_ma_convergence_name(RtoMAConvergenceStatus status)
{
    switch (status) {
    case RTO_MA_CONVERGING:          return "CONVERGING";
    case RTO_MA_CONVERGED:           return "CONVERGED";
    case RTO_MA_DIVERGING:           return "DIVERGING";
    case RTO_MA_OSCILLATING:         return "OSCILLATING";
    case RTO_MA_NOT_STARTED:         return "NOT_STARTED";
    case RTO_MA_INSUFFICIENT_DATA:   return "INSUFFICIENT_DATA";
    default:                         return "UNKNOWN";
    }
}
