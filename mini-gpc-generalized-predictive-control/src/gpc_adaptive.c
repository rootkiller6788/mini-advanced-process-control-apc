/**
 * @file gpc_adaptive.c
 * @brief Adaptive Generalized Predictive Control
 *
 * Implements:
 *   - L5: Adaptive GPC with online RLS identification
 *   - L7: Self-tuning regulator for industrial processes
 *   - L8: Gain-scheduled GPC (model bank + interpolation)
 *   - L8: Robust adaptive control (dead-zone, projection, leakage)
 *
 * Reference: Clarke & Mohtadi (1989) Automatica 25(6), 859-875.
 * Reference: Astrom & Wittenmark (2013) Adaptive Control, 2nd Ed.
 */

#include "gpc_adaptive.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* ============= Adaptive GPC Configuration ============= */

void gpc_adaptive_config_init(gpc_adaptive_config_t* config)
{
    if (!config) return;
    gpc_config_init(&config->gpc_config);
    config->na = 2;
    config->nb = 2;
    config->delay = 0;
    config->lambda_forgetting = 0.995;
    config->initial_covariance = 1000.0;
    config->enable_covariance_reset = true;
    config->covariance_reset_interval = 100;
    config->cov_condition_limit = 1e8;
    config->enable_excitation = false;
    config->excitation_amplitude = 0.01;
    config->excitation_frequency = 0.1;
    config->window_size = 20;
}

/* ============= Adaptive GPC Initialization ============= */

gpc_status_t gpc_adaptive_init(gpc_adaptive_t* agpc,
    const gpc_adaptive_config_t* config,
    const gpc_carima_model_t* initial_model)
{
    if (!agpc || !config) return GPC_ERR_NULL_POINTER;

    agpc->na = config->na;
    agpc->nb = config->nb;
    agpc->delay = config->delay;
    agpc->lambda_forgetting = config->lambda_forgetting;

    agpc->covariance_reset_enabled = config->enable_covariance_reset;
    agpc->covariance_reset_interval = config->covariance_reset_interval;
    agpc->covariance_condition_limit = config->cov_condition_limit;

    agpc->persist_excitation = config->enable_excitation;
    agpc->excitation_amplitude = config->excitation_amplitude;
    agpc->excitation_frequency = config->excitation_frequency;

    agpc->window_size = config->window_size;
    agpc->pred_error_sum = 0.0;
    agpc->pred_error_sq_sum = 0.0;
    agpc->pred_error_count = 0;
    agpc->recent_rmse = 0.0;
    agpc->parameter_drift_norm = 0.0;

    agpc->identification_frozen = false;
    agpc->step_counter = 0;
    agpc->initialized = false;

    /* Initialize GPC state */
    gpc_config_t gpc_cfg = config->gpc_config;
    gpc_state_init(&agpc->gpc_state, &gpc_cfg);
    agpc->gpc_config = gpc_cfg;

    /* Initialize RLS estimator */
    gpc_status_t st = gpc_rls_init_arx(&agpc->rls_state,
        config->na, config->nb, config->delay,
        config->lambda_forgetting, config->initial_covariance);
    if (st != GPC_SUCCESS) return st;

    /* Store initial model */
    if (initial_model)
        memcpy(&agpc->initial_model, initial_model, sizeof(gpc_carima_model_t));
    else
        gpc_carima_init(&agpc->initial_model);

    memcpy(&agpc->current_model, &agpc->initial_model, sizeof(gpc_carima_model_t));

    agpc->initialized = true;
    return GPC_SUCCESS;
}

/* ============= Adaptive GPC Step ============= */

gpc_status_t gpc_adaptive_step(gpc_adaptive_t* agpc,
    double setpoint, double y_meas, double* u_out)
{
    if (!agpc || !u_out) return GPC_ERR_NULL_POINTER;
    if (!agpc->initialized) return GPC_ERR_NOT_IMPL;

    /* 1. RLS Update (if not frozen) */
    if (!agpc->identification_frozen) {
        gpc_rls_update(&agpc->rls_state, y_meas, agpc->gpc_state.last_u);

        /* Extract updated CARIMA model */
        gpc_rls_extract_model(&agpc->rls_state, &agpc->current_model,
            agpc->na, agpc->nb, agpc->delay);
    }

    /* 2. GPC Control Step */
    gpc_status_t st = gpc_control_step(&agpc->gpc_state,
        &agpc->current_model, &agpc->gpc_config,
        setpoint, y_meas, u_out);

    /* 3. Update performance monitors */
    agpc->pred_error_sum += agpc->rls_state.pred_error;
    agpc->pred_error_sq_sum += agpc->rls_state.pred_error *
        agpc->rls_state.pred_error;
    agpc->pred_error_count++;

    if (agpc->pred_error_count >= agpc->window_size) {
        agpc->recent_rmse = sqrt(agpc->pred_error_sq_sum /
            (double)agpc->pred_error_count);

        /* Estimate parameter drift */
        double drift = 0.0;
        for (uint32_t i = 0; i < agpc->rls_state.n_params; i++)
            drift += agpc->rls_state.theta[i] * agpc->rls_state.theta[i];
        agpc->parameter_drift_norm = sqrt(drift);

        agpc->pred_error_sum = 0.0;
        agpc->pred_error_sq_sum = 0.0;
        agpc->pred_error_count = 0;
    }

    /* 4. Covariance reset if needed */
    agpc->step_counter++;
    if (agpc->covariance_reset_enabled &&
        agpc->step_counter % agpc->covariance_reset_interval == 0) {
        /* Check condition number of P */
        double max_diag = 0.0, min_diag = DBL_MAX;
        uint32_t np = agpc->rls_state.n_params;
        for (uint32_t i = 0; i < np; i++) {
            double diag = agpc->rls_state.P[i * np + i];
            if (diag > max_diag) max_diag = diag;
            if (diag < min_diag) min_diag = diag;
        }
        if (min_diag > 1e-15 && max_diag / min_diag >
            agpc->covariance_condition_limit) {
            for (uint32_t i = 0; i < np; i++) {
                for (uint32_t j = 0; j < np; j++)
                    agpc->rls_state.P[i * np + j] = 0.0;
                agpc->rls_state.P[i * np + i] = agpc->lambda_forgetting * max_diag;
            }
        }
    }

    return st;
}

void gpc_adaptive_freeze_id(gpc_adaptive_t* agpc, bool freeze)
{
    if (!agpc) return;
    agpc->identification_frozen = freeze;
}

void gpc_adaptive_reset(gpc_adaptive_t* agpc)
{
    if (!agpc) return;
    /* Reset RLS covariance only */
    uint32_t np = agpc->rls_state.n_params;
    for (uint32_t i = 0; i < np; i++) {
        for (uint32_t j = 0; j < np; j++)
            agpc->rls_state.P[i * np + j] = 0.0;
        agpc->rls_state.P[i * np + i] = 1000.0;
    }
    agpc->rls_state.iteration = 0;
    agpc->pred_error_sum = 0.0;
    agpc->pred_error_sq_sum = 0.0;
    agpc->pred_error_count = 0;
    agpc->recent_rmse = 0.0;
    agpc->parameter_drift_norm = 0.0;
}

void gpc_adaptive_get_model(const gpc_adaptive_t* agpc,
    gpc_carima_model_t* model)
{
    if (!agpc || !model) return;
    memcpy(model, &agpc->current_model, sizeof(gpc_carima_model_t));
}

void gpc_adaptive_get_id_quality(const gpc_adaptive_t* agpc,
    double* rmse, double* param_drift)
{
    if (!agpc) return;
    if (rmse) *rmse = agpc->recent_rmse;
    if (param_drift) *param_drift = agpc->parameter_drift_norm;
}

void gpc_adaptive_free(gpc_adaptive_t* agpc)
{
    if (!agpc) return;
    gpc_state_free(&agpc->gpc_state);
    gpc_rls_free(&agpc->rls_state);
    agpc->initialized = false;
}

/* ============= Gain-Scheduled GPC ============= */

gpc_status_t gpc_gs_init(gpc_gain_scheduled_t* gs,
    const gpc_carima_model_t* models,
    const double* op_points, uint32_t num_models,
    const gpc_config_t* config)
{
    if (!gs || !models || !op_points || !config)
        return GPC_ERR_NULL_POINTER;
    if (num_models == 0) return GPC_ERR_DIM_MISMATCH;

    gs->num_models = num_models;
    gs->models = (gpc_carima_model_t*)malloc(
        num_models * sizeof(gpc_carima_model_t));
    gs->op_points = (double*)malloc(num_models * sizeof(double));
    if (!gs->models || !gs->op_points) {
        free(gs->models); free(gs->op_points);
        return GPC_ERR_NUMERICAL;
    }

    memcpy(gs->models, models, num_models * sizeof(gpc_carima_model_t));
    memcpy(gs->op_points, op_points, num_models * sizeof(double));

    gs->gpc_config = *config;
    gpc_state_init(&gs->gpc_state, config);
    gs->active_index = 0;
    gs->current_op = op_points[0];
    gs->interpolate = false;
    gpc_carima_init(&gs->interpolated);

    return GPC_SUCCESS;
}

gpc_status_t gpc_gs_schedule(gpc_gain_scheduled_t* gs, double op_point)
{
    if (!gs) return GPC_ERR_NULL_POINTER;

    gs->current_op = op_point;
    uint32_t n = gs->num_models;

    /* Find nearest models (binary search for sorted op_points) */
    if (op_point <= gs->op_points[0]) {
        gs->active_index = 0;
        return GPC_SUCCESS;
    }
    if (op_point >= gs->op_points[n - 1]) {
        gs->active_index = n - 1;
        return GPC_SUCCESS;
    }

    /* Linear interpolation between nearest if enabled */
    uint32_t lo = 0, hi = n - 1;
    while (hi - lo > 1) {
        uint32_t mid = (lo + hi) / 2;
        if (gs->op_points[mid] <= op_point)
            lo = mid;
        else
            hi = mid;
    }
    gs->active_index = lo;

    if (gs->interpolate && hi != lo) {
        double frac = (op_point - gs->op_points[lo]) /
            (gs->op_points[hi] - gs->op_points[lo]);

        gpc_carima_model_t* m0 = &gs->models[lo];
        gpc_carima_model_t* m1 = &gs->models[hi];

        /* Interpolate a and b polynomials */
        gpc_carima_init(&gs->interpolated);
        uint32_t max_na = (m0->a.order > m1->a.order) ? m0->a.order : m1->a.order;
        uint32_t max_nb = (m0->b.order > m1->b.order) ? m0->b.order : m1->b.order;

        gs->interpolated.a.coeff[0] = 1.0;
        gs->interpolated.a.order = max_na;
        for (uint32_t i = 1; i <= max_na; i++) {
            double v0 = (i <= m0->a.order) ? m0->a.coeff[i] : 0.0;
            double v1 = (i <= m1->a.order) ? m1->a.coeff[i] : 0.0;
            gs->interpolated.a.coeff[i] = (1.0 - frac) * v0 + frac * v1;
        }

        gs->interpolated.b.order = max_nb;
        for (uint32_t i = 0; i <= max_nb; i++) {
            double v0 = (i <= m0->b.order) ? m0->b.coeff[i] : 0.0;
            double v1 = (i <= m1->b.order) ? m1->b.coeff[i] : 0.0;
            gs->interpolated.b.coeff[i] = (1.0 - frac) * v0 + frac * v1;
        }

        gs->interpolated.c.coeff[0] = 1.0;
        gs->interpolated.delay = m0->delay;
        gs->interpolated.ts = m0->ts;
    }

    return GPC_SUCCESS;
}

gpc_status_t gpc_gs_step(gpc_gain_scheduled_t* gs,
    double setpoint, double y_meas, double op_point,
    double* u_out)
{
    if (!gs || !u_out) return GPC_ERR_NULL_POINTER;

    gpc_gs_schedule(gs, op_point);

    const gpc_carima_model_t* active_model;
    if (gs->interpolate)
        active_model = &gs->interpolated;
    else
        active_model = &gs->models[gs->active_index];

    return gpc_control_step(&gs->gpc_state, active_model,
        &gs->gpc_config, setpoint, y_meas, u_out);
}

void gpc_gs_free(gpc_gain_scheduled_t* gs)
{
    if (!gs) return;
    gpc_state_free(&gs->gpc_state);
    free(gs->models);    gs->models = NULL;
    free(gs->op_points); gs->op_points = NULL;
    gs->num_models = 0;
}

/* ============= Robust Adaptive Control ============= */

void gpc_robust_adaptive_init(gpc_robust_adaptive_t* ra)
{
    if (!ra) return;
    ra->deadzone_enabled = true;
    ra->deadzone_threshold = 0.01;
    ra->projection_enabled = true;
    ra->param_min = NULL;
    ra->param_max = NULL;
    ra->conditional_update_enabled = true;
    ra->min_regressor_norm = 0.001;
    ra->leakage_enabled = true;
    ra->leakage_factor = 0.001;
}

double gpc_robust_rls_update(gpc_rls_state_t* state,
    const gpc_robust_adaptive_t* robust,
    double y_new, double u_new)
{
    if (!state || !robust) return 0.0;

    /* Dead-zone: skip update if prediction error is small */
    if (robust->deadzone_enabled) {
        double y_hat = 0.0;
        uint32_t n = state->n_params;
        for (uint32_t i = 0; i < n; i++)
            y_hat += state->phi[i] * state->theta[i];
        double eps = y_new - y_hat;
        if (fabs(eps) < robust->deadzone_threshold) {
            state->pred_error = eps;
            return eps;
        }
    }

    /* Conditional update: only update when informative */
    if (robust->conditional_update_enabled) {
        double phi_norm = 0.0;
        uint32_t n = state->n_params;
        for (uint32_t i = 0; i < n; i++)
            phi_norm += state->phi[i] * state->phi[i];
        phi_norm = sqrt(phi_norm);
        if (phi_norm < robust->min_regressor_norm)
            return gpc_rls_update(state, y_new, u_new);
    }

    /* Standard RLS update */
    double pred_error = gpc_rls_update(state, y_new, u_new);

    /* Parameter projection */
    if (robust->projection_enabled && robust->param_min && robust->param_max) {
        for (uint32_t i = 0; i < state->n_params; i++) {
            if (state->theta[i] < robust->param_min[i])
                state->theta[i] = robust->param_min[i];
            if (state->theta[i] > robust->param_max[i])
                state->theta[i] = robust->param_max[i];
        }
    }

    /* Covariance leakage */
    if (robust->leakage_enabled) {
        uint32_t n = state->n_params;
        for (uint32_t i = 0; i < n; i++)
            state->P[i * n + i] += robust->leakage_factor;
    }

    return pred_error;
}
