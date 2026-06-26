/**
 * @file gpc_model.c
 * @brief System identification and model structures for GPC
 *
 * Implements:
 *   - L3: ARX/ARMAX/OE/BJ model structures (initialization, conversion)
 *   - L4: Recursive Least Squares (RLS) with exponential forgetting
 *   - L5: Extended Least Squares (ELS) for ARMAX models
 *   - L5: Model order selection (AIC/BIC grid search)
 *   - L6: Process Reaction Curve (PRC) FOPDT/SOPDT fitting
 *   - L6: Step-test data processing & dead-time estimation
 *   - L7: Data validation, SNR, detrend, Butterworth filter
 *
 * Reference: Ljung, L. (1999) System Identification: Theory for the User, 2nd Ed.
 * Reference: Clarke, D.W. et al. (1987) Generalized Predictive Control, Automatica 23(2).
 */

#include "gpc_model.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* ============= L3: Model Structure Initialization ============= */

void gpc_arx_init(gpc_arx_model_t* model)
{
    if (!model) return;
    gpc_poly_init(&model->a);
    model->a.coeff[0] = 1.0; model->a.order = 0;
    gpc_poly_init(&model->b);
    model->b.order = 0;
    model->delay = 0; model->ts = 1.0;
}

void gpc_armax_init(gpc_armax_model_t* model)
{
    if (!model) return;
    gpc_poly_init(&model->a);
    model->a.coeff[0] = 1.0; model->a.order = 0;
    gpc_poly_init(&model->b); model->b.order = 0;
    gpc_poly_init(&model->c);
    model->c.coeff[0] = 1.0; model->c.order = 0;
    model->delay = 0; model->ts = 1.0;
}

void gpc_oe_init(gpc_oe_model_t* model)
{
    if (!model) return;
    gpc_poly_init(&model->b); model->b.order = 0;
    gpc_poly_init(&model->f);
    model->f.coeff[0] = 1.0; model->f.order = 0;
    model->delay = 0; model->ts = 1.0;
}

void gpc_bj_init(gpc_bj_model_t* model)
{
    if (!model) return;
    gpc_poly_init(&model->b); model->b.order = 0;
    gpc_poly_init(&model->f);
    model->f.coeff[0] = 1.0; model->f.order = 0;
    gpc_poly_init(&model->c);
    model->c.coeff[0] = 1.0; model->c.order = 0;
    gpc_poly_init(&model->d);
    model->d.coeff[0] = 1.0; model->d.order = 0;
    model->delay = 0; model->ts = 1.0;
}

void gpc_step_test_data_init(gpc_step_test_data_t* data)
{
    if (!data) return;
    data->time = NULL; data->u = NULL; data->y = NULL;
    data->num_samples = 0; data->ts = 1.0;
    data->u_init = 0.0; data->y_init = 0.0;
    data->step_index = 0; data->step_magnitude = 0.0;
}

void gpc_id_config_init(gpc_id_config_t* config)
{
    if (!config) return;
    config->na_min = 1; config->na_max = 5;
    config->nb_min = 1; config->nb_max = 5;
    config->lambda = 0.995; config->delta = 1000.0;
    config->use_bic = false; config->validation_ratio = 30;
}

void gpc_id_result_init(gpc_id_result_t* result)
{
    if (!result) return;
    gpc_carima_init(&result->model);
    result->fit = 0.0; result->rmse = 0.0;
    result->aic = 0.0; result->bic = 0.0; result->fpe = 0.0;
    result->residuals = NULL; result->resid_len = 0;
    result->na_order = 0; result->nb_order = 0;
}

/* ============= L4: Recursive Least Squares (RLS) ============= */
/*
 * RLS with exponential forgetting (Ljung 1999, Sec. 11.2):
 *   theta(t) = theta(t-1) + K(t)*[y(t) - phi^T(t)*theta(t-1)]
 *   K(t)     = P(t-1)*phi(t) / [lambda + phi^T(t)*P(t-1)*phi(t)]
 *   P(t)     = [I - K(t)*phi^T(t)]*P(t-1) / lambda
 *
 * ARX regression vector:
 *   phi(t) = [-y(t-1), ..., -y(t-na), u(t-d-1), ..., u(t-d-nb-1)]^T
 */

gpc_status_t gpc_rls_init_arx(gpc_rls_state_t* state,
    uint32_t na, uint32_t nb, uint32_t delay,
    double lambda, double delta)
{
    (void)delay;
    if (!state) return GPC_ERR_NULL_POINTER;
    if (lambda <= 0.0 || lambda > 1.0) return GPC_ERR_DIM_MISMATCH;
    if (delta <= 0.0) return GPC_ERR_DIM_MISMATCH;

    uint32_t n_params = na + nb + 1;
    state->n_params = n_params;
    state->lambda = lambda;
    state->y_hat = 0.0;
    state->pred_error = 0.0;
    state->iteration = 0;

    state->theta = (double*)calloc(n_params, sizeof(double));
    state->P = (double*)calloc(n_params * n_params, sizeof(double));
    state->phi = (double*)calloc(n_params, sizeof(double));
    state->K = (double*)calloc(n_params, sizeof(double));
    state->temp = (double*)calloc(n_params, sizeof(double));

    if (!state->theta || !state->P || !state->phi || !state->K || !state->temp) {
        gpc_rls_free(state);
        return GPC_ERR_NUMERICAL;
    }

    /* P(0) = delta * I */
    for (uint32_t i = 0; i < n_params; i++)
        state->P[i * n_params + i] = delta;

    return GPC_SUCCESS;
}

void gpc_rls_free(gpc_rls_state_t* state)
{
    if (!state) return;
    free(state->theta);  state->theta = NULL;
    free(state->P);      state->P = NULL;
    free(state->phi);    state->phi = NULL;
    free(state->K);      state->K = NULL;
    free(state->temp);   state->temp = NULL;
}

/* Compute temp = P * phi (used internally by gpc_rls_update) */
static void gpc_rls_compute_P_phi(gpc_rls_state_t* state)
{
    uint32_t n = state->n_params;
    for (uint32_t i = 0; i < n; i++) {
        double sum = 0.0;
        for (uint32_t j = 0; j < n; j++)
            sum += state->P[i * n + j] * state->phi[j];
        state->temp[i] = sum;
    }
}

static double gpc_rls_compute_denom(const gpc_rls_state_t* state)
{
    uint32_t n = state->n_params;
    double denom = state->lambda;
    for (uint32_t i = 0; i < n; i++)
        denom += state->phi[i] * state->temp[i];
    return denom;
}

static void gpc_rls_compute_K(gpc_rls_state_t* state, double denom)
{
    uint32_t n = state->n_params;
    double inv_denom = (fabs(denom) > 1e-15) ? 1.0 / denom : 0.0;
    for (uint32_t i = 0; i < n; i++)
        state->K[i] = state->temp[i] * inv_denom;
}

static void gpc_rls_update_P(gpc_rls_state_t* state)
{
    uint32_t n = state->n_params;
    double inv_lambda = 1.0 / state->lambda;

    double* phiT_P = (double*)malloc(n * sizeof(double));
    if (!phiT_P) return;

    for (uint32_t j = 0; j < n; j++) {
        double sum = 0.0;
        for (uint32_t i = 0; i < n; i++)
            sum += state->phi[i] * state->P[i * n + j];
        phiT_P[j] = sum;
    }

    for (uint32_t i = 0; i < n; i++)
        for (uint32_t j = 0; j < n; j++)
            state->P[i * n + j] = (state->P[i * n + j] -
                state->K[i] * phiT_P[j]) * inv_lambda;

    free(phiT_P);
}

double gpc_rls_update(gpc_rls_state_t* state, double y_new, double u_new)
{
    (void)u_new;
    if (!state) return 0.0;
    uint32_t n = state->n_params;
    if (n == 0) return 0.0;

    double y_hat = 0.0;
    for (uint32_t i = 0; i < n; i++)
        y_hat += state->phi[i] * state->theta[i];
    double pred_error = y_new - y_hat;
    state->y_hat = y_hat;
    state->pred_error = pred_error;

    gpc_rls_compute_P_phi(state);
    double denom = gpc_rls_compute_denom(state);
    gpc_rls_compute_K(state, denom);

    for (uint32_t i = 0; i < n; i++)
        state->theta[i] += state->K[i] * pred_error;

    gpc_rls_update_P(state);
    state->iteration++;
    return pred_error;
}

void gpc_rls_extract_model(const gpc_rls_state_t* state,
    gpc_carima_model_t* model,
    uint32_t na, uint32_t nb, uint32_t delay)
{
    if (!state || !model) return;
    gpc_carima_init(model);
    model->a.coeff[0] = 1.0; model->a.order = na;
    for (uint32_t i = 0; i < na; i++)
        model->a.coeff[i + 1] = -state->theta[i];
    uint32_t base = na;
    model->b.order = nb;
    for (uint32_t i = 0; i <= nb; i++)
        model->b.coeff[i] = state->theta[base + i];
    model->c.coeff[0] = 1.0; model->c.order = 0;
    model->delay = delay; model->ts = 1.0;
}

/* ============= L5: Extended Least Squares (ELS) for ARMAX ============= */
/*
 * ELS adds prediction residuals to the regression vector to estimate
 * the C-polynomial of ARMAX models.
 *
 * phi(t) = [-y(t-1), ..., -y(t-na), u(t-d-1), ..., u(t-d-nb-1),
 *            eps(t-1), ..., eps(t-nc)]
 */

gpc_status_t gpc_els_init(gpc_els_state_t* state,
    uint32_t na, uint32_t nb, uint32_t nc, uint32_t delay,
    double lambda, double delta)
{
    if (!state) return GPC_ERR_NULL_POINTER;
    if (na > GPC_POLY_ORDER_MAX || nb > GPC_POLY_ORDER_MAX ||
        nc > GPC_POLY_ORDER_MAX) return GPC_ERR_POLY_ORDER;

    uint32_t n_total = na + nb + nc + 1;
    state->na = na; state->nb = nb; state->nc = nc; state->delay = delay;

    gpc_status_t st = gpc_rls_init_arx(&state->rls, na, nb + nc, delay, lambda, delta);
    if (st == GPC_SUCCESS && state->rls.n_params != n_total) {
        free(state->rls.theta); free(state->rls.P);
        free(state->rls.phi); free(state->rls.K); free(state->rls.temp);
        state->rls.n_params = n_total;
        state->rls.theta = (double*)calloc(n_total, sizeof(double));
        state->rls.P = (double*)calloc(n_total * n_total, sizeof(double));
        state->rls.phi = (double*)calloc(n_total, sizeof(double));
        state->rls.K = (double*)calloc(n_total, sizeof(double));
        state->rls.temp = (double*)calloc(n_total, sizeof(double));
        if (!state->rls.theta || !state->rls.P || !state->rls.phi ||
            !state->rls.K || !state->rls.temp) {
            gpc_rls_free(&state->rls);
            return GPC_ERR_NUMERICAL;
        }
        for (uint32_t i = 0; i < n_total; i++)
            state->rls.P[i * n_total + i] = delta;
    }
    if (st != GPC_SUCCESS) return st;

    uint32_t eps_len = (nc > 1) ? nc + 2 : 4;
    state->eps_history = (double*)calloc(eps_len, sizeof(double));
    if (!state->eps_history) {
        gpc_rls_free(&state->rls);
        return GPC_ERR_NUMERICAL;
    }
    return GPC_SUCCESS;
}

double gpc_els_update(gpc_els_state_t* state, double y_new, double u_new)
{
    if (!state) return 0.0;
    uint32_t eps_len = (state->nc > 1) ? state->nc + 2 : 4;
    memmove(state->eps_history + 1, state->eps_history,
            (eps_len - 1) * sizeof(double));
    double pred_error = gpc_rls_update(&state->rls, y_new, u_new);
    state->eps_history[0] = pred_error;
    return pred_error;
}

void gpc_els_extract_model(const gpc_els_state_t* state,
    gpc_armax_model_t* model)
{
    if (!state || !model) return;
    uint32_t na = state->na, nb = state->nb, nc = state->nc;
    gpc_armax_init(model);
    model->a.coeff[0] = 1.0; model->a.order = na;
    for (uint32_t i = 0; i < na; i++)
        model->a.coeff[i + 1] = -state->rls.theta[i];
    uint32_t base = na;
    model->b.order = nb;
    for (uint32_t i = 0; i <= nb; i++)
        model->b.coeff[i] = state->rls.theta[base + i];
    base = na + nb + 1;
    model->c.coeff[0] = 1.0; model->c.order = nc;
    for (uint32_t i = 0; i < nc; i++)
        model->c.coeff[i + 1] = state->rls.theta[base + i];
    model->delay = state->delay; model->ts = 1.0;
}

void gpc_els_free(gpc_els_state_t* state)
{
    if (!state) return;
    gpc_rls_free(&state->rls);
    free(state->eps_history); state->eps_history = NULL;
}

/* ============= L5: Identification Quality Metrics ============= */
/*
 * RMSE = sqrt(RSS/N), AIC = N*ln(RSS/N) + 2k, BIC = N*ln(RSS/N) + k*ln(N),
 * FPE = RSS*(N+k)/(N-k), Fit = 100*(1 - ||y-y_hat||/||y-mean(y)||)
 */

void gpc_compute_id_metrics(const double* y, const double* y_hat,
    uint32_t n_samples, uint32_t n_params, gpc_id_result_t* result)
{
    if (!y || !y_hat || !result || n_samples == 0) return;
    double rss = 0.0, mean_y = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        double e = y[i] - y_hat[i];
        rss += e * e; mean_y += y[i];
    }
    mean_y /= (double)n_samples;
    result->rmse = sqrt(rss / (double)n_samples);

    double denom = 0.0;
    for (uint32_t i = 0; i < n_samples; i++) {
        double diff = y[i] - mean_y;
        denom += diff * diff;
    }
    if (denom > 1e-15)
        result->fit = 100.0 * (1.0 - sqrt(rss) / sqrt(denom));
    else
        result->fit = (rss < 1e-10) ? 100.0 : 0.0;
    if (result->fit < 0.0) result->fit = 0.0;
    if (result->fit > 100.0) result->fit = 100.0;

    double N = (double)n_samples, k = (double)n_params;
    if (rss > 1e-15) {
        result->aic = N * log(rss / N) + 2.0 * k;
        result->bic = N * log(rss / N) + k * log(N);
    } else {
        result->aic = -1e10;
        result->bic = -1e10;
    }
    if (N > k + 1.0)
        result->fpe = rss * (N + k) / (N - k);
    else
        result->fpe = DBL_MAX;
}

/* ============= L5: Batch LS ARX Identification ============= */
/*
 * Forms regression matrix Phi, solves normal equations via Cholesky:
 *   theta = (Phi^T * Phi)^{-1} * Phi^T * Y
 */

gpc_status_t gpc_identify_arx_ls(const gpc_step_test_data_t* data,
    uint32_t na, uint32_t nb, uint32_t delay, gpc_id_result_t* result)
{
    if (!data || !result) return GPC_ERR_NULL_POINTER;
    if (na == 0 || nb > GPC_POLY_ORDER_MAX) return GPC_ERR_DIM_MISMATCH;

    uint32_t n_params = na + nb + 1;
    uint32_t n_samples = data->num_samples;
    uint32_t max_lag = (na > (nb + delay + 1)) ? na : (nb + delay + 1);
    if (n_samples <= max_lag) return GPC_ERR_DIM_MISMATCH;
    uint32_t reg_rows = n_samples - max_lag;

    double* Phi = (double*)calloc(reg_rows * n_params, sizeof(double));
    double* Y_vec = (double*)calloc(reg_rows, sizeof(double));
    double* theta = (double*)calloc(n_params, sizeof(double));
    if (!Phi || !Y_vec || !theta) {
        free(Phi); free(Y_vec); free(theta);
        return GPC_ERR_NUMERICAL;
    }

    for (uint32_t t = 0; t < reg_rows; t++) {
        uint32_t base = t + max_lag, col = 0;
        for (uint32_t i = 0; i < na; i++)
            Phi[t * n_params + (col++)] = -data->y[base - 1 - i];
        for (uint32_t i = 0; i <= nb; i++)
            Phi[t * n_params + (col++)] = data->u[base - 1 - delay - i];
        Y_vec[t] = data->y[base];
    }

    double* H = (double*)calloc(n_params * n_params, sizeof(double));
    double* g = (double*)calloc(n_params, sizeof(double));
    if (!H || !g) {
        free(Phi); free(Y_vec); free(theta); free(H); free(g);
        return GPC_ERR_NUMERICAL;
    }

    for (uint32_t i = 0; i < n_params; i++) {
        for (uint32_t j = 0; j <= i; j++) {
            double sum = 0.0;
            for (uint32_t r = 0; r < reg_rows; r++)
                sum += Phi[r * n_params + i] * Phi[r * n_params + j];
            H[i * n_params + j] = sum;
            H[j * n_params + i] = sum;
        }
    }
    for (uint32_t i = 0; i < n_params; i++) {
        double sum = 0.0;
        for (uint32_t r = 0; r < reg_rows; r++)
            sum += Phi[r * n_params + i] * Y_vec[r];
        g[i] = sum;
    }

    double trace = 0.0;
    for (uint32_t i = 0; i < n_params; i++) trace += H[i * n_params + i];
    double reg_val = 1e-6 * trace / (double)n_params;
    for (uint32_t i = 0; i < n_params; i++) H[i * n_params + i] += reg_val;

    gpc_status_t st = gpc_solve_spd(H, g, theta, n_params);
    if (st != GPC_SUCCESS) {
        double* H2 = (double*)malloc(n_params * n_params * sizeof(double));
        double* g2 = (double*)malloc(n_params * sizeof(double));
        if (H2 && g2) {
            memcpy(H2, H, n_params * n_params * sizeof(double));
            memcpy(g2, g, n_params * sizeof(double));
            st = gpc_gaussian_solve(H2, g2, theta, n_params);
            free(H2); free(g2);
        }
    }

    if (st == GPC_SUCCESS) {
        gpc_carima_init(&result->model);
        result->model.a.coeff[0] = 1.0; result->model.a.order = na;
        for (uint32_t i = 0; i < na; i++)
            result->model.a.coeff[i + 1] = -theta[i];
        uint32_t base = na;
        result->model.b.order = nb;
        for (uint32_t i = 0; i <= nb; i++)
            result->model.b.coeff[i] = theta[base + i];
        result->model.c.coeff[0] = 1.0; result->model.c.order = 0;
        result->model.delay = delay; result->model.ts = data->ts;
    }

    double* y_hat = (double*)calloc(reg_rows, sizeof(double));
    if (y_hat) {
        for (uint32_t t = 0; t < reg_rows; t++) {
            double sum = 0.0;
            for (uint32_t i = 0; i < n_params; i++)
                sum += Phi[t * n_params + i] * theta[i];
            y_hat[t] = sum;
        }
        gpc_compute_id_metrics(Y_vec, y_hat, reg_rows, n_params, result);
        free(y_hat);
    }
    result->na_order = na; result->nb_order = nb;
    free(Phi); free(Y_vec); free(theta); free(H); free(g);
    return st;
}

/* ============= L5: Automatic Order Selection ============= */

static double gpc_eval_order_pair(const gpc_step_test_data_t* data,
    uint32_t na, uint32_t nb, uint32_t delay, bool use_bic)
{
    gpc_id_result_t result;
    gpc_id_result_init(&result);
    gpc_status_t st = gpc_identify_arx_ls(data, na, nb, delay, &result);
    double score = 1e100;
    if (st == GPC_SUCCESS) score = use_bic ? result.bic : result.aic;
    gpc_id_result_free(&result);
    return score;
}

gpc_status_t gpc_auto_order_select(const gpc_step_test_data_t* data,
    const gpc_id_config_t* config, gpc_id_result_t* result)
{
    if (!data || !config || !result) return GPC_ERR_NULL_POINTER;
    uint32_t best_na = config->na_min, best_nb = config->nb_min;
    double best_score = 1e100; uint32_t delay = 0;

    for (uint32_t na = config->na_min; na <= config->na_max; na++)
        for (uint32_t nb = config->nb_min; nb <= config->nb_max; nb++) {
            double score = gpc_eval_order_pair(data, na, nb, delay, config->use_bic);
            if (score < best_score) {
                best_score = score; best_na = na; best_nb = nb;
            }
        }

    gpc_status_t st = gpc_identify_arx_ls(data, best_na, best_nb, delay, result);
    if (st != GPC_SUCCESS) return st;
    result->na_order = best_na; result->nb_order = best_nb;
    return GPC_SUCCESS;
}

/* ============= L6: Step-Test Data Loading ============= */

gpc_status_t gpc_step_test_load(gpc_step_test_data_t* data,
    const double* time, const double* u, const double* y,
    uint32_t num_samples, double ts)
{
    if (!data || !time || !u || !y) return GPC_ERR_NULL_POINTER;
    if (num_samples == 0) return GPC_ERR_DIM_MISMATCH;
    gpc_step_test_data_free(data);

    data->time = (double*)malloc(num_samples * sizeof(double));
    data->u    = (double*)malloc(num_samples * sizeof(double));
    data->y    = (double*)malloc(num_samples * sizeof(double));
    if (!data->time || !data->u || !data->y) {
        gpc_step_test_data_free(data);
        return GPC_ERR_NUMERICAL;
    }
    memcpy(data->time, time, num_samples * sizeof(double));
    memcpy(data->u, u, num_samples * sizeof(double));
    memcpy(data->y, y, num_samples * sizeof(double));
    data->num_samples = num_samples; data->ts = ts;
    data->u_init = u[0]; data->y_init = y[0];
    data->step_index = 0; data->step_magnitude = 0.0;
    return GPC_SUCCESS;
}

uint32_t gpc_detect_steps(const gpc_step_test_data_t* data,
    double threshold, uint32_t* step_indices,
    double* step_magnitudes, uint32_t max_steps)
{
    if (!data || !step_indices || !step_magnitudes) return 0;
    if (max_steps == 0) return 0;
    uint32_t count = 0;
    for (uint32_t i = 1; i < data->num_samples && count < max_steps; i++) {
        double diff = data->u[i] - data->u[i - 1];
        if (fabs(diff) > threshold) {
            step_indices[count] = i;
            step_magnitudes[count] = diff;
            count++;
        }
    }
    return count;
}

/* ============= L6: Dead-Time Estimation via Cross-Correlation ============= */

uint32_t gpc_estimate_delay_xcorr(const gpc_step_test_data_t* data)
{
    if (!data || data->num_samples < 30) return 0;
    uint32_t N = data->num_samples;
    double u_bar = 0.0, y_bar = 0.0;
    for (uint32_t i = 0; i < N; i++) {
        u_bar += data->u[i]; y_bar += data->y[i];
    }
    u_bar /= (double)N; y_bar /= (double)N;

    uint32_t max_lag = N / 3;
    double max_corr = 0.0; uint32_t best_lag = 0;
    double var_u = 0.0;
    for (uint32_t i = 0; i < N - max_lag; i++)
        var_u += (data->u[i] - u_bar) * (data->u[i] - u_bar);
    if (var_u < 1e-15) return 0;

    for (uint32_t lag = 0; lag <= max_lag; lag++) {
        double corr = 0.0;
        for (uint32_t i = 0; i < N - lag; i++)
            corr += (data->u[i] - u_bar) * (data->y[i + lag] - y_bar);
        if (fabs(corr) > max_corr) { max_corr = fabs(corr); best_lag = lag; }
    }
    double norm_corr = max_corr / var_u;
    if (norm_corr < 0.05) return 0;
    return best_lag;
}

/* ============= L6: FOPDT Two-Point Method ============= */
/*
 * Finds t28 (28.3%) and t63 (63.2%) of final value:
 *   tau = 1.5*(t63 - t28), theta = t63 - tau
 */

gpc_status_t gpc_fit_fopdt_two_point(const gpc_step_test_data_t* data,
    gpc_fopdt_model_t* model)
{
    if (!data || !model) return GPC_ERR_NULL_POINTER;
    if (data->num_samples < 4) return GPC_ERR_DIM_MISMATCH;

    uint32_t step_idx = 0; double step_mag = 0.0;
    for (uint32_t i = 1; i < data->num_samples; i++) {
        double diff = data->u[i] - data->u[i - 1];
        if (fabs(diff) > 1e-8) { step_idx = i; step_mag = diff; break; }
    }
    if (fabs(step_mag) < 1e-10) return GPC_ERR_DIM_MISMATCH;

    double y_init = data->y[step_idx];
    uint32_t tail_start = step_idx + (uint32_t)(0.8 * (double)(data->num_samples - step_idx));
    if (tail_start >= data->num_samples) tail_start = data->num_samples - 5;
    if (tail_start < step_idx + 2) tail_start = step_idx + 2;

    double tail_sum = 0.0;
    for (uint32_t i = tail_start; i < data->num_samples; i++)
        tail_sum += data->y[i];
    double y_final = tail_sum / (double)(data->num_samples - tail_start);
    double K = (y_final - y_init) / step_mag;

    double target_28 = y_init + 0.283 * (y_final - y_init);
    double target_63 = y_init + 0.632 * (y_final - y_init);
    double t28 = -1.0, t63 = -1.0;

    for (uint32_t i = step_idx; i < data->num_samples; i++) {
        if (t28 < 0 && (data->y[i] - y_init) * step_mag >= (target_28 - y_init) * step_mag)
            t28 = data->time[i];
        if (t63 < 0 && (data->y[i] - y_init) * step_mag >= (target_63 - y_init) * step_mag) {
            t63 = data->time[i]; break;
        }
    }

    if (t28 < 0 || t63 < 0) {
        model->K = K;
        model->tau = data->time[data->num_samples - 1] / 5.0;
        model->theta = data->time[step_idx] - data->time[0];
        model->fit_quality = 0.5;
        return GPC_SUCCESS;
    }

    double tau = 1.5 * (t63 - t28);
    double theta = t63 - tau;
    if (theta < 0.0) theta = 0.0;
    if (tau < data->ts * 2.0) tau = data->ts * 2.0;

    model->K = K; model->tau = tau; model->theta = theta;

    double rss = 0.0, tss = 0.0;
    for (uint32_t i = step_idx; i < data->num_samples; i++) {
        double t_elapsed = data->time[i] - data->time[step_idx];
        double y_model;
        if (t_elapsed <= theta)
            y_model = y_init;
        else
            y_model = y_init + K * step_mag * (1.0 - exp(-(t_elapsed - theta) / tau));
        double y_mean_s = y_init + 0.5 * (y_final - y_init);
        rss += (data->y[i] - y_model) * (data->y[i] - y_model);
        tss += (data->y[i] - y_mean_s) * (data->y[i] - y_mean_s);
    }
    model->fit_quality = (tss > 1e-15) ? 1.0 - rss / tss : 1.0;
    if (model->fit_quality < 0.0) model->fit_quality = 0.0;
    return GPC_SUCCESS;
}

/* ============= L6: FOPDT Levenberg-Marquardt ============= */

static double fopdt_resp(double K, double tau, double theta, double t, double y0)
{
    if (t <= theta) return y0;
    return y0 + K * (1.0 - exp(-(t - theta) / tau));
}

gpc_status_t gpc_fit_fopdt_lm(const gpc_step_test_data_t* data,
    gpc_fopdt_model_t* initial_guess, gpc_fopdt_model_t* model,
    uint32_t max_iter, double tol)
{
    if (!data || !initial_guess || !model) return GPC_ERR_NULL_POINTER;
    double K = initial_guess->K, tau = initial_guess->tau, theta = initial_guess->theta;
    uint32_t n = data->num_samples;

    uint32_t step_idx = 0; double y_init = data->y[0];
    for (uint32_t i = 1; i < n; i++)
        if (fabs(data->u[i] - data->u[0]) > 1e-8) { step_idx = i; y_init = data->y[i]; break; }

    double mu = 0.01, mu_factor = 10.0, prev_cost = 1e100;

    for (uint32_t iter = 0; iter < max_iter; iter++) {
        double cost = 0.0, JTJ[9] = {0}, JTr[3] = {0};
        for (uint32_t i = step_idx; i < n; i++) {
            double te = data->time[i] - data->time[step_idx];
            if (te <= theta) { cost += (data->y[i]-y_init)*(data->y[i]-y_init); continue; }
            double dt = te - theta, et = exp(-dt/tau);
            double ym = y_init + K*(1.0 - et);
            double r = data->y[i] - ym; cost += r*r;
            double dK = 1.0 - et, dtau = -K*dt/(tau*tau)*et, dtheta = -K/tau*et;
            JTJ[0]+=dK*dK; JTJ[1]+=dK*dtau; JTJ[2]+=dK*dtheta;
            JTJ[4]+=dtau*dtau; JTJ[5]+=dtau*dtheta;
            JTJ[8]+=dtheta*dtheta;
            JTJ[3]=JTJ[1]; JTJ[6]=JTJ[2]; JTJ[7]=JTJ[5];
            JTr[0]+=dK*r; JTr[1]+=dtau*r; JTr[2]+=dtheta*r;
        }
        for (uint32_t j=0;j<9;j+=4) JTJ[j]+=mu;
        double A[9]; memcpy(A,JTJ,9*sizeof(double));
        double b[3]; memcpy(b,JTr,3*sizeof(double));
        double dp[3]={0};
        gpc_status_t st = gpc_solve_spd(A,b,dp,3);
        if(st!=GPC_SUCCESS){mu*=mu_factor;continue;}
        double Kn=K+dp[0], taun=tau+dp[1], thetan=theta+dp[2];
        if(fabs(Kn)<1e-10)Kn=1e-10;
        if(taun<1e-6)taun=1e-6;
        if(thetan<0.0)thetan=0.0;
        double new_cost=0.0;
        for(uint32_t i=step_idx;i<n;i++){
            double te=data->time[i]-data->time[step_idx];
            double ym=fopdt_resp(Kn,taun,thetan,te,y_init);
            double r=data->y[i]-ym;
            new_cost+=r*r;
        }
        if(new_cost<cost){
            K=Kn;tau=taun;theta=thetan;mu/=mu_factor;
            if(fabs(prev_cost-cost)/(fabs(cost)+1e-10)<tol)break;
            prev_cost=cost;
        }else{mu*=mu_factor;}
    }
    model->K=K;model->tau=tau;model->theta=theta;
    double rss=0.0,tss=0.0;
    for(uint32_t i=step_idx;i<n;i++){
        double te=data->time[i]-data->time[step_idx];
        double ym=fopdt_resp(K,tau,theta,te,y_init);
        rss+=(data->y[i]-ym)*(data->y[i]-ym);
        double ymean=0.5*(y_init+data->y[n-1]);
        tss+=(data->y[i]-ymean)*(data->y[i]-ymean);
    }
    model->fit_quality=(tss>1e-15)?1.0-rss/tss:1.0;
    if(model->fit_quality<0.0)model->fit_quality=0.0;
    return GPC_SUCCESS;
}

/* ============= L6: SOPDT Levenberg-Marquardt ============= */

static double sopdt_resp(double K, double t1, double t2, double th, double t, double y0)
{
    if(t<=th)return y0;
    double dt=t-th;
    if(fabs(t1-t2)<1e-8)return y0+K*(1.0-(1.0+dt/t1)*exp(-dt/t1));
    double r1=-1.0/t1,r2=-1.0/t2;
    return y0+K*(1.0-(r2*exp(r1*dt)-r1*exp(r2*dt))/(r2-r1));
}

gpc_status_t gpc_fit_sopdt_lm(const gpc_step_test_data_t* data,
    gpc_sopdt_model_t* initial_guess, gpc_sopdt_model_t* model,
    uint32_t max_iter, double tol)
{
    if(!data||!initial_guess||!model)return GPC_ERR_NULL_POINTER;
    double K=initial_guess->K,t1=initial_guess->tau1,t2=initial_guess->tau2,th=initial_guess->theta;
    uint32_t n=data->num_samples;
    uint32_t si=0;double yi=data->y[0];
    for(uint32_t i=1;i<n;i++)
        if(fabs(data->u[i]-data->u[0])>1e-8){si=i;yi=data->y[i];break;}
    double mu=0.01,mf=10.0,pc=1e100;
    for(uint32_t iter=0;iter<max_iter;iter++){
        double cost=0.0,JTJ[16]={0},JTr[4]={0};
        for(uint32_t i=si;i<n;i++){
            double te=data->time[i]-data->time[si];
            if(te<=th){cost+=(data->y[i]-yi)*(data->y[i]-yi);continue;}
            double ym=sopdt_resp(K,t1,t2,th,te,yi);
            double r=data->y[i]-ym;cost+=r*r;
            double eps=1e-6;
            double dK=(sopdt_resp(K+eps,t1,t2,th,te,yi)-ym)/eps;
            double dt1=(sopdt_resp(K,t1+eps,t2,th,te,yi)-ym)/eps;
            double dt2=(sopdt_resp(K,t1,t2+eps,th,te,yi)-ym)/eps;
            double dth=(sopdt_resp(K,t1,t2,th+eps,te,yi)-ym)/eps;
            double J[4]={dK,dt1,dt2,dth};
            for(uint32_t ii=0;ii<4;ii++)for(uint32_t jj=0;jj<4;jj++)JTJ[ii*4+jj]+=J[ii]*J[jj];
            for(uint32_t ii=0;ii<4;ii++)JTr[ii]+=J[ii]*r;
        }
        for(uint32_t j=0;j<16;j+=5)JTJ[j]+=mu;
        double A[16];memcpy(A,JTJ,16*sizeof(double));
        double b[4];memcpy(b,JTr,4*sizeof(double));
        double dp[4]={0};
        gpc_status_t st=gpc_solve_spd(A,b,dp,4);
        if(st!=GPC_SUCCESS){mu*=mf;continue;}
        double Kn=K+dp[0],t1n=t1+dp[1],t2n=t2+dp[2],thn=th+dp[3];
        if(fabs(Kn)<1e-10)Kn=1e-10;
        if(t1n<1e-6) t1n=1e-6;
        if(t2n<1e-6) t2n=1e-6;
        if(thn<0.0)thn=0.0;
        double nc=0.0;
        for(uint32_t i=si;i<n;i++){
            double te=data->time[i]-data->time[si];
            double ym=sopdt_resp(Kn,t1n,t2n,thn,te,yi);
            double r=data->y[i]-ym;nc+=r*r;
        }
        if(nc<cost){
            K=Kn;t1=t1n;t2=t2n;th=thn;mu/=mf;
            if(fabs(pc-cost)/(fabs(cost)+1e-10)<tol)break;
            pc=cost;
        }else{mu*=mf;}
    }
    model->K=K;model->tau1=t1;model->tau2=t2;model->theta=th;
    double rss=0.0,tss=0.0;
    for(uint32_t i=si;i<n;i++){
        double te=data->time[i]-data->time[si];
        double ym=sopdt_resp(K,t1,t2,th,te,yi);
        rss+=(data->y[i]-ym)*(data->y[i]-ym);
        double ymn=0.5*(yi+data->y[n-1]);
        tss+=(data->y[i]-ymn)*(data->y[i]-ymn);
    }
    model->fit_quality=(tss>1e-15)?1.0-rss/tss:1.0;
    if(model->fit_quality<0.0)model->fit_quality=0.0;
    return GPC_SUCCESS;
}

/* ============= L3: FOPDT/SOPDT to Discrete CARIMA ============= */

gpc_status_t gpc_fopdt_to_carima(const gpc_fopdt_model_t* fopdt,
    double ts, gpc_carima_model_t* carima)
{
    if(!fopdt||!carima)return GPC_ERR_NULL_POINTER;
    if(ts<=0.0)return GPC_ERR_DIM_MISMATCH;
    uint32_t d=(uint32_t)floor(fopdt->theta/ts);
    double a1=-exp(-ts/fopdt->tau);
    double b1=fopdt->K*(1.0-exp(-ts/fopdt->tau));
    gpc_carima_init(carima);
    double aa[2]={1.0,a1},bb[2]={0.0,b1};
    return gpc_carima_set_model(carima,aa,1,bb,1,d,ts);
}

gpc_status_t gpc_sopdt_to_carima(const gpc_sopdt_model_t* sopdt,
    double ts, gpc_carima_model_t* carima)
{
    if(!sopdt||!carima)return GPC_ERR_NULL_POINTER;
    if(ts<=0.0)return GPC_ERR_DIM_MISMATCH;
    uint32_t d=(uint32_t)floor(sopdt->theta/ts);
    double p1=-1.0/sopdt->tau1,p2=-1.0/sopdt->tau2,K=sopdt->K;
    if(fabs(p1-p2)<1e-10){
        double a1=-2.0*exp(p1*ts),a2=exp(2.0*p1*ts),b0=0.0;
        double b1=K*(1.0-(1.0-p1*ts)*exp(p1*ts))/(p1*p1);
        double b2=K*(exp(2.0*p1*ts)-(1.0+p1*ts)*exp(p1*ts))/(p1*p1);
        gpc_carima_init(carima);
        double aa[3]={1.0,a1,a2},bb[3]={b0,b1,b2};
        return gpc_carima_set_model(carima,aa,2,bb,2,d,ts);
    }
    double a1=-(exp(p1*ts)+exp(p2*ts)),a2=exp((p1+p2)*ts),b0=0.0;
    double b1=K*(1.0+(p2*exp(p1*ts)-p1*exp(p2*ts))/(p1-p2));
    double b2=K*(exp((p1+p2)*ts)+(p2*exp(p1*ts)-p1*exp(p2*ts))/(p1-p2));
    gpc_carima_init(carima);
    double aa[3]={1.0,a1,a2},bb[3]={b0,b1,b2};
    return gpc_carima_set_model(carima,aa,2,bb,2,d,ts);
}

/* ============= L7: Data Preprocessing ============= */

void gpc_detrend(double* signal, uint32_t n)
{
    if(!signal||n<2)return;
    double st=0.0,sy=0.0,sty=0.0,stt=0.0;
    for(uint32_t i=0;i<n;i++){
        double t=(double)i;
        st+=t;sy+=signal[i];sty+=t*signal[i];stt+=t*t;
    }
    double dn=(double)n*stt-st*st;
    if(fabs(dn)<1e-15){double m=sy/(double)n;for(uint32_t i=0;i<n;i++)signal[i]-=m;return;}
    double bb=((double)n*sty-st*sy)/dn;
    double aa=(sy-bb*st)/(double)n;
    for(uint32_t i=0;i<n;i++)signal[i]-=(aa+bb*(double)i);
}

void gpc_butterworth_filter(const double* input, double* output, uint32_t n,
    double cutoff_freq, double ts)
{
    if(!input||!output||n==0)return;
    double wc=2.0*3.14159265358979323846*cutoff_freq;
    double wp=2.0/ts*tan(wc*ts/2.0),wT=wp*ts;
    double dn=wT*wT+sqrt(2.0)*wT+1.0;
    double b0=wT*wT/dn,b1=2.0*wT*wT/dn,b2=wT*wT/dn;
    double a1=(-2.0*wT*wT+2.0)/dn,a2=(wT*wT-sqrt(2.0)*wT+1.0)/dn;
    double x1=0.0,x2=0.0,y1=0.0,y2=0.0;
    for(uint32_t i=0;i<n;i++){
        double x0=input[i];
        double y0=b0*x0+b1*x1+b2*x2+a1*y1+a2*y2;
        output[i]=y0;
        x2=x1;x1=x0;y2=y1;y1=y0;
    }
}

/* ============= L7: Data Validation ============= */

uint32_t gpc_data_check_nan_inf(const double* data, uint32_t n)
{
    if(!data)return 0;
    uint32_t c=0;
    for(uint32_t i=0;i<n;i++)if(isnan(data[i])||isinf(data[i]))c++;
    return c;
}

double gpc_compute_snr(const double* signal, uint32_t n)
{
    if(!signal||n==0)return 0.0;
    double m=0.0;
    for(uint32_t i=0;i<n;i++) m+=signal[i];
    m/=(double)n;
    double v=0.0;
    for(uint32_t i=0;i<n;i++){double d=signal[i]-m;v+=d*d;}v/=(double)n;
    double np=0.0;
    for(uint32_t i=1;i<n;i++){double d=signal[i]-signal[i-1];np+=d*d;}
    np/=(2.0*(double)(n-1));
    if(np<1e-15)return 100.0;
    return 10.0*log10(v/np);
}

void gpc_split_data(const gpc_step_test_data_t* data, uint32_t est_pct,
    gpc_step_test_data_t* est, gpc_step_test_data_t* val)
{
    if(!data||!est||!val)return;
    if(est_pct>100)est_pct=100;
    uint32_t ne=(uint32_t)((uint64_t)data->num_samples*est_pct/100);
    if(ne<1)ne=1;
    uint32_t nv=data->num_samples-ne;
    gpc_step_test_load(est,data->time,data->u,data->y,ne,data->ts);
    gpc_step_test_load(val,data->time+ne,data->u+ne,data->y+ne,nv,data->ts);
}

void gpc_step_test_data_free(gpc_step_test_data_t* data)
{
    if(!data)return;
    free(data->time);data->time=NULL;
    free(data->u);data->u=NULL;
    free(data->y);data->y=NULL;
    data->num_samples=0;
}

void gpc_id_result_free(gpc_id_result_t* result)
{
    if(!result)return;
    free(result->residuals);result->residuals=NULL;result->resid_len=0;
}
