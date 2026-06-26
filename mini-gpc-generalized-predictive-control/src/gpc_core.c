#include "gpc_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* L1: Configuration Management */

void gpc_config_init(gpc_config_t* config)
{
    if (!config) return;
    config->n1 = GPC_N1_DEFAULT;
    config->n2 = GPC_N2_DEFAULT;
    config->nu = GPC_NU_DEFAULT;
    config->lambda = GPC_LAMBDA_DEFAULT;
    config->alpha = 0.0;
    config->soft_constraints = false;
    config->soft_weight = 1.0;
}

bool gpc_config_validate(const gpc_config_t* config)
{
    if (!config) return false;
    if (config->n1 < GPC_N1_MIN) return false;
    if (config->n2 < config->n1) return false;
    if (config->n2 > GPC_N2_MAX) return false;
    if (config->nu < GPC_NU_MIN) return false;
    if (config->nu > config->n2) return false;
    if (config->nu > GPC_NU_MAX) return false;
    if (config->lambda < 0.0) return false;
    if (config->alpha < 0.0) return false;
    if (config->alpha >= 1.0) return false;
    return true;
}

const char* gpc_status_string(gpc_status_t status)
{
    switch (status) {
    case GPC_SUCCESS:          return "Success";
    case GPC_ERR_INFEASIBLE:   return "Infeasible QP - no solution exists";
    case GPC_ERR_MAX_ITER:     return "Maximum iterations exceeded";
    case GPC_ERR_SINGULAR:     return "Matrix is singular or ill-conditioned";
    case GPC_ERR_NULL_POINTER: return "NULL pointer argument";
    case GPC_ERR_DIM_MISMATCH: return "Dimension mismatch in arguments";
    case GPC_ERR_POLY_ORDER:   return "Polynomial order exceeds maximum";
    case GPC_ERR_NUMERICAL:    return "Numerical instability detected";
    case GPC_ERR_NOT_IMPL:     return "Feature not implemented";
    default:                   return "Unknown status code";
    }
}

/* L1: State Management */

gpc_status_t gpc_state_init(gpc_state_t* state, const gpc_config_t* config)
{
    if (!state || !config) return GPC_ERR_NULL_POINTER;
    if (!gpc_config_validate(config)) return GPC_ERR_DIM_MISMATCH;
    uint32_t n2 = config->n2;
    uint32_t nu = config->nu;
    uint32_t n_pred = n2 - config->n1 + 1;
    uint32_t max_past = n2 > 20 ? n2 : 20;
    state->past_y_cap = max_past + 2;
    state->past_y_len = 0;
    state->past_y = (double*)calloc(state->past_y_cap, sizeof(double));
    if (!state->past_y) { gpc_state_free(state); return GPC_ERR_NUMERICAL; }
    state->past_u_cap = max_past + 2;
    state->past_u_len = 0;
    state->past_u = (double*)calloc(state->past_u_cap, sizeof(double));
    if (!state->past_u) { gpc_state_free(state); return GPC_ERR_NUMERICAL; }
    state->future_du_len = nu;
    state->future_du = (double*)calloc(nu, sizeof(double));
    if (!state->future_du) { gpc_state_free(state); return GPC_ERR_NUMERICAL; }
    state->free_response_len = n_pred;
    state->free_response = (double*)calloc(n_pred, sizeof(double));
    if (!state->free_response) { gpc_state_free(state); return GPC_ERR_NUMERICAL; }
    state->G_rows = n_pred;
    state->G_cols = nu;
    state->G_matrix = (double*)calloc(n_pred * nu, sizeof(double));
    if (!state->G_matrix) { gpc_state_free(state); return GPC_ERR_NUMERICAL; }
    state->hessian_size = nu;
    state->hessian = (double*)calloc(nu * nu, sizeof(double));
    if (!state->hessian) { gpc_state_free(state); return GPC_ERR_NUMERICAL; }
    state->gradient_len = nu;
    state->gradient = (double*)calloc(nu, sizeof(double));
    if (!state->gradient) { gpc_state_free(state); return GPC_ERR_NUMERICAL; }
    state->current_y = 0.0;
    state->current_setpoint = 0.0;
    state->last_u = 0.0;
    state->iteration = 0;
    state->solver_status = GPC_SUCCESS;
    return GPC_SUCCESS;
}

void gpc_state_free(gpc_state_t* state)
{
    if (!state) return;
    free(state->past_y); state->past_y = NULL;
    free(state->past_u); state->past_u = NULL;
    free(state->future_du); state->future_du = NULL;
    free(state->free_response); state->free_response = NULL;
    free(state->G_matrix); state->G_matrix = NULL;
    free(state->hessian); state->hessian = NULL;
    free(state->gradient); state->gradient = NULL;
}

void gpc_state_reset(gpc_state_t* state)
{
    if (!state) return;
    memset(state->past_y, 0, state->past_y_cap * sizeof(double));
    memset(state->past_u, 0, state->past_u_cap * sizeof(double));
    memset(state->future_du, 0, state->future_du_len * sizeof(double));
    memset(state->free_response, 0, state->free_response_len * sizeof(double));
    memset(state->G_matrix, 0, state->G_rows * state->G_cols * sizeof(double));
    memset(state->hessian, 0, state->hessian_size * state->hessian_size * sizeof(double));
    memset(state->gradient, 0, state->gradient_len * sizeof(double));
    state->past_y_len = 0;
    state->past_u_len = 0;
    state->current_y = 0.0;
    state->current_setpoint = 0.0;
    state->last_u = 0.0;
    state->iteration = 0;
    state->solver_status = GPC_SUCCESS;
}

/* L1: Polynomial Operations */

void gpc_poly_init(gpc_polynomial_t* poly)
{
    if (!poly) return;
    memset(poly->coeff, 0, sizeof(poly->coeff));
    poly->order = 0;
}

gpc_status_t gpc_poly_set_coeff(gpc_polynomial_t* poly, uint32_t index, double value)
{
    if (!poly) return GPC_ERR_NULL_POINTER;
    if (index > GPC_POLY_ORDER_MAX) return GPC_ERR_POLY_ORDER;
    poly->coeff[index] = value;
    if (value != 0.0 && index > poly->order) poly->order = index;
    else if (value == 0.0 && index == poly->order) {
        while (poly->order > 0 && poly->coeff[poly->order] == 0.0) poly->order--;
    }
    return GPC_SUCCESS;
}

double gpc_poly_eval(const gpc_polynomial_t* poly, double z_inv)
{
    if (!poly) return 0.0;
    double result = 0.0;
    for (int32_t i = (int32_t)poly->order; i >= 0; i--)
        result = result * z_inv + poly->coeff[i];
    return result;
}

void gpc_poly_add(const gpc_polynomial_t* a, const gpc_polynomial_t* b, gpc_polynomial_t* c)
{
    if (!a || !b || !c) return;
    uint32_t max_order = (a->order > b->order) ? a->order : b->order;
    if (max_order > GPC_POLY_ORDER_MAX) max_order = GPC_POLY_ORDER_MAX;
    for (uint32_t i = 0; i <= max_order; i++) {
        double va = (i <= a->order) ? a->coeff[i] : 0.0;
        double vb = (i <= b->order) ? b->coeff[i] : 0.0;
        c->coeff[i] = va + vb;
    }
    c->order = 0;
    for (uint32_t i = max_order; i > 0; i--)
        if (fabs(c->coeff[i]) > 1e-15) { c->order = i; break; }
    for (uint32_t i = max_order + 1; i <= GPC_POLY_ORDER_MAX; i++) c->coeff[i] = 0.0;
}

void gpc_poly_mul(const gpc_polynomial_t* a, const gpc_polynomial_t* b, gpc_polynomial_t* c)
{
    if (!a || !b || !c) return;
    gpc_polynomial_t temp;
    gpc_poly_init(&temp);
    uint32_t result_order = a->order + b->order;
    if (result_order > GPC_POLY_ORDER_MAX) result_order = GPC_POLY_ORDER_MAX;
    for (uint32_t i = 0; i <= a->order; i++) {
        if (a->coeff[i] == 0.0) continue;
        for (uint32_t j = 0; j <= b->order; j++) {
            uint32_t k = i + j;
            if (k > GPC_POLY_ORDER_MAX) break;
            temp.coeff[k] += a->coeff[i] * b->coeff[j];
        }
    }
    temp.order = 0;
    for (uint32_t i = result_order; i > 0; i--)
        if (fabs(temp.coeff[i]) > 1e-15) { temp.order = i; break; }
    memcpy(c, &temp, sizeof(gpc_polynomial_t));
}

void gpc_poly_from_roots(const double* roots, uint32_t n, gpc_polynomial_t* p)
{
    if (!roots || !p || n == 0) {
        if (p) { gpc_poly_init(p); p->coeff[0] = 1.0; }
        return;
    }
    gpc_polynomial_t acc; gpc_poly_init(&acc);
    acc.coeff[1] = 1.0; acc.order = 1;
    gpc_polynomial_t factor;
    for (uint32_t i = 0; i < n; i++) {
        gpc_poly_init(&factor);
        factor.coeff[0] = -roots[i]; factor.coeff[1] = 1.0; factor.order = 1;
        gpc_polynomial_t product;
        gpc_poly_mul(&acc, &factor, &product);
        memcpy(&acc, &product, sizeof(gpc_polynomial_t));
    }
    memcpy(p, &acc, sizeof(gpc_polynomial_t));
    if (p->order > 0 && fabs(p->coeff[p->order] - 1.0) > 1e-12) {
        double lead = p->coeff[p->order];
        if (fabs(lead) > 1e-15)
            for (uint32_t i = 0; i <= p->order; i++) p->coeff[i] /= lead;
    }
}

void gpc_poly_to_array(const gpc_polynomial_t* poly, double* dest, uint32_t len)
{
    if (!poly || !dest) return;
    uint32_t copy_len = (poly->order + 1 < len) ? poly->order + 1 : len;
    for (uint32_t i = 0; i < copy_len; i++) dest[i] = poly->coeff[i];
    for (uint32_t i = copy_len; i < len; i++) dest[i] = 0.0;
}

void gpc_poly_copy(gpc_polynomial_t* dst, const gpc_polynomial_t* src)
{
    if (!dst || !src) return;
    memcpy(dst, src, sizeof(gpc_polynomial_t));
}

/* L2: CARIMA Model Operations */

void gpc_carima_init(gpc_carima_model_t* model)
{
    if (!model) return;
    gpc_poly_init(&model->a); gpc_poly_init(&model->b); gpc_poly_init(&model->c);
    model->a.coeff[0] = 1.0; model->a.order = 0;
    model->b.order = 0;
    model->c.coeff[0] = 1.0; model->c.order = 0;
    model->delay = 0; model->ts = 1.0;
}

gpc_status_t gpc_carima_set_model(gpc_carima_model_t* model,
    const double* a_coeff, uint32_t na,
    const double* b_coeff, uint32_t nb,
    uint32_t delay, double ts)
{
    if (!model || !a_coeff || !b_coeff) return GPC_ERR_NULL_POINTER;
    if (na > GPC_POLY_ORDER_MAX || nb > GPC_POLY_ORDER_MAX) return GPC_ERR_POLY_ORDER;
    gpc_poly_init(&model->a);
    model->a.coeff[0] = 1.0;
    for (uint32_t i = 1; i <= na; i++) model->a.coeff[i] = a_coeff[i];
    model->a.order = na;
    gpc_poly_init(&model->b);
    for (uint32_t i = 0; i <= nb; i++) model->b.coeff[i] = b_coeff[i];
    model->b.order = 0;
    for (uint32_t i = nb; i > 0; i--)
        if (fabs(model->b.coeff[i]) > 1e-15) { model->b.order = i; break; }
    gpc_poly_init(&model->c);
    model->c.coeff[0] = 1.0; model->c.order = 0;
    model->delay = delay; model->ts = ts;
    return GPC_SUCCESS;
}

gpc_status_t gpc_step_response(const gpc_carima_model_t* model, uint32_t horizon, double* g)
{
    if (!model || !g) return GPC_ERR_NULL_POINTER;
    if (horizon == 0) return GPC_SUCCESS;
    uint32_t na = model->a.order, nb = model->b.order, d = model->delay;
    uint32_t buf_size = (na > nb + d + 2) ? na + 2 : nb + d + 4;
    double* y_hist = (double*)calloc(buf_size, sizeof(double));
    double* u_hist = (double*)calloc(buf_size, sizeof(double));
    if (!y_hist || !u_hist) { free(y_hist); free(u_hist); return GPC_ERR_NUMERICAL; }
    for (uint32_t t = 0; t < horizon; t++) {
        if (t > 0) {
            memmove(y_hist + 1, y_hist, (buf_size - 1) * sizeof(double));
            memmove(u_hist + 1, u_hist, (buf_size - 1) * sizeof(double));
        }
        u_hist[0] = 1.0;
        double yt = 0.0;
        for (uint32_t i = 1; i <= na && i <= t; i++)
            yt -= model->a.coeff[i] * y_hist[i];
        for (uint32_t i = 0; i <= nb; i++) {
            uint32_t lag = d + i + 1;
            if (t >= lag) yt += model->b.coeff[i] * u_hist[lag];
        }
        y_hist[0] = yt; g[t] = yt;
    }
    free(y_hist); free(u_hist);
    return GPC_SUCCESS;
}

gpc_status_t gpc_impulse_response(const gpc_carima_model_t* model, uint32_t horizon, double* h)
{
    if (!model || !h) return GPC_ERR_NULL_POINTER;
    if (horizon == 0) return GPC_SUCCESS;
    double* g = (double*)malloc(horizon * sizeof(double));
    if (!g) return GPC_ERR_NUMERICAL;
    gpc_status_t st = gpc_step_response(model, horizon, g);
    if (st != GPC_SUCCESS) { free(g); return st; }
    h[0] = g[0];
    for (uint32_t k = 1; k < horizon; k++) h[k] = g[k] - g[k-1];
    free(g);
    return GPC_SUCCESS;
}

gpc_status_t gpc_carima_to_state_space(const gpc_carima_model_t* model,
    double* Phi, double* Gamma, double* H, uint32_t* n)
{
    if (!model || !Phi || !Gamma || !H || !n) return GPC_ERR_NULL_POINTER;
    uint32_t na = model->a.order, nb = model->b.order;
    uint32_t order = (na > nb + 1) ? na : (nb + 1);
    if (order == 0) order = 1;
    *n = order;
    memset(Phi, 0, order * order * sizeof(double));
    for (uint32_t i = 0; i < order; i++)
        if (i + 1 <= na) Phi[i] = -model->a.coeff[i + 1];
    for (uint32_t i = 1; i < order; i++) Phi[i * order + (i - 1)] = 1.0;
    memset(Gamma, 0, order * sizeof(double)); Gamma[0] = 1.0;
    memset(H, 0, order * sizeof(double));
    for (uint32_t i = 0; i <= nb && i < order; i++) H[i] = model->b.coeff[i];
    return GPC_SUCCESS;
}

double gpc_carima_dc_gain(const gpc_carima_model_t* model)
{
    if (!model) return 0.0;
    double a_sum = gpc_poly_eval(&model->a, 1.0);
    double b_sum = gpc_poly_eval(&model->b, 1.0);
    if (fabs(a_sum) < 1e-15) return (b_sum >= 0.0) ? DBL_MAX : -DBL_MAX;
    return b_sum / a_sum;
}

bool gpc_carima_is_stable(const gpc_carima_model_t* model)
{
    if (!model) return false;
    uint32_t na = model->a.order;
    if (na == 0) return true;
    double* C = (double*)calloc(na * na, sizeof(double));
    if (!C) return false;
    for (uint32_t i = 0; i < na; i++) C[i] = -model->a.coeff[i + 1];
    for (uint32_t i = 1; i < na; i++) C[i * na + (i - 1)] = 1.0;
    double* v = (double*)malloc(na * sizeof(double));
    double* w = (double*)malloc(na * sizeof(double));
    if (!v || !w) { free(C); free(v); free(w); return false; }
    for (uint32_t i = 0; i < na; i++) v[i] = 1.0;
    double lambda_est = 0.0, lambda_prev = 0.0;
    for (uint32_t iter = 0; iter < 100; iter++) {
        for (uint32_t i = 0; i < na; i++) {
            double sum = 0.0;
            for (uint32_t j = 0; j < na; j++) sum += C[i * na + j] * v[j];
            w[i] = sum;
        }
        double num = 0.0, den = 0.0;
        for (uint32_t i = 0; i < na; i++) { num += v[i] * w[i]; den += v[i] * v[i]; }
        if (den < 1e-15) break;
        lambda_est = num / den;
        double norm = 0.0;
        for (uint32_t i = 0; i < na; i++) norm += w[i] * w[i];
        norm = sqrt(norm);
        if (norm < 1e-15) break;
        for (uint32_t i = 0; i < na; i++) v[i] = w[i] / norm;
        if (fabs(lambda_est - lambda_prev) < 1e-10) break;
        lambda_prev = lambda_est;
    }
    free(C); free(v); free(w);
    return fabs(lambda_est) < 0.9999;
}

/* L2: Free Response & G-Matrix Build */

gpc_status_t gpc_free_response(const gpc_carima_model_t* model,
    const gpc_state_t* state, uint32_t N1, uint32_t N2, double* f)
{
    if (!model || !state || !f) return GPC_ERR_NULL_POINTER;
    if (N2 < N1) return GPC_ERR_DIM_MISMATCH;
    uint32_t na = model->a.order, nb = model->b.order;
    uint32_t max_order = na;
    if (nb + 1 > max_order) max_order = nb + 1;
    double* y_init = (double*)calloc(max_order + 1, sizeof(double));
    double* u_init = (double*)calloc(max_order + 1, sizeof(double));
    if (!y_init || !u_init) { free(y_init); free(u_init); return GPC_ERR_NUMERICAL; }
    y_init[0] = state->current_y;
    for (uint32_t i = 0; i < na && i < state->past_y_len; i++)
        y_init[i + 1] = state->past_y[i];
    u_init[0] = state->last_u;
    for (uint32_t i = 0; i < nb + 1 && i < state->past_u_len; i++)
        u_init[i + 1] = state->past_u[i];
    double* y_pred = (double*)calloc(N2 + 1, sizeof(double));
    if (!y_pred) { free(y_init); free(u_init); return GPC_ERR_NUMERICAL; }
    y_pred[0] = state->current_y;
    for (uint32_t j = 1; j <= N2; j++) {
        double yj = 0.0;
        for (uint32_t i = 1; i <= na; i++) {
            if (i <= j) yj -= model->a.coeff[i] * y_pred[j - i];
            else {
                int32_t past_idx = (int32_t)i - (int32_t)j;
                if (past_idx <= (int32_t)max_order)
                    yj -= model->a.coeff[i] * y_init[past_idx];
            }
        }
        uint32_t d = model->delay;
        for (uint32_t i = 0; i <= nb; i++) {
            int32_t lag = (int32_t)d + (int32_t)i + 1;
            int32_t ut_idx = (int32_t)j - lag;
            if (ut_idx >= 0) yj += model->b.coeff[i] * state->last_u;
            else {
                int32_t past_idx = -ut_idx - 1;
                if (past_idx <= (int32_t)max_order)
                    yj += model->b.coeff[i] * u_init[past_idx];
            }
        }
        y_pred[j] = yj;
        if (j >= N1) f[j - N1] = yj;
    }
    free(y_init); free(u_init); free(y_pred);
    return GPC_SUCCESS;
}

gpc_status_t gpc_build_G_matrix(const gpc_carima_model_t* model,
    const gpc_config_t* config, double* G)
{
    if (!model || !config || !G) return GPC_ERR_NULL_POINTER;
    uint32_t N1 = config->n1, N2 = config->n2, NU = config->nu;
    uint32_t n_pred = N2 - N1 + 1;
    uint32_t step_len = N2 + NU + 2;
    double* g = (double*)malloc(step_len * sizeof(double));
    if (!g) return GPC_ERR_NUMERICAL;
    gpc_status_t st = gpc_step_response(model, step_len, g);
    if (st != GPC_SUCCESS) { free(g); return st; }
    memset(G, 0, (size_t)n_pred * NU * sizeof(double));
    for (uint32_t i = 0; i < n_pred; i++) {
        for (uint32_t j = 0; j < NU; j++) {
            /* G(i,j) = step response coefficient for du(t+j) -> y(t+N1+i)
             * Standard Toeplitz: G[i][j] = g[N1-1 + i - j] when N1-1+i>=j */
            if (i + N1 - 1 >= j) {
                int32_t idx = (int32_t)(i + N1 - 1 - j);
                G[i * NU + j] = (idx < (int32_t)step_len) ? g[idx] : g[step_len - 1];
            }
        }
    }
    free(g);
    return GPC_SUCCESS;
}

/* L4: Cholesky Decomposition */

gpc_status_t gpc_cholesky_decomp(double* A, uint32_t n)
{
    if (!A) return GPC_ERR_NULL_POINTER;
    if (n == 0) return GPC_SUCCESS;
    for (uint32_t i = 0; i < n; i++) {
        for (uint32_t j = 0; j <= i; j++) {
            double sum = A[i * n + j];
            for (uint32_t k = 0; k < j; k++)
                sum -= A[i * n + k] * A[j * n + k];
            if (i == j) {
                if (sum <= 0.0) return GPC_ERR_SINGULAR;
                A[i * n + i] = sqrt(sum);
            } else {
                if (fabs(A[j * n + j]) < 1e-15) return GPC_ERR_SINGULAR;
                A[i * n + j] = sum / A[j * n + j];
                A[j * n + i] = 0.0;
            }
        }
    }
    return GPC_SUCCESS;
}

void gpc_cholesky_solve(const double* L, const double* b, double* x, uint32_t n)
{
    if (!L || !b || !x || n == 0) return;
    double* y = (double*)malloc(n * sizeof(double));
    if (!y) return;
    for (uint32_t i = 0; i < n; i++) {
        double sum = b[i];
        for (uint32_t j = 0; j < i; j++) sum -= L[i * n + j] * y[j];
        y[i] = (fabs(L[i * n + i]) > 1e-15) ? sum / L[i * n + i] : 0.0;
    }
    for (int32_t i = (int32_t)n - 1; i >= 0; i--) {
        double sum = y[i];
        for (int32_t j = (int32_t)n - 1; j > i; j--)
            sum -= L[j * n + i] * x[j];
        x[i] = (fabs(L[i * n + i]) > 1e-15) ? sum / L[i * n + i] : 0.0;
    }
    free(y);
}

/* L4: QR Decomposition (Householder Reflections) */

gpc_status_t gpc_qr_decomp(const double* A, uint32_t m, uint32_t n, double* Q, double* R)
{
    if (!A || !Q || !R) return GPC_ERR_NULL_POINTER;
    if (m < n) return GPC_ERR_DIM_MISMATCH;
    memcpy(R, A, m * n * sizeof(double));
    double* beta = (double*)malloc(n * sizeof(double));
    if (!beta) return GPC_ERR_NUMERICAL;
    memset(Q, 0, m * m * sizeof(double));
    for (uint32_t i = 0; i < m; i++) Q[i * m + i] = 1.0;
    for (uint32_t k = 0; k < n; k++) {
        double norm_x = 0.0;
        for (uint32_t i = k; i < m; i++)
            norm_x += R[i * n + k] * R[i * n + k];
        norm_x = sqrt(norm_x);
        if (norm_x < 1e-15) { beta[k] = 0.0; continue; }
        double alpha = R[k * n + k];
        double sigma = (alpha > 0.0) ? -norm_x : norm_x;
        double v1 = alpha - sigma;
        R[k * n + k] = sigma;
        beta[k] = 2.0 / (v1 * v1 + norm_x * norm_x - alpha * alpha);
        for (uint32_t j = k + 1; j < n; j++) {
            double tau = 0.0;
            for (uint32_t i = k; i < m; i++) {
                double vi = (i == k) ? v1 : R[i * n + k];
                tau += vi * R[i * n + j];
            }
            tau *= beta[k];
            for (uint32_t i = k; i < m; i++) {
                double vi = (i == k) ? v1 : R[i * n + k];
                R[i * n + j] -= tau * vi;
            }
        }
        for (uint32_t i = 0; i < m; i++) {
            double tau = 0.0;
            for (uint32_t j = k; j < m; j++) {
                double vj = (j == k) ? v1 : R[j * n + k];
                tau += Q[i * m + j] * vj;
            }
            tau *= beta[k];
            for (uint32_t j = k; j < m; j++) {
                double vj = (j == k) ? v1 : R[j * n + k];
                Q[i * m + j] -= tau * vj;
            }
        }
    }
    for (uint32_t i = 0; i < m; i++)
        for (uint32_t j = 0; j < n; j++)
            if (i > j) R[i * n + j] = 0.0;
    free(beta);
    return GPC_SUCCESS;
}

void gpc_qr_solve(const double* Q, const double* R, const double* b,
    uint32_t m, uint32_t n, double* x)
{
    if (!Q || !R || !b || !x || m < n) return;
    double* c = (double*)malloc(m * sizeof(double));
    if (!c) return;
    for (uint32_t i = 0; i < m; i++) {
        double sum = 0.0;
        for (uint32_t j = 0; j < m; j++) sum += Q[j * m + i] * b[j];
        c[i] = sum;
    }
    for (int32_t i = (int32_t)n - 1; i >= 0; i--) {
        double sum = c[i];
        for (int32_t j = (int32_t)n - 1; j > i; j--)
            sum -= R[i * n + j] * x[j];
        x[i] = (fabs(R[i * n + i]) > 1e-15) ? sum / R[i * n + i] : 0.0;
    }
    free(c);
}

/* L4: Matrix/Vector Operations */

void gpc_matrix_transpose(const double* A, uint32_t rows, uint32_t cols, double* B)
{
    if (!A || !B) return;
    for (uint32_t i = 0; i < rows; i++)
        for (uint32_t j = 0; j < cols; j++)
            B[j * rows + i] = A[i * cols + j];
}

void gpc_matrix_mul(const double* A, const double* B, uint32_t m, uint32_t k, uint32_t n, double* C)
{
    if (!A || !B || !C) return;
    memset(C, 0, m * n * sizeof(double));
    for (uint32_t i = 0; i < m; i++)
        for (uint32_t l = 0; l < k; l++) {
            double ail = A[i * k + l];
            if (ail == 0.0) continue;
            for (uint32_t j = 0; j < n; j++)
                C[i * n + j] += ail * B[l * n + j];
        }
}

void gpc_matrix_vec_mul(double alpha, const double* A, uint32_t m, uint32_t n,
    const double* x, double beta, double* y)
{
    if (!A || !x || !y) return;
    for (uint32_t i = 0; i < m; i++) {
        double sum = 0.0;
        for (uint32_t j = 0; j < n; j++) sum += A[i * n + j] * x[j];
        y[i] = alpha * sum + beta * y[i];
    }
}

double gpc_vector_norm2(const double* v, uint32_t n)
{
    if (!v) return 0.0;
    double sum = 0.0;
    for (uint32_t i = 0; i < n; i++) sum += v[i] * v[i];
    return sqrt(sum);
}

double gpc_vector_dot(const double* a, const double* b, uint32_t n)
{
    if (!a || !b) return 0.0;
    double sum = 0.0;
    for (uint32_t i = 0; i < n; i++) sum += a[i] * b[i];
    return sum;
}

gpc_status_t gpc_solve_spd(const double* H, const double* g, double* x, uint32_t n)
{
    if (!H || !g || !x || n == 0) return GPC_ERR_NULL_POINTER;
    double* H_work = (double*)malloc(n * n * sizeof(double));
    double* b = (double*)malloc(n * sizeof(double));
    if (!H_work || !b) { free(H_work); free(b); return GPC_ERR_NUMERICAL; }
    memcpy(H_work, H, n * n * sizeof(double));
    for (uint32_t i = 0; i < n; i++) b[i] = -g[i];
    gpc_status_t st = gpc_cholesky_decomp(H_work, n);
    if (st != GPC_SUCCESS) { free(H_work); free(b); return st; }
    gpc_cholesky_solve(H_work, b, x, n);
    free(H_work); free(b);
    return GPC_SUCCESS;
}

gpc_status_t gpc_gaussian_solve(double* A, const double* b, double* x, uint32_t n)
{
    if (!A || !b || !x || n == 0) return GPC_ERR_NULL_POINTER;
    double* A_work = (double*)malloc(n * n * sizeof(double));
    double* b_work = (double*)malloc(n * sizeof(double));
    if (!A_work || !b_work) { free(A_work); free(b_work); return GPC_ERR_NUMERICAL; }
    memcpy(A_work, A, n * n * sizeof(double));
    memcpy(b_work, b, n * sizeof(double));
    for (uint32_t k = 0; k < n; k++) {
        uint32_t pivot_row = k;
        double max_val = fabs(A_work[k * n + k]);
        for (uint32_t i = k + 1; i < n; i++) {
            double val = fabs(A_work[i * n + k]);
            if (val > max_val) { max_val = val; pivot_row = i; }
        }
        if (max_val < 1e-15) { free(A_work); free(b_work); return GPC_ERR_SINGULAR; }
        if (pivot_row != k) {
            for (uint32_t j = k; j < n; j++) {
                double tmp = A_work[k * n + j];
                A_work[k * n + j] = A_work[pivot_row * n + j];
                A_work[pivot_row * n + j] = tmp;
            }
            double tmp = b_work[k]; b_work[k] = b_work[pivot_row]; b_work[pivot_row] = tmp;
        }
        double pivot = A_work[k * n + k];
        for (uint32_t i = k + 1; i < n; i++) {
            double factor = A_work[i * n + k] / pivot;
            A_work[i * n + k] = 0.0;
            for (uint32_t j = k + 1; j < n; j++)
                A_work[i * n + j] -= factor * A_work[k * n + j];
            b_work[i] -= factor * b_work[k];
        }
    }
    for (int32_t i = (int32_t)n - 1; i >= 0; i--) {
        double sum = b_work[i];
        for (int32_t j = (int32_t)n - 1; j > i; j--)
            sum -= A_work[i * n + j] * x[j];
        x[i] = sum / A_work[i * n + i];
    }
    free(A_work); free(b_work);
    return GPC_SUCCESS;
}

/* L2: GPC Control Step — Main Receding-Horizon Controller */

gpc_status_t gpc_control_step(gpc_state_t* state,
    const gpc_carima_model_t* model, const gpc_config_t* config,
    double setpoint, double y_meas, double* u_out)
{
    if (!state || !model || !config || !u_out) return GPC_ERR_NULL_POINTER;
    if (!gpc_config_validate(config)) return GPC_ERR_DIM_MISMATCH;
    uint32_t N1 = config->n1, N2 = config->n2, NU = config->nu;
    double lambda = config->lambda;
    uint32_t n_pred = N2 - N1 + 1;

    /* 1. Record current measurement */
    state->current_y = y_meas;
    state->current_setpoint = setpoint;

    /* 2. Compute free response f(N1..N2) */
    gpc_status_t st = gpc_free_response(model, state, N1, N2, state->free_response);
    if (st != GPC_SUCCESS) { state->solver_status = st; *u_out = state->last_u; return st; }

    /* 3. Build G matrix */
    st = gpc_build_G_matrix(model, config, state->G_matrix);
    if (st != GPC_SUCCESS) { state->solver_status = st; *u_out = state->last_u; return st; }

    /* 4. Build reference trajectory w */
    double* w = (double*)malloc(n_pred * sizeof(double));
    double* du_opt = (double*)malloc(NU * sizeof(double));
    if (!w || !du_opt) { free(w); free(du_opt); *u_out = state->last_u; return GPC_ERR_NUMERICAL; }

    if (config->alpha == 0.0) {
        for (uint32_t i = 0; i < n_pred; i++) w[i] = setpoint;
    } else {
        double w_prev = state->current_y;
        for (uint32_t i = 0; i < n_pred; i++) {
            w_prev = config->alpha * w_prev + (1.0 - config->alpha) * setpoint;
            w[i] = w_prev;
        }
    }

    /* 5. Form Hessian H = G^T G + lambda*I (NU x NU) */
    for (uint32_t i = 0; i < NU; i++) {
        for (uint32_t j = 0; j < NU; j++) {
            double sum = 0.0;
            for (uint32_t k = 0; k < n_pred; k++)
                sum += state->G_matrix[k * NU + i] * state->G_matrix[k * NU + j];
            state->hessian[i * NU + j] = sum;
            if (i == j) state->hessian[i * NU + j] += lambda;
        }
    }

    /* 6. Gradient: g = -G^T(w-f) */
    for (uint32_t i = 0; i < NU; i++) {
        double sum = 0.0;
        for (uint32_t k = 0; k < n_pred; k++)
            sum += state->G_matrix[k * NU + i] * (w[k] - state->free_response[k]);
        state->gradient[i] = -sum;
    }

    /* 7. Solve H * du = -g (i.e., solve H*du = G^T(w-f)) */
    st = gpc_solve_spd(state->hessian, state->gradient, du_opt, NU);
    if (st != GPC_SUCCESS) {
        /* Fallback: Gaussian elimination */
        double* H_copy = (double*)malloc(NU * NU * sizeof(double));
        double* rhs = (double*)malloc(NU * sizeof(double));
        if (H_copy && rhs) {
            memcpy(H_copy, state->hessian, NU * NU * sizeof(double));
            for (uint32_t i = 0; i < NU; i++) rhs[i] = -state->gradient[i];
            st = gpc_gaussian_solve(H_copy, rhs, du_opt, NU);
            free(H_copy); free(rhs);
        }
        if (st != GPC_SUCCESS)
            for (uint32_t i = 0; i < NU; i++) du_opt[i] = 0.0;
    }

    /* 8. Apply receding horizon: u(t) = u(t-1) + Delta_u(t|t) */
    double new_u = state->last_u + du_opt[0];
    *u_out = new_u;

    /* 9. Update state buffers for next iteration */
    if (state->past_y_cap > 0) {
        memmove(state->past_y + 1, state->past_y, (state->past_y_cap - 1) * sizeof(double));
        state->past_y[0] = y_meas;
        if (state->past_y_len < state->past_y_cap) state->past_y_len++;
    }
    if (state->past_u_cap > 0) {
        memmove(state->past_u + 1, state->past_u, (state->past_u_cap - 1) * sizeof(double));
        state->past_u[0] = new_u;
        if (state->past_u_len < state->past_u_cap) state->past_u_len++;
    }
    memcpy(state->future_du, du_opt, NU * sizeof(double));

    state->last_u = new_u;
    state->iteration++;
    state->solver_status = st;

    free(w); free(du_opt);
    return (st == GPC_SUCCESS) ? GPC_SUCCESS : st;
}
