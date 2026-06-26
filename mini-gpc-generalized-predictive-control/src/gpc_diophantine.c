/**
 * @file gpc_diophantine.c
 * @brief Diophantine equation solver for GPC prediction
 *
 * Implements: L1 Diophantine eq., L3 recursive solver, L5 G/G' polynomials,
 *             L5 predictor, L4 verification.
 *
 * Reference: Clarke et al. (1987) Automatica 23(2).
 */

#include "gpc_diophantine.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* A_tilde(z) = A(z) * Delta = A(z) * (1 - z^{-1}) */
void gpc_compute_A_tilde(const gpc_polynomial_t* A, gpc_polynomial_t* A_tilde)
{
    if (!A || !A_tilde) return;
    uint32_t na = A->order;
    gpc_poly_init(A_tilde);
    A_tilde->coeff[0] = A->coeff[0];
    for (uint32_t i = 1; i <= na; i++)
        A_tilde->coeff[i] = A->coeff[i] - A->coeff[i - 1];
    A_tilde->coeff[na + 1] = -A->coeff[na];
    A_tilde->order = na + 1;
    while (A_tilde->order > 0 && fabs(A_tilde->coeff[A_tilde->order]) < 1e-15)
        A_tilde->order--;
}

/*
 * Single-step Diophantine: 1 = E_j * A_tilde + z^{-j} * F_j
 *
 * Base (j=1): E_1 = e0 = 1/a0; F_1 coeff: f_i = -e0*a_{i+1}
 * Recurrence: e_j = f_{j,0}/a0; E_{j+1} = E_j + e_j*z^{-j}
 *             f_{j+1,i} = f_{j,i+1} - e_j*a_{i+1}
 */
gpc_status_t gpc_diophantine_single_step(const gpc_polynomial_t* A_tilde,
    uint32_t j, const gpc_polynomial_t* E_prev,
    const gpc_polynomial_t* F_prev,
    gpc_polynomial_t* E_j, gpc_polynomial_t* F_j)
{
    if (!A_tilde || !E_j || !F_j) return GPC_ERR_NULL_POINTER;
    if (j == 0) return GPC_ERR_DIM_MISMATCH;
    uint32_t na = (A_tilde->order > 0) ? A_tilde->order - 1 : 0;
    double a0 = A_tilde->coeff[0];
    if (fabs(a0) < 1e-15) return GPC_ERR_SINGULAR;

    if (j == 1) {
        gpc_poly_init(E_j);
        E_j->coeff[0] = 1.0 / a0;
        E_j->order = 0;
        gpc_poly_init(F_j);
        for (uint32_t i = 0; i <= na; i++)
            F_j->coeff[i] = -E_j->coeff[0] * A_tilde->coeff[i + 1];
        F_j->order = 0;
        for (uint32_t i = na; i > 0; i--)
            if (fabs(F_j->coeff[i]) > 1e-15) { F_j->order = i; break; }
        return GPC_SUCCESS;
    }

    if (!E_prev || !F_prev) return GPC_ERR_NULL_POINTER;
    double e_new = F_prev->coeff[0] / a0;
    gpc_poly_copy(E_j, E_prev);
    E_j->coeff[j - 1] = e_new;
    if (j - 1 > E_j->order) E_j->order = j - 1;
    gpc_poly_init(F_j);
    for (uint32_t i = 0; i < na; i++)
        F_j->coeff[i] = F_prev->coeff[i + 1] - e_new * A_tilde->coeff[i + 1];
    F_j->coeff[na] = -e_new * A_tilde->coeff[na + 1];
    F_j->order = 0;
    for (uint32_t i = na; i > 0; i--)
        if (fabs(F_j->coeff[i]) > 1e-15) { F_j->order = i; break; }
    return GPC_SUCCESS;
}

/* Solve all Diophantine equations for j=1..N2 recursively */
gpc_status_t gpc_diophantine_solve_all(const gpc_polynomial_t* A,
    uint32_t N2, gpc_diophantine_batch_t* batch)
{
    if (!A || !batch) return GPC_ERR_NULL_POINTER;
    if (N2 == 0) return GPC_ERR_DIM_MISMATCH;
    gpc_polynomial_t A_tilde;
    gpc_compute_A_tilde(A, &A_tilde);
    uint32_t na = A->order;
    gpc_diophantine_batch_free(batch);
    batch->N2 = N2;
    batch->na = na;
    gpc_poly_copy(&batch->A_tilde, &A_tilde);
    batch->solutions = (gpc_diophantine_solution_t*)calloc(N2,
        sizeof(gpc_diophantine_solution_t));
    if (!batch->solutions) return GPC_ERR_NUMERICAL;

    gpc_polynomial_t E_prev, F_prev;
    gpc_poly_init(&E_prev); gpc_poly_init(&F_prev);

    for (uint32_t j = 1; j <= N2; j++) {
        gpc_polynomial_t* Ej = &batch->solutions[j - 1].E;
        gpc_polynomial_t* Fj = &batch->solutions[j - 1].F;
        gpc_status_t st = (j == 1)
            ? gpc_diophantine_single_step(&A_tilde, 1, NULL, NULL, Ej, Fj)
            : gpc_diophantine_single_step(&A_tilde, j, &E_prev, &F_prev, Ej, Fj);
        if (st != GPC_SUCCESS) { gpc_diophantine_batch_free(batch); return st; }
        batch->solutions[j - 1].j = j;
        batch->solutions[j - 1].valid = true;
        gpc_poly_copy(&E_prev, Ej);
        gpc_poly_copy(&F_prev, Fj);
    }
    return GPC_SUCCESS;
}

/* G_j(z) = truncation of E_j*B to order j-1 (forced response) */
void gpc_compute_G_polynomial(const gpc_polynomial_t* E_j,
    const gpc_polynomial_t* B, uint32_t j, gpc_polynomial_t* G_j)
{
    if (!E_j || !B || !G_j) return;
    gpc_poly_mul(E_j, B, G_j);
    if (G_j->order >= j) {
        for (uint32_t i = j; i <= G_j->order; i++) G_j->coeff[i] = 0.0;
        G_j->order = j - 1;
        while (G_j->order > 0 && fabs(G_j->coeff[G_j->order]) < 1e-15)
            G_j->order--;
    }
}

/* Gj'(z) = tail of E_j*B beyond order j-1, shifted back */
void gpc_compute_Gp_polynomial(const gpc_polynomial_t* E_j,
    const gpc_polynomial_t* B, const gpc_polynomial_t* G_j,
    uint32_t j, gpc_polynomial_t* Gp_j)
{
    if (!E_j || !B || !G_j || !Gp_j) return;
    gpc_polynomial_t full;
    gpc_poly_mul(E_j, B, &full);
    gpc_poly_init(Gp_j);
    uint32_t nb = B->order;
    for (uint32_t i = 0; i <= nb; i++) {
        uint32_t src_idx = j + i;
        Gp_j->coeff[i] = (src_idx <= full.order) ? full.coeff[src_idx] : 0.0;
    }
    Gp_j->order = 0;
    for (uint32_t i = nb; i > 0; i--)
        if (fabs(Gp_j->coeff[i]) > 1e-15) { Gp_j->order = i; break; }
}

/* Initialize predictor: precompute Diophantine + G/G' for all j */
gpc_status_t gpc_predictor_init(gpc_predictor_t* pred,
    const gpc_carima_model_t* model, uint32_t N2)
{
    if (!pred || !model) return GPC_ERR_NULL_POINTER;
    memcpy(&pred->model_ref, model, sizeof(gpc_carima_model_t));
    gpc_status_t st = gpc_diophantine_solve_all(&model->a, N2, &pred->dio);
    if (st != GPC_SUCCESS) return st;
    pred->G_poly = (gpc_polynomial_t*)calloc(N2, sizeof(gpc_polynomial_t));
    pred->Gp_poly = (gpc_polynomial_t*)calloc(N2, sizeof(gpc_polynomial_t));
    if (!pred->G_poly || !pred->Gp_poly) {
        free(pred->G_poly); free(pred->Gp_poly);
        gpc_diophantine_batch_free(&pred->dio);
        return GPC_ERR_NUMERICAL;
    }
    for (uint32_t j = 1; j <= N2; j++) {
        const gpc_polynomial_t* Ej = &pred->dio.solutions[j - 1].E;
        gpc_compute_G_polynomial(Ej, &model->b, j, &pred->G_poly[j - 1]);
        gpc_compute_Gp_polynomial(Ej, &model->b, &pred->G_poly[j - 1], j,
                                  &pred->Gp_poly[j - 1]);
    }
    pred->built = true;
    return GPC_SUCCESS;
}

/* j-step-ahead prediction: y_hat = free(from past) + forced(from future du) */
double gpc_predict_jstep(const gpc_predictor_t* pred, uint32_t j,
    const double* future_du, const double* past_y, uint32_t past_y_len,
    const double* past_du, uint32_t past_du_len)
{
    if (!pred || !pred->built || j == 0 || j > pred->dio.N2) return 0.0;
    const gpc_polynomial_t* Fj = &pred->dio.solutions[j - 1].F;
    double free_y = 0.0;
    for (uint32_t i = 0; i <= Fj->order && i < past_y_len; i++)
        free_y += Fj->coeff[i] * past_y[i];
    const gpc_polynomial_t* Gpj = &pred->Gp_poly[j - 1];
    double free_u = 0.0;
    for (uint32_t i = 0; i <= Gpj->order && i < past_du_len; i++)
        free_u += Gpj->coeff[i] * past_du[i];
    const gpc_polynomial_t* Gj = &pred->G_poly[j - 1];
    double forced = 0.0;
    for (uint32_t i = 0; i <= Gj->order && i < j; i++)
        forced += Gj->coeff[i] * future_du[j - 1 - i];
    return free_y + free_u + forced;
}

void gpc_predictor_free(gpc_predictor_t* pred)
{
    if (!pred) return;
    gpc_diophantine_batch_free(&pred->dio);
    free(pred->G_poly); pred->G_poly = NULL;
    free(pred->Gp_poly); pred->Gp_poly = NULL;
    pred->built = false;
}

void gpc_diophantine_batch_init(gpc_diophantine_batch_t* batch)
{
    if (!batch) return;
    batch->solutions = NULL; batch->N2 = 0; batch->na = 0;
    gpc_poly_init(&batch->A_tilde);
}

void gpc_diophantine_batch_free(gpc_diophantine_batch_t* batch)
{
    if (!batch) return;
    free(batch->solutions); batch->solutions = NULL;
    batch->N2 = 0; batch->na = 0;
}

/* Verify: 1 = E_j*A_tilde + z^{-j}*F_j numerically */
double gpc_diophantine_verify(const gpc_polynomial_t* A_tilde,
    const gpc_diophantine_solution_t* sol, double tol)
{
    if (!A_tilde || !sol) return 1e10;
    gpc_polynomial_t E_times_A, shifted_F, sum;
    gpc_poly_mul(&sol->E, A_tilde, &E_times_A);
    gpc_poly_init(&shifted_F);
    for (uint32_t i = 0; i <= sol->F.order; i++)
        if (i + sol->j <= GPC_POLY_ORDER_MAX)
            shifted_F.coeff[i + sol->j] = sol->F.coeff[i];
    shifted_F.order = sol->F.order + sol->j;
    if (shifted_F.order > GPC_POLY_ORDER_MAX)
        shifted_F.order = GPC_POLY_ORDER_MAX;
    gpc_poly_add(&E_times_A, &shifted_F, &sum);
    double max_err = fabs(sum.coeff[0] - 1.0);
    for (uint32_t i = 1; i <= sum.order; i++)
        if (fabs(sum.coeff[i]) > max_err) max_err = fabs(sum.coeff[i]);
    (void)tol;
    return max_err;
}
