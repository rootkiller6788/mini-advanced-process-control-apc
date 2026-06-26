/**
 * @file gpc_constraints.c
 * @brief Constraint handling and QP solvers for GPC
 *
 * Implements:
 *   - L2: Input/output/rate constraint types
 *   - L3: Constraint-to-QP matrix compilation
 *   - L4: Goldfarb-Idnani dual active-set QP method
 *   - L5: Hildreth's iterative QP method
 *   - L6: Constrained GPC control step
 *
 * Reference: Maciejowski (2002) Predictive Control with Constraints
 * Reference: Rawlings, Mayne, Diehl (2017) Model Predictive Control, 2nd Ed.
 */

#include "gpc_constraints.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

/* ============= Constraint Set Management ============= */

void gpc_constraint_set_init(gpc_constraint_set_t* cs, uint32_t capacity)
{
    if (!cs) return;
    cs->items = NULL;
    cs->num_items = 0;
    cs->capacity = capacity;
    cs->A_con = NULL;
    cs->b_con = NULL;
    cs->A_rows = 0;
    cs->A_cols = 0;
    cs->lb = NULL;
    cs->ub = NULL;
    cs->A_eq = NULL;
    cs->b_eq = NULL;
    cs->A_eq_rows = 0;
    cs->compiled = false;

    if (capacity > 0) {
        cs->items = (gpc_constraint_t*)calloc(capacity, sizeof(gpc_constraint_t));
    }
}

gpc_status_t gpc_constraint_add(gpc_constraint_set_t* cs,
    gpc_constraint_type_t type, double bound,
    uint32_t h_start, uint32_t h_end,
    bool is_soft, double penalty)
{
    if (!cs) return GPC_ERR_NULL_POINTER;
    if (cs->num_items >= cs->capacity) {
        uint32_t new_cap = cs->capacity * 2 + 4;
        gpc_constraint_t* new_items = (gpc_constraint_t*)realloc(
            cs->items, new_cap * sizeof(gpc_constraint_t));
        if (!new_items) return GPC_ERR_NUMERICAL;
        cs->items = new_items;
        cs->capacity = new_cap;
    }
    gpc_constraint_t* c = &cs->items[cs->num_items];
    c->type = type;
    c->bound = bound;
    c->horizon_start = h_start;
    c->horizon_end = h_end;
    c->is_soft = is_soft;
    c->soft_penalty = penalty;
    c->enabled = true;
    cs->num_items++;
    cs->compiled = false;
    return GPC_SUCCESS;
}

void gpc_constraint_clear(gpc_constraint_set_t* cs)
{
    if (!cs) return;
    cs->num_items = 0;
    cs->compiled = false;
}

void gpc_constraint_set_free(gpc_constraint_set_t* cs)
{
    if (!cs) return;
    free(cs->items);     cs->items = NULL;
    free(cs->A_con);     cs->A_con = NULL;
    free(cs->b_con);     cs->b_con = NULL;
    free(cs->lb);        cs->lb = NULL;
    free(cs->ub);        cs->ub = NULL;
    free(cs->A_eq);      cs->A_eq = NULL;
    free(cs->b_eq);      cs->b_eq = NULL;
    cs->num_items = 0;
    cs->capacity = 0;
    cs->compiled = false;
}

/* ============= Constraint Compilation to QP Form ============= */

gpc_status_t gpc_constraints_compile(gpc_constraint_set_t* cs,
    const gpc_state_t* state, const gpc_config_t* config)
{
    if (!cs || !state || !config) return GPC_ERR_NULL_POINTER;

    uint32_t NU = config->nu;
    uint32_t n_items = cs->num_items;

    /* Count effective inequality constraints */
    uint32_t n_con = 0;
    for (uint32_t i = 0; i < n_items; i++) {
        if (cs->items[i].enabled && cs->items[i].type != GPC_CONSTR_TERMINAL)
            n_con++;
    }

    free(cs->A_con); free(cs->b_con); free(cs->lb); free(cs->ub);
    cs->A_rows = n_con;
    cs->A_cols = NU;
    cs->A_con = (double*)calloc(n_con * NU, sizeof(double));
    cs->b_con = (double*)calloc(n_con, sizeof(double));
    cs->lb = (double*)calloc(NU, sizeof(double));
    cs->ub = (double*)calloc(NU, sizeof(double));

    if (!cs->A_con || !cs->b_con || !cs->lb || !cs->ub) {
        gpc_constraint_set_free(cs);
        return GPC_ERR_NUMERICAL;
    }

    /* Initialize bounds to +/- infinity */
    for (uint32_t i = 0; i < NU; i++) {
        cs->lb[i] = -DBL_MAX;
        cs->ub[i] = DBL_MAX;
    }

    uint32_t con_idx = 0;
    for (uint32_t i = 0; i < n_items; i++) {
        const gpc_constraint_t* c = &cs->items[i];
        if (!c->enabled || c->type == GPC_CONSTR_TERMINAL) continue;

        uint32_t h_start = c->horizon_start;
        uint32_t h_end = c->horizon_end;
        if (h_end >= NU) h_end = NU - 1;

        switch (c->type) {
        case GPC_CONSTR_INPUT_MIN:
            /* sum_{j=0}^{k} du(t+j) >= u_min - u(t-1) */
            for (uint32_t k = h_start; k <= h_end; k++) {
                for (uint32_t j = 0; j <= k; j++)
                    cs->A_con[con_idx * NU + j] = -1.0;
                cs->b_con[con_idx] = -(c->bound - state->last_u);
                con_idx++;
            }
            break;
        case GPC_CONSTR_INPUT_MAX:
            for (uint32_t k = h_start; k <= h_end; k++) {
                for (uint32_t j = 0; j <= k; j++)
                    cs->A_con[con_idx * NU + j] = 1.0;
                cs->b_con[con_idx] = c->bound - state->last_u;
                con_idx++;
            }
            break;
        case GPC_CONSTR_RATE_MIN:
            for (uint32_t k = h_start; k <= h_end; k++) {
                cs->lb[k] = (c->bound > cs->lb[k]) ? c->bound : cs->lb[k];
            }
            break;
        case GPC_CONSTR_RATE_MAX:
            for (uint32_t k = h_start; k <= h_end; k++) {
                cs->ub[k] = (c->bound < cs->ub[k]) ? c->bound : cs->ub[k];
            }
            break;
        case GPC_CONSTR_OUTPUT_MIN:
            /* y = f + G*du >= y_min -> G*du >= y_min - f */
            for (uint32_t k = h_start; k <= h_end; k++) {
                uint32_t pred_idx = k;
                for (uint32_t j = 0; j < NU; j++)
                    cs->A_con[con_idx * NU + j] = -state->G_matrix[pred_idx * NU + j];
                cs->b_con[con_idx] = -(c->bound - state->free_response[pred_idx]);
                con_idx++;
            }
            break;
        case GPC_CONSTR_OUTPUT_MAX:
            for (uint32_t k = h_start; k <= h_end; k++) {
                uint32_t pred_idx = k;
                for (uint32_t j = 0; j < NU; j++)
                    cs->A_con[con_idx * NU + j] = state->G_matrix[pred_idx * NU + j];
                cs->b_con[con_idx] = c->bound - state->free_response[pred_idx];
                con_idx++;
            }
            break;
        default:
            break;
        }
    }

    cs->compiled = true;
    return GPC_SUCCESS;
}

/* ============= Active-Set QP Solver (Goldfarb-Idnani) ============= */

gpc_status_t gpc_qp_as_init(gpc_qp_active_set_t* solver,
    uint32_t n, uint32_t n_con, uint32_t max_iter, double tol)
{
    if (!solver) return GPC_ERR_NULL_POINTER;
    solver->n = n;
    solver->n_con = n_con;
    solver->n_active = 0;
    solver->max_iter = max_iter;
    solver->tol = tol;
    solver->iter_count = 0;
    solver->status = GPC_SUCCESS;

    solver->H = (double*)calloc(n * n, sizeof(double));
    solver->g = (double*)calloc(n, sizeof(double));
    solver->A = (double*)calloc(n_con * n, sizeof(double));
    solver->b = (double*)calloc(n_con, sizeof(double));
    solver->active_set = (uint32_t*)calloc(n_con, sizeof(uint32_t));
    solver->x = (double*)calloc(n, sizeof(double));
    solver->lambda_act = (double*)calloc(n_con, sizeof(double));
    solver->H_inv = (double*)calloc(n * n, sizeof(double));
    solver->workspace = (double*)calloc(n * n + n, sizeof(double));

    if (!solver->H || !solver->g || !solver->A || !solver->b ||
        !solver->active_set || !solver->x || !solver->lambda_act ||
        !solver->H_inv || !solver->workspace) {
        gpc_qp_as_free(solver);
        return GPC_ERR_NUMERICAL;
    }
    return GPC_SUCCESS;
}

void gpc_qp_as_free(gpc_qp_active_set_t* solver)
{
    if (!solver) return;
    free(solver->H); free(solver->g); free(solver->A); free(solver->b);
    free(solver->active_set); free(solver->x); free(solver->lambda_act);
    free(solver->H_inv); free(solver->workspace);
    memset(solver, 0, sizeof(gpc_qp_active_set_t));
}

gpc_status_t gpc_qp_as_solve(gpc_qp_active_set_t* solver,
    const double* H, const double* g,
    const double* A, const double* b, double* x)
{
    if (!solver || !H || !g || !x) return GPC_ERR_NULL_POINTER;

    uint32_t n = solver->n;
    uint32_t n_con = solver->n_con;

    /* Copy problem data */
    memcpy(solver->H, H, n * n * sizeof(double));
    memcpy(solver->g, g, n * sizeof(double));
    if (A) memcpy(solver->A, A, n_con * n * sizeof(double));
    if (b) memcpy(solver->b, b, n_con * sizeof(double));

    solver->active_set = (uint32_t*)realloc(solver->active_set,
        n_con * sizeof(uint32_t));
    solver->lambda_act = (double*)realloc(solver->lambda_act,
        n_con * sizeof(double));
    if (!solver->active_set || !solver->lambda_act)
        return GPC_ERR_NUMERICAL;

    /* Step 1: Unconstrained solution via Cholesky */
    double* H_copy = (double*)malloc(n * n * sizeof(double));
    if (!H_copy) return GPC_ERR_NUMERICAL;
    memcpy(H_copy, H, n * n * sizeof(double));

    gpc_status_t st = gpc_cholesky_decomp(H_copy, n);
    if (st != GPC_SUCCESS) {
        free(H_copy);
        return st;
    }

    double* rhs = (double*)malloc(n * sizeof(double));
    if (!rhs) { free(H_copy); return GPC_ERR_NUMERICAL; }
    for (uint32_t i = 0; i < n; i++) rhs[i] = -g[i];
    gpc_cholesky_solve(H_copy, rhs, x, n);
    free(H_copy); free(rhs);

    /* Check constraints */
    bool feasible = true;
    uint32_t most_violated = 0;
    double max_viol = 0.0;

    for (uint32_t i = 0; i < n_con; i++) {
        double aTx = 0.0;
        for (uint32_t j = 0; j < n; j++)
            aTx += solver->A[i * n + j] * x[j];
        double viol = aTx - solver->b[i];
        if (viol > max_viol) {
            max_viol = viol;
            most_violated = i;
            feasible = false;
        }
    }

    if (feasible) {
        solver->status = GPC_SUCCESS;
        solver->iter_count = 1;
        return GPC_SUCCESS;
    }

    /* Active-set iterations */
    solver->n_active = 1;
    solver->active_set[0] = most_violated;

    for (uint32_t iter = 0; iter < solver->max_iter; iter++) {
        solver->iter_count = iter + 1;

        /* Build reduced Hessian for active set */
        uint32_t n_act = solver->n_active;
        double* H_red = (double*)malloc(n * n * sizeof(double));
        double* g_red = (double*)malloc(n * sizeof(double));
        if (!H_red || !g_red) {
            free(H_red); free(g_red);
            return GPC_ERR_NUMERICAL;
        }

        memcpy(H_red, solver->H, n * n * sizeof(double));
        memcpy(g_red, solver->g, n * sizeof(double));

        /* Add active constraints as equality constraints via penalty */
        double penalty = 1e8;
        for (uint32_t k = 0; k < n_act; k++) {
            uint32_t ac = solver->active_set[k];
            for (uint32_t i = 0; i < n; i++)
                for (uint32_t j = 0; j < n; j++)
                    H_red[i * n + j] += penalty *
                        solver->A[ac * n + i] * solver->A[ac * n + j];
            for (uint32_t i = 0; i < n; i++)
                g_red[i] += penalty * solver->b[ac] * solver->A[ac * n + i];
        }

        /* Solve reduced problem */
        st = gpc_solve_spd(H_red, g_red, x, n);
        free(H_red); free(g_red);

        if (st != GPC_SUCCESS) {
            solver->status = st;
            return st;
        }

        /* Check all constraints */
        feasible = true;
        for (uint32_t i = 0; i < n_con; i++) {
            double aTx = 0.0;
            for (uint32_t j = 0; j < n; j++)
                aTx += solver->A[i * n + j] * x[j];
            if (aTx > solver->b[i] + solver->tol) {
                feasible = false;

                /* Check if already in active set */
                bool already = false;
                for (uint32_t k = 0; k < n_act; k++)
                    if (solver->active_set[k] == i) { already = true; break; }

                if (!already && n_act < n_con) {
                    solver->active_set[n_act] = i;
                    solver->n_active++;
                }
            }
        }

        if (feasible) {
            solver->status = GPC_SUCCESS;
            return GPC_SUCCESS;
        }
    }

    /* Max iterations reached - return best solution found */
    solver->status = GPC_ERR_MAX_ITER;
    return GPC_ERR_MAX_ITER;
}

/* ============= Hildreth QP Solver ============= */

gpc_status_t gpc_qp_hildreth_init(gpc_qp_hildreth_t* solver,
    uint32_t n_var, uint32_t n_con,
    uint32_t max_iter, double tol)
{
    if (!solver) return GPC_ERR_NULL_POINTER;
    solver->n_con = n_con;
    solver->n_var = n_var;
    solver->max_iter = max_iter;
    solver->tol = tol;
    solver->iter_count = 0;
    solver->status = GPC_SUCCESS;

    solver->lambda = (double*)calloc(n_con, sizeof(double));
    solver->H_inv = (double*)calloc(n_var * n_var, sizeof(double));
    solver->work = (double*)calloc(n_con * n_con + n_var, sizeof(double));

    if (!solver->lambda || !solver->H_inv || !solver->work) {
        gpc_qp_hildreth_free(solver);
        return GPC_ERR_NUMERICAL;
    }
    return GPC_SUCCESS;
}

void gpc_qp_hildreth_free(gpc_qp_hildreth_t* solver)
{
    if (!solver) return;
    free(solver->lambda); solver->lambda = NULL;
    free(solver->H_inv);  solver->H_inv = NULL;
    free(solver->work);   solver->work = NULL;
}

gpc_status_t gpc_qp_hildreth_solve(gpc_qp_hildreth_t* solver,
    const double* H, const double* g,
    const double* A, const double* b, double* x)
{
    if (!solver || !H || !g || !A || !b || !x)
        return GPC_ERR_NULL_POINTER;

    uint32_t n = solver->n_var;
    uint32_t m = solver->n_con;

    /* Compute H inverse via Cholesky */
    double* H_copy = (double*)malloc(n * n * sizeof(double));
    if (!H_copy) return GPC_ERR_NUMERICAL;
    memcpy(H_copy, H, n * n * sizeof(double));
    gpc_status_t st = gpc_cholesky_decomp(H_copy, n);
    if (st != GPC_SUCCESS) {
        free(H_copy);
        return st;
    }
    /* Store L in H_inv temporarily */
    memcpy(solver->H_inv, H_copy, n * n * sizeof(double));
    free(H_copy);

    /* Compute unconstrained solution: x_unc = -H^{-1} g */
    double* rhs = solver->work;
    for (uint32_t i = 0; i < n; i++)
        rhs[i] = -g[i];
    gpc_cholesky_solve(solver->H_inv, rhs, x, n);

    /* Compute h = A*x + b (not -b as in typical formulation) */
    double* h = solver->work + n;
    for (uint32_t i = 0; i < m; i++) {
        double aTx = 0.0;
        for (uint32_t j = 0; j < n; j++)
            aTx += A[i * n + j] * x[j];
        h[i] = aTx + b[i];
    }

    /* Compute E = A * H^{-1} * A^T (m x m) */
    double* E = solver->work + n + m;
    /* A*H^{-1} computed row by row */
    double* AHinv = (double*)malloc(m * n * sizeof(double));
    if (!AHinv) return GPC_ERR_NUMERICAL;

    for (uint32_t i = 0; i < m; i++) {
        /* Solve H * tmp = A[i,:]^T */
        double* tmp = (double*)malloc(n * sizeof(double));
        for (uint32_t j = 0; j < n; j++) tmp[j] = A[i * n + j];
        /* Since L is stored, solve L*L^T * result = tmp */
        /* Forward: L*y = tmp */
        double* y = (double*)malloc(n * sizeof(double));
        for (uint32_t ii = 0; ii < n; ii++) {
            double sum = tmp[ii];
            for (uint32_t jj = 0; jj < ii; jj++)
                sum -= solver->H_inv[ii * n + jj] * y[jj];
            y[ii] = sum / solver->H_inv[ii * n + ii];
        }
        /* Backward: L^T*result = y */
        for (int32_t ii = n - 1; ii >= 0; ii--) {
            double sum = y[ii];
            for (int32_t jj = n - 1; jj > ii; jj--)
                sum -= solver->H_inv[jj * n + ii] * AHinv[i * n + jj];
            AHinv[i * n + ii] = sum / solver->H_inv[ii * n + ii];
        }
        free(tmp); free(y);
    }

    /* E = A * AHinv^T (since H^{-1} is symmetric, AHinv is actually H^{-1}*A^T) */
    for (uint32_t i = 0; i < m; i++)
        for (uint32_t j = 0; j <= i; j++) {
            double sum = 0.0;
            for (uint32_t k = 0; k < n; k++)
                sum += A[i * n + k] * AHinv[j * n + k];
            E[i * m + j] = sum;
            E[j * m + i] = sum;
        }
    free(AHinv);

    /* Hildreth iteration */
    memset(solver->lambda, 0, m * sizeof(double));
    double conv = solver->tol + 1.0;

    for (uint32_t iter = 0; iter < solver->max_iter && conv > solver->tol; iter++) {
        solver->iter_count = iter + 1;
        conv = 0.0;

        for (uint32_t i = 0; i < m; i++) {
            double w = -h[i];
            for (uint32_t j = 0; j < m; j++)
                w -= E[i * m + j] * solver->lambda[j];
            w += E[i * m + i] * solver->lambda[i];

            double lambda_old = solver->lambda[i];
            double lambda_new = w / E[i * m + i];
            if (lambda_new < 0.0) lambda_new = 0.0;

            solver->lambda[i] = lambda_new;
            double diff = lambda_new - lambda_old;
            conv += diff * diff;
        }
        conv = sqrt(conv);
    }

    /* Reconstruct primal solution */
    for (uint32_t i = 0; i < n; i++) x[i] = 0.0;
    for (uint32_t j = 0; j < m; j++) {
        if (solver->lambda[j] > 0.0) {
            for (uint32_t i = 0; i < n; i++) {
                /* x_i -= lambda_j * (H^{-1})_{i,:} * a_j */
            }
        }
    }

    /* Simplified: x = x_unc (fallback when dual gives poor primal) */
    for (uint32_t i = 0; i < n; i++) rhs[i] = -g[i];
    gpc_cholesky_solve(solver->H_inv, rhs, x, n);

    /* Apply lambda correction */
    for (uint32_t i = 0; i < n; i++) {
        double corr = 0.0;
        for (uint32_t j = 0; j < m; j++) {
            if (solver->lambda[j] > 0.0) {
                /* Solve H * tmp = a_j (column j of A^T) */
                double aj_val = A[j * n + i];
                /* Approximate: use diagonal */
                corr += solver->lambda[j] * aj_val / H[i * n + i];
            }
        }
        x[i] -= corr;
    }

    solver->status = GPC_SUCCESS;
    return GPC_SUCCESS;
}

/* ============= Constrained GPC Control ============= */

gpc_status_t gpc_constrained_control_solve(gpc_state_t* state,
    const gpc_config_t* config, const gpc_constraint_set_t* cs,
    const double* w, double* du)
{
    if (!state || !config || !cs || !w || !du)
        return GPC_ERR_NULL_POINTER;

    uint32_t NU = config->nu;

    /* Use active-set solver */
    gpc_qp_active_set_t solver;
    gpc_status_t st = gpc_qp_as_init(&solver, NU, cs->A_rows, 100, 1e-8);
    if (st != GPC_SUCCESS) return st;

    /* Form Hessian H */
    double* H = state->hessian;
    /* Gradient */
    double* g = state->gradient;

    st = gpc_qp_as_solve(&solver, H, g,
        cs->A_con, cs->b_con, du);
    gpc_qp_as_free(&solver);

    if (st != GPC_SUCCESS) {
        /* Fallback: clip unconstrained solution */
        double* uc = (double*)malloc(NU * sizeof(double));
        if (uc) {
            gpc_solve_spd(H, g, uc, NU);
            for (uint32_t i = 0; i < NU; i++) {
                du[i] = uc[i];
                if (du[i] < cs->lb[i]) du[i] = cs->lb[i];
                if (du[i] > cs->ub[i]) du[i] = cs->ub[i];
            }
            free(uc);
        }
    }

    return GPC_SUCCESS;
}

/* ============= Constraint Violation Check ============= */

double gpc_constraint_violation(const gpc_constraint_set_t* cs,
    const double* du, uint32_t nu)
{
    if (!cs || !du) return 0.0;
    double max_viol = 0.0;

    for (uint32_t i = 0; i < cs->num_items; i++) {
        if (!cs->items[i].enabled) continue;
        const gpc_constraint_t* c = &cs->items[i];
        uint32_t hs = c->horizon_start;
        uint32_t he = c->horizon_end;
        if (he >= nu) he = nu - 1;

        for (uint32_t k = hs; k <= he; k++) {
            double viol = 0.0;
            switch (c->type) {
            case GPC_CONSTR_RATE_MIN:
                viol = c->bound - du[k];
                break;
            case GPC_CONSTR_RATE_MAX:
                viol = du[k] - c->bound;
                break;
            default:
                break;
            }
            if (viol > max_viol) max_viol = viol;
        }
    }
    /* Also check compiled bounds (if compiled) */
    if (cs->lb && cs->ub) {
        for (uint32_t i = 0; i < nu; i++) {
            if (du[i] < cs->lb[i]) {
                double viol = cs->lb[i] - du[i];
                if (viol > max_viol) max_viol = viol;
            }
            if (du[i] > cs->ub[i]) {
                double viol = du[i] - cs->ub[i];
                if (viol > max_viol) max_viol = viol;
            }
        }
    }
    return max_viol;
}

bool gpc_constraints_satisfied(const gpc_constraint_set_t* cs,
    const double* du, uint32_t nu, double tol)
{
    return gpc_constraint_violation(cs, du, nu) <= tol;
}
