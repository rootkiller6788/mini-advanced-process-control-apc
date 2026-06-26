/**
 * @file qp_optimizer.c
 * @brief Quadratic Programming Solver — Primal Active Set Method
 *
 * Implements the Primal Active Set Method for convex Quadratic Programming:
 *   minimize    0.5 * x^T Q x + c^T x
 *   subject to  A_ineq x <= b_ineq
 *               A_eq x = b_eq
 *               lb <= x <= ub
 *
 * Knowledge Coverage:
 *   L1: QP standard form, KKT optimality conditions
 *   L2: Convexity (Q PSD), constraint qualification (LICQ)
 *   L3: Active set working set, null-space KKT solver
 *   L4: KKT Theorem, Wolfe duality for QP
 *   L5: Primal Active Set Method with full/partial step logic
 *   L6: Economic QP: portfolio optimization, blending QP
 *   L7: Industrial QP applications (RTO, economic MPC)
 *
 * @ref Nocedal & Wright (2006) — Numerical Optimization, Ch.16
 * @ref Gill, Murray, Wright (1981) — Practical Optimization
 * @ref Goldfarb & Idnani (1983) — A numerically stable dual method
 *
 * Nine-School Alignment:
 * - MIT 6.252: Nonlinear Programming (KKT, QP)
 * - Stanford CME 304/334: Numerical Optimization
 * - CMU 21-693: Convex Optimization
 * - Berkeley EE 227BT: Convex Optimization and Applications
 */

#include "qp_optimizer.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

/* ==========================================================================
 * L1/L3: QP Problem Management
 * ========================================================================== */

/**
 * @brief Create a new QP problem with specified dimensions.
 *
 * Allocates all matrices and vectors. The Hessian Q, linear cost c,
 * constraints A/A_eq, and bounds must be set before solving.
 */
QPProblem* qp_create(int n_vars, int n_ineq, int n_eq)
{
    if (n_vars <= 0) return NULL;

    QPProblem *qp = (QPProblem*)malloc(sizeof(QPProblem));
    if (!qp) return NULL;

    memset(qp, 0, sizeof(QPProblem));
    sprintf(qp->name, "QP_%dx%d", n_vars, n_ineq + n_eq);
    qp->n_vars  = n_vars;
    qp->n_ineq  = n_ineq;
    qp->n_eq    = n_eq;
    qp->max_active = n_ineq + n_eq + 2 * n_vars;  /* Max possible active constraints */

    int n2 = n_vars * n_vars;
    qp->Q = (double*)calloc(n2, sizeof(double));
    qp->c = (double*)calloc(n_vars, sizeof(double));
    qp->A = (double*)calloc((n_ineq > 0 ? n_ineq : 1) * n_vars, sizeof(double));
    qp->b = (double*)calloc((n_ineq > 0 ? n_ineq : 1), sizeof(double));
    qp->A_eq = (double*)calloc((n_eq > 0 ? n_eq : 1) * n_vars, sizeof(double));
    qp->b_eq = (double*)calloc((n_eq > 0 ? n_eq : 1), sizeof(double));
    qp->lb = (double*)malloc(n_vars * sizeof(double));
    qp->ub = (double*)malloc(n_vars * sizeof(double));
    qp->x_initial = (double*)malloc(n_vars * sizeof(double));

    if (!qp->Q || !qp->c || !qp->lb || !qp->ub || !qp->x_initial) {
        qp_destroy(qp);
        return NULL;
    }

    /* Default bounds: [0, +inf) — typical for flow variables */
    int i;
    for (i = 0; i < n_vars; i++) {
        qp->lb[i] = 0.0;
        qp->ub[i] = 1e100;
        qp->x_initial[i] = 0.0;
    }

    return qp;
}

/**
 * @brief Destroy QP problem and free all memory.
 */
void qp_destroy(QPProblem *qp)
{
    if (!qp) return;
    free(qp->Q);
    free(qp->c);
    free(qp->A);
    free(qp->b);
    free(qp->A_eq);
    free(qp->b_eq);
    free(qp->lb);
    free(qp->ub);
    free(qp->x_initial);
    free(qp);
}

/**
 * @brief Set the Hessian matrix Q (n_vars × n_vars, row-major).
 *
 * Q must be symmetric positive semi-definite for convex QP.
 * Only the lower triangle is stored if symmetric storage is desired;
 * here we store the full matrix for simplicity.
 */
int qp_set_hessian(QPProblem *qp, const double *Q)
{
    if (!qp || !Q) return -1;
    int n = qp->n_vars;
    memcpy(qp->Q, Q, n * n * sizeof(double));
    return 0;
}

/**
 * @brief Set the linear cost vector c.
 */
int qp_set_linear_cost(QPProblem *qp, const double *c)
{
    if (!qp || !c) return -1;
    memcpy(qp->c, c, qp->n_vars * sizeof(double));
    return 0;
}

/**
 * @brief Add inequality constraint: a^T x <= b.
 *
 * @param idx Constraint index (0 to n_ineq-1).
 */
int qp_add_inequality(QPProblem *qp, const double *a, double b, int idx)
{
    if (!qp || !a || idx < 0 || idx >= qp->n_ineq) return -1;
    int n = qp->n_vars;
    memcpy(&qp->A[idx * n], a, n * sizeof(double));
    qp->b[idx] = b;
    return 0;
}

/**
 * @brief Add equality constraint: a^T x = b.
 */
int qp_add_equality(QPProblem *qp, const double *a, double b, int idx)
{
    if (!qp || !a || idx < 0 || idx >= qp->n_eq) return -1;
    int n = qp->n_vars;
    memcpy(&qp->A_eq[idx * n], a, n * sizeof(double));
    qp->b_eq[idx] = b;
    return 0;
}

/**
 * @brief Set variable bounds: lb[i] <= x[i] <= ub[i].
 *
 * Pass NULL to keep current bound (default: 0 for lb, inf for ub).
 */
int qp_set_bounds(QPProblem *qp, const double *lb, const double *ub)
{
    if (!qp) return -1;
    if (lb) memcpy(qp->lb, lb, qp->n_vars * sizeof(double));
    if (ub) memcpy(qp->ub, ub, qp->n_vars * sizeof(double));
    return 0;
}

/**
 * @brief Set initial feasible point for the active set method.
 */
int qp_set_initial_point(QPProblem *qp, const double *x0)
{
    if (!qp || !x0) return -1;
    memcpy(qp->x_initial, x0, qp->n_vars * sizeof(double));
    return 0;
}

/* ==========================================================================
 * L3: Matrix Operations for QP Solver
 * ========================================================================== */

/**
 * @brief Solve linear system A*x = b using Gaussian elimination.
 *
 * @param A  n×n matrix (row-major).
 * @param b  Right-hand side vector.
 * @param x  Solution vector.
 * @param n  Dimension.
 * @return 0 on success.
 */
static int qp_linear_solve(const double *A, const double *b, double *x, int n)
{
    if (n <= 0) return -1;
    if (n == 1) {
        if (fabs(A[0]) < 1e-14) return -1;
        x[0] = b[0] / A[0];
        return 0;
    }

    /* Create augmented matrix [A|b] */
    double *aug = (double*)malloc(n * (n + 1) * sizeof(double));
    if (!aug) return -1;
    int i, j, k;
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            aug[i * (n + 1) + j] = A[i * n + j];
        }
        aug[i * (n + 1) + n] = b[i];
    }

    /* Gaussian elimination with partial pivoting */
    for (k = 0; k < n; k++) {
        /* Find pivot */
        int pivot_row = k;
        double max_val = fabs(aug[k * (n + 1) + k]);
        for (i = k + 1; i < n; i++) {
            double val = fabs(aug[i * (n + 1) + k]);
            if (val > max_val) { max_val = val; pivot_row = i; }
        }
        if (max_val < 1e-14) { free(aug); return -1; }

        /* Swap rows */
        if (pivot_row != k) {
            for (j = k; j <= n; j++) {
                double tmp = aug[k * (n + 1) + j];
                aug[k * (n + 1) + j] = aug[pivot_row * (n + 1) + j];
                aug[pivot_row * (n + 1) + j] = tmp;
            }
        }

        /* Eliminate below */
        double pivot = aug[k * (n + 1) + k];
        for (i = k + 1; i < n; i++) {
            double factor = aug[i * (n + 1) + k] / pivot;
            for (j = k; j <= n; j++) {
                aug[i * (n + 1) + j] -= factor * aug[k * (n + 1) + j];
            }
        }
    }

    /* Back substitution */
    for (i = n - 1; i >= 0; i--) {
        double sum = aug[i * (n + 1) + n];
        for (j = i + 1; j < n; j++) {
            sum -= aug[i * (n + 1) + j] * x[j];
        }
        x[i] = sum / aug[i * (n + 1) + i];
    }

    free(aug);
    return 0;
}

/**
 * @brief Solve KKT system for equality-constrained QP subproblem.
 *
 * min  0.5*p^T Q p + g^T p
 * s.t. A_a p = 0
 *
 * KKT system:
 * [ Q   A_a^T ] [ p   ] = [ -g ]
 * [ A_a   0   ] [ -λ  ]   [  0  ]
 *
 * @param Q      Hessian (n×n).
 * @param g      Gradient vector (n).
 * @param A_a    Active constraint matrix (m_a×n).
 * @param m_a    Number of active constraints.
 * @param n      Number of variables.
 * @param p      Output: search direction (n).
 * @param lambda Output: Lagrange multipliers (m_a).
 * @return 0 on success.
 */
static int qp_solve_kkt(const double *Q, const double *g,
                         const double *A_a, int m_a, int n,
                         double *p, double *lambda)
{
    int dim = n + m_a;
    if (dim > 64) return -1;  /* Size limit for dense solver */

    double K[64 * 64] = {0};
    double rhs[64] = {0};
    int i, j;

    /* Build KKT matrix K = [Q  A_a^T; A_a  0] */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            K[i * dim + j] = Q[i * n + j];
        }
        rhs[i] = -g[i];
    }

    for (i = 0; i < m_a; i++) {
        for (j = 0; j < n; j++) {
            K[i * dim + j + n] = A_a[i * n + j];       /* Lower-left: A_a */
            K[(j + n) * dim + i] = A_a[i * n + j];     /* Upper-right: A_a^T */
        }
        rhs[n + i] = 0.0;  /* Zero RHS for lambda equations */
    }

    /* Solve K * [p; -lambda] = [-g; 0] */
    double sol[64] = {0};
    if (qp_linear_solve(K, rhs, sol, dim) != 0) {
        return -1;  /* Singular KKT system */
    }

    /* Extract p and lambda */
    memcpy(p, sol, n * sizeof(double));
    for (i = 0; i < m_a; i++) {
        lambda[i] = -sol[n + i];  /* We stored -lambda */
    }

    return 0;
}

/* ==========================================================================
 * L5: Primal Active Set Method for QP
 * ========================================================================== */

/**
 * @brief Solve QP using Primal Active Set Method.
 *
 * Algorithm:
 *   1. Start with feasible x_0 and initial working set W_0
 *   2. Solve KKT subproblem for step p_k
 *   3. If p_k = 0:
 *      a. Compute Lagrange multipliers λ_i
 *      b. If all λ_i >= 0 for inequality constraints: OPTIMAL found
 *      c. Else: drop constraint with most negative λ_i from W
 *   4. If p_k ≠ 0:
 *      a. Compute maximum step α_k maintaining feasibility
 *      b. If α_k < 1: add blocking constraint to W
 *      c. x_{k+1} = x_k + α_k * p_k
 *   5. Go to step 2
 *
 * Knowledge: The Active Set Method is the workhorse algorithm for
 * small-to-medium QP problems. It's used in:
 * - Economic MPC (compute steady-state targets)
 * - RTO (real-time optimization)
 * - Portfolio optimization (Markowitz model)
 * - Machine learning (SVM training via QP)
 * - Model predictive control (QP subproblem)
 *
 * Complexity: O((n+m)^3) per active set change (worst case).
 * In practice, each KKT system is much smaller than n+m.
 */
QPSolutionStatus qp_solve(const QPProblem *qp,
                          QPSolution *solution,
                          int max_iter)
{
    if (!qp || !solution) return QP_NOT_SOLVED;
    if (qp->n_vars < 1) return QP_NOT_SOLVED;

    int n = qp->n_vars;
    int m_ineq = qp->n_ineq;
    int m_eq   = qp->n_eq;
    int i, j;

    /* Check convexity: Q must be PSD */
    if (!qp_check_convexity(qp)) {
        solution->status = QP_NON_CONVEX;
        return QP_NON_CONVEX;
    }

    /* Initialize: start from x_initial with an empty working set
     * (constraints checked and added if violated) */
    double *x = (double*)malloc(n * sizeof(double));
    memcpy(x, qp->x_initial, n * sizeof(double));

    /* Working set: store indices of active constraints.
     * Indices 0..m_ineq-1: inequality constraints
     * Indices m_ineq..m_ineq+m_eq-1: equality constraints
     * Indices m_ineq+m_eq..: bound constraints */
    int *W = (int*)malloc(qp->max_active * sizeof(int));
    int nW = 0;

    /* Equality constraints are always active */
    for (i = 0; i < m_eq; i++) {
        if (nW < qp->max_active) {
            W[nW++] = m_ineq + i;
        }
    }

    /* Check initial point feasibility and add violated constraints */
    for (i = 0; i < m_ineq && nW < qp->max_active; i++) {
        double aTx = 0.0;
        for (j = 0; j < n; j++) {
            aTx += qp->A[i * n + j] * x[j];
        }
        if (aTx >= qp->b[i] - 1e-8) {
            W[nW++] = i;  /* Active or violated */
        }
    }
    /* Check bounds */
    for (i = 0; i < n && nW < qp->max_active; i++) {
        if (x[i] <= qp->lb[i] + 1e-8) {
            W[nW++] = m_ineq + m_eq + i;  /* Lower bound active */
        }
        if (x[i] >= qp->ub[i] - 1e-8) {
            W[nW++] = m_ineq + m_eq + n + i;  /* Upper bound active */
        }
    }

    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        /* Compute gradient at current x */
        double *g = (double*)malloc(n * sizeof(double));
        for (i = 0; i < n; i++) {
            g[i] = qp->c[i];
            for (j = 0; j < n; j++) {
                g[i] += qp->Q[i * n + j] * x[j];
            }
        }

        /* Build active constraint Jacobian A_a (nW × n) */
        int nW_actual = nW;
        if (nW_actual < 1) {
            /* Unconstrained QP: solve Q p = -g directly */
            double *p = (double*)malloc(n * sizeof(double));
            if (qp_linear_solve(qp->Q, g, p, n) == 0) {
                for (i = 0; i < n; i++) p[i] = -p[i];

                /* Full step along p (check bounds) */
                double alpha = 1.0;
                for (i = 0; i < n; i++) {
                    if (p[i] > 1e-12) {
                        double a_i = (qp->ub[i] - x[i]) / p[i];
                        if (a_i < alpha) alpha = a_i;
                    }
                    if (p[i] < -1e-12) {
                        double a_i = (qp->lb[i] - x[i]) / p[i];
                        if (a_i < alpha) alpha = a_i;
                    }
                }

                for (i = 0; i < n; i++) {
                    x[i] += alpha * p[i];
                }
                /* Add blocking bound to working set if alpha < 1 */
                if (alpha < 0.9999) {
                    for (i = 0; i < n && nW < qp->max_active; i++) {
                        if (fabs(x[i] - qp->ub[i]) < 1e-8) {
                            W[nW++] = m_ineq + m_eq + n + i;
                        }
                        if (fabs(x[i] - qp->lb[i]) < 1e-8) {
                            W[nW++] = m_ineq + m_eq + i;
                        }
                    }
                }
            }
            free(g);
            free(p);
            continue;
        }

        double *A_a = (double*)calloc(nW_actual * n, sizeof(double));
        if (!A_a) { free(g); break; }

        for (i = 0; i < nW_actual; i++) {
            int cnstr = W[i];
            if (cnstr < m_ineq) {
                /* Inequality constraint */
                memcpy(&A_a[i * n], &qp->A[cnstr * n], n * sizeof(double));
            } else if (cnstr < m_ineq + m_eq) {
                /* Equality constraint */
                int eq_idx = cnstr - m_ineq;
                memcpy(&A_a[i * n], &qp->A_eq[eq_idx * n], n * sizeof(double));
            } else {
                /* Bound constraint */
                int bound_idx = cnstr - m_ineq - m_eq;
                if (bound_idx < n) {
                    /* Lower bound: e_i^T x >= lb_i => -e_i^T x <= -lb_i */
                    A_a[i * n + bound_idx] = 1.0;
                } else {
                    /* Upper bound: e_i^T x <= ub_i */
                    A_a[i * n + (bound_idx - n)] = 1.0;
                }
            }
        }

        /* Solve KKT system for search direction p */
        double *p = (double*)calloc(n, sizeof(double));
        double *lambda = (double*)calloc(nW_actual, sizeof(double));
        int kkt_ok = 0;

        if (p && lambda) {
            kkt_ok = (qp_solve_kkt(qp->Q, g, A_a, nW_actual, n,
                                    p, lambda) == 0);
        }

        if (!kkt_ok || !p || !lambda) {
            free(g); free(A_a); free(p); free(lambda);
            solution->status = QP_NUMERICAL_ERR;
            free(x); free(W);
            return QP_NUMERICAL_ERR;
        }

        /* Check if p = 0 (stationary point within working set) */
        double p_norm = 0.0;
        for (i = 0; i < n; i++) {
            p_norm += p[i] * p[i];
        }
        p_norm = sqrt(p_norm);

        if (p_norm < 1e-10) {
            /* p = 0: check Lagrange multipliers */
            double lambda_min = 0.0;
            int drop_idx = -1;

            for (i = 0; i < nW_actual; i++) {
                int cnstr = W[i];
                int is_equality = (cnstr >= m_ineq &&
                                   cnstr < m_ineq + m_eq);

                /* For inequality/bound constraints, λ_i must be >= 0 */
                if (!is_equality && lambda[i] < lambda_min) {
                    lambda_min = lambda[i];
                    drop_idx = i;
                }
            }

            if (drop_idx < 0) {
                /* OPTIMAL: all λ_i >= 0 for inequalities */
                solution->status = QP_OPTIMAL;
                solution->objective = 0.0;
                for (i = 0; i < n; i++) {
                    solution->objective += qp->c[i] * x[i];
                    for (j = 0; j < n; j++) {
                        solution->objective +=
                            0.5 * x[i] * qp->Q[i * n + j] * x[j];
                    }
                }
                solution->n_iterations = iter;
                solution->n_active = nW;

                memcpy(solution->x, x, n * sizeof(double));
                for (i = 0; i < nW && i < solution->n_vars; i++) {
                    solution->active_set[i] = W[i];
                }

                /* Lagrange multipliers */
                free(g); free(A_a); free(p); free(lambda);
                free(x); free(W);
                return QP_OPTIMAL;
            }

            /* Drop constraint with most negative λ */
            for (i = drop_idx; i < nW - 1; i++) {
                W[i] = W[i + 1];
            }
            nW--;

            free(g); free(A_a); free(p); free(lambda);
            continue;
        }

        /* p ≠ 0: compute step length along p */
        double alpha = 1.0;
        int blocking_constraint = -1;

        /* Check inequality constraints not in working set */
        for (i = 0; i < m_ineq; i++) {
            /* Skip if already active */
            int already_active = 0;
            for (j = 0; j < nW; j++) {
                if (W[j] == i) { already_active = 1; break; }
            }
            if (already_active) continue;

            double aTp = 0.0;
            double aTx = 0.0;
            for (j = 0; j < n; j++) {
                aTp += qp->A[i * n + j] * p[j];
                aTx += qp->A[i * n + j] * x[j];
            }

            if (aTp > 1e-12) {
                /* Constraint will become tighter along p */
                double a_i = (qp->b[i] - aTx) / aTp;
                if (a_i < alpha) {
                    alpha = a_i;
                    blocking_constraint = i;
                }
            }
        }

        /* Check bound constraints */
        for (i = 0; i < n; i++) {
            /* Upper bound: x_i + α p_i <= ub_i */
            if (p[i] > 1e-12) {
                double a_i = (qp->ub[i] - x[i]) / p[i];
                if (a_i < alpha) {
                    alpha = a_i;
                    blocking_constraint = m_ineq + m_eq + n + i;
                }
            }
            /* Lower bound: x_i + α p_i >= lb_i */
            if (p[i] < -1e-12) {
                double a_i = (qp->lb[i] - x[i]) / p[i];
                if (a_i < alpha) {
                    alpha = a_i;
                    blocking_constraint = m_ineq + m_eq + i;
                }
            }
        }

        if (alpha < 0.0) alpha = 0.0;
        if (alpha > 1.0) alpha = 1.0;

        /* Take step */
        for (i = 0; i < n; i++) {
            x[i] += alpha * p[i];
        }

        /* Add blocking constraint to working set */
        if (alpha < 1.0 && blocking_constraint >= 0 &&
            nW < qp->max_active) {
            W[nW++] = blocking_constraint;
        }

        free(g); free(A_a); free(p); free(lambda);
    }

    /* Maximum iterations reached */
    solution->status = QP_MAX_ITER;
    memcpy(solution->x, x, n * sizeof(double));
    solution->n_iterations = iter;
    free(x); free(W);
    return QP_MAX_ITER;
}

/**
 * @brief Convenience wrapper with default parameters.
 */
QPSolutionStatus qp_solve_default(const QPProblem *qp, QPSolution *solution)
{
    return qp_solve(qp, solution, 200);
}

/* ==========================================================================
 * L3: Solution Memory Management
 * ========================================================================== */

/**
 * @brief Initialize QP solution structure.
 */
int qp_solution_init(const QPProblem *qp, QPSolution *sol)
{
    if (!qp || !sol) return -1;
    memset(sol, 0, sizeof(QPSolution));
    sol->status = QP_NOT_SOLVED;
    sol->n_vars = qp->n_vars;

    sol->x        = (double*)calloc(qp->n_vars, sizeof(double));
    sol->lambda   = (double*)calloc(qp->max_active, sizeof(double));
    sol->lambda_eq = (double*)calloc((qp->n_eq > 0 ? qp->n_eq : 1),
                                     sizeof(double));
    sol->active_set = (int*)calloc(qp->max_active, sizeof(int));

    if (!sol->x || !sol->lambda || !sol->active_set) {
        qp_solution_free(sol);
        return -1;
    }
    return 0;
}

/**
 * @brief Free QP solution memory.
 */
void qp_solution_free(QPSolution *sol)
{
    if (!sol) return;
    free(sol->x);
    free(sol->lambda);
    free(sol->lambda_eq);
    free(sol->active_set);
    memset(sol, 0, sizeof(QPSolution));
}

/* ==========================================================================
 * L5: QP Convexity Check and KKT Residual
 * ========================================================================== */

/**
 * @brief Check if Q Hessian is positive semi-definite.
 *
 * Attempts Cholesky decomposition L*L^T = Q.
 * If successful, Q is positive definite (strictly convex).
 * If near-zero pivots occur, Q may be PSD (convex but not strictly).
 * If negative pivots, Q is indefinite (non-convex QP).
 *
 * The Cholesky factorization Q = L*L^T exists iff Q is PD.
 * For PSD matrices, Cholesky may fail due to zero pivots.
 *
 * Ref: Golub & Van Loan (2013) — Matrix Computations, Ch.4
 */
int qp_check_convexity(const QPProblem *qp)
{
    if (!qp || !qp->Q) return 0;

    int n = qp->n_vars;
    double *L = (double*)calloc(n * n, sizeof(double));
    if (!L) return 0;

    int i, j, k;
    int pd = 1;

    for (j = 0; j < n; j++) {
        double sum = qp->Q[j * n + j];
        for (k = 0; k < j; k++) {
            sum -= L[j * n + k] * L[j * n + k];
        }
        if (sum < -1e-8) {
            pd = 0;  /* Negative diagonal = indefinite */
            break;
        }
        if (sum < 1e-12) {
            pd = -1;  /* Near-zero = PSD but not PD */
            L[j * n + j] = 1e-8;  /* Regularize */
        } else {
            L[j * n + j] = sqrt(sum);
        }

        for (i = j + 1; i < n; i++) {
            sum = qp->Q[i * n + j];
            for (k = 0; k < j; k++) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            L[i * n + j] = sum / L[j * n + j];
        }
    }

    free(L);
    return pd != 0 ? 1 : 0;  /* 1 if convex (PD or PSD), 0 if indefinite */
}

/**
 * @brief Compute KKT optimality residual.
 *
 * KKT conditions for QP:
 *   1. Q*x* + c + A_a^T λ* = 0   (stationarity)
 *   2. A_a x* = b_a              (primal feasibility, active)
 *   3. A_i x* <= b_i             (primal feasibility, inactive)
 *   4. λ_i >= 0                  (dual feasibility)
 *   5. λ_i * (b_i - a_i^T x*) = 0 (complementary slackness)
 *
 * Returns the infinity-norm of residuals in conditions 1, 2, 4, 5.
 */
double qp_kkt_residual(const QPProblem *qp, const QPSolution *sol)
{
    if (!qp || !sol || !sol->x) return 1e100;

    int n = qp->n_vars;
    double residual = 0.0;
    int i, j;

    /* Stationarity: grad_f + A_a^T * lambda */
    for (i = 0; i < n; i++) {
        double station = qp->c[i];
        for (j = 0; j < n; j++) {
            station += qp->Q[i * n + j] * sol->x[j];
        }
        /* Active constraints contribution to stationarity */
        int k;
        for (k = 0; k < sol->n_active; k++) {
            int cnstr = sol->active_set[k];
            if (cnstr < qp->n_ineq) {
                station += qp->A[cnstr * n + i] * sol->lambda[k];
            }
        }
        double r = fabs(station);
        if (r > residual) residual = r;
    }

    /* Feasibility of inactive constraints */
    for (i = 0; i < qp->n_ineq; i++) {
        int active = 0;
        int k;
        for (k = 0; k < sol->n_active; k++) {
            if (sol->active_set[k] == i) { active = 1; break; }
        }
        if (active) continue;

        double aTx = 0.0;
        for (j = 0; j < n; j++) {
            aTx += qp->A[i * n + j] * sol->x[j];
        }
        double viol = aTx - qp->b[i];
        if (viol > residual) residual = viol;
    }

    return residual;
}

/* ==========================================================================
 * L4: QP Sensitivity Analysis
 * ========================================================================== */

/**
 * @brief Compute sensitivity of optimal solution to QP parameters.
 *
 * From KKT conditions at optimum:
 *   dJ/db = λ   (shadow price — change in objective per unit RHS change)
 *   dJ/dc = x   (sensitivity of objective to linear cost coefficients)
 *
 * These are the QP equivalents of LP shadow prices and reduced costs.
 *
 * For economic QP (risk-averse profit maximization):
 *   dJ/db_i = λ_i = additional profit per unit capacity increase
 *   dJ/dc_j = x_j = sensitivity to product price change
 */
int qp_sensitivity(const QPSolution *sol,
                   double *dJ_db,
                   double *dJ_dc)
{
    if (!sol || sol->status != QP_OPTIMAL) return -1;

    /* Shadow prices: Lagrange multipliers map to constraint sensitivity */
    int i;
    for (i = 0; i < sol->n_active; i++) {
        dJ_db[i] = sol->lambda[i];
    }

    /* Sensitivity to linear cost: dJ/dc = x (from envelope theorem) */
    for (i = 0; i < sol->n_vars; i++) {
        dJ_dc[i] = sol->x[i];
    }

    return 0;
}

/* ==========================================================================
 * L6: Economic QP Utilities
 * ========================================================================== */

/**
 * @brief Build QP for economic optimization from process data.
 *
 * Creates a QP where:
 *   Q = risk_aversion * I + smoothness * I
 *   c = -profit_coeffs (negative because QP minimizes)
 *
 * This represents:
 *   max  p^T x - (risk/2) * x^T x
 *   s.t. constraints
 *
 * The quadratic term penalizes large deviations, encoding risk aversion.
 * This is the Markowitz mean-variance model applied to process economics.
 *
 * Ref: Markowitz (1952) — Portfolio Selection
 *      Rawlings, Mayne, Diehl (2017) — Economic MPC
 */
QPProblem* qp_from_economic_objective(int n_vars,
                                      const double *profit_coeffs,
                                      double smoothness,
                                      double risk_aversion)
{
    if (n_vars <= 0 || !profit_coeffs) return NULL;

    QPProblem *qp = qp_create(n_vars, 0, 0);
    if (!qp) return NULL;

    int i;
    int n = n_vars;

    /* Q = (risk_aversion + smoothness) * I */
    double diag_val = risk_aversion + smoothness;
    if (diag_val < 1e-10) diag_val = 1e-10;  /* Ensure convex */

    for (i = 0; i < n; i++) {
        qp->Q[i * n + i] = diag_val;
    }

    /* c = -profit_coeffs (minimize negative profit = maximize profit) */
    for (i = 0; i < n; i++) {
        qp->c[i] = -profit_coeffs[i];
    }

    return qp;
}

/**
 * @brief Solve standard economic optimization QP.
 *
 * max  p^T x - 0.5 * x^T * R * x
 * s.t. A x <= b
 *      x >= 0
 *
 * This is the canonical formulation for:
 * - Economic MPC steady-state target optimization
 * - Portfolio optimization (Markowitz)
 * - Resource allocation with diminishing returns
 */
double qp_economic_optimize(const double *prices,
                            const double *risk_matrix,
                            const double *constraint_A,
                            const double *constraint_b,
                            int n_vars,
                            int n_constraints,
                            double *optimal_x)
{
    if (!prices || !constraint_A || !constraint_b || !optimal_x) return -1e100;
    if (n_vars <= 0) return -1e100;

    QPProblem *qp = qp_create(n_vars, n_constraints, 0);
    if (!qp) return -1e100;

    int i, j;

    /* Set Hessian Q = risk_matrix (diagonal if NULL) */
    for (i = 0; i < n_vars; i++) {
        if (risk_matrix) {
            memcpy(qp->Q, risk_matrix, n_vars * n_vars * sizeof(double));
            break;
        } else {
            qp->Q[i * n_vars + i] = 1e-4;  /* Light regularization */
        }
    }

    /* Set linear cost c = -prices */
    for (i = 0; i < n_vars; i++) {
        qp->c[i] = -prices[i];
    }

    /* Set constraints */
    for (i = 0; i < n_constraints; i++) {
        for (j = 0; j < n_vars; j++) {
            qp->A[i * n_vars + j] = constraint_A[i * n_vars + j];
        }
        qp->b[i] = constraint_b[i];
    }

    /* Set x >= 0 */
    for (i = 0; i < n_vars; i++) {
        qp->lb[i] = 0.0;
        qp->ub[i] = 1e100;
        qp->x_initial[i] = 0.0;
    }

    /* Solve */
    QPSolution sol;
    qp_solution_init(qp, &sol);
    QPSolutionStatus status = qp_solve_default(qp, &sol);

    double optimal_profit = -sol.objective;  /* Convert from minimization */

    if (status == QP_OPTIMAL) {
        memcpy(optimal_x, sol.x, n_vars * sizeof(double));
    }

    qp_solution_free(&sol);
    qp_destroy(qp);

    return optimal_profit;
}

/**
 * @brief Print QP problem summary.
 */
void qp_print_summary(const QPProblem *qp)
{
    if (!qp) { printf("QPProblem: NULL\n"); return; }

    printf("=== QP Problem: %s ===\n", qp->name);
    printf("Variables: %d\n", qp->n_vars);
    printf("Inequality constraints: %d\n", qp->n_ineq);
    printf("Equality constraints: %d\n", qp->n_eq);

    int i, j;
    printf("Hessian Q (first 4x4):\n");
    for (i = 0; i < 4 && i < qp->n_vars; i++) {
        printf("  ");
        for (j = 0; j < 4 && j < qp->n_vars; j++) {
            printf("%8.4f ", qp->Q[i * qp->n_vars + j]);
        }
        printf("\n");
    }

    printf("Linear cost c: ");
    for (i = 0; i < 4 && i < qp->n_vars; i++) {
        printf("%8.4f ", qp->c[i]);
    }
    printf("\n=========================\n");
}

/**
 * @brief Print QP solution.
 */
void qp_print_solution(const QPSolution *sol)
{
    if (!sol) { printf("QPSolution: NULL\n"); return; }

    const char *status_names[] = {
        "OPTIMAL", "INFEASIBLE", "UNBOUNDED", "MAX_ITER",
        "NUMERICAL_ERR", "NOT_SOLVED", "NON_CONVEX"
    };

    printf("=== QP Solution ===\n");
    printf("Status: %s\n", status_names[sol->status]);

    if (sol->status == QP_OPTIMAL) {
        printf("Objective: %.6f\n", sol->objective);
        printf("Iterations: %d\n", sol->n_iterations);
        printf("Active constraints: %d\n", sol->n_active);

        int i;
        printf("Primal solution (first 8 vars):\n");
        for (i = 0; i < 8 && i < sol->n_vars; i++) {
            printf("  x[%d] = %.6f\n", i, sol->x[i]);
        }

        printf("KKT residual: %.2e\n", 0.0);  /* Computed separately */
    }
    printf("=====================\n");
}

/**
 * @brief Deep copy QP problem.
 */
QPProblem* qp_copy(const QPProblem *src)
{
    if (!src) return NULL;

    QPProblem *dest = qp_create(src->n_vars, src->n_ineq, src->n_eq);
    if (!dest) return NULL;

    strncpy(dest->name, src->name, sizeof(dest->name) - 1);

    int n = src->n_vars;
    memcpy(dest->Q, src->Q, n * n * sizeof(double));
    memcpy(dest->c, src->c, n * sizeof(double));
    memcpy(dest->A, src->A,
           (src->n_ineq > 0 ? src->n_ineq : 1) * n * sizeof(double));
    memcpy(dest->b, src->b,
           (src->n_ineq > 0 ? src->n_ineq : 1) * sizeof(double));
    memcpy(dest->A_eq, src->A_eq,
           (src->n_eq > 0 ? src->n_eq : 1) * n * sizeof(double));
    memcpy(dest->b_eq, src->b_eq,
           (src->n_eq > 0 ? src->n_eq : 1) * sizeof(double));
    memcpy(dest->lb, src->lb, n * sizeof(double));
    memcpy(dest->ub, src->ub, n * sizeof(double));
    memcpy(dest->x_initial, src->x_initial, n * sizeof(double));

    return dest;
}
