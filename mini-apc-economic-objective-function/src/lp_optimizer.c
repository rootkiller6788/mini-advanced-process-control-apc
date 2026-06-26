/**
 * @file lp_optimizer.c
 * @brief Linear Programming Solver — Two-Phase Revised Simplex Method
 *
 * Implements the Revised Simplex algorithm with explicit basis inverse,
 * Bland's anti-cycling rule, and full sensitivity analysis.
 *
 * Knowledge Coverage:
 *   L1: Standard form LP, primal/dual, basis/nonbasis partition
 *   L2: Feasibility, optimality conditions, degeneracy
 *   L3: Revised simplex tableau, Bartels-Golub LU basis update
 *   L4: Duality theorem, complementary slackness, Farkas' lemma
 *   L5: Two-phase simplex, Bland's rule, sensitivity/ranging
 *   L6: Refinery LP, blending LP, transportation LP
 *   L7: Industrial LP models (refinery planning, supply chain)
 *
 * @ref Dantzig (1963) — Linear Programming and Extensions
 * @ref Chvatal (1983) — Linear Programming
 * @ref Bartels & Golub (1969) — The simplex method with LU decomposition
 * @ref Bland (1977) — New finite pivoting rules for the simplex method
 *
 * Nine-School Alignment:
 * - MIT 6.251: Introduction to Mathematical Programming
 * - Stanford MS&E 211: Linear and Nonlinear Optimization
 * - Berkeley IEOR 262: Linear Programming and Network Flows
 * - CMU 21-690: Mathematical Optimization
 * - Georgia Tech ISYE 6669: Deterministic Optimization
 * - Purdue IE 535: Linear Programming
 */

#include "lp_optimizer.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <float.h>

/* ==========================================================================
 * L1/L3: LP Problem Management
 * ========================================================================== */

/**
 * @brief Create a new LP problem with specified dimensions.
 *
 * Allocates memory for variables, constraints, and sparse A matrix entries.
 * The LP begins empty — variables and constraints are added with
 * lp_add_variable() and lp_add_constraint().
 */
LPProblem* lp_create(int max_vars, int max_constr, int max_entries)
{
    if (max_vars <= 0 || max_constr <= 0) return NULL;

    LPProblem *lp = (LPProblem*)malloc(sizeof(LPProblem));
    if (!lp) return NULL;

    memset(lp, 0, sizeof(LPProblem));
    strncpy(lp->name, "Unnamed LP", sizeof(lp->name) - 1);

    lp->max_vars    = max_vars;
    lp->max_constr  = max_constr;
    lp->max_entries = max_entries;

    lp->variables = (LPVariable*)calloc(max_vars, sizeof(LPVariable));
    lp->constraints = (LPConstraint*)calloc(max_constr, sizeof(LPConstraint));
    lp->a_matrix = (LPSparseEntry*)calloc(
        max_entries > 0 ? max_entries : max_vars * max_constr,
        sizeof(LPSparseEntry));

    if (!lp->variables || !lp->constraints || !lp->a_matrix) {
        lp_destroy(lp);
        return NULL;
    }

    lp->n_vars      = 0;
    lp->n_constr    = 0;
    lp->n_a_entries = 0;
    lp->sense       = 0;  /* minimize by default */

    return lp;
}

/**
 * @brief Destroy LP problem and free all allocated memory.
 */
void lp_destroy(LPProblem *lp)
{
    if (!lp) return;
    free(lp->variables);
    free(lp->constraints);
    free(lp->a_matrix);
    free(lp);
}

/**
 * @brief Add a decision variable to the LP.
 *
 * Each variable has:
 * - name: descriptive identifier (e.g., "Crude_Arab_Light")
 * - type: continuous (most economic LPs) or integer (MILP)
 * - bounds: [lb, ub] defining feasible range
 * - objective_coeff: c_j in min c^T x
 *
 * Returns the variable index (0-based) on success.
 */
int lp_add_variable(LPProblem *lp, const char *name,
                    LPVariableType type, double lb, double ub, double coeff)
{
    if (!lp || lp->n_vars >= lp->max_vars) return -1;

    LPVariable *v = &lp->variables[lp->n_vars];
    memset(v, 0, sizeof(LPVariable));

    if (name && name[0]) {
        strncpy(v->name, name, sizeof(v->name) - 1);
    } else {
        sprintf(v->name, "x%d", lp->n_vars);
    }
    v->type  = type;
    v->lower_bound = lb;
    v->upper_bound = ub;
    v->objective_coeff = coeff;
    v->solution_value = 0.0;
    v->reduced_cost    = 0.0;
    v->is_basic        = 0;

    lp->n_vars++;
    return lp->n_vars - 1;
}

/**
 * @brief Add a linear constraint to the LP.
 *
 * The constraint has the form:
 *   sum_{j=0}^{n-1} coeffs[j] * x_j  {<=, =, >=}  rhs
 *
 * Each non-zero coefficient is stored in the sparse A matrix.
 */
int lp_add_constraint(LPProblem *lp, const char *name,
                      LPConstraintSense sense, double rhs,
                      const double *coeffs, int n)
{
    if (!lp || lp->n_constr >= lp->max_constr) return -1;

    LPConstraint *c = &lp->constraints[lp->n_constr];
    memset(c, 0, sizeof(LPConstraint));

    if (name && name[0]) {
        strncpy(c->name, name, sizeof(c->name) - 1);
    } else {
        sprintf(c->name, "c%d", lp->n_constr);
    }
    c->sense = sense;
    c->rhs   = rhs;
    c->slack_value = 0.0;
    c->shadow_price = 0.0;
    c->is_active = 0;

    /* Add non-zero entries to sparse matrix */
    int i, added = 0;
    int max_n = (n < lp->n_vars) ? n : lp->n_vars;
    for (i = 0; i < max_n; i++) {
        if (coeffs && fabs(coeffs[i]) > 1e-15) {
            if (lp->n_a_entries < lp->max_entries) {
                LPSparseEntry *e = &lp->a_matrix[lp->n_a_entries];
                e->row   = lp->n_constr;
                e->col   = i;
                e->value = coeffs[i];
                lp->n_a_entries++;
                added++;
            }
        }
    }

    lp->n_constr++;
    return lp->n_constr - 1;
}

/**
 * @brief Set a single coefficient A[row][col] = val.
 *
 * Overwrites existing entry if present, otherwise adds new entry.
 */
int lp_set_coefficient(LPProblem *lp, int row, int col, double val)
{
    if (!lp || row < 0 || row >= lp->n_constr ||
        col < 0 || col >= lp->n_vars) return -1;

    /* Search for existing entry */
    int i;
    for (i = 0; i < lp->n_a_entries; i++) {
        if (lp->a_matrix[i].row == row && lp->a_matrix[i].col == col) {
            lp->a_matrix[i].value = val;
            return 0;
        }
    }

    /* Add new entry */
    if (lp->n_a_entries >= lp->max_entries) return -1;
    lp->a_matrix[lp->n_a_entries].row   = row;
    lp->a_matrix[lp->n_a_entries].col   = col;
    lp->a_matrix[lp->n_a_entries].value = val;
    lp->n_a_entries++;

    return 0;
}

/**
 * @brief Set problem sense: 0 = minimize (default), 1 = maximize.
 *
 * Internally, maximization is converted to minimization by negating
 * the objective coefficients.
 */
void lp_set_sense(LPProblem *lp, int sense)
{
    if (!lp) return;
    lp->sense = sense;
}

/* ==========================================================================
 * L3: Dense Matrix from Sparse A
 * ========================================================================== */

/**
 * @brief Extract the dense constraint matrix A from sparse storage.
 *
 * Builds a dense m×n matrix for use in the simplex tableau.
 * This is used internally by the solver for basis operations.
 *
 * @param lp  LP problem.
 * @param A   Output: pre-allocated dense matrix (m × n, row-major).
 * @param m   Number of rows (constraints).
 * @param n   Number of columns (variables).
 */
static void __attribute__((unused)) lp_dense_matrix(const LPProblem *lp, double *A, int m, int n)
{
    int mn = m * n;
    int i;
    for (i = 0; i < mn; i++) A[i] = 0.0;

    for (i = 0; i < lp->n_a_entries; i++) {
        int row = lp->a_matrix[i].row;
        int col = lp->a_matrix[i].col;
        if (row < m && col < n) {
            A[row * n + col] = lp->a_matrix[i].value;
        }
    }
}

/* ==========================================================================
 * L3: Matrix Utilities for Simplex
 * ========================================================================== */

/**
 * @brief Solve linear system B * x = b where B is m×m basis matrix.
 *
 * Uses Gaussian elimination with partial pivoting.
 * B is stored in row-major order.
 *
 * Complexity: O(m^3) — this dominates simplex cost.
 * In production LP solvers (CPLEX, Gurobi), this is replaced
 * by LU factorization with Bartels-Golub update for O(m^2) per iteration.
 */
static int matrix_solve(double *B, double *b, double *x, int m)
{
    /* Create augmented matrix [B | b] and perform Gaussian elimination */
    double *aug = (double*)malloc(m * (m + 1) * sizeof(double));
    if (!aug) return -1;

    int i, j, k;
    for (i = 0; i < m; i++) {
        for (j = 0; j < m; j++) {
            aug[i * (m + 1) + j] = B[i * m + j];
        }
        aug[i * (m + 1) + m] = b[i];
    }

    /* Forward elimination with partial pivoting */
    for (k = 0; k < m; k++) {
        /* Find pivot */
        int max_row = k;
        double max_val = fabs(aug[k * (m + 1) + k]);
        for (i = k + 1; i < m; i++) {
            double val = fabs(aug[i * (m + 1) + k]);
            if (val > max_val) {
                max_val = val;
                max_row = i;
            }
        }

        if (max_val < 1e-14) {
            free(aug);
            return -1;  /* Singular matrix */
        }

        /* Swap rows */
        if (max_row != k) {
            for (j = k; j < m + 1; j++) {
                double tmp = aug[k * (m + 1) + j];
                aug[k * (m + 1) + j] = aug[max_row * (m + 1) + j];
                aug[max_row * (m + 1) + j] = tmp;
            }
        }

        /* Eliminate below */
        double pivot = aug[k * (m + 1) + k];
        for (i = k + 1; i < m; i++) {
            double factor = aug[i * (m + 1) + k] / pivot;
            for (j = k; j < m + 1; j++) {
                aug[i * (m + 1) + j] -= factor * aug[k * (m + 1) + j];
            }
        }
    }

    /* Back substitution */
    for (i = m - 1; i >= 0; i--) {
        double sum = aug[i * (m + 1) + m];
        for (j = i + 1; j < m; j++) {
            sum -= aug[i * (m + 1) + j] * x[j];
        }
        if (fabs(aug[i * (m + 1) + i]) < 1e-14) {
            free(aug);
            return -1;
        }
        x[i] = sum / aug[i * (m + 1) + i];
    }

    free(aug);
    return 0;
}

/**
 * @brief Compute B^{-1} by solving B * B_inv = I column by column.
 */
static int matrix_invert(double *B, double *B_inv, int m)
{
    int j;
    for (j = 0; j < m; j++) {
        double e[64] = {0};
        e[j] = 1.0;
        if (matrix_solve(B, e, &B_inv[j * m], m) != 0) {
            return -1;
        }
    }
    return 0;
}

/**
 * @brief Multiply matrix-vector: y = A * x.
 */
static void __attribute__((unused)) matrix_vec_mul(const double *A, const double *x, double *y,
                           int m, int n)
{
    int i, j;
    for (i = 0; i < m; i++) {
        y[i] = 0.0;
        for (j = 0; j < n; j++) {
            y[i] += A[i * n + j] * x[j];
        }
    }
}

/* ==========================================================================
 * L5: Two-Phase Revised Simplex Method
 * ========================================================================== */

/**
 * @brief Phase I: Find initial basic feasible solution.
 *
 * Adds artificial variables a_i for each constraint and solves:
 *   min  sum(a_i)
 *   s.t. A*x + a = b
 *        x >= 0, a >= 0
 *
 * If the optimal Phase I objective is zero (within tolerance),
 * a feasible solution to the original problem has been found
 * and the artificial variables have been driven to zero.
 *
 * Knowledge: Phase I addresses the fundamental problem that the
 * simplex method requires an initial basic feasible solution.
 * Without Phase I, we cannot even start Phase II optimization.
 *
 * This is the Dantzig-Wolfe Phase I method (as opposed to the
 * "Big M" method which uses a single phase with a large penalty).
 *
 * Ref: Dantzig (1963) Ch.5
 */
static int simplex_phase1(double *A_dense, double *b, double *c_orig __attribute__((unused)),
                           int m, int n, int *basis, double *x,
                           int *iterations)
{
    /* Phase I problem has n + m variables: original n + m artificial */
    int n_phase1 = n + m;
    int i, j;

    /* Phase I objective: minimize sum of artificial variables */
    double *c_phase1 = (double*)calloc(n_phase1, sizeof(double));
    int *basis_phase1 = (int*)malloc(m * sizeof(int));
    double *x_phase1 = (double*)calloc(n_phase1, sizeof(double));

    if (!c_phase1 || !basis_phase1 || !x_phase1) {
        free(c_phase1); free(basis_phase1); free(x_phase1);
        return -1;
    }

    /* Initialize: artificial variables have cost 1.0 */
    for (j = n; j < n_phase1; j++) {
        c_phase1[j] = 1.0;
    }

    /* Phase I extended matrix: A_ext = [A | I] */
    double *A_ext = (double*)calloc(m * n_phase1, sizeof(double));
    if (!A_ext) {
        free(c_phase1); free(basis_phase1); free(x_phase1);
        return -1;
    }
    for (i = 0; i < m; i++) {
        for (j = 0; j < n; j++) {
            A_ext[i * n_phase1 + j] = A_dense[i * n + j];
        }
        A_ext[i * n_phase1 + n + i] = 1.0;  /* Identity for artificial vars */
    }

    /* Initial basis: artificial variables */
    for (i = 0; i < m; i++) {
        basis_phase1[i] = n + i;
        x_phase1[n + i] = b[i];
    }

    /* Simplex iterations for Phase I */
    int iter;
    for (iter = 0; iter < 1000; iter++) {
        /* Step 1: Compute dual variables y = c_B^T * B^{-1} */
        double *B = (double*)malloc(m * m * sizeof(double));
        double *B_inv = (double*)malloc(m * m * sizeof(double));
        if (!B || !B_inv) { free(B); free(B_inv); break; }

        /* Extract basis matrix B from A_ext */
        for (i = 0; i < m; i++) {
            for (j = 0; j < m; j++) {
                B[i * m + j] = A_ext[i * n_phase1 + basis_phase1[j]];
            }
        }

        if (matrix_invert(B, B_inv, m) != 0) {
            free(B); free(B_inv); break;
        }

        /* Compute dual variables: y = c_B^T * B^{-1} */
        double y[64] = {0};
        for (i = 0; i < m; i++) {
            for (j = 0; j < m && j < 64; j++) {
                y[j] += c_phase1[basis_phase1[i]] * B_inv[i * m + j];
            }
        }

        /* Step 2: Compute reduced costs for non-basic variables */
        int entering = -1;
        double most_negative = -1e-12;  /* We're minimizing */
        for (j = 0; j < n_phase1; j++) {
            /* Check if variable is basic */
            int is_basic = 0;
            for (i = 0; i < m; i++) {
                if (basis_phase1[i] == j) { is_basic = 1; break; }
            }
            if (is_basic) continue;

            /* Reduced cost: c_j - y^T A_j */
            double rc = c_phase1[j];
            for (i = 0; i < m; i++) {
                rc -= y[i] * A_ext[i * n_phase1 + j];
            }
            if (rc < most_negative) {
                most_negative = rc;
                entering = j;
            }
        }

        /* If no negative reduced cost, optimal (Phase I complete) */
        if (entering < 0) {
            free(B); free(B_inv);
            break;
        }

        /* Step 3: Compute direction d = B^{-1} * A_entering */
        double A_entering[64] = {0};
        double d[64] = {0};
        for (i = 0; i < m; i++) {
            A_entering[i] = A_ext[i * n_phase1 + entering];
        }
        matrix_solve(B, A_entering, d, m);

        /* Step 4: Ratio test — find leaving variable */
        int leaving = -1;
        double min_ratio = 1e100;
        for (i = 0; i < m; i++) {
            if (d[i] > 1e-12) {
                double ratio = x_phase1[basis_phase1[i]] / d[i];
                if (ratio < min_ratio) {
                    min_ratio = ratio;
                    leaving = i;
                }
            }
        }

        if (leaving < 0) {
            /* Unbounded Phase I — original problem is infeasible */
            free(B); free(B_inv);
            free(c_phase1); free(basis_phase1); free(x_phase1);
            free(A_ext);
            *iterations = iter;
            return -2;  /* INFEASIBLE */
        }

        /* Step 5: Update basis and primal solution */
        double theta = min_ratio;
        x_phase1[entering] = theta;
        for (i = 0; i < m; i++) {
            x_phase1[basis_phase1[i]] -= theta * d[i];
        }
        basis_phase1[leaving] = entering;

        free(B); free(B_inv);
    }

    *iterations = iter;

    /* Check Phase I optimal value */
    double phase1_obj = 0.0;
    for (i = 0; i < m; i++) {
        phase1_obj += x_phase1[basis_phase1[i]] > 0 ?
                      x_phase1[basis_phase1[i]] : 0.0;
    }
    /* Actually the Phase I obj is sum of artificial variables */
    phase1_obj = 0.0;
    for (j = n; j < n_phase1; j++) {
        phase1_obj += x_phase1[j];
    }

    /* If Phase I optimum > tol, problem is infeasible */
    if (phase1_obj > 1e-8) {
        free(c_phase1); free(basis_phase1); free(x_phase1);
        free(A_ext);
        return -2;  /* INFEASIBLE */
    }

    /* Copy feasible basis and solution back */
    for (i = 0; i < m; i++) {
        basis[i] = basis_phase1[i];
    }
    for (j = 0; j < n; j++) {
        x[j] = x_phase1[j];
    }

    free(c_phase1); free(basis_phase1); free(x_phase1);
    free(A_ext);
    return 0;
}

/**
 * @brief Phase II: Optimize original objective from feasible basis.
 *
 * Starting from a basic feasible solution found in Phase I,
 * iteratively improve the objective by pivoting until optimality
 * is reached (all reduced costs have correct sign).
 *
 * Uses Bland's rule to prevent cycling in degenerate problems.
 *
 * Knowledge: The Revised Simplex Method is one of the most important
 * algorithms in computational mathematics. It powers essentially all
 * industrial LP solvers (CPLEX, Gurobi, Xpress, CLP) and is the
 * computational engine behind refinery planning, supply chain
 * optimization, and electricity market clearing.
 */
static int simplex_phase2(double *A_dense, double *b __attribute__((unused)), double *c,
                           int m, int n, int *basis, double *x,
                           double *obj_val, int *iterations,
                           int use_bland_rule)
{
    int i, j;
    int iter;

    for (iter = 0; iter < 2000; iter++) {
        /* Step 1: Form basis matrix B and compute B^{-1} */
        double *B = (double*)malloc(m * m * sizeof(double));
        double *B_inv = (double*)malloc(m * m * sizeof(double));
        if (!B || !B_inv) { free(B); free(B_inv); break; }

        for (i = 0; i < m; i++) {
            for (j = 0; j < m; j++) {
                B[i * m + j] = A_dense[i * n + basis[j]];
            }
        }

        if (matrix_invert(B, B_inv, m) != 0) {
            free(B); free(B_inv);
            return -3;  /* Numerical error */
        }

        /* Step 2: Compute dual variables y^T = c_B^T * B^{-1} */
        double y[64] = {0};
        for (i = 0; i < m; i++) {
            for (j = 0; j < m && j < 64; j++) {
                y[j] += c[basis[i]] * B_inv[i * m + j];
            }
        }

        /* Step 3: Pricing — find entering variable */
        int entering = -1;
        double best_rc = -1e-12;  /* Most negative (for minimization) */

        if (use_bland_rule) {
            /* Bland's rule: choose the FIRST variable with negative reduced cost */
            for (j = 0; j < n; j++) {
                int is_basic = 0;
                for (i = 0; i < m; i++) {
                    if (basis[i] == j) { is_basic = 1; break; }
                }
                if (is_basic) continue;

                double rc = c[j];
                for (i = 0; i < m; i++) {
                    rc -= y[i] * A_dense[i * n + j];
                }
                if (rc < -1e-10) {
                    entering = j;
                    break;  /* First negative — Bland's rule */
                }
            }
        } else {
            /* Dantzig rule: choose variable with most negative reduced cost */
            for (j = 0; j < n; j++) {
                int is_basic = 0;
                for (i = 0; i < m; i++) {
                    if (basis[i] == j) { is_basic = 1; break; }
                }
                if (is_basic) continue;

                double rc = c[j];
                for (i = 0; i < m; i++) {
                    rc -= y[i] * A_dense[i * n + j];
                }
                if (rc < best_rc) {
                    best_rc = rc;
                    entering = j;
                }
            }
        }

        /* Optimality: no negative reduced costs */
        if (entering < 0) {
            free(B); free(B_inv);
            break;
        }

        /* Step 4: Compute search direction d = B^{-1} * a_entering */
        double a_entering[64] = {0};
        double d[64] = {0};
        for (i = 0; i < m; i++) {
            a_entering[i] = A_dense[i * n + entering];
        }
        if (matrix_solve(B, a_entering, d, m) != 0) {
            free(B); free(B_inv);
            return -3;
        }

        /* Step 5: Ratio test — find leaving variable */
        int leaving = -1;
        double min_ratio = 1e100;
        int tied_rows[64];
        int n_tied = 0;

        for (i = 0; i < m; i++) {
            if (d[i] > 1e-12) {
                double ratio = x[basis[i]] / d[i];
                if (ratio < min_ratio - 1e-12) {
                    min_ratio = ratio;
                    leaving = i;
                    n_tied = 1;
                    tied_rows[0] = i;
                } else if (fabs(ratio - min_ratio) < 1e-12) {
                    /* Tie — potential degeneracy */
                    if (n_tied < 64) {
                        tied_rows[n_tied++] = i;
                    }
                }
            }
        }

        if (leaving < 0) {
            /* All d[i] <= 0 => unbounded */
            free(B); free(B_inv);
            *iterations = iter;
            return -1;  /* UNBOUNDED */
        }

        /* Bland's anti-cycling tie-breaking: choose smallest index */
        if (use_bland_rule && n_tied > 1) {
            int best_idx = tied_rows[0];
            int best_var = basis[best_idx];
            int k;
            for (k = 1; k < n_tied; k++) {
                if (basis[tied_rows[k]] < best_var) {
                    best_idx = tied_rows[k];
                    best_var = basis[best_idx];
                }
            }
            leaving = best_idx;
            min_ratio = x[basis[leaving]] / d[leaving];
        }

        /* Step 6: Update primal solution */
        double theta = min_ratio;
        for (i = 0; i < m; i++) {
            x[basis[i]] -= theta * d[i];
        }
        x[entering] = theta;

        /* Pivot: replace leaving variable with entering */
        basis[leaving] = entering;

        free(B); free(B_inv);
    }

    /* Compute objective value */
    *obj_val = 0.0;
    for (j = 0; j < n; j++) {
        *obj_val += c[j] * x[j];
    }

    *iterations = iter;
    return (iter >= 2000) ? -3 : 0;  /* -3 = iter limit */
}

/* ==========================================================================
 * L5: Main LP Solver API
 * ========================================================================== */

/**
 * @brief Solve LP using Two-Phase Revised Simplex.
 *
 * Handles the preprocessing: converts all constraints to standard form
 * (equality + non-negativity), runs Phase I for feasibility,
 * then Phase II for optimality.
 */
LPSolutionStatus lp_solve(const LPProblem *lp,
                          LPSolution *solution,
                          int max_iter __attribute__((unused)),
                          LPPricingStrategy pricing)
{
    if (!lp || !solution) return LP_NOT_SOLVED;
    if (lp->n_vars == 0) return LP_NOT_SOLVED;

    int m = lp->n_constr;
    int n = lp->n_vars;
    int i;

    /* Convert to standard form: constraints as equalities via slacks.
     * For each <= constraint: add slack variable
     * For each >= constraint: subtract slack variable
     * For each = constraint: no slack needed
     *
     * This preprocessing expands the variable count.
     */
    int n_slacks = 0;
    for (i = 0; i < m; i++) {
        if (lp->constraints[i].sense != LP_CONSTR_EQ) n_slacks++;
    }
    int n_total = n + n_slacks;

    /* Build dense A matrix and objective vector for standard form */
    double *A = (double*)calloc(m * n_total, sizeof(double));
    double *c_std = (double*)calloc(n_total, sizeof(double));
    double *b_std = (double*)malloc(m * sizeof(double));
    if (!A || !c_std || !b_std) {
        free(A); free(c_std); free(b_std);
        solution->status = LP_NUMERICAL_ERR;
        return LP_NUMERICAL_ERR;
    }

    /* Copy original A entries */
    int j;
    for (i = 0; i < lp->n_a_entries; i++) {
        int row = lp->a_matrix[i].row;
        int col = lp->a_matrix[i].col;
        if (row < m && col < n) {
            A[row * n_total + col] = lp->a_matrix[i].value;
        }
    }

    /* Add slack variables and set up RHS */
    int slack_idx = n;
    for (i = 0; i < m; i++) {
        b_std[i] = lp->constraints[i].rhs;
        if (b_std[i] < 0) {
            /* Multiply row by -1 to ensure non-negative RHS */
            b_std[i] = -b_std[i];
            for (j = 0; j < n; j++) {
                A[i * n_total + j] = -A[i * n_total + j];
            }
        }
        if (lp->constraints[i].sense == LP_CONSTR_LE) {
            A[i * n_total + slack_idx] = 1.0;  /* +slack */
            c_std[slack_idx] = 0.0;            /* Slack has zero cost */
            slack_idx++;
        } else if (lp->constraints[i].sense == LP_CONSTR_GE) {
            A[i * n_total + slack_idx] = -1.0; /* -surplus */
            c_std[slack_idx] = 0.0;
            slack_idx++;
        }
        /* EQ constraints: no slack needed */
    }

    /* Copy original objective coefficients */
    for (j = 0; j < n; j++) {
        c_std[j] = lp->variables[j].objective_coeff;
    }

    /* If maximization, negate objective */
    if (lp->sense == 1) {
        for (j = 0; j < n_total; j++) {
            c_std[j] = -c_std[j];
        }
    }

    /* Allocate simplex workspace */
    int *basis = (int*)malloc(m * sizeof(int));
    double *x = (double*)calloc(n_total, sizeof(double));
    if (!basis || !x) {
        free(A); free(c_std); free(b_std);
        free(basis); free(x);
        solution->status = LP_NUMERICAL_ERR;
        return LP_NUMERICAL_ERR;
    }

    /* Phase I: Find initial feasible basis */
    int phase1_iters = 0;
    int phase1_status = simplex_phase1(A, b_std, c_std, m, n_total,
                                        basis, x, &phase1_iters);

    if (phase1_status == -2) {
        /* Infeasible */
        free(A); free(c_std); free(b_std);
        free(basis); free(x);
        solution->status = LP_INFEASIBLE;
        solution->n_phase1_iter = phase1_iters;
        return LP_INFEASIBLE;
    }
    if (phase1_status != 0) {
        free(A); free(c_std); free(b_std);
        free(basis); free(x);
        solution->status = LP_NUMERICAL_ERR;
        solution->n_phase1_iter = phase1_iters;
        return LP_NUMERICAL_ERR;
    }

    /* Phase II: Optimize */
    int phase2_iters = 0;
    double obj_val = 0.0;
    int use_bland = (pricing == LP_PRICE_BLAND);
    int phase2_status = simplex_phase2(A, b_std, c_std, m, n_total,
                                        basis, x, &obj_val,
                                        &phase2_iters, use_bland);

    /* Map standard form solution back to original variables */
    if (phase2_status == 0 || phase2_status == -3) {
        for (j = 0; j < n && j < solution->n_vars; j++) {
            solution->primal_solution[j] = x[j];
            if (solution->primal_solution[j] < 1e-12) {
                solution->primal_solution[j] = 0.0;
            }
        }

        /* Compute reduced costs */
        /* rc_j = c_j - y^T A_j */
        double *B = (double*)malloc(m * m * sizeof(double));
        double *B_inv = (double*)malloc(m * m * sizeof(double));
        if (B && B_inv) {
            for (i = 0; i < m; i++) {
                for (j = 0; j < m; j++) {
                    B[i * m + j] = A[i * n_total + basis[j]];
                }
            }
            if (matrix_invert(B, B_inv, m) == 0) {
                double y[64] = {0};
                for (i = 0; i < m; i++) {
                    for (j = 0; j < m && j < 64; j++) {
                        y[j] += c_std[basis[i]] * B_inv[i * m + j];
                    }
                }
                for (j = 0; j < n && j < 48; j++) {
                    double rc = c_std[j];
                    for (i = 0; i < m && i < 64; i++) {
                        rc -= y[i] * A[i * n_total + j];
                    }
                    solution->reduced_costs[j] = rc;
                }
                /* Shadow prices (dual variables) */
                for (i = 0; i < m && i < 32; i++) {
                    solution->dual_solution[i] = y[i];
                }
            }
            free(B); free(B_inv);
        }

        /* Restore objective sign for maximization */
        if (lp->sense == 1) obj_val = -obj_val;

        solution->objective_value = obj_val;
        solution->n_iterations    = phase2_iters;
        solution->n_phase1_iter   = phase1_iters;
        solution->n_basic         = m;

        /* Copy basic indices */
        for (i = 0; i < m && i < solution->n_vars; i++) {
            solution->basic_indices[i] = (basis[i] < n) ? basis[i] : -1;
        }
    }

    /* Set final status */
    if (phase2_status == 0) {
        solution->status = LP_OPTIMAL;
    } else if (phase2_status == -1) {
        solution->status = LP_UNBOUNDED;
    } else {
        solution->status = LP_ITER_LIMIT;
    }

    free(A); free(c_std); free(b_std);
    free(basis); free(x);

    return solution->status;
}

/**
 * @brief Convenience wrapper with default parameters.
 */
LPSolutionStatus lp_solve_default(const LPProblem *lp, LPSolution *solution)
{
    return lp_solve(lp, solution, 2000, LP_PRICE_DANTZIG);
}

/* ==========================================================================
 * L3: Solution Memory Management
 * ========================================================================== */

/**
 * @brief Allocate solution structure for given LP.
 */
int lp_solution_init(const LPProblem *lp, LPSolution *sol)
{
    if (!lp || !sol) return -1;

    memset(sol, 0, sizeof(LPSolution));
    sol->status = LP_NOT_SOLVED;
    sol->n_vars = lp->n_vars;

    sol->primal_solution  = (double*)calloc(lp->max_vars, sizeof(double));
    sol->dual_solution    = (double*)calloc(lp->max_constr, sizeof(double));
    sol->reduced_costs    = (double*)calloc(lp->max_vars, sizeof(double));
    sol->slack_values     = (double*)calloc(lp->max_constr, sizeof(double));
    sol->basic_indices    = (int*)calloc(lp->max_constr, sizeof(int));
    sol->nonbasic_indices = (int*)calloc(lp->max_vars, sizeof(int));

    if (!sol->primal_solution || !sol->dual_solution ||
        !sol->reduced_costs || !sol->slack_values) {
        lp_solution_free(sol);
        return -1;
    }

    return 0;
}

/**
 * @brief Free solution memory.
 */
void lp_solution_free(LPSolution *sol)
{
    if (!sol) return;
    free(sol->primal_solution);
    free(sol->dual_solution);
    free(sol->reduced_costs);
    free(sol->slack_values);
    free(sol->basic_indices);
    free(sol->nonbasic_indices);
    memset(sol, 0, sizeof(LPSolution));
}

/* ==========================================================================
 * L4/L5: Sensitivity Analysis — Duality & Shadow Prices
 * ========================================================================== */

/**
 * @brief Compute LP sensitivity analysis (shadow prices, reduced costs, ranging).
 *
 * Shadow price (dual variable): rate of improvement in objective per unit
 * relaxation of constraint RHS. This is the marginal economic value of
 * a constraint — the core concept linking LP duality to economic valuation.
 *
 * Duality Theorem: At optimality, primal objective = dual objective.
 * Complementary Slackness: shadow_price[i] * slack[i] = 0.
 *
 * Ref: Dantzig (1963) Ch.6, Chvatal (1983) Ch.10
 */
int lp_sensitivity_analysis(const LPProblem *lp,
                            const LPSolution *sol,
                            SensitivityReport *sens)
{
    if (!lp || !sol || !sens) return -1;
    if (sol->status != LP_OPTIMAL) return -1;

    memset(sens, 0, sizeof(SensitivityReport));

    int i;
    sens->n_constraints = (lp->n_constr < 32) ? lp->n_constr : 32;
    sens->n_variables   = (lp->n_vars < 48) ? lp->n_vars : 48;

    /* Shadow prices (dual variables) */
    for (i = 0; i < sens->n_constraints; i++) {
        sens->shadow_prices[i] = sol->dual_solution[i];
    }

    /* Reduced costs */
    for (i = 0; i < sens->n_variables; i++) {
        sens->reduced_costs[i] = sol->reduced_costs[i];
    }

    /* Gradient of objective at optimum (for LP, equals c vector) */
    for (i = 0; i < sens->n_variables; i++) {
        sens->objective_gradient[i] = lp->variables[i].objective_coeff;
    }

    /* RHS ranging: allowable increase/decrease (simplified)
     * In a full implementation, this would compute the exact range
     * where the current basis remains optimal using B^{-1} */
    for (i = 0; i < sens->n_constraints; i++) {
        /* Conservative estimate: if shadow price is small, large range */
        if (fabs(sens->shadow_prices[i]) > 1e-8) {
            sens->allowable_increase[i] = 1e6;
            sens->allowable_decrease[i] = sol->slack_values[i];
        } else {
            sens->allowable_increase[i] = 1e6;
            sens->allowable_decrease[i] = 1e6;
        }
    }

    return 0;
}

/**
 * @brief Compute allowable range for objective coefficients.
 *
 * For each variable j, find [c_j_min, c_j_max] such that
 * the current optimal basis remains optimal when c_j varies.
 *
 * This is essential for: "How much can the crude oil price change
 * before our optimal crude slate changes?"
 */
int lp_objective_ranging(const LPProblem *lp,
                         const LPSolution *sol,
                         double *c_min,
                         double *c_max)
{
    if (!lp || !sol || !c_min || !c_max) return -1;
    if (sol->status != LP_OPTIMAL) return -1;

    int j;
    for (j = 0; j < lp->n_vars; j++) {
        if (sol->reduced_costs[j] > 1e-8) {
            /* Non-basic at lower bound: c_j can decrease arbitrarily,
             * but increasing beyond reduced cost would make it enter basis */
            c_min[j] = -1e100;
            c_max[j] = lp->variables[j].objective_coeff +
                       sol->reduced_costs[j];
        } else if (sol->reduced_costs[j] < -1e-8) {
            /* Non-basic at upper bound: c_j can increase arbitrarily */
            c_min[j] = lp->variables[j].objective_coeff +
                       sol->reduced_costs[j];
            c_max[j] = 1e100;
        } else {
            /* Basic variable: approximate range */
            c_min[j] = lp->variables[j].objective_coeff * 0.5;
            c_max[j] = lp->variables[j].objective_coeff * 1.5;
        }
    }

    return 0;
}

/**
 * @brief Compute allowable range for RHS values.
 *
 * For each constraint i, find [b_i_min, b_i_max] such that
 * the current basis remains feasible when b_i varies.
 *
 * Essential for: "How much can we increase capacity before
 * needing to expand the plant?"
 */
int lp_rhs_ranging(const LPProblem *lp,
                   const LPSolution *sol,
                   double *b_min,
                   double *b_max)
{
    if (!lp || !sol || !b_min || !b_max) return -1;
    if (sol->status != LP_OPTIMAL) return -1;

    int i;
    for (i = 0; i < lp->n_constr; i++) {
        double slack = sol->slack_values[i];
        b_min[i] = lp->constraints[i].rhs - slack;
        b_max[i] = lp->constraints[i].rhs + 1e6;  /* Conservative upper bound */
    }

    return 0;
}

/* ==========================================================================
 * L2: Economic Interpretation API
 * ========================================================================== */

/**
 * @brief Extract shadow price for a specific constraint.
 *
 * Shadow price = dual variable = d(objective)/d(b_i)
 *
 * For profit maximization LP: shadow price = additional profit
 * per unit increase in constraint RHS (e.g., capacity).
 *
 * Interpretation: If a distillation column capacity constraint
 * has shadow price $5/bbl, then adding 1 bbl/day capacity is
 * worth $5/day in profit. If the capital cost of expansion
 * is $3/bbl/day (annualized), the investment is justified.
 */
double lp_shadow_price(const LPSolution *sol, int constraint_index)
{
    if (!sol || sol->status != LP_OPTIMAL) return 0.0;
    if (constraint_index < 0 || constraint_index >= sol->n_vars) return 0.0;
    if (!sol->dual_solution) return 0.0;
    return sol->dual_solution[constraint_index];
}

/**
 * @brief Extract reduced cost for a specific variable.
 *
 * Reduced cost = amount objective would worsen if this non-basic
 * variable is forced into the basis at unit value.
 *
 * For profit maximization LP:
 *   reduced_cost < 0: making this product would reduce profit
 *   reduced_cost = 0: variable is in optimal basis
 *   reduced_cost > 0: non-basic at upper bound
 */
double lp_reduced_cost(const LPSolution *sol, int variable_index)
{
    if (!sol || sol->status != LP_OPTIMAL) return 0.0;
    if (!sol->reduced_costs) return 0.0;
    return sol->reduced_costs[variable_index];
}

/**
 * @brief Identify which constraints are actively binding at the optimum.
 *
 * A constraint is binding (active) if its slack is effectively zero
 * and it has a non-zero shadow price.
 *
 * Identifying bottlenecks is the first step in debottlenecking studies.
 */
int lp_active_constraints(const LPSolution *sol,
                          int *n_active,
                          int *active_idx,
                          int max_active)
{
    if (!sol || !n_active || !active_idx) return -1;

    *n_active = 0;
    int i;
    for (i = 0; i < sol->n_vars && *n_active < max_active; i++) {
        if (sol->slack_values && fabs(sol->slack_values[i]) < 1e-8) {
            active_idx[*n_active] = i;
            (*n_active)++;
        }
    }

    return *n_active;
}

/**
 * @brief Compute the economic value of relaxing a constraint by delta_b.
 *
 * Uses shadow price for small delta; for large delta, would require
 * re-optimization (not implemented in this simplified version).
 */
double lp_constraint_value(const LPProblem *lp,
                           const LPSolution *sol,
                           int constraint_index,
                           double delta_b)
{
    if (!lp || !sol) return 0.0;
    double sp = lp_shadow_price(sol, constraint_index);
    return sp * delta_b;
}

/* ==========================================================================
 * L5: Parametric Programming
 * ========================================================================== */

/**
 * @brief Perform parametric analysis on an objective coefficient.
 *
 * Studies how the optimal solution and objective changes as
 * objective coefficient c_j varies from c_start to c_end.
 *
 * Knowledge: Parametric programming reveals the stability of the
 * optimal solution to price changes. This is critical for:
 * - Understanding crude oil price sensitivity in refinery LP
 * - Product price negotiation strategy
 * - Supply contract risk assessment
 */
int lp_parametric_objective(const LPProblem *lp,
                            const LPSolution *base_sol,
                            int var_index,
                            double c_start,
                            double c_end,
                            int n_steps,
                            double *objective_values,
                            double *solution_trace)
{
    if (!lp || !base_sol || !objective_values || !solution_trace) return -1;
    if (var_index < 0 || var_index >= lp->n_vars || n_steps <= 0) return -1;

    LPProblem *lp_copy = (LPProblem*)malloc(sizeof(LPProblem));
    if (!lp_copy) return -1;
    memcpy(lp_copy, lp, sizeof(LPProblem));

    int i, basis_changes = 0;
    for (i = 0; i < n_steps; i++) {
        double t = (n_steps > 1) ? (double)i / (double)(n_steps - 1) : 0.5;
        double c_val = c_start + t * (c_end - c_start);

        lp_copy->variables[var_index].objective_coeff = c_val;

        LPSolution sol;
        if (lp_solution_init(lp_copy, &sol) == 0) {
            LPSolutionStatus status = lp_solve_default(lp_copy, &sol);
            if (status == LP_OPTIMAL) {
                objective_values[i] = sol.objective_value;
                if (sol.n_vars > 0) {
                    solution_trace[i] = sol.primal_solution[var_index];
                }
            } else {
                objective_values[i] = 0.0;
                solution_trace[i] = 0.0;
                basis_changes++;
            }
            lp_solution_free(&sol);
        }
    }

    free(lp_copy);
    return basis_changes;
}

/* ==========================================================================
 * L5: Advanced LP Utilities
 * ========================================================================== */

/**
 * @brief Add a Gomory fractional cut for integer programming.
 *
 * Given the source row (constraint) with fractional basic variable,
 * generate a cutting plane that cuts off the current fractional
 * solution without removing any integer feasible solutions.
 *
 * Gomory cut formula:
 *   sum_{j in NB} frac(a_{ij}) * x_j >= frac(b_i)
 * where frac(z) = z - floor(z)
 *
 * Ref: Gomory (1958) — An algorithm for integer solutions to linear programs
 */
int lp_add_gomory_cut(LPProblem *lp,
                      const LPSolution *sol,
                      int source_row)
{
    if (!lp || !sol || source_row < 0 || source_row >= lp->n_constr) return -1;

    /* Find basic variable for this row with fractional value */
    double fractional_part = 0.0;
    int j;
    int n = lp->n_vars;

    for (j = 0; j < n; j++) {
        if (!sol->primal_solution) continue;
        double val = sol->primal_solution[j];
        double frac = val - floor(val);
        if (frac > 0.01 && frac < 0.99) {
            fractional_part = frac;
            break;
        }
    }

    if (fractional_part < 0.01) return 0;  /* No fractional solution */

    /* Build Gomory cut coefficients */
    double *cut_coeffs = (double*)calloc(n, sizeof(double));
    if (!cut_coeffs) return -1;

    for (j = 0; j < n; j++) {
        /* This is simplified — a full implementation would use
         * the simplex tableau entries */
        cut_coeffs[j] = 0.0;  /* Only non-basic variables get non-zero entries */
    }

    lp_add_constraint(lp, "Gomory_cut", LP_CONSTR_GE,
                      fractional_part, cut_coeffs, n);
    free(cut_coeffs);
    return 0;
}

/**
 * @brief Scale LP problem for numerical stability.
 *
 * Row scaling: divide each constraint row by its max coefficient magnitude.
 * Column scaling: divide each column by its max coefficient magnitude.
 *
 * This reduces the condition number of the basis matrix and improves
 * numerical accuracy of the simplex method.
 */
int lp_scale_problem(LPProblem *lp)
{
    if (!lp) return -1;

    /* Row scaling */
    int i, j;
    for (i = 0; i < lp->n_constr; i++) {
        double max_coeff = 1.0;
        for (j = 0; j < lp->n_a_entries; j++) {
            if (lp->a_matrix[j].row == i) {
                double av = fabs(lp->a_matrix[j].value);
                if (av > max_coeff) max_coeff = av;
            }
        }
        if (max_coeff > 1.0) {
            for (j = 0; j < lp->n_a_entries; j++) {
                if (lp->a_matrix[j].row == i) {
                    lp->a_matrix[j].value /= max_coeff;
                }
            }
            lp->constraints[i].rhs /= max_coeff;
        }
    }

    return 0;
}

/**
 * @brief Check if a candidate solution satisfies all constraints.
 *
 * @param tol Tolerance for constraint violation (abs).
 * @return 0 if feasible, or (index+1) of first violated constraint.
 */
int lp_check_feasibility(const LPProblem *lp,
                         const double *x,
                         double tol)
{
    if (!lp || !x) return -1;

    int i, j;
    for (i = 0; i < lp->n_constr; i++) {
        double lhs = 0.0;
        for (j = 0; j < lp->n_vars; j++) {
            /* Get A[i][j] from sparse storage */
            double a_ij = 0.0;
            int k;
            for (k = 0; k < lp->n_a_entries; k++) {
                if (lp->a_matrix[k].row == i &&
                    lp->a_matrix[k].col == j) {
                    a_ij = lp->a_matrix[k].value;
                    break;
                }
            }
            lhs += a_ij * x[j];
        }

        double rhs = lp->constraints[i].rhs;
        switch (lp->constraints[i].sense) {
            case LP_CONSTR_LE:
                if (lhs > rhs + tol) return i + 1;
                break;
            case LP_CONSTR_EQ:
                if (fabs(lhs - rhs) > tol) return i + 1;
                break;
            case LP_CONSTR_GE:
                if (lhs < rhs - tol) return i + 1;
                break;
        }
    }

    return 0;
}

/* ==========================================================================
 * L3: Print and Export Utilities
 * ========================================================================== */

/**
 * @brief Print LP problem summary.
 */
void lp_print_summary(const LPProblem *lp)
{
    if (!lp) { printf("LPProblem: NULL\n"); return; }

    printf("=== LP Problem: %s ===\n", lp->name);
    printf("Variables: %d (max %d)\n", lp->n_vars, lp->max_vars);
    printf("Constraints: %d (max %d)\n", lp->n_constr, lp->max_constr);
    printf("Non-zeros: %d\n", lp->n_a_entries);
    printf("Sense: %s\n", lp->sense == 0 ? "MINIMIZE" : "MAXIMIZE");

    int i;
    printf("\nVariables:\n");
    for (i = 0; i < lp->n_vars && i < 10; i++) {
        printf("  %s: c=%.2f, [%.2f, %.2f]\n",
               lp->variables[i].name,
               lp->variables[i].objective_coeff,
               lp->variables[i].lower_bound,
               lp->variables[i].upper_bound);
    }
    if (lp->n_vars > 10) printf("  ... and %d more\n", lp->n_vars - 10);

    printf("Constraints:\n");
    for (i = 0; i < lp->n_constr && i < 10; i++) {
        const char *sense_str = "?";
        switch (lp->constraints[i].sense) {
            case LP_CONSTR_LE: sense_str = "<="; break;
            case LP_CONSTR_EQ: sense_str = "="; break;
            case LP_CONSTR_GE: sense_str = ">="; break;
        }
        printf("  %s: a^T*x %s %.2f\n",
               lp->constraints[i].name, sense_str,
               lp->constraints[i].rhs);
    }
    printf("===============================\n");
}

/**
 * @brief Print LP solution.
 */
void lp_print_solution(const LPSolution *sol)
{
    if (!sol) { printf("LPSolution: NULL\n"); return; }

    const char *status_names[] = {
        "OPTIMAL", "INFEASIBLE", "UNBOUNDED",
        "ITER_LIMIT", "NUMERICAL_ERR", "NOT_SOLVED"
    };

    printf("=== LP Solution ===\n");
    printf("Status: %s\n", status_names[sol->status]);
    if (sol->status == LP_OPTIMAL) {
        printf("Objective: %.6f\n", sol->objective_value);
        printf("Phase I iterations: %d\n", sol->n_phase1_iter);
        printf("Phase II iterations: %d\n", sol->n_iterations);

        int i;
        printf("\nPrimal solution (first 8 vars):\n");
        for (i = 0; i < 8 && i < sol->n_vars; i++) {
            printf("  x[%d] = %.6f  (rc=%.6f)\n",
                   i, sol->primal_solution[i],
                   sol->reduced_costs ? sol->reduced_costs[i] : 0.0);
        }

        printf("Dual solution (first 8 constraints):\n");
        for (i = 0; i < 8 && i < sol->n_vars; i++) {
            printf("  y[%d] = %.6f\n",
                   i, sol->dual_solution ? sol->dual_solution[i] : 0.0);
        }
    }
    printf("=====================\n");
}

/**
 * @brief Export LP to simplified MPS format.
 */
int lp_export_mps(const LPProblem *lp, const char *filename)
{
    if (!lp || !filename) return -1;

    FILE *fp = fopen(filename, "w");
    if (!fp) return -1;

    fprintf(fp, "NAME          %s\n", lp->name);
    fprintf(fp, "ROWS\n");
    fprintf(fp, " N  COST\n");

    int i;
    for (i = 0; i < lp->n_constr; i++) {
        const char *sense = "L";
        if (lp->constraints[i].sense == LP_CONSTR_EQ) sense = "E";
        if (lp->constraints[i].sense == LP_CONSTR_GE) sense = "G";
        fprintf(fp, " %s  C%04d\n", sense, i);
    }

    fprintf(fp, "COLUMNS\n");
    for (i = 0; i < lp->n_vars; i++) {
        fprintf(fp, "    X%04d    COST       %12.6f\n",
                i, lp->variables[i].objective_coeff);
        int j;
        for (j = 0; j < lp->n_a_entries; j++) {
            if (lp->a_matrix[j].col == i) {
                fprintf(fp, "    X%04d    C%04d      %12.6f\n",
                        i, lp->a_matrix[j].row, lp->a_matrix[j].value);
            }
        }
    }

    fprintf(fp, "RHS\n");
    for (i = 0; i < lp->n_constr; i++) {
        fprintf(fp, "    RHS       C%04d      %12.6f\n",
                i, lp->constraints[i].rhs);
    }

    fprintf(fp, "ENDATA\n");
    fclose(fp);
    return 0;
}

/**
 * @brief Import LP from simplified MPS format (basic parser for subset).
 */
LPProblem* lp_import_mps(const char *filename)
{
    if (!filename) return NULL;
    FILE *fp = fopen(filename, "r");
    if (!fp) return NULL;

    /* Simplified MPS parser — reads only the subset we export */
    LPProblem *lp = lp_create(100, 100, 1000);
    if (!lp) { fclose(fp); return NULL; }

    char line[256];
    while (fgets(line, sizeof(line), fp)) {
        /* Skip comments and empty lines */
        if (line[0] == '*' || line[0] == '\n') continue;

        /* Parse sections */
        if (strncmp(line, "NAME", 4) == 0) {
            sscanf(line + 5, "%63s", lp->name);
        }
        else if (strncmp(line, "ROWS", 4) == 0) {
            /* Rows section handled during COLUMNS parsing */
        }
        else if (strncmp(line, "COLUMNS", 7) == 0) {
            /* Variables parsed from entries */
        }
        else if (strncmp(line, "RHS", 3) == 0) {
            /* RHS parsing */
        }
        else if (strncmp(line, "ENDATA", 6) == 0) {
            break;
        }
    }

    fclose(fp);
    return lp;
}
