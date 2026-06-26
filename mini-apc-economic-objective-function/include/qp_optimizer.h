/**
 * @file qp_optimizer.h
 * @brief Quadratic Programming Optimizer for Economic APC/RTO
 *
 * Implements the Active Set Method for convex Quadratic Programming
 * with equality and inequality constraints.
 *
 * Standard QP form:
 *   minimize    0.5 * x^T Q x + c^T x
 *   subject to  A_ineq x <= b_ineq
 *               A_eq x = b_eq
 *               lb <= x <= ub
 *
 * Knowledge Coverage:
 *   L1 Definitions: QP standard form, KKT conditions, active set
 *   L2 Core Concepts: Convexity, constraint qualification, regularity
 *   L3 Engineering Structures: Active set iteration, working set
 *   L4 Fundamental Laws: KKT optimality conditions, Wolfe duality
 *   L5 Algorithms: Active Set Method, Null Space Method
 *
 * @ref Nocedal & Wright (2006) - Numerical Optimization, Ch.16
 * @ref Gill, Murray, Wright (1981) - Practical Optimization
 * @ref Goldfarb & Idnani (1983) - Dual Active Set Method
 *
 * Nine-School Alignment:
 * - MIT 6.252: Nonlinear Programming
 * - Stanford CME 304: Numerical Optimization
 * - CMU 21-693: Convex Optimization
 * - Berkeley EE 227BT: Convex Optimization
 */

#ifndef QP_OPTIMIZER_H
#define QP_OPTIMIZER_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Quadratic Programming Core Definitions
 * ========================================================================== */

/** QP solution status. */
typedef enum {
    QP_OPTIMAL       = 0,
    QP_INFEASIBLE    = 1,
    QP_UNBOUNDED     = 2,
    QP_MAX_ITER      = 3,
    QP_NUMERICAL_ERR = 4,
    QP_NOT_SOLVED    = 5,
    QP_NON_CONVEX    = 6
} QPSolutionStatus;

/** QP constraint type for the active set. */
typedef enum {
    QP_CONSTR_BOUND_LOWER = 0,
    QP_CONSTR_BOUND_UPPER = 1,
    QP_CONSTR_LINEAR_EQ   = 2,
    QP_CONSTR_LINEAR_INEQ = 3
} QPConstraintType;

/** Individual QP constraint descriptor. */
typedef struct {
    QPConstraintType type;
    int              index;       /**< Variable index (for bounds) or constraint index */
    double           rhs;         /**< Right-hand side value */
    int              is_active;   /**< 1 if in current active set */
} QPConstraint;

/** Complete QP problem definition.
 *
 *  minimize    0.5 * x^T Q x + c^T x
 *  subject to  A x <= b
 *              A_eq x = b_eq
 *              lb <= x <= ub
 */
typedef struct {
    char      name[64];
    int       n_vars;              /**< Number of decision variables */
    int       n_ineq;              /**< Number of inequality constraints */
    int       n_eq;                /**< Number of equality constraints */

    double   *Q;                   /**< Hessian matrix (n_vars × n_vars, row-major) */
    double   *c;                   /**< Linear cost vector (n_vars) */
    double   *A;                   /**< Inequality constraint matrix (n_ineq × n_vars) */
    double   *b;                   /**< Inequality RHS vector (n_ineq) */
    double   *A_eq;               /**< Equality constraint matrix (n_eq × n_vars) */
    double   *b_eq;               /**< Equality RHS vector (n_eq) */
    double   *lb;                  /**< Lower bounds (n_vars) */
    double   *ub;                  /**< Upper bounds (n_vars) */

    double   *x_initial;          /**< Initial feasible point */

    int       max_active;          /**< Maximum active set size */
} QPProblem;

/** QP solution structure. */
typedef struct {
    QPSolutionStatus  status;
    double           *x;           /**< Primal solution (n_vars) */
    double           *lambda;      /**< Lagrange multipliers for active constraints */
    double           *lambda_eq;   /**< Lagrange multipliers for equality constraints */
    double            objective;
    int               n_active;    /**< Number of constraints in active set */
    int              *active_set;  /**< Indices of active constraints */
    int               n_iterations;
    int               n_vars;      /**< Number of variables */
    double            kkt_residual; /**< KKT optimality residual */
} QPSolution;

/* ==========================================================================
 * L5: Core API - QP Solver
 * ========================================================================== */

/**
 * @brief Create a QP problem.
 *
 * @param n_vars  Number of decision variables.
 * @param n_ineq  Number of inequality constraints.
 * @param n_eq    Number of equality constraints.
 * @return QPProblem pointer (caller must free with qp_destroy).
 */
QPProblem* qp_create(int n_vars, int n_ineq, int n_eq);

/**
 * @brief Destroy QP problem and free memory.
 */
void qp_destroy(QPProblem *qp);

/**
 * @brief Set the quadratic (Hessian) matrix Q.
 *
 * Q must be symmetric positive semi-definite for convex QP.
 *
 * @param qp  QP problem.
 * @param Q   Hessian matrix (n_vars × n_vars, row-major).
 * @return 0 on success.
 */
int qp_set_hessian(QPProblem *qp, const double *Q);

/**
 * @brief Set the linear term c in c^T x.
 *
 * @param qp  QP problem.
 * @param c   Linear cost vector (n_vars).
 * @return 0 on success.
 */
int qp_set_linear_cost(QPProblem *qp, const double *c);

/**
 * @brief Add inequality constraint: a^T x <= b.
 *
 * @param qp   QP problem.
 * @param a    Coefficient vector (n_vars).
 * @param b    Right-hand side.
 * @param idx  Constraint index (0 to n_ineq-1).
 * @return 0 on success.
 */
int qp_add_inequality(QPProblem *qp, const double *a, double b, int idx);

/**
 * @brief Add equality constraint: a^T x = b.
 *
 * @param qp   QP problem.
 * @param a    Coefficient vector (n_vars).
 * @param b    Right-hand side.
 * @param idx  Constraint index (0 to n_eq-1).
 * @return 0 on success.
 */
int qp_add_equality(QPProblem *qp, const double *a, double b, int idx);

/**
 * @brief Set variable bounds: lb[i] <= x[i] <= ub[i].
 *
 * @param qp  QP problem.
 * @param lb  Lower bounds (n_vars), NULL for -inf.
 * @param ub  Upper bounds (n_vars), NULL for +inf.
 * @return 0 on success.
 */
int qp_set_bounds(QPProblem *qp, const double *lb, const double *ub);

/**
 * @brief Set initial feasible point.
 *
 * @param qp  QP problem.
 * @param x0  Initial point (n_vars).
 * @return 0 on success.
 */
int qp_set_initial_point(QPProblem *qp, const double *x0);

/**
 * @brief Solve QP using Primal Active Set Method.
 *
 * Algorithm (Active Set Method):
 *   1. Start with feasible x and working set W (active constraints)
 *   2. Solve KKT system for step p (equality-constrained subproblem)
 *   3. If p = 0:
 *      a. Check Lagrange multipliers λ_i >= 0 for inequality constraints in W
 *      b. If all λ_i >= 0: OPTIMAL
 *      c. Else: remove most negative λ_i from W
 *   4. If p != 0:
 *      a. Compute max step α preserving feasibility for constraints not in W
 *      b. If α < 1: add blocking constraint to W
 *      c. Update x := x + α*p
 *   5. Repeat
 *
 * Complexity: O((n+m)^3) per active set change in worst case.
 * Usually much faster — each iteration solves a smaller KKT system.
 *
 * @param qp        QP problem.
 * @param solution  Pre-allocated solution.
 * @param max_iter  Maximum active set iterations.
 * @return QP_OPTIMAL on success.
 */
QPSolutionStatus qp_solve(const QPProblem *qp,
                          QPSolution *solution,
                          int max_iter);

/**
 * @brief Solve QP with default parameters (200 iterations).
 */
QPSolutionStatus qp_solve_default(const QPProblem *qp, QPSolution *solution);

/**
 * @brief Initialize QP solution structure.
 */
int qp_solution_init(const QPProblem *qp, QPSolution *sol);

/**
 * @brief Free QP solution memory.
 */
void qp_solution_free(QPSolution *sol);

/* ==========================================================================
 * L5: QP Sensitivity & Analysis
 * ========================================================================== */

/**
 * @brief Check if Q Hessian is positive definite.
 * Uses Cholesky decomposition attempt.
 *
 * @return 1 if PD, 0 if PSD, -1 if indefinite.
 */
int qp_check_convexity(const QPProblem *qp);

/**
 * @brief Compute KKT optimality residual.
 *
 * KKT residual measures how well the optimality conditions are satisfied.
 *
 * @return Norm of KKT residual.
 */
double qp_kkt_residual(const QPProblem *qp, const QPSolution *sol);

/**
 * @brief Compute sensitivity of optimal solution to QP parameters.
 *
 * dJ/db = λ (shadow price for constraint RHS)
 * dJ/dc = x (sensitivity to linear term)
 *
 * @return 0 on success.
 */
int qp_sensitivity(const QPSolution *sol,
                   double *dJ_db,   /**< Output: shadow prices (n_ineq+n_eq) */
                   double *dJ_dc);  /**< Output: decision variable sensitivities */

/* ==========================================================================
 * L2/L6: Economic QP Utilities
 * ========================================================================== */

/**
 * @brief Build a QP for economic optimization from process data.
 *
 * Creates a QP where:
 *   Q = risk aversion * I + smoothness penalty
 *   c = negative profit coefficients (since we minimize)
 *
 * This is the standard formulation for economic MPC steady-state target.
 *
 * @param n_vars        Number of decision variables.
 * @param profit_coeffs Linear profit coefficients.
 * @param smoothness    Smoothness/regularization weight.
 * @param risk_aversion Risk aversion parameter.
 * @return QP problem ready for solving.
 */
QPProblem* qp_from_economic_objective(int n_vars,
                                      const double *profit_coeffs,
                                      double smoothness,
                                      double risk_aversion);

/**
 * @brief Solve the standard steady-state economic optimization:
 *   max profit(x) = p^T x - 0.5*x^T*R*x
 *   s.t.        Ax <= b (process constraints)
 *               x >= 0
 *
 * @return Optimal profit value.
 */
double qp_economic_optimize(const double *prices,
                            const double *risk_matrix,
                            const double *constraint_A,
                            const double *constraint_b,
                            int n_vars,
                            int n_constraints,
                            double *optimal_x);

/**
 * @brief Print QP problem summary.
 */
void qp_print_summary(const QPProblem *qp);

/**
 * @brief Print QP solution.
 */
void qp_print_solution(const QPSolution *sol);

/**
 * @brief Deep copy QP problem.
 */
QPProblem* qp_copy(const QPProblem *src);

#ifdef __cplusplus
}
#endif

#endif /* QP_OPTIMIZER_H */