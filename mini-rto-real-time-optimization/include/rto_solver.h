/**
 * @file rto_solver.h
 * @brief LP, QP, and NLP Solvers for Real-Time Optimization
 *
 * Implements optimization algorithms used in RTO: Linear Programming
 * (Two-Phase Revised Simplex), Quadratic Programming (Active-Set),
 * and frameworks for Nonlinear Programming (SQP, Reduced Gradient).
 *
 * Knowledge Coverage:
 *   L1 Definitions: LP/QP standard form, active set, basis, pivot
 *   L2 Core Concepts: Primal/dual feasibility, optimality, degeneracy
 *   L3 Engineering Structures: Revised simplex tableau, basis inverse, KKT matrix
 *   L4 Fundamental Laws: LP duality theorem, QP KKT conditions, Wolfe duality
 *   L5 Algorithms: Two-Phase Simplex, Active-Set QP, SQP outline, Reduced Gradient
 *
 * @ref Nocedal & Wright (2006) - Numerical Optimization, Ch.13, 16
 * @ref Dantzig (1963) - Linear Programming and Extensions
 * @ref Gill, Murray, Wright (1981) - Practical Optimization
 * @ref Biegler (2010) - Nonlinear Programming
 *
 * Nine-School Alignment:
 * - MIT 6.251: Mathematical Programming
 * - Stanford MS&E 211: Linear and Nonlinear Optimization
 * - Berkeley IEOR 262: Mathematical Programming
 * - CMU 21-690: Optimization
 * - Georgia Tech ISYE 6669: Deterministic Optimization
 * - Purdue ME 575: Process optimization
 * - RWTH Aachen: Numerische Optimierung
 * - Tsinghua: 最优化方法
 * - ISA-95: Production performance optimization
 */

#ifndef RTO_SOLVER_H
#define RTO_SOLVER_H

#include <stddef.h>
#include "rto_core.h"
#include "rto_objective.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: LP Problem Definition
 * ========================================================================== */

/** LP Problem in standard form (transformed internally).
 *  min cᵀx  subject to  Ax ≤ b,  l ≤ x ≤ u
 *  For maximization problems, negate c.
 */
typedef struct {
    int       n_vars;          /**< number of decision variables */
    int       n_constraints;   /**< number of constraints (excluding bounds) */
    double   *c;               /**< objective coefficients (length n_vars) */
    double   *A;               /**< constraint matrix (n_cons × n_vars, row-major) */
    double   *b;               /**< constraint RHS (length n_cons) */
    char     *constraint_sense; /**< 'L'=≤, 'E'=, 'G'=≥ (length n_cons) */
    double   *lb;              /**< variable lower bounds (length n_vars) */
    double   *ub;              /**< variable upper bounds (length n_vars) */
    int       is_maximization;
} RtoLPProblem;

/** LP Solution. */
typedef struct {
    RtoSolutionStatus status;
    double    objective_value;
    double   *x;              /**< primal solution (length n_vars) */
    double   *lambda;         /**< dual solution / shadow prices (length n_cons) */
    double   *reduced_costs;  /**< reduced costs (length n_vars) */
    int       iterations;
    int       n_basic;
    int      *basic_indices;  /**< indices of basic variables */
    double    solve_time_ms;
} RtoLPSolution;

/* ==========================================================================
 * L1: QP Problem Definition
 * ========================================================================== */

/** QP Problem.
 *  min 0.5·xᵀHx + cᵀx  subject to  Ax ≤ b,  l ≤ x ≤ u
 *  H must be positive semi-definite for convex QP.
 */
typedef struct {
    int       n_vars;
    int       n_constraints;
    double   *H;               /**< Hessian matrix (n_vars × n_vars, row-major) */
    double   *c;               /**< linear objective coefficients */
    double   *A;               /**< constraint matrix (row-major) */
    double   *b;               /**< constraint RHS */
    char     *constraint_sense;
    double   *lb;
    double   *ub;
    int       is_maximization;
} RtoQPProblem;

/** QP Solution. */
typedef struct {
    RtoSolutionStatus status;
    double    objective_value;
    double   *x;
    double   *lambda;
    int       active_set_size;
    int      *active_set;      /**< indices of active constraints */
    int       iterations;
    double    solve_time_ms;
} RtoQPSolution;

/* ==========================================================================
 * L1: NLP Problem Definition
 * ========================================================================== */

/** Forward declaration for NLP callback types. */
typedef struct RtoNLPProblem RtoNLPProblem;

/** NLP objective function callback: f(x) → R. */
typedef double (*RtoNLPObjFunc)(const double *x, void *user_data);

/** NLP constraint function callback: c(x) → R^m. */
typedef void (*RtoNLPConFunc)(const double *x, double *c, void *user_data);

/** NLP gradient callback: ∇f(x) → R^n. */
typedef void (*RtoNLPObjGrad)(const double *x, double *grad, void *user_data);

/** NLP constraint Jacobian callback: ∇c(x) → R^{m×n} (row-major). */
typedef void (*RtoNLPConJac)(const double *x, double *jac, void *user_data);

/** NLP Problem definition (user provides callback functions). */
struct RtoNLPProblem {
    int               n_vars;
    int               n_eq_constraints;
    int               n_ineq_constraints;
    double           *lb;
    double           *ub;
    RtoNLPObjFunc     obj_func;
    RtoNLPObjGrad     obj_grad;
    RtoNLPConFunc     con_func;
    RtoNLPConJac      con_jac;
    void             *user_data;
    int               is_maximization;
};

/** NLP Solution. */
typedef struct {
    RtoSolutionStatus status;
    double    objective_value;
    double   *x;
    double   *lambda_eq;
    double   *lambda_ineq;
    int       iterations;
    double   *obj_history;    /**< objective history for debugging */
    int       n_obj_history;
    double    solve_time_ms;
    RtoKKTResidual kkt_residual;
} RtoNLPSolution;

/* ==========================================================================
 * L5: LP Solver — Two-Phase Revised Simplex
 * ========================================================================== */

/**
 * Initialize LP problem. Caller allocates, this fills defaults.
 * Storage for arrays is caller-owned.
 */
void rto_lp_init(RtoLPProblem *lp, int n_vars, int n_cons,
                  double *c, double *A, double *b, char *sense,
                  double *lb, double *ub);

/**
 * Initialize LP solution structure.
 */
void rto_lp_solution_init(RtoLPSolution *sol, int n_vars, int n_cons);

/** Free LP solution internal allocations. */
void rto_lp_solution_free(RtoLPSolution *sol);

/**
 * Solve LP using Two-Phase Revised Simplex Method with Bland's rule.
 *
 * Phase I: Find feasible basis using artificial variables.
 * Phase II: Optimize from feasible basis.
 *
 * Uses explicit basis inverse (Bartels-Golub update for numerical stability).
 *
 * Reference: Chvátal (1983) Linear Programming, Ch.3-4
 * Complexity: O(m³) worst case, typically O(m²·n) where m=constraints, n=vars
 */
int rto_lp_solve(const RtoLPProblem *lp, RtoLPSolution *sol, int max_iter);

/**
 * Perform LP sensitivity analysis: compute allowable ranges for
 * objective coefficients and RHS values without changing optimal basis.
 *
 * Complexity: O(m·n)
 */
void rto_lp_sensitivity(const RtoLPProblem *lp, const RtoLPSolution *sol,
                         double *c_range_low, double *c_range_high,
                         double *b_range_low, double *b_range_high);

/**
 * Compute reduced costs from basic solution.
 * r_j = c_j - c_Bᵀ B⁻¹ A_j
 *
 * Complexity: O(m·n)
 */
void rto_lp_reduced_costs(const RtoLPProblem *lp, const RtoLPSolution *sol,
                           double *reduced_costs);

/* ==========================================================================
 * L5: QP Solver — Active-Set Method
 * ========================================================================== */

/**
 * Initialize QP problem. Caller allocates array storage.
 */
void rto_qp_init(RtoQPProblem *qp, int n_vars, int n_cons,
                  double *H, double *c, double *A, double *b, char *sense,
                  double *lb, double *ub);

/**
 * Initialize QP solution structure.
 */
void rto_qp_solution_init(RtoQPSolution *sol, int n_vars, int n_cons);

/** Free QP solution internal allocations. */
void rto_qp_solution_free(RtoQPSolution *sol);

/**
 * Solve QP using Primal Active-Set Method.
 *
 * At each iteration:
 *   1. Solve KKT system for current active set: [H Aᵀ; A 0][p; -λ] = [-g; 0]
 *   2. If ||p|| < tol, check Lagrange multipliers
 *      If all λ ≥ 0 → optimal
 *      Else remove most negative λ constraint
 *   3. Compute step length α to maintain feasibility
 *   4. If α < 1, add blocking constraint to active set
 *
 * Reference: Nocedal & Wright (2006), Algorithm 16.3
 * Complexity: O(m³) per iteration, O(k·m³) total where k=active set changes.
 */
int rto_qp_solve(const RtoQPProblem *qp, RtoQPSolution *sol, int max_iter);

/**
 * Check if Hessian is positive semi-definite (necessary for convex QP).
 * Uses Cholesky attempt with small regularization.
 *
 * Complexity: O(n³)
 */
int rto_qp_check_psd(const double *H, int n);

/* ==========================================================================
 * L5: NLP Solver Frameworks
 * ========================================================================== */

/**
 * Initialize NLP problem structure.
 */
void rto_nlp_init(RtoNLPProblem *nlp, int n_vars, int n_eq, int n_ineq,
                   double *lb, double *ub,
                   RtoNLPObjFunc obj_f, RtoNLPObjGrad grad_f,
                   RtoNLPConFunc con_f, RtoNLPConJac jac_f,
                   void *user_data);

/**
 * Initialize NLP solution structure. Allocates internal buffers.
 */
void rto_nlp_solution_init(RtoNLPSolution *sol, int n_vars,
                            int n_eq, int n_ineq, int max_history);

/** Free NLP solution internal allocations. */
void rto_nlp_solution_free(RtoNLPSolution *sol);

/**
 * Solve NLP using a simplified SQP (Sequential Quadratic Programming) framework.
 *
 * At each major iteration:
 *   1. Evaluate f(x_k), ∇f(x_k), c(x_k), ∇c(x_k)
 *   2. Form QP subproblem with linearized constraints
 *   3. Solve QP for search direction p_k
 *   4. Line search for step length α (Armijo condition)
 *   5. Update x_{k+1} = x_k + α·p_k
 *
 * For the Hessian of the Lagrangian, uses BFGS approximation.
 *
 * Reference: Nocedal & Wright (2006), Algorithm 18.1
 * Complexity: O(k·(n³ + n·m)) for k major iterations
 */
int rto_nlp_solve_sqp(RtoNLPProblem *nlp, RtoNLPSolution *sol,
                       int max_iter, double tol);

/**
 * Solve NLP using Generalized Reduced Gradient (GRG) method.
 *
 * Partitions variables into basic (dependent) and nonbasic (independent).
 * Uses Newton steps on reduced space.
 *
 * Reference: Lasdon et al. (1978) - "Design and testing of GRG"
 * Complexity: O(k·(m³ + n)) for k iterations
 */
int rto_nlp_solve_grg(RtoNLPProblem *nlp, RtoNLPSolution *sol,
                       int max_iter, double tol);

/**
 * Armijo line search: find step α satisfying sufficient decrease.
 *
 * f(x + α·p) ≤ f(x) + c·α·∇f(x)ᵀp
 *
 * Reference: Nocedal & Wright (2006), Algorithm 3.1
 * Complexity: O(k_backtracks) function evaluations
 */
double rto_nlp_line_search(RtoNLPProblem *nlp, const double *x,
                            const double *p, double *x_new,
                            double f_current, double grad_dot_p,
                            double c1, double tau);

/**
 * BFGS Hessian approximation update.
 *
 * H_{k+1} = H_k + (y·yᵀ)/(yᵀ·s) - (H_k·s·sᵀ·H_k)/(sᵀ·H_k·s)
 *
 * where s = x_{k+1} - x_k, y = ∇L_{k+1} - ∇L_k
 *
 * Reference: Nocedal & Wright (2006), Algorithm 6.1
 * Complexity: O(n²)
 */
void rto_nlp_bfgs_update(double *H, const double *s, const double *y,
                          int n);

/**
 * Compute finite-difference gradient for objective function.
 * Used when analytical gradient is not available.
 *
 * Complexity: O(n) function evaluations
 */
void rto_nlp_finite_diff_grad(RtoNLPObjFunc func, const double *x,
                               int n, double *grad, double h, void *user_data);

/* ==========================================================================
 * L2: Solver Selection Heuristic
 * ========================================================================== */

/**
 * Recommend problem type based on variable count, constraint structure,
 * and objective form. Returns RtoProblemType.
 *
 * Heuristic:
 *   - All linear objective + linear constraints → LP
 *   - Quadratic objective + linear constraints → QP
 *   - Nonlinear in objective or constraints → NLP
 */
RtoProblemType rto_solver_recommend(int n_vars, int n_cons,
                                     int has_quadratic_obj,
                                     int has_nonlinear_cons);

/**
 * Get solver status name string.
 */
const char *rto_solver_status_name(RtoSolutionStatus status);

#ifdef __cplusplus
}
#endif

#endif /* RTO_SOLVER_H */
