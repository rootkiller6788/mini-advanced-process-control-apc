/**
 * @file gpc_constraints.h
 * @brief Constraint handling for Generalized Predictive Control
 *
 * Reference: Maciejowski, J.M. (2002) "Predictive Control with Constraints"
 *   Prentice Hall.
 *
 * Reference: Rawlings, J.B., Mayne, D.Q., Diehl, M.M. (2017)
 *   "Model Predictive Control: Theory, Computation, and Design"
 *   Nob Hill Publishing, 2nd Edition.
 *
 * Knowledge Coverage:
 *   L2: Input/output/rate constraints in MPC
 *   L3: Constraint matrix formulation for QP
 *   L4: Active set method for QP (Goldfarb-Idnani)
 *   L5: Soft constraint formulation, Hildreth's QP algorithm
 *   L6: Constrained GPC for industrial processes
 *
 * Course Mapping:
 *   MIT 6.302: Constrained optimization in control
 *   Stanford ENGR205: Constrained MPC
 *   CMU 24-677: Quadratic Programming in MPC
 */

#ifndef GPC_CONSTRAINTS_H
#define GPC_CONSTRAINTS_H

#include "gpc_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================*
 * L2: Constraint Types                                                      *
 *===========================================================================*/

/**
 * Constraint type enumeration.
 */
typedef enum {
    GPC_CONSTR_NONE        = 0,  /**< No constraint                         */
    GPC_CONSTR_INPUT_MIN   = 1,  /**< u_min <= u(t+j)                       */
    GPC_CONSTR_INPUT_MAX   = 2,  /**< u(t+j) <= u_max                       */
    GPC_CONSTR_RATE_MIN    = 3,  /**< Delta_u_min <= Delta_u(t+j)           */
    GPC_CONSTR_RATE_MAX    = 4,  /**< Delta_u(t+j) <= Delta_u_max           */
    GPC_CONSTR_OUTPUT_MIN  = 5,  /**< y_min <= y(t+j)                       */
    GPC_CONSTR_OUTPUT_MAX  = 6,  /**< y(t+j) <= y_max                       */
    GPC_CONSTR_TERMINAL    = 7   /**< Terminal equality constraint          */
} gpc_constraint_type_t;

/**
 * Single constraint specification.
 *
 * Constraints are expressed as linear inequalities:
 *   A_con * Delta_u <= b_con
 *
 * where A_con is a matrix and b_con is a vector.
 */
typedef struct {
    gpc_constraint_type_t type;   /**< Type of constraint                   */
    double  bound;                /**< Bound value                          */
    uint32_t horizon_start;       /**< Start of enforcement horizon         */
    uint32_t horizon_end;         /**< End of enforcement horizon           */
    bool    is_soft;              /**< True for soft (penalized) constraint */
    double  soft_penalty;         /**< Penalty weight for soft constraint   */
    bool    enabled;              /**< Whether this constraint is active    */
} gpc_constraint_t;

/**
 * Collection of constraints for GPC.
 *
 * All constraints are mapped to the standard QP form:
 *   min  0.5 * x^T * H * x + g^T * x
 *   s.t. A_con * x <= b_con
 *        A_eq  * x  = b_eq
 *        lb <= x <= ub
 */
typedef struct {
    gpc_constraint_t* items;      /**< Array of constraint specifications   */
    uint32_t          num_items;  /**< Number of constraints                */
    uint32_t          capacity;   /**< Allocated capacity                   */

    /* Compiled constraint matrices for QP solver */
    double*  A_con;               /**< Inequality constraint matrix         */
    double*  b_con;               /**< Inequality constraint RHS            */
    uint32_t A_rows;              /**< Number of inequality constraints     */
    uint32_t A_cols;              /**< NU (dimension of Delta_u)            */

    double*  lb;                  /**< Lower bounds on Delta_u              */
    double*  ub;                  /**< Upper bounds on Delta_u              */

    double*  A_eq;                /**< Equality constraint matrix           */
    double*  b_eq;                /**< Equality constraint RHS              */
    uint32_t A_eq_rows;           /**< Number of equality constraints       */

    bool     compiled;            /**< Whether constraints have been compiled */
} gpc_constraint_set_t;

/**
 * Active-set QP solver state.
 *
 * Implements the Goldfarb-Idnani dual active-set method for:
 *   min  0.5 * x^T * H * x + g^T * x
 *   s.t. A * x <= b
 *
 * where H is positive-definite (NU x NU), A is (n_con x NU).
 */
typedef struct {
    double*  H;                /**< Hessian matrix (NU x NU, row-major)     */
    double*  g;                /**< Gradient vector (NU elements)           */
    double*  A;                /**< Constraint matrix (n_con x NU)          */
    double*  b;                /**< Constraint RHS (n_con elements)         */
    uint32_t n;                /**< Number of variables (NU)                */
    uint32_t n_con;            /**< Number of constraints                   */
    uint32_t n_active;         /**< Number of active constraints            */
    uint32_t* active_set;      /**< Indices of active constraints           */
    double*  x;                /**< Current solution                        */
    double*  lambda_act;       /**< Lagrange multipliers for active set     */
    double*  H_inv;            /**< Inverse of reduced Hessian (Cholesky)   */
    double*  workspace;        /**< Workspace for QP operations             */
    uint32_t max_iter;         /**< Maximum iterations                      */
    double   tol;              /**< Convergence tolerance                   */
    uint32_t iter_count;       /**< Actual number of iterations used        */
    gpc_status_t status;       /**< Solver status                           */
} gpc_qp_active_set_t;

/**
 * Hildreth's QP solver state.
 *
 * Hildreth's method is a simple iterative dual method for solving:
 *   min  0.5 * x^T * H * x + g^T * x
 *   s.t. A * x <= b
 *
 * It is numerically robust and guaranteed to converge for convex QP.
 * Advantage: simple implementation, no matrix factorization needed
 * per iteration.
 * Disadvantage: linear convergence (slower than active-set).
 */
typedef struct {
    double*  lambda;           /**< Dual variables (Lagrange multipliers)   */
    uint32_t n_con;            /**< Number of constraints                   */
    uint32_t n_var;            /**< Number of primal variables              */
    double*  H_inv;            /**< Inverse of Hessian                      */
    double*  work;             /**< Workspace buffer                        */
    uint32_t max_iter;         /**< Maximum iterations                      */
    double   tol;              /**< Convergence tolerance                   */
    uint32_t iter_count;       /**< Iterations used                         */
    gpc_status_t status;       /**< Solver status                           */
} gpc_qp_hildreth_t;

/*===========================================================================*
 * Public API: Constraint Management                                         *
 *===========================================================================*/

/** Initialize empty constraint set. */
void
gpc_constraint_set_init(gpc_constraint_set_t* cs, uint32_t capacity);

/** Add a constraint to the set. Expands capacity if needed. */
gpc_status_t
gpc_constraint_add(gpc_constraint_set_t* cs,
                   gpc_constraint_type_t type, double bound,
                   uint32_t h_start, uint32_t h_end,
                   bool is_soft, double penalty);

/** Remove all constraints from the set (keeps allocated memory). */
void
gpc_constraint_clear(gpc_constraint_set_t* cs);

/** Free constraint set memory. */
void
gpc_constraint_set_free(gpc_constraint_set_t* cs);

/**
 * Compile constraints into QP-form matrices.
 *
 * This function converts the high-level constraint specifications
 * into the linear inequality form:
 *
 * Input constraints:
 *   u_min <= u(t-1) + sum_{i=0}^{j} Delta_u(t+i) <= u_max
 *
 * Rate constraints:
 *   Delta_u_min <= Delta_u(t+j) <= Delta_u_max
 *
 * Output constraints (using the G matrix):
 *   y_min <= f + G * Delta_u <= y_max
 *
 * O(NU * n_con) for matrix assembly.
 */
gpc_status_t
gpc_constraints_compile(gpc_constraint_set_t* cs,
                        const gpc_state_t* state,
                        const gpc_config_t* config);

/*===========================================================================*
 * Public API: QP Solvers                                                    *
 *===========================================================================*/

/**
 * Initialize active-set QP solver.
 *
 * Allocates internal storage for the QP of given dimensions.
 * O(n^2 + n * n_con).
 */
gpc_status_t
gpc_qp_as_init(gpc_qp_active_set_t* solver,
               uint32_t n, uint32_t n_con, uint32_t max_iter, double tol);

/** Free active-set QP solver memory. */
void
gpc_qp_as_free(gpc_qp_active_set_t* solver);

/**
 * Solve QP using Goldfarb-Idnani dual active-set method.
 *
 * Algorithm:
 *   1. Start with unconstrained optimum: x = -H^{-1} g
 *   2. If x violates constraints, activate the most violated one
 *   3. Compute step to constraint boundary maintaining optimality
 *      of the reduced problem
 *   4. Update active set (add/remove constraints as needed)
 *   5. Repeat until KKT conditions are satisfied
 *
 * O(max_iter * n^3) worst case, typical O(max_iter * n^2).
 */
gpc_status_t
gpc_qp_as_solve(gpc_qp_active_set_t* solver,
                const double* H, const double* g,
                const double* A, const double* b,
                double* x);

/**
 * Initialize Hildreth's QP solver.
 * O(n_con^2 + n_var^3) for Hessian inversion.
 */
gpc_status_t
gpc_qp_hildreth_init(gpc_qp_hildreth_t* solver,
                     uint32_t n_var, uint32_t n_con,
                     uint32_t max_iter, double tol);

/** Free Hildreth QP solver memory. */
void
gpc_qp_hildreth_free(gpc_qp_hildreth_t* solver);

/**
 * Solve QP using Hildreth's method.
 *
 * Algorithm:
 *   1. Compute unconstrained solution: x_unc = -H^{-1} g
 *   2. Initialize Lagrange multipliers lambda = 0
 *   3. Iterate over constraints, updating lambda_i:
 *        lambda_i = max(0, w_i)
 *        w_i = -(h_i + sum_{j!=i} lambda_j * e_{ij}) / e_{ii}
 *      where E = A * H^{-1} * A^T, h = b + A * H^{-1} * g
 *      (actually h = A * x_unc + b since x_unc = -H^{-1}g)
 *   4. Reconstruct primal: x = -H^{-1}(g + A^T * lambda)
 *   5. Stop when ||lambda_new - lambda_old|| < tol
 *
 * O(max_iter * n_con^2).
 */
gpc_status_t
gpc_qp_hildreth_solve(gpc_qp_hildreth_t* solver,
                      const double* H, const double* g,
                      const double* A, const double* b,
                      double* x);

/**
 * Solve constrained GPC control problem.
 *
 * Formulates and solves:
 *   min  0.5 * Delta_u^T * H * Delta_u - (w-f)^T * G * Delta_u
 *   s.t. constraints
 *
 * This is the complete constrained GPC optimization step.
 *
 * @param state    GPC state (provides G, f, H, buffers)
 * @param config   GPC configuration
 * @param cs       Constraint set (must be compiled)
 * @param w        Reference trajectory [N2-N1+1]
 * @param du       [out] Optimal Delta_u [NU]
 * @return GPC_SUCCESS or error code
 */
gpc_status_t
gpc_constrained_control_solve(gpc_state_t* state,
                               const gpc_config_t* config,
                               const gpc_constraint_set_t* cs,
                               const double* w, double* du);

/**
 * Compute constraint violation magnitude.
 * Returns the maximum violation (positive = violated, 0 = satisfied).
 */
double
gpc_constraint_violation(const gpc_constraint_set_t* cs,
                         const double* du, uint32_t nu);

/**
 * Check if a given Delta_u sequence satisfies all constraints.
 * Returns true if all constraints are satisfied (within tolerance).
 */
bool
gpc_constraints_satisfied(const gpc_constraint_set_t* cs,
                          const double* du, uint32_t nu, double tol);

#ifdef __cplusplus
}
#endif

#endif /* GPC_CONSTRAINTS_H */
