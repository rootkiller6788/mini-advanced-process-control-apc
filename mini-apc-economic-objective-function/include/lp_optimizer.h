/**
 * @file lp_optimizer.h
 * @brief Linear Programming Optimizer for Economic APC/RTO
 *
 * Implements the Two-Phase Revised Simplex Method with explicit
 * basis inverse maintenance (Bartels-Golub update).
 *
 * Knowledge Coverage:
 *   L1 Definitions: LP standard form, primal/dual, basis
 *   L2 Core Concepts: Feasibility, optimality, degeneracy, cycling
 *   L3 Engineering Structures: Revised simplex tableau, basis factorization
 *   L4 Fundamental Laws: Duality theorem, complementary slackness
 *   L5 Algorithms: Two-phase simplex, Bland's anti-cycling rule
 *
 * @ref Dantzig (1963) - Linear Programming and Extensions
 * @ref Chvatal (1983) - Linear Programming
 * @ref Nocedal & Wright (2006) - Numerical Optimization, Ch.13
 *
 * Nine-School Alignment:
 * - MIT 6.251: Introduction to Mathematical Programming
 * - Stanford MS&E 211: Linear and Nonlinear Optimization
 * - Berkeley IEOR 262: Linear Programming
 * - CMU 21-690: Mathematical Optimization
 * - Georgia Tech ISYE 6669: Deterministic Optimization
 */

#ifndef LP_OPTIMIZER_H
#define LP_OPTIMIZER_H

#include <stddef.h>
#include "economic_objective.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Linear Programming Core Definitions
 * ========================================================================== */

/** LP variable type classification.
 *  Maps to the economic interpretation in RTO. */
typedef enum {
    LP_VAR_CONTINUOUS = 0,
    LP_VAR_INTEGER    = 1,
    LP_VAR_BINARY     = 2,
    LP_VAR_SEMICONT   = 3
} LPVariableType;

/** LP constraint sense.
 *  Standard form: Ax <= b or Ax = b or Ax >= b. */
typedef enum {
    LP_CONSTR_LE = 0,   /**< a*x <= b */
    LP_CONSTR_EQ = 1,   /**< a*x = b */
    LP_CONSTR_GE = 2    /**< a*x >= b */
} LPConstraintSense;

/** LP solution status. */
typedef enum {
    LP_OPTIMAL       = 0,
    LP_INFEASIBLE    = 1,
    LP_UNBOUNDED     = 2,
    LP_ITER_LIMIT    = 3,
    LP_NUMERICAL_ERR = 4,
    LP_NOT_SOLVED    = 5
} LPSolutionStatus;

/** Linear programming variable definition. */
typedef struct {
    char            name[32];
    LPVariableType  type;
    double          lower_bound;
    double          upper_bound;
    double          objective_coeff;
    double          solution_value;
    double          reduced_cost;
    int             is_basic;
} LPVariable;

/** Linear programming constraint definition.
 *  a1*x1 + a2*x2 + ... + an*xn {<=, =, >=} b */
typedef struct {
    char               name[32];
    LPConstraintSense  sense;
    double             rhs;
    double             slack_value;
    double             shadow_price;
    int                is_active;
} LPConstraint;

/** Sparse matrix entry for LP constraint coefficients. */
typedef struct {
    int     row;
    int     col;
    double  value;
} LPSparseEntry;

/** Complete LP problem definition.
 *  minimize    c^T x
 *  subject to  A x <= b  (or = or >=)
 *              lb <= x <= ub
 */
typedef struct {
    char             name[64];
    LPVariable      *variables;
    int              n_vars;
    LPConstraint    *constraints;
    int              n_constr;
    LPSparseEntry   *a_matrix;     /**< Non-zero entries of A */
    int              n_a_entries;
    int              max_vars;
    int              max_constr;
    int              max_entries;
    double           objective_offset;
    int              sense;        /**< 0 = minimize, 1 = maximize */
} LPProblem;

/** LP solution structure. */
typedef struct {
    LPSolutionStatus  status;
    double           *primal_solution;
    double           *dual_solution;
    double           *reduced_costs;
    double           *slack_values;
    double            objective_value;
    int               n_iterations;
    int               n_phase1_iter;
    double            optimality_gap;
    int               n_basic;
    int               n_vars;
    int              *basic_indices;
    int              *nonbasic_indices;
} LPSolution;

/* ==========================================================================
 * L3: Simplex Tableau and Basis Structures
 * ========================================================================== */

/** Basis inverse representation for Revised Simplex.
 *  Uses explicit basis matrix B and its LU factorization.
 *  In the Revised Simplex, we maintain B^{-1} explicitly
 *  and update it using the Bartels-Golub method. */
typedef struct {
    double  *basis_inv;     /**< B^{-1} stored as dense m×m matrix */
    int     *basis_indices; /**< Indices of basic variables */
    int      m;             /**< Number of constraints (basis dimension) */
    int      max_m;
} LPBasis;

/** Pricing strategies for simplex column selection. */
typedef enum {
    LP_PRICE_DANTZIG    = 0,  /**< Most negative reduced cost (Dantzig rule) */
    LP_PRICE_STEEPEST   = 1,  /**< Steepest edge pricing */
    LP_PRICE_PARTIAL    = 2,  /**< Partial pricing (large problems) */
    LP_PRICE_BLAND      = 3   /**< Bland's rule (anti-cycling) */
} LPPricingStrategy;

/* ==========================================================================
 * L5: Core API - LP Solver
 * ========================================================================== */

/**
 * @brief Create a new LP problem.
 *
 * @param max_vars    Maximum number of variables.
 * @param max_constr  Maximum number of constraints.
 * @param max_entries Maximum number of non-zero entries in A matrix.
 * @return Pointer to LPProblem (caller must free with lp_destroy).
 */
LPProblem* lp_create(int max_vars, int max_constr, int max_entries);

/**
 * @brief Destroy an LP problem and free all memory.
 */
void lp_destroy(LPProblem *lp);

/**
 * @brief Add a variable to the LP problem.
 *
 * @param lp     LP problem.
 * @param name   Variable name.
 * @param type   Variable type (continuous, integer, binary).
 * @param lb     Lower bound.
 * @param ub     Upper bound.
 * @param coeff  Objective coefficient.
 * @return Variable index on success, -1 on error.
 */
int lp_add_variable(LPProblem *lp, const char *name,
                    LPVariableType type, double lb, double ub, double coeff);

/**
 * @brief Add a linear constraint to the LP problem.
 *
 * @param lp     LP problem.
 * @param name   Constraint name.
 * @param sense  Constraint sense (<=, =, >=).
 * @param rhs    Right-hand side value.
 * @param coeffs Coefficient array (length = lp->n_vars).
 * @param n      Number of coefficients.
 * @return Constraint index on success, -1 on error.
 */
int lp_add_constraint(LPProblem *lp, const char *name,
                      LPConstraintSense sense, double rhs,
                      const double *coeffs, int n);

/**
 * @brief Add a single matrix entry (sparse format).
 *
 * @param lp   LP problem.
 * @param row  Constraint row index.
 * @param col  Variable column index.
 * @param val  Coefficient value.
 * @return 0 on success.
 */
int lp_set_coefficient(LPProblem *lp, int row, int col, double val);

/**
 * @brief Set the optimization sense (minimize or maximize).
 *
 * @param lp    LP problem.
 * @param sense 0 = minimize, 1 = maximize.
 */
void lp_set_sense(LPProblem *lp, int sense);

/**
 * @brief Solve the LP problem using Two-Phase Revised Simplex.
 *
 * Phase I: Find initial basic feasible solution using artificial variables.
 * Phase II: Optimize the original objective from the feasible basis.
 *
 * Implements Bland's rule for anti-cycling protection.
 *
 * Complexity: O(m^3 + m*n*iter) in worst case, typically O(m^2*n*iter).
 *
 * @param lp       LP problem.
 * @param solution Pre-allocated solution structure.
 * @param max_iter Maximum simplex iterations.
 * @param pricing  Pivot selection strategy.
 * @return LP_OPTIMAL on success.
 */
LPSolutionStatus lp_solve(const LPProblem *lp,
                          LPSolution *solution,
                          int max_iter,
                          LPPricingStrategy pricing);

/**
 * @brief Solve with default parameters (2000 iterations, Dantzig pricing).
 */
LPSolutionStatus lp_solve_default(const LPProblem *lp, LPSolution *solution);

/**
 * @brief Initialize solution structure for given LP.
 */
int lp_solution_init(const LPProblem *lp, LPSolution *sol);

/**
 * @brief Free solution memory.
 */
void lp_solution_free(LPSolution *sol);

/* ==========================================================================
 * L3/L5: Sensitivity Analysis API
 * ========================================================================== */

/**
 * @brief Compute sensitivity analysis (shadow prices, reduced costs, ranging).
 *
 * Only valid after optimal solution is found.
 *
 * @param lp   LP problem.
 * @param sol  Optimal solution (from lp_solve).
 * @param sens Output sensitivity report.
 * @return 0 on success.
 */
int lp_sensitivity_analysis(const LPProblem *lp,
                            const LPSolution *sol,
                            SensitivityReport *sens);

/**
 * @brief Compute allowable range for objective coefficients (cost ranging).
 *
 * For each variable j, compute [c_j_min, c_j_max] such that
 * the current basis remains optimal when c_j varies within this range.
 *
 * @return 0 on success, -1 if solution not optimal.
 */
int lp_objective_ranging(const LPProblem *lp,
                         const LPSolution *sol,
                         double *c_min,
                         double *c_max);

/**
 * @brief Compute allowable range for RHS values (RHS ranging).
 *
 * For each constraint i, compute [b_i_min, b_i_max] such that
 * the current basis remains optimal/feasible.
 *
 * @return 0 on success.
 */
int lp_rhs_ranging(const LPProblem *lp,
                   const LPSolution *sol,
                   double *b_min,
                   double *b_max);

/* ==========================================================================
 * L2: Economic Interpretation API
 * ========================================================================== */

/**
 * @brief Extract shadow price for a specific constraint.
 *
 * Shadow price = rate of improvement in objective per unit increase
 * in constraint RHS. This is the marginal economic value of the constraint.
 *
 * @return Shadow price value, or 0 if not computed.
 */
double lp_shadow_price(const LPSolution *sol, int constraint_index);

/**
 * @brief Extract reduced cost for a specific variable.
 *
 * Reduced cost = amount objective would worsen if this non-basic variable
 * is forced into the basis at unit value.
 *
 * @return Reduced cost value.
 */
double lp_reduced_cost(const LPSolution *sol, int variable_index);

/**
 * @brief Identify bottleneck constraints (binding at optimum).
 *
 * A constraint is binding if its slack is zero (within tolerance)
 * and its shadow price is non-zero.
 *
 * @param sol        Optimal solution.
 * @param n_active   Output: number of active constraints.
 * @param active_idx Output: indices of active constraints (pre-allocated).
 * @return Number of active constraints.
 */
int lp_active_constraints(const LPSolution *sol,
                          int *n_active,
                          int *active_idx,
                          int max_active);

/**
 * @brief Compute the economic value of relaxing a constraint.
 *
 * Estimates the profit increase if a constraint RHS is relaxed by delta.
 * Uses shadow price for small delta, re-optimizes for large delta.
 *
 * @return Estimated profit increase.
 */
double lp_constraint_value(const LPProblem *lp,
                           const LPSolution *sol,
                           int constraint_index,
                           double delta_b);

/* ==========================================================================
 * L5: Advanced LP Utilities
 * ========================================================================== */

/**
 * @brief Perform parametric programming on objective coefficients.
 *
 * Studies how optimal solution changes as objective coefficient
 * for variable var_index varies from c_start to c_end.
 *
 * @return Number of basis changes detected.
 */
int lp_parametric_objective(const LPProblem *lp,
                            const LPSolution *base_sol,
                            int var_index,
                            double c_start,
                            double c_end,
                            int n_steps,
                            double *objective_values,
                            double *solution_trace);

/**
 * @brief Add a cut constraint (Gomory cut for integer programming).
 *
 * Generates a Gomory fractional cut from the current LP solution.
 * Used in branch-and-cut for MILP problems.
 *
 * @return 0 on success.
 */
int lp_add_gomory_cut(LPProblem *lp,
                      const LPSolution *sol,
                      int source_row);

/**
 * @brief Scale the LP problem for numerical stability.
 *
 * Row scaling: divide each constraint by its largest coefficient.
 * Column scaling: divide each variable column by its largest coefficient.
 *
 * @return 0 on success.
 */
int lp_scale_problem(LPProblem *lp);

/**
 * @brief Check if LP solution satisfies all constraints.
 *
 * @param tol Tolerance for constraint violation.
 * @return 0 if feasible, 1 if infeasible (index+1 of violated constraint).
 */
int lp_check_feasibility(const LPProblem *lp,
                         const double *x,
                         double tol);

/**
 * @brief Print LP problem summary.
 */
void lp_print_summary(const LPProblem *lp);

/**
 * @brief Print LP solution.
 */
void lp_print_solution(const LPSolution *sol);

/**
 * @brief Export LP to MPS file format.
 */
int lp_export_mps(const LPProblem *lp, const char *filename);

/**
 * @brief Import LP from MPS file format (subset).
 */
LPProblem* lp_import_mps(const char *filename);

#ifdef __cplusplus
}
#endif

#endif /* LP_OPTIMIZER_H */