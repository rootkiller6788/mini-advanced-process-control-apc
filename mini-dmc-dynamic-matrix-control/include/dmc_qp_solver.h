#ifndef DMC_QP_SOLVER_H
#define DMC_QP_SOLVER_H

#include "dmc_defs.h"
#include "dmc_predictor.h"

/**
 * dmc_qp_solver.h — Quadratic Programming Solver for Constrained DMC
 *
 * L1: QP formulation: min 0.5 x^T H x + f^T x s.t. lb <= x <= ub, A_ineq x <= b
 * L2: Constraint handling via active-set method
 * L3: KKT optimality conditions for QP
 * L4: Convergence theory of active-set methods (finite termination guarantee)
 * L5: Active-set algorithm; warm start strategy; move blocking reduction
 */

#ifdef __cplusplus
extern "C" {
#endif

DMCStatus dmc_constraints_alloc(DMCConstraints *cons, int M, int P);
void      dmc_constraints_free(DMCConstraints *cons);
DMCStatus dmc_constraints_set_du_bounds(DMCConstraints *cons, const double *lb, const double *ub, int M);
DMCStatus dmc_constraints_set_y_bounds(DMCConstraints *cons, const double *lb, const double *ub, int P);
DMCStatus dmc_constraints_set_u_bounds(DMCConstraints *cons, double lb_u, double ub_u, double u_prev);

DMCStatus dmc_qp_formulate(const DynamicMatrix *A, const double *error, double lambda, const DMCConstraints *cons, double **H_out, double **f_out, int *n);

DMCStatus dmc_qp_active_set_solve(int n, const double *H, const double *f, const DMCConstraints *cons, double *x, int *iter, DMCStatus *status, int max_iter);

DMCStatus dmc_qp_warm_start(const double *x_prev, int n, const DMCConstraints *cons, double *x_init);

DMCStatus dmc_qp_check_feasibility(const double *x, int n, const DMCConstraints *cons, int *violations);

DMCStatus dmc_constrained_solve(const DynamicMatrix *A, const double *error, double lambda, const DMCConstraints *cons, DMCSolution *sol);

DMCStatus dmc_move_blocking_reduce(int M_full, const int *block_starts, int n_blocks, int **M_reduced_map, int *M_reduced);

DMCStatus dmc_kkt_verify(const double *x, const double *lambda_vec, int n, const double *H, const double *f, const DMCConstraints *cons, double tol);

#ifdef __cplusplus
}
#endif
#endif
