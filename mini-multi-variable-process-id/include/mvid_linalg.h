#ifndef MVID_LINALG_H
#define MVID_LINALG_H

/**
 * mvid_linalg.h — Linear Algebra Primitives for System Identification
 *
 * Self-contained LA operations used across all MVID modules.
 * All matrices column-major (Fortran/LAPACK convention).
 *
 * References:
 *   - Golub & Van Loan (2013) "Matrix Computations", 4th ed.
 *   - Trefethen & Bau (1997) "Numerical Linear Algebra"
 */
#include <stdlib.h>
#include <stddef.h>
#include <math.h>
#include <string.h>
#ifdef __cplusplus
extern "C" {
#endif
#define MVID_IDX(i, j, ld) ((size_t)(i) + (size_t)(ld) * (size_t)(j))

double mvid_dnrm2(const double *x, int n);
double mvid_ddot(const double *x, const double *y, int n);
void   mvid_dscal(double *x, int n, double alpha);
void   mvid_daxpy(const double *x, double *y, int n, double alpha);
void   mvid_dgemm(const double *A, const double *B, double *C,
                  int m, int k, int n, double alpha, double beta);
void   mvid_eye(double *A, int n);
double mvid_cond_est(const double *A, int n, int max_iter, double tol);
int    mvid_lu_decomp(double *A, int n, int *ipiv);
void   mvid_lu_solve(const double *LU, int n, const int *ipiv,
                     double *x, const double *b);
int    mvid_inverse(double *A, int n);
int    mvid_cholesky(double *A, int n);
void   mvid_cholesky_solve(const double *L, int n, double *x, const double *b);
int    mvid_qr_decomp(double *A, int m, int n, double *tau);
double mvid_qr_ls_solve(double *A, int m, int n, double *tau,
                        double *b, double *x);
int    mvid_svd(const double *A, int m, int n,
               double *U, double *S, double *V, int max_iter, double tol);
int    mvid_symeig(double *A, int n, double *w, int max_iter, double tol);
double mvid_ls_solve(const double *A, int m, int n, const double *b, double *x);
double mvid_ridge_solve(const double *A, int m, int n,
                        const double *b, double lambda, double *x);
double mvid_gcv_score(const double *A, int m, int n,
                      const double *b, double lambda);
double *mvid_matrix_alloc(int rows, int cols);
void    mvid_matrix_free(double *A);
#ifdef __cplusplus
}
#endif
#endif
