/**
 * mvid_linalg.c - Linear Algebra Primitives for System Identification
 *
 * Self-contained LA operations: BLAS-like vector ops, LU/Cholesky/QR/SVD
 * factorizations, and least-squares solvers. All column-major storage.
 *
 * Knowledge coverage:
 *   L3: Matrix decomposition structures (LU, Cholesky, QR, SVD)
 *   L5: Numerical linear algebra algorithms (Householder, Jacobi SVD)
 *   L4: Numerical stability (partial pivoting, Hager-Higham cond est)
 *
 * References:
 *   - Golub & Van Loan (2013) "Matrix Computations", 4th ed.
 *   - Trefethen & Bau (1997) "Numerical Linear Algebra"
 *   - Higham (1988) ACM TOMS 14(4):381-396
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/mvid_linalg.h"

/* ===== Memory management ===== */

double *mvid_matrix_alloc(int rows, int cols) {
    if (rows <= 0 || cols <= 0) return NULL;
    return (double *)calloc((size_t)rows * (size_t)cols, sizeof(double));
}

void mvid_matrix_free(double *A) { free(A); }

/* ===== BLAS Level 1 operations ===== */

/** Euclidean norm with scaling to avoid overflow/underflow. O(n).
 *  Ref: Blue (1978) "A portable Fortran 77 program to find the
 *  Euclidean norm of a vector", ACM TOMS 4(1):15-23. */
double mvid_dnrm2(const double *x, int n) {
    if (!x || n <= 0) return 0.0;
    double scale = 0.0, ssq = 1.0;
    for (int i = 0; i < n; i++) {
        if (x[i] != 0.0) {
            double absxi = fabs(x[i]);
            if (scale < absxi) {
                double r = scale / absxi;
                ssq = 1.0 + ssq * r * r;
                scale = absxi;
            } else {
                double r = absxi / scale;
                ssq += r * r;
            }
        }
    }
    return scale * sqrt(ssq);
}

/** Dot product x^T y. O(n) */
double mvid_ddot(const double *x, const double *y, int n) {
    if (!x || !y || n <= 0) return 0.0;
    double sum = 0.0;
    for (int i = 0; i < n; i++) sum += x[i] * y[i];
    return sum;
}

/** x = alpha * x. O(n) */
void mvid_dscal(double *x, int n, double alpha) {
    if (!x || n <= 0) return;
    for (int i = 0; i < n; i++) x[i] *= alpha;
}

/** y = alpha * x + y. O(n). BLAS-1 AXPY. */
void mvid_daxpy(const double *x, double *y, int n, double alpha) {
    if (!x || !y || n <= 0) return;
    for (int i = 0; i < n; i++) y[i] += alpha * x[i];
}

/* ===== Matrix multiplication: C = alpha*A*B + beta*C (BLAS-3 GEMM) ===== */

void mvid_dgemm(const double *A, const double *B, double *C,
                int m, int k, int n, double alpha, double beta) {
    if (!A || !B || !C || m <= 0 || k <= 0 || n <= 0) return;
    if (beta != 1.0)
        for (int j = 0; j < n; j++)
            for (int i = 0; i < m; i++)
                C[MVID_IDX(i,j,m)] *= beta;
    if (alpha != 0.0)
        for (int j = 0; j < n; j++)
            for (int l = 0; l < k; l++) {
                double blj = B[MVID_IDX(l,j,k)];
                if (blj != 0.0) {
                    double tmp = alpha * blj;
                    for (int i = 0; i < m; i++)
                        C[MVID_IDX(i,j,m)] += tmp * A[MVID_IDX(i,l,m)];
                }
            }
}

/** Create nxn identity matrix. O(n^2) */
void mvid_eye(double *A, int n) {
    if (!A || n <= 0) return;
    memset(A, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) A[MVID_IDX(i,i,n)] = 1.0;
}

/* ===== Condition number: Hager-Higham 1-norm estimator ===== */

/** Estimate 1-norm condition number kappa_1(A) = ||A||_1 * ||A^{-1}||_1.
 *  Uses LU decomposition and iterative sign-vector method.
 *  Ref: Higham (1988) ACM TOMS 14(4):381-396. */
double mvid_cond_est(const double *A, int n, int max_iter, double tol) {
    if (!A || n <= 0) return 0.0;
    if (max_iter <= 0) max_iter = 5;
    if (tol <= 0.0) tol = 1e-3;

    double normA1 = 0.0;
    for (int j = 0; j < n; j++) {
        double cs = 0.0;
        for (int i = 0; i < n; i++) cs += fabs(A[MVID_IDX(i,j,n)]);
        if (cs > normA1) normA1 = cs;
    }
    if (normA1 == 0.0) return 0.0;

    double *LU = mvid_matrix_alloc(n, n);
    memcpy(LU, A, (size_t)n * (size_t)n * sizeof(double));
    int *ipiv = (int *)malloc((size_t)n * sizeof(int));
    if (mvid_lu_decomp(LU, n, ipiv) != 0) {
        free(ipiv); mvid_matrix_free(LU); return -1.0;
    }

    double *y = mvid_matrix_alloc(n, 1);
    double *x = mvid_matrix_alloc(n, 1);
    for (int i = 0; i < n; i++) y[i] = 1.0 / (double)n;

    double est = 0.0, est_old;
    for (int iter = 0; iter < max_iter; iter++) {
        /* Solve A^T x = y via L^T U^T with pivot */
        for (int i = 0; i < n; i++) {
            x[i] = y[i];
            for (int j = 0; j < i; j++) x[i] -= LU[MVID_IDX(j,i,n)] * x[j];
        }
        for (int i = n - 1; i >= 0; i--) {
            for (int j = i + 1; j < n; j++)
                x[i] -= LU[MVID_IDX(j,i,n)] * x[j];
            x[i] /= LU[MVID_IDX(i,i,n)];
        }
        /* Apply permutation P to x */
        double *xtmp = mvid_matrix_alloc(n, 1);
        for (int i = 0; i < n; i++) xtmp[ipiv[i]] = x[i];
        for (int i = 0; i < n; i++) x[i] = xtmp[i];
        mvid_matrix_free(xtmp);

        est_old = est; est = 0.0;
        for (int i = 0; i < n; i++) est += fabs(x[i]);
        if (fabs(est - est_old) < tol * est) break;

        for (int i = 0; i < n; i++) y[i] = (x[i] >= 0.0) ? 1.0 : -1.0;

        /* Solve A z = y */
        mvid_lu_solve(LU, n, ipiv, x, y);
        for (int i = 0; i < n; i++) y[i] = (x[i] >= 0.0) ? 1.0 : -1.0;
    }

    free(ipiv); free(y); free(x); mvid_matrix_free(LU);
    return normA1 * est;
}

/* ===== LU decomposition with partial (row) pivoting ===== */

/** LU = PA, Doolittle form. L unit-diagonal stored implicitly.
 *  Complexity O(n^3/3). Returns 0 on success, k+1 if zero pivot at col k. */
int mvid_lu_decomp(double *A, int n, int *ipiv) {
    if (!A || !ipiv || n <= 0) return -1;
    for (int i = 0; i < n; i++) ipiv[i] = i;
    for (int k = 0; k < n; k++) {
        double maxval = fabs(A[MVID_IDX(k,k,n)]);
        int maxrow = k;
        for (int i = k + 1; i < n; i++) {
            double v = fabs(A[MVID_IDX(i,k,n)]);
            if (v > maxval) { maxval = v; maxrow = i; }
        }
        if (maxval < DBL_EPSILON) return k + 1;
        if (maxrow != k) {
            int t = ipiv[k]; ipiv[k] = ipiv[maxrow]; ipiv[maxrow] = t;
            for (int j = 0; j < n; j++) {
                double tmp = A[MVID_IDX(k,j,n)];
                A[MVID_IDX(k,j,n)] = A[MVID_IDX(maxrow,j,n)];
                A[MVID_IDX(maxrow,j,n)] = tmp;
            }
        }
        double pivot = A[MVID_IDX(k,k,n)];
        for (int i = k + 1; i < n; i++) {
            double mult = A[MVID_IDX(i,k,n)] / pivot;
            A[MVID_IDX(i,k,n)] = mult;
            for (int j = k + 1; j < n; j++)
                A[MVID_IDX(i,j,n)] -= mult * A[MVID_IDX(k,j,n)];
        }
    }
    return 0;
}

/** Solve LU x = b. Forward: L y = Pb, Backward: U x = y. O(n^2) */
void mvid_lu_solve(const double *LU, int n, const int *ipiv,
                   double *x, const double *b) {
    if (!LU || !ipiv || !x || !b || n <= 0) return;
    for (int i = 0; i < n; i++) {
        x[i] = b[ipiv[i]];
        for (int j = 0; j < i; j++) x[i] -= LU[MVID_IDX(i,j,n)] * x[j];
    }
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++)
            x[i] -= LU[MVID_IDX(i,j,n)] * x[j];
        x[i] /= LU[MVID_IDX(i,i,n)];
    }
}

/** Matrix inverse: solve A X = I columnwise via LU. O(n^3) */
int mvid_inverse(double *A, int n) {
    if (!A || n <= 0) return -1;
    double *LU = mvid_matrix_alloc(n, n);
    int *ipiv = (int *)malloc((size_t)n * sizeof(int));
    memcpy(LU, A, (size_t)n * (size_t)n * sizeof(double));
    if (mvid_lu_decomp(LU, n, ipiv) != 0) {
        free(ipiv); mvid_matrix_free(LU); return -1;
    }
    double *e = mvid_matrix_alloc(n, 1);
    double *x = mvid_matrix_alloc(n, 1);
    for (int j = 0; j < n; j++) {
        memset(e, 0, (size_t)n * sizeof(double)); e[j] = 1.0;
        mvid_lu_solve(LU, n, ipiv, x, e);
        for (int i = 0; i < n; i++) A[MVID_IDX(i,j,n)] = x[i];
    }
    free(e); free(x); free(ipiv); mvid_matrix_free(LU);
    return 0;
}

/* ===== Cholesky decomposition LL^T (SPD matrices only) ===== */

/** A = L L^T, lower-triangular in place. O(n^3/6).
 *  Returns 0 on success, -1 if not positive definite. */
int mvid_cholesky(double *A, int n) {
    if (!A || n <= 0) return -1;
    for (int j = 0; j < n; j++) {
        double sum = 0.0;
        for (int k = 0; k < j; k++)
            sum += A[MVID_IDX(j,k,n)] * A[MVID_IDX(j,k,n)];
        double d = A[MVID_IDX(j,j,n)] - sum;
        if (d <= DBL_EPSILON) return -1;
        A[MVID_IDX(j,j,n)] = sqrt(d);
        for (int i = j + 1; i < n; i++) {
            double s = 0.0;
            for (int k = 0; k < j; k++)
                s += A[MVID_IDX(i,k,n)] * A[MVID_IDX(j,k,n)];
            A[MVID_IDX(i,j,n)] = (A[MVID_IDX(i,j,n)] - s) / A[MVID_IDX(j,j,n)];
        }
    }
    return 0;
}

/** Solve L L^T x = b via forward/back substitution. O(n^2) */
void mvid_cholesky_solve(const double *L, int n, double *x, const double *b) {
    if (!L || !x || !b || n <= 0) return;
    memcpy(x, b, (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < i; j++) x[i] -= L[MVID_IDX(i,j,n)] * x[j];
        x[i] /= L[MVID_IDX(i,i,n)];
    }
    for (int i = n - 1; i >= 0; i--) {
        for (int j = i + 1; j < n; j++)
            x[i] -= L[MVID_IDX(j,i,n)] * x[j];
        x[i] /= L[MVID_IDX(i,i,n)];
    }
}

/* ===== Householder QR decomposition ===== */

/** Generate Householder reflector: H = I - beta v v^T, H x = sigma e_1.
 *  Ref: Golub & Van Loan (2013), Algorithm 5.1.1 */
static double hh_gen(double *x, int n, double *sigma) {
    double tn = 0.0;
    for (int i = 1; i < n; i++) tn += x[i] * x[i];
    double xnorm = sqrt(x[0] * x[0] + tn);
    if (xnorm < DBL_EPSILON) { *sigma = 0.0; return 0.0; }
    *sigma = (x[0] > 0.0) ? -xnorm : xnorm;
    double alpha = x[0] - *sigma;
    double beta = alpha * alpha;
    for (int i = 1; i < n; i++) beta += x[i] * x[i];
    beta = (beta > DBL_EPSILON) ? 1.0 / beta : 0.0;
    x[0] = alpha;
    return beta;
}

/** Apply Householder from left: A -= beta v (v^T A).
 *  Only operates on columns [start_col, start_col+n-1] of A. */
static void hh_apply_left(const double *v, double tau, double *A,
                           int mv, int n, int ldA, int start_col) {
    if (tau <= DBL_EPSILON || mv <= 0) return;
    double *w = (double *)calloc((size_t)n, sizeof(double));
    for (int j = 0; j < n; j++) {
        double s = 0.0;
        for (int i = 0; i < mv; i++)
            s += v[i] * A[MVID_IDX(start_col + i, j, ldA)];
        w[j] = tau * s;
    }
    for (int j = 0; j < n; j++)
        for (int i = 0; i < mv; i++)
            A[MVID_IDX(start_col + i, j, ldA)] -= v[i] * w[j];
    free(w);
}

/** QR decomposition A (mxn, m>=n) via Householder reflectors.
 *  R in upper triangle, Householder vectors in lower. tau[n] stores betas.
 *  Complexity O(m n^2). Returns 0 on success. */
int mvid_qr_decomp(double *A, int m, int n, double *tau) {
    if (!A || !tau || m <= 0 || n <= 0 || m < n) return -1;
    for (int k = 0; k < n; k++) {
        double *col = &A[MVID_IDX(k, k, m)];
        int len = m - k;
        if (len > 1) {
            double sigma;
            tau[k] = hh_gen(col, len, &sigma);
            col[0] = sigma;
            if (tau[k] > DBL_EPSILON)
                hh_apply_left(col, tau[k], A, len, n - k - 1, m, k + 1);
        } else {
            tau[k] = 0.0;
        }
    }
    return 0;
}

/** QR least-squares: min ||Ax - b||_2. Returns residual norm.
 *  Computes c = Q^T b, solves R x = c[0:n]. O(m n) after QR. */
double mvid_qr_ls_solve(double *A, int m, int n, double *tau,
                        double *b, double *x) {
    if (!A || !tau || !b || !x || m <= 0 || n <= 0 || m < n) return -1.0;

    for (int k = 0; k < n; k++) {
        double *v = &A[MVID_IDX(k, k, m)];
        int len = m - k;
        double dot = b[k];
        for (int i = 1; i < len; i++) dot += v[i] * b[k + i];
        double bd = tau[k] * dot;
        b[k] -= bd;
        for (int i = 1; i < len; i++) b[k + i] -= bd * v[i];
    }

    for (int i = 0; i < n; i++) x[i] = b[i];
    for (int i = n - 1; i >= 0; i--) {
        if (fabs(A[MVID_IDX(i,i,m)]) < DBL_EPSILON) return -1.0;
        for (int j = i + 1; j < n; j++)
            x[i] -= A[MVID_IDX(i,j,m)] * x[j];
        x[i] /= A[MVID_IDX(i,i,m)];
    }

    double rn = 0.0;
    for (int i = n; i < m; i++) rn += b[i] * b[i];
    return sqrt(rn);
}

/* ===== SVD via one-sided Jacobi (Golub & Reinsch 1970) ===== */

int mvid_svd(const double *A, int m, int n,
             double *U, double *S, double *V, int max_iter, double tol) {
    if (!A || !U || !S || !V || m <= 0 || n <= 0) return -1;
    if (max_iter <= 0) max_iter = 200;
    if (tol <= 0.0) tol = 1e-10;
    int mn = (m < n) ? m : n;

    double *W = mvid_matrix_alloc(m, n);
    memcpy(W, A, (size_t)m * (size_t)n * sizeof(double));
    memset(U, 0, (size_t)m * (size_t)m * sizeof(double));
    for (int i = 0; i < m; i++) U[MVID_IDX(i,i,m)] = 1.0;
    memset(V, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int i = 0; i < n; i++) V[MVID_IDX(i,i,n)] = 1.0;

    for (int iter = 0; iter < max_iter; iter++) {
        double off = 0.0;
        for (int j = 0; j < mn; j++)
            for (int i = 0; i < m; i++)
                if (i != j) off += W[MVID_IDX(i,j,m)] * W[MVID_IDX(i,j,m)];
        if (sqrt(off) < tol) {
            /* Sort singular values descending */
            for (int i = 0; i < mn; i++) {
                int best = i; double bv = fabs(W[MVID_IDX(i,i,m)]);
                for (int k = i + 1; k < mn; k++) {
                    double kv = fabs(W[MVID_IDX(k,k,m)]);
                    if (kv > bv) { bv = kv; best = k; }
                }
                if (best != i) {
                    for (int r = 0; r < m; r++) {
                        double t = W[MVID_IDX(r,i,m)];
                        W[MVID_IDX(r,i,m)] = W[MVID_IDX(r,best,m)];
                        W[MVID_IDX(r,best,m)] = t;
                        t = U[MVID_IDX(r,i,m)];
                        U[MVID_IDX(r,i,m)] = U[MVID_IDX(r,best,m)];
                        U[MVID_IDX(r,best,m)] = t;
                    }
                    for (int r = 0; r < n; r++) {
                        double t = V[MVID_IDX(r,i,n)];
                        V[MVID_IDX(r,i,n)] = V[MVID_IDX(r,best,n)];
                        V[MVID_IDX(r,best,n)] = t;
                    }
                }
            }
            for (int i = 0; i < mn; i++) S[i] = fabs(W[MVID_IDX(i,i,m)]);
            mvid_matrix_free(W); return 0;
        }

        for (int p = 0; p < mn - 1; p++)
            for (int q = p + 1; q < mn; q++) {
                double app = 0.0, aqq = 0.0, apq = 0.0;
                for (int i = 0; i < m; i++) {
                    double wp = W[MVID_IDX(i,p,m)], wq = W[MVID_IDX(i,q,m)];
                    app += wp*wp; aqq += wq*wq; apq += wp*wq;
                }
                if (fabs(apq) < tol) continue;
                double dif = aqq - app;
                double tj = (fabs(dif) > DBL_EPSILON)
                    ? (dif + sqrt(dif*dif + 4.0*apq*apq)) / (2.0*apq)
                    : ((apq > 0.0) ? 1.0 : -1.0);
                double t = 1.0 / (fabs(tj) + sqrt(1.0 + tj*tj));
                if (tj < 0.0) t = -t;
                double c = 1.0 / sqrt(1.0 + t*t), s = c * t;
                for (int i = 0; i < m; i++) {
                    double wp = W[MVID_IDX(i,p,m)], wq = W[MVID_IDX(i,q,m)];
                    W[MVID_IDX(i,p,m)] = c*wp + s*wq;
                    W[MVID_IDX(i,q,m)] = -s*wp + c*wq;
                    double up = U[MVID_IDX(i,p,m)], uq = U[MVID_IDX(i,q,m)];
                    U[MVID_IDX(i,p,m)] = c*up + s*uq;
                    U[MVID_IDX(i,q,m)] = -s*up + c*uq;
                }
                for (int i = 0; i < n; i++) {
                    double vp = V[MVID_IDX(i,p,n)], vq = V[MVID_IDX(i,q,n)];
                    V[MVID_IDX(i,p,n)] = c*vp + s*vq;
                    V[MVID_IDX(i,q,n)] = -s*vp + c*vq;
                }
            }
    }
    for (int i = 0; i < mn; i++)
        S[i] = sqrt(W[MVID_IDX(i,i,m)] * W[MVID_IDX(i,i,m)]);
    mvid_matrix_free(W); return -1;
}

/* ===== Symmetric eigenvalue via classical Jacobi ===== */

/** Symmetric eigenvalue decomposition. A overwritten; eigenvalues in w[n].
 *  Classical cyclic Jacobi method with quadratic convergence.
 *  Complexity O(n^3) per sweep. Returns 0 on convergence. */
int mvid_symeig(double *A, int n, double *w, int max_iter, double tol) {
    if (!A || !w || n <= 0) return -1;
    if (max_iter <= 0) max_iter = 100;
    if (tol <= 0.0) tol = 1e-10;

    for (int iter = 0; iter < max_iter; iter++) {
        double mo = 0.0; int p = 0, q = 1;
        for (int i = 0; i < n - 1; i++)
            for (int j = i + 1; j < n; j++) {
                double v = fabs(A[MVID_IDX(i,j,n)]);
                if (v > mo) { mo = v; p = i; q = j; }
            }
        if (mo < tol) {
            for (int i = 0; i < n; i++) w[i] = A[MVID_IDX(i,i,n)];
            return 0;
        }
        double app = A[MVID_IDX(p,p,n)], aqq = A[MVID_IDX(q,q,n)];
        double apq = A[MVID_IDX(p,q,n)];
        double theta = 0.5 * atan2(2.0 * apq, aqq - app);
        double c = cos(theta), s = sin(theta);
        for (int j = 0; j < n; j++) {
            if (j != p && j != q) {
                double apj = A[MVID_IDX(p,j,n)], aqj = A[MVID_IDX(q,j,n)];
                A[MVID_IDX(p,j,n)] = A[MVID_IDX(j,p,n)] = c*apj + s*aqj;
                A[MVID_IDX(q,j,n)] = A[MVID_IDX(j,q,n)] = -s*apj + c*aqj;
            }
        }
        A[MVID_IDX(p,p,n)] = c*c*app - 2.0*s*c*apq + s*s*aqq;
        A[MVID_IDX(q,q,n)] = s*s*app + 2.0*s*c*apq + c*c*aqq;
        A[MVID_IDX(p,q,n)] = A[MVID_IDX(q,p,n)] = 0.0;
    }
    for (int i = 0; i < n; i++) w[i] = A[MVID_IDX(i,i,n)];
    return -1;
}

/* ===== Least-squares solvers ===== */

/** Linear least squares via normal equations: (A^T A) x = A^T b.
 *  Uses Cholesky. Returns residual ||Ax-b||_2.
 *  Note: condition number squared; QR preferred for ill-conditioned A. */
double mvid_ls_solve(const double *A, int m, int n, const double *b, double *x) {
    if (!A || !b || !x || m <= 0 || n <= 0 || m < n) return -1.0;
    double *ATA = mvid_matrix_alloc(n, n);
    for (int j = 0; j < n; j++)
        for (int i = 0; i <= j; i++) {
            double s = 0.0;
            for (int k = 0; k < m; k++)
                s += A[MVID_IDX(k,i,m)] * A[MVID_IDX(k,j,m)];
            ATA[MVID_IDX(i,j,n)] = ATA[MVID_IDX(j,i,n)] = s;
        }
    double *ATb = (double *)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int k = 0; k < m; k++)
            ATb[i] += A[MVID_IDX(k,i,m)] * b[k];
    if (mvid_cholesky(ATA, n) != 0) {
        mvid_matrix_free(ATA); free(ATb); return -1.0;
    }
    mvid_cholesky_solve(ATA, n, x, ATb);
    double r = 0.0;
    for (int k = 0; k < m; k++) {
        double p = 0.0;
        for (int i = 0; i < n; i++) p += A[MVID_IDX(k,i,m)] * x[i];
        r += (b[k] - p) * (b[k] - p);
    }
    mvid_matrix_free(ATA); free(ATb);
    return sqrt(r);
}

/** Ridge (Tikhonov) regression: min ||Ax - b||^2 + lambda ||x||^2.
 *  Solution: x = (A^T A + lambda I)^{-1} A^T b. Returns residual norm. */
double mvid_ridge_solve(const double *A, int m, int n,
                        const double *b, double lambda, double *x) {
    if (!A || !b || !x || m <= 0 || n <= 0) return -1.0;
    double *ATA = mvid_matrix_alloc(n, n);
    for (int j = 0; j < n; j++)
        for (int i = 0; i <= j; i++) {
            double s = 0.0;
            for (int k = 0; k < m; k++)
                s += A[MVID_IDX(k,i,m)] * A[MVID_IDX(k,j,m)];
            ATA[MVID_IDX(i,j,n)] = ATA[MVID_IDX(j,i,n)] = s;
        }
    for (int i = 0; i < n; i++) ATA[MVID_IDX(i,i,n)] += lambda;
    double *ATb = (double *)calloc((size_t)n, sizeof(double));
    for (int i = 0; i < n; i++)
        for (int k = 0; k < m; k++)
            ATb[i] += A[MVID_IDX(k,i,m)] * b[k];
    if (mvid_cholesky(ATA, n) != 0) {
        mvid_matrix_free(ATA); free(ATb); return -1.0;
    }
    mvid_cholesky_solve(ATA, n, x, ATb);
    double r = 0.0;
    for (int k = 0; k < m; k++) {
        double p = 0.0;
        for (int i = 0; i < n; i++) p += A[MVID_IDX(k,i,m)] * x[i];
        r += (b[k] - p) * (b[k] - p);
    }
    mvid_matrix_free(ATA); free(ATb);
    return sqrt(r);
}

/** GCV score for ridge parameter selection.
 *  GCV(lambda) = RSS / ((trace(I-H))/m)^2 where H is the hat matrix.
 *  Uses SVD for efficient df computation: df = sum(s_i^2/(s_i^2+lambda)).
 *  Ref: Golub, Heath & Wahba (1979) Technometrics, 21:215-223. */
double mvid_gcv_score(const double *A, int m, int n,
                      const double *b, double lambda) {
    if (!A || !b || m <= 0 || n <= 0) return DBL_MAX;
    double *x = mvid_matrix_alloc(n, 1);
    double rss = mvid_ridge_solve(A, m, n, b, lambda, x);
    double *Ac = mvid_matrix_alloc(m, n);
    memcpy(Ac, A, (size_t)m * (size_t)n * sizeof(double));
    double *U = mvid_matrix_alloc(m, m);
    int mn = (m < n) ? m : n;
    double *S_arr = (double *)calloc((size_t)mn, sizeof(double));
    double *Vt = mvid_matrix_alloc(n, n);
    mvid_svd(Ac, m, n, U, S_arr, Vt, 100, 1e-8);
    double df = 0.0;
    for (int i = 0; i < mn; i++) {
        double s2 = S_arr[i] * S_arr[i];
        df += s2 / (s2 + lambda);
    }
    double gcv = (df > 0.0 && df < (double)m - 1.0)
        ? rss * rss / ((1.0 - df / (double)m) * (1.0 - df / (double)m))
        : DBL_MAX;
    mvid_matrix_free(x); mvid_matrix_free(Ac); mvid_matrix_free(U);
    free(S_arr); mvid_matrix_free(Vt);
    return gcv;
}