/**
 * @file least_squares.c
 * Least Squares Estimation for Process Model Identification.
 *
 * L1: OLS, WLS, IV, Ridge, PEM, ARX model
 * L2: Persistent excitation, identifiability, bias-variance
 * L3: Design matrix, normal equations, Gaussian elimination
 * L4: Gauss-Markov theorem, Fisher information
 * L5: OLS 2/3/k-param, WLS, IV, Ridge, PEM, ARX identification
 * L6: FOPDT from ARX, step response scaling
 * L7: Industrial preprocessing (scaling, filtering)
 * L8: Bayesian LS, Huber robust regression
 *
 * Refs: Ljung (1999), Seborg et al. (2016), Gelman et al. (2013)
 */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "least_squares.h"

/* ---- 2x2 Linear System Solver (Cramer's rule) ---- */
static int solve_2x2(double a, double b, double c, double d,
                     double r0, double r1, double *x0, double *x1) {
    double det = a * d - b * c;
    if (fabs(det) < 1e-15) return -1;
    *x0 = (d * r0 - b * r1) / det;
    *x1 = (a * r1 - c * r0) / det;
    return 0;
}

/* ---- 3x3 Gaussian Elimination with Partial Pivoting ---- */
static int solve_3x3(double A[3][3], double b[3], double x[3]) {
    int i, j, k, imax; double max, tmp, mult;
    for (k = 0; k < 2; k++) {
        imax = k; max = fabs(A[k][k]);
        for (i = k+1; i < 3; i++) {
            if (fabs(A[i][k]) > max) { max = fabs(A[i][k]); imax = i; }
        }
        if (max < 1e-15) return -1;
        if (imax != k) {
            for (j = k; j < 3; j++)
                { tmp = A[k][j]; A[k][j] = A[imax][j]; A[imax][j] = tmp; }
            tmp = b[k]; b[k] = b[imax]; b[imax] = tmp;
        }
        for (i = k+1; i < 3; i++) {
            mult = A[i][k] / A[k][k];
            for (j = k+1; j < 3; j++) A[i][j] -= mult * A[k][j];
            b[i] -= mult * b[k];
            A[i][k] = 0.0;
        }
    }
    if (fabs(A[2][2]) < 1e-15) return -1;
    x[2] = b[2] / A[2][2];
    x[1] = (b[1] - A[1][2]*x[2]) / A[1][1];
    x[0] = (b[0] - A[0][1]*x[1] - A[0][2]*x[2]) / A[0][0];
    return 0;
}

/* ---- OLS 2-parameter ----
 * Model: y = beta0*phi0 + beta1*phi1 + eps
 * Normal eqns: X^T*X * beta = X^T*y
 * Theorem (Gauss-Markov, L4): OLS = BLUE under homoskedastic white noise.
 */
int mi_ols_2param(const double *y, const double *phi0, const double *phi1,
                  size_t n, double beta[2], double *resid_var) {
    if (!y || !phi0 || !phi1 || n < 3) return -1;
    double s00=0,s01=0,s11=0,r0=0,r1=0;
    size_t i;
    for (i = 0; i < n; i++) {
        s00 += phi0[i]*phi0[i]; s01 += phi0[i]*phi1[i];
        s11 += phi1[i]*phi1[i];
        r0  += phi0[i]*y[i];    r1  += phi1[i]*y[i];
    }
    if (solve_2x2(s00,s01,s01,s11,r0,r1,&beta[0],&beta[1]) != 0) return -1;
    if (resid_var) {
        double ss = 0.0;
        for (i = 0; i < n; i++) {
            double e = y[i] - beta[0]*phi0[i] - beta[1]*phi1[i];
            ss += e*e;
        }
        *resid_var = ss / (double)(n - 2);
    }
    return 0;
}

/* ---- OLS 3-parameter ---- */
int mi_ols_3param(const double *y, const double *phi0, const double *phi1,
                  const double *phi2, size_t n, double beta[3], double *resid_var) {
    if (!y || !phi0 || !phi1 || !phi2 || n < 4) return -1;
    double A[3][3] = {{0}};
    double r[3] = {0};
    size_t i; int j,m;
    for (i = 0; i < n; i++) {
        double p[3] = {phi0[i], phi1[i], phi2[i]};
        for (j = 0; j < 3; j++) {
            r[j] += p[j] * y[i];
            for (m = 0; m < 3; m++) A[j][m] += p[j] * p[m];
        }
    }
    if (solve_3x3(A, r, beta) != 0) return -1;
    if (resid_var) {
        double ss = 0.0;
        for (i = 0; i < n; i++) {
            double yh = beta[0]*phi0[i]+beta[1]*phi1[i]+beta[2]*phi2[i];
            ss += (y[i]-yh)*(y[i]-yh);
        }
        *resid_var = ss / (double)(n - 3);
    }
    return 0;
}

/* ---- OLS k-parameter (general) ----
 * X: design matrix, n rows, k cols, row-major.
 * Solves X^T*X*beta = X^T*y via Gaussian elimination.
 * Complexity: O(n*k^2 + k^3).
 */
int mi_ols_general(const double *X, const double *y,
                   size_t n, size_t k, double *beta, double *resid_var) {
    if (!X || !y || !beta || n < k || k < 1 || k > 20) return -1;
    double *A = (double *)calloc(k*k, sizeof(double));
    double *r = (double *)calloc(k, sizeof(double));
    if (!A || !r) { free(A); free(r); return -1; }
    size_t i; size_t j,m;
    for (i = 0; i < n; i++) {
        for (j = 0; j < k; j++) {
            double xj = X[i*k + j];
            r[j] += xj * y[i];
            for (m = 0; m < k; m++) A[j*k+m] += xj * X[i*k+m];
        }
    }
    /* Gaussian elim with partial pivoting */
    for (j = 0; j < k; j++) {
        int imax = (int)j; double vmax = fabs(A[j*k+j]);
        for (i = j+1; i < k; i++) {
            if (fabs(A[i*k+j]) > vmax) { vmax = fabs(A[i*k+j]); imax = (int)i; }
        }
        if (vmax < 1e-15) { free(A); free(r); return -1; }
        if (imax != (int)j) {
            for (m = 0; m < k; m++) { double t=A[j*k+m]; A[j*k+m]=A[imax*k+m]; A[imax*k+m]=t; }
            double t = r[j]; r[j] = r[imax]; r[imax] = t;
        }
        for (i = j+1; i < k; i++) {
            double mult = A[i*k+j] / A[j*k+j];
            for (m = j+1; m < k; m++) A[i*k+m] -= mult * A[j*k+m];
            r[i] -= mult * r[j];
            A[i*k+j] = 0.0;
        }
    }
    for (j = (int)k; j >= 1; j--) {
        size_t jj = (size_t)(j-1);
        double s = r[jj];
        for (m = jj+1; m < k; m++) s -= A[jj*k+m] * beta[m];
        beta[jj] = s / A[jj*k+jj];
    }
    if (resid_var) {
        double ss = 0.0;
        for (i = 0; i < n; i++) {
            double yh = 0.0;
            for (j = 0; j < k; j++) yh += X[i*k+j] * beta[j];
            ss += (y[i]-yh)*(y[i]-yh);
        }
        *resid_var = ss / (double)(n - k);
    }
    free(A); free(r);
    return 0;
}

/* ---- WLS (Weighted LS) ----
 * Heteroskedastic errors: Cov(eps) = sigma^2 * W^{-1}.
 * beta_WLS = (X^T*W*X)^{-1} * X^T*W*y.
 */
int mi_wls_general(const double *X, const double *y, const double *w,
                   size_t n, size_t k, double *beta, double *resid_var) {
    if (!X || !y || !w || !beta || n < k || k < 1 || k > 20) return -1;
    double *A = (double *)calloc(k*k, sizeof(double));
    double *r = (double *)calloc(k, sizeof(double));
    if (!A || !r) { free(A); free(r); return -1; }
    size_t i; size_t j,m;
    for (i = 0; i < n; i++) {
        for (j = 0; j < k; j++) {
            double xj = X[i*k+j];
            r[j] += w[i] * xj * y[i];
            for (m = 0; m < k; m++) A[j*k+m] += w[i] * xj * X[i*k+m];
        }
    }
    for (j = 0; j < k; j++) {
        int imax = (int)j; double vmax = fabs(A[j*k+j]);
        for (i = j+1; i < k; i++)
            if (fabs(A[i*k+j]) > vmax) { vmax = fabs(A[i*k+j]); imax = (int)i; }
        if (vmax < 1e-15) { free(A); free(r); return -1; }
        if (imax != (int)j) {
            for (m = 0; m < k; m++) { double t=A[j*k+m]; A[j*k+m]=A[imax*k+m]; A[imax*k+m]=t; }
            double t=r[j]; r[j]=r[imax]; r[imax]=t;
        }
        for (i = j+1; i < k; i++) {
            double mult = A[i*k+j]/A[j*k+j];
            for (m = j+1; m < k; m++) A[i*k+m] -= mult*A[j*k+m];
            r[i] -= mult*r[j]; A[i*k+j] = 0.0;
        }
    }
    for (j = (int)k; j >= 1; j--) {
        size_t jj = (size_t)(j-1);
        double s = r[jj];
        for (m = jj+1; m < k; m++) s -= A[jj*k+m]*beta[m];
        beta[jj] = s / A[jj*k+jj];
    }
    if (resid_var) {
        double ss = 0.0;
        for (i = 0; i < n; i++) {
            double yh = 0.0;
            for (j = 0; j < k; j++) yh += X[i*k+j]*beta[j];
            ss += w[i] * (y[i]-yh)*(y[i]-yh);
        }
        *resid_var = ss / (double)(n-k);
    }
    free(A); free(r); return 0;
}

/* ---- IV (Instrumental Variables) 2-parameter ----
 * For endogeneity: beta_IV = (Z^T*X)^{-1} * Z^T*y
 * (exact identification with dim(Z)=dim(X))
 */
int mi_iv_2param(const double *y, const double *phi0, const double *phi1,
                 const double *z0, const double *z1,
                 size_t n, double beta[2], double *resid_var) {
    if (!y || !phi0 || !phi1 || !z0 || !z1 || n < 4) return -1;
    double sz00=0,sz01=0,sz11=0,sx0=0,sx1=0,sy0=0,sy1=0;
    size_t i;
    for (i = 0; i < n; i++) {
        sz00 += z0[i]*phi0[i]; sz01 += z0[i]*phi1[i];
        sz11 += z1[i]*phi1[i];
        sx0  += z1[i]*phi0[i]; sx1  += z0[i]*phi1[i];
        sy0  += z0[i]*y[i];     sy1  += z1[i]*y[i];
    }
    /* Build Z^T*X and Z^T*y, solve with Cramer */
    double a=sz00, b=sz01, c=sx0, d=sz11;
    if (solve_2x2(a,b,c,d,sy0,sy1,&beta[0],&beta[1]) != 0) return -1;
    if (resid_var) {
        double ss = 0.0;
        for (i = 0; i < n; i++) {
            double e = y[i] - beta[0]*phi0[i] - beta[1]*phi1[i];
            ss += e*e;
        }
        *resid_var = ss / (double)(n-2);
    }
    return 0;
}

/* ---- Ridge Regression 2-param ----
 * beta_ridge = (X^T*X + lambda*I)^{-1} * X^T*y
 * Theorem (Hoerl & Kennard, 1970): exists lambda>0 with MSE(beta_ridge) < MSE(beta_OLS).
 */
int mi_ridge_2param(const double *y, const double *phi0, const double *phi1,
                    size_t n, double lambda, double beta[2], double *resid_var) {
    if (!y || !phi0 || !phi1 || n < 3 || lambda < 0.0) return -1;
    double s00=0,s01=0,s11=0,r0=0,r1=0;
    size_t i;
    for (i = 0; i < n; i++) {
        s00 += phi0[i]*phi0[i]; s01 += phi0[i]*phi1[i];
        s11 += phi1[i]*phi1[i];
        r0  += phi0[i]*y[i];    r1  += phi1[i]*y[i];
    }
    s00 += lambda; s11 += lambda;
    if (solve_2x2(s00,s01,s01,s11,r0,r1,&beta[0],&beta[1]) != 0) return -1;
    if (resid_var) {
        double ss = 0.0;
        for (i = 0; i < n; i++) {
            double e = y[i] - beta[0]*phi0[i] - beta[1]*phi1[i];
            ss += e*e;
        }
        *resid_var = ss / (double)(n-2);
    }
    return 0;
}

/* ---- PEM Loss for ARX ----
 * V_N = (1/N)*sum(y[k] - y_hat[k])^2
 * ARX predictor: y_hat[k] = sum(-a_j*y[k-j]) + sum(b_j*u[k-nk-j])
 */
double mi_pem_loss_arx(const double *y, const double *u, size_t N,
                       const double *a, int na, const double *b, int nb, int nk) {
    if (!y || !u || !a || !b || N < 2 || na < 0 || nb < 0 || nk < 1) return DBL_MAX;
    double loss = 0.0;
    int max_lag = na;
    if (nb + nk - 1 > max_lag) max_lag = nb + nk - 1;
    if (max_lag < 1) max_lag = 1;
    size_t count = 0;
    size_t k;
    for (k = (size_t)max_lag; k < N; k++) {
        double y_hat = 0.0;
        int j;
        for (j = 0; j < na; j++) y_hat -= a[j] * y[k-1-(size_t)j];
        for (j = 0; j < nb; j++) y_hat += b[j] * u[k-(size_t)nk-(size_t)j];
        double e = y[k] - y_hat;
        loss += e * e;
        count++;
    }
    return (count > 0) ? loss / (double)count : DBL_MAX;
}

/* ---- ARX Identification via LS ----
 * ARX(na,nb,nk): A(q)y = B(q)u[nk] + e
 * Regressors: [-y[k-1],...,-y[k-na], u[k-nk],...,u[k-nk-nb+1]]
 */
int mi_identify_arx_ls(const double *y, const double *u, size_t N,
                       int na, int nb, int nk, double *a, double *b, double *resid_var) {
    if (!y || !u || !a || !b || N < 2 || na < 0 || nb < 0 || nk < 1) return -1;
    int np = na + nb;
    if (np < 1 || np > 20 || (size_t)np > N) return -1;
    int max_lag = na;
    if (nb + nk - 1 > max_lag) max_lag = nb + nk - 1;
    if (max_lag < 1) max_lag = 1;
    size_t n_eff = N - (size_t)max_lag;
    if (n_eff < (size_t)np) return -1;
    double *X = (double *)malloc(n_eff * (size_t)np * sizeof(double));
    double *Y = (double *)malloc(n_eff * sizeof(double));
    if (!X || !Y) { free(X); free(Y); return -1; }
    size_t i; int j;
    for (i = 0; i < n_eff; i++) {
        size_t k = (size_t)max_lag + i;
        Y[i] = y[k];
        for (j = 0; j < na; j++)
            X[i*(size_t)np+(size_t)j] = -y[k-1-(size_t)j];
        for (j = 0; j < nb; j++)
            X[i*(size_t)np+(size_t)(na+j)] = u[k-(size_t)nk-(size_t)j];
    }
    double *theta = (double *)malloc((size_t)np * sizeof(double));
    int ret = mi_ols_general(X, Y, n_eff, (size_t)np, theta, resid_var);
    if (ret == 0) {
        memcpy(a, theta, (size_t)na * sizeof(double));
        memcpy(b, theta + na, (size_t)nb * sizeof(double));
    }
    free(X); free(Y); free(theta);
    return ret;
}

/* ---- FOPDT from ARX ----
 * Discretized FOPDT (ZOH): y[k] = a*y[k-1] + b*u[k-d-1]
 * a = exp(-Ts/tau), b = K*(1-a), d = round(theta/Ts).
 * Recovery: K = b/(1-a), tau = -Ts/ln(a).
 */
int mi_fopdt_from_arx(const double *y, const double *u, size_t N,
                      double Ts, int delay, MIFOPDT *fopdt, double *fit) {
    if (!y || !u || !fopdt || N < 10 || delay < 0 || Ts <= 0.0) return -1;
    double a_est, b_est, var;
    int ret = mi_identify_arx_ls(y, u, N, 1, 1, delay+1, &a_est, &b_est, &var);
    if (ret != 0 || a_est <= 0.0 || a_est >= 1.0 || b_est <= 0.0) return -1;
    fopdt->tau = -Ts / log(a_est);
    fopdt->K = b_est / (1.0 - a_est);
    fopdt->theta = (double)delay * Ts;
    if (fit) {
        double y_mean = 0.0, ss_tot = 0.0, ss_res = 0.0;
        size_t i;
        for (i = 0; i < N; i++) y_mean += y[i];
        y_mean /= (double)N;
        for (i = 0; i < N; i++) {
            double yh = (i > (size_t)delay) ?
                a_est*y[i-1] + b_est*u[i-(size_t)delay-1] : 0.0;
            ss_res += (y[i]-yh)*(y[i]-yh);
            ss_tot += (y[i]-y_mean)*(y[i]-y_mean);
        }
        *fit = (ss_tot > 1e-15) ? (1.0 - ss_res/ss_tot) : 0.0;
    }
    return 0;
}

/* ---- Industrial Preprocessing ---- */
int mi_scale_step_response(double *y, size_t n, double y0, double step_amp) {
    if (!y || n == 0 || fabs(step_amp) < 1e-15) return -1;
    size_t i;
    for (i = 0; i < n; i++) y[i] = (y[i] - y0) / step_amp;
    return 0;
}

int mi_exp_filter(const double *y_raw, size_t n, double alpha, double *y_filt) {
    if (!y_raw || !y_filt || n == 0 || alpha < 0.0 || alpha > 1.0) return -1;
    y_filt[0] = y_raw[0];
    size_t i;
    for (i = 1; i < n; i++)
        y_filt[i] = alpha * y_raw[i] + (1.0 - alpha) * y_filt[i-1];
    return 0;
}

/* ---- Bayesian LS 2-param ----
 * Prior: beta ~ N(beta0, Sigma0)
 * Posterior: beta|y ~ N(beta_post, Sigma_post)
 * Conjugate update with known sigma^2.
 */
int mi_bayesian_ls_2param(const double *y, const double *phi0, const double *phi1,
                          size_t n, double sigma2,
                          double beta_prior[2], double Sigma_prior[4],
                          double beta_post[2], double Sigma_post[4]) {
    if (!y || !phi0 || !phi1 || n < 2 || sigma2 <= 0.0) return -1;
    double s00=0,s01=0,s11=0,r0=0,r1=0;
    size_t i;
    for (i = 0; i < n; i++) {
        s00 += phi0[i]*phi0[i]/sigma2; s01 += phi0[i]*phi1[i]/sigma2;
        s11 += phi1[i]*phi1[i]/sigma2;
        r0  += phi0[i]*y[i]/sigma2;     r1  += phi1[i]*y[i]/sigma2;
    }
    /* Prior precision: Sigma0^{-1} */
    double det_prior = Sigma_prior[0]*Sigma_prior[3] - Sigma_prior[1]*Sigma_prior[2];
    if (fabs(det_prior) < 1e-15) return -1;
    double inv0_00 =  Sigma_prior[3]/det_prior;
    double inv0_01 = -Sigma_prior[1]/det_prior;
    double inv0_11 =  Sigma_prior[0]/det_prior;
    s00 += inv0_00; s01 += inv0_01; s11 += inv0_11;
    r0  += inv0_00*beta_prior[0] + inv0_01*beta_prior[1];
    r1  += inv0_01*beta_prior[0] + inv0_11*beta_prior[1];
    if (solve_2x2(s00,s01,s01,s11,r0,r1,&beta_post[0],&beta_post[1]) != 0) return -1;
    double det_post = s00*s11 - s01*s01;
    if (fabs(det_post) < 1e-15) return -1;
    Sigma_post[0] = s11/det_post; Sigma_post[1] = -s01/det_post;
    Sigma_post[2] = -s01/det_post; Sigma_post[3] = s00/det_post;
    return 0;
}

/* ---- Huber Robust Regression (IRLS) ----
 * Huber psi: rho'(e) = e (|e|<=delta), delta*sign(e) (|e|>delta).
 * Resistant to outliers (sensor spikes, data corruption).
 * L9: Critical for industrial data with sensor failures.
 */
int mi_huber_regression_2param(const double *y, const double *phi0,
                               const double *phi1, size_t n,
                               double delta, double beta[2],
                               double *resid_var, int max_iter) {
    if (!y || !phi0 || !phi1 || n < 3 || delta <= 0.0) return -1;
    if (max_iter < 1 || max_iter > 100) max_iter = 20;
    /* Initialize with OLS */
    if (mi_ols_2param(y, phi0, phi1, n, beta, resid_var) != 0) return -1;
    int iter;
    for (iter = 0; iter < max_iter; iter++) {
        double *w = (double *)malloc(n * sizeof(double));
        if (!w) return -1;
        size_t i;
        for (i = 0; i < n; i++) {
            double e = y[i] - beta[0]*phi0[i] - beta[1]*phi1[i];
            double ae = fabs(e);
            w[i] = (ae <= delta) ? 1.0 : (delta / ae);
        }
        double s00w=0,s01w=0,s11w=0,r0w=0,r1w=0;
        for (i = 0; i < n; i++) {
            s00w += w[i]*phi0[i]*phi0[i]; s01w += w[i]*phi0[i]*phi1[i];
            s11w += w[i]*phi1[i]*phi1[i];
            r0w  += w[i]*phi0[i]*y[i];     r1w  += w[i]*phi1[i]*y[i];
        }
        double bn[2];
        if (solve_2x2(s00w,s01w,s01w,s11w,r0w,r1w,&bn[0],&bn[1]) != 0) { free(w); return -1; }
        double diff = fabs(bn[0]-beta[0]) + fabs(bn[1]-beta[1]);
        beta[0] = bn[0]; beta[1] = bn[1];
        free(w);
        if (diff < 1e-8) break;
    }
    if (resid_var) {
        double ss = 0.0;
        size_t i;
        for (i = 0; i < n; i++) {
            double e = y[i] - beta[0]*phi0[i] - beta[1]*phi1[i];
            ss += e*e;
        }
        *resid_var = ss / (double)(n-2);
    }
    return 0;
}
