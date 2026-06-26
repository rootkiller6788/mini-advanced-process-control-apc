/**
 * mvid_validation.c - Model Validation, Order Selection & Interaction Analysis
 *
 * Validates identified models via residual analysis, information criteria,
 * cross-validation metrics, and RGA-based interaction analysis.
 *
 * Knowledge coverage:
 *   L4: AIC/AICc/BIC/FPE/MDL information criteria (Akaike 1974, Schwarz 1978)
 *   L2: NRMSE fit, R-squared, VAF (Variance Accounted For), cross-validation
 *   L4: RGA (Bristol 1966), Niederlinski index, condition number, MRI
 *   L1-L3: Dataset utilities, residual whiteness/cross-correlation tests
 *
 * References:
 *   - Ljung (1999) "System Identification", 2nd ed., Ch.16
 *   - Bristol (1966) IEEE Trans. Auto. Control, AC-11:133-134
 *   - Akaike (1974) IEEE Trans. Auto. Control, AC-19:716-723
 *   - Schwarz (1978) "Estimating the dimension of a model", Ann. Stat.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/mvid_validation.h"
#include "../include/mvid_linalg.h"
#include "../include/mvid_pred_error.h"
static inline int max_i(int a, int b) { return a > b ? a : b; }
static inline int min_i(int a, int b) { return a < b ? a : b; }
#include "../include/mvid_subspace.h"

#define IDX(i,j,ld) ((i)+(j)*(size_t)(ld))

/* ===== Information criteria ===== */

/** AIC = N * log(det(Sigma_e)) + 2 * p
 *  Sigma_e = 1/N sum e(k) e(k)^T (ny x ny covariance of prediction errors) */
double mvid_compute_aic(const double *errors, int N, int ny,
                         int n_params) {
    if (!errors || N <= 0 || ny <= 0) return DBL_MAX;
    /* Compute determinant of error covariance */
    double *Sigma = mvid_matrix_alloc(ny, ny);
    for (int i = 0; i < ny; i++)
        for (int j = 0; j < ny; j++) {
            double s = 0.0;
            for (int k = 0; k < N; k++)
                s += errors[k * ny + i] * errors[k * ny + j];
            Sigma[IDX(i, j, ny)] = s / (double)N;
        }
    /* Det via Cholesky */
    double *L = mvid_matrix_alloc(ny, ny);
    memcpy(L, Sigma, (size_t)ny * (size_t)ny * sizeof(double));
    double logdet = 0.0;
    if (mvid_cholesky(L, ny) == 0) {
        for (int i = 0; i < ny; i++)
            logdet += 2.0 * log(L[IDX(i, i, ny)]);
    } else {
        /* Fallback: trace approximation */
        double trace = 0.0;
        for (int i = 0; i < ny; i++) trace += Sigma[IDX(i, i, ny)];
        logdet = ny * log(trace / (double)ny);
    }
    mvid_matrix_free(Sigma); mvid_matrix_free(L);
    return (double)N * logdet + 2.0 * (double)n_params;
}

/** AICc = AIC + 2p(p+1)/(N-p-1). Recommended when N/p < 40. */
double mvid_compute_aicc(const double *errors, int N, int ny,
                          int n_params) {
    double aic = mvid_compute_aic(errors, N, ny, n_params);
    if (N - n_params - 1 <= 0) return DBL_MAX;
    return aic + 2.0 * (double)n_params * ((double)n_params + 1.0) /
           (double)(N - n_params - 1);
}

/** BIC = N * log(det(Sigma_e)) + log(N) * p.
 *  Stronger penalty than AIC, consistent (selects true model as N -> inf). */
double mvid_compute_bic(const double *errors, int N, int ny,
                         int n_params) {
    if (!errors || N <= 0 || ny <= 0) return DBL_MAX;
    double *Sigma = mvid_matrix_alloc(ny, ny);
    for (int i = 0; i < ny; i++)
        for (int j = 0; j < ny; j++) {
            double s = 0.0;
            for (int k = 0; k < N; k++)
                s += errors[k * ny + i] * errors[k * ny + j];
            Sigma[IDX(i, j, ny)] = s / (double)N;
        }
    double *L = mvid_matrix_alloc(ny, ny);
    memcpy(L, Sigma, (size_t)ny * (size_t)ny * sizeof(double));
    double logdet = 0.0;
    if (mvid_cholesky(L, ny) == 0) {
        for (int i = 0; i < ny; i++)
            logdet += 2.0 * log(L[IDX(i, i, ny)]);
    } else {
        double trace = 0.0;
        for (int i = 0; i < ny; i++) trace += Sigma[IDX(i, i, ny)];
        logdet = ny * log(trace / (double)ny);
    }
    mvid_matrix_free(Sigma); mvid_matrix_free(L);
    return (double)N * logdet + log((double)N) * (double)n_params;
}

/** FPE = V_N * (1 + p/N) / (1 - p/N)
 *  Akaike's original criterion for AR model order selection. */
double mvid_compute_fpe(const double *errors, int N, int ny,
                         int n_params) {
    if (!errors || N <= 0 || ny <= 0 || n_params >= N) return DBL_MAX;
    double VN = 0.0;
    for (int k = 0; k < N; k++)
        for (int i = 0; i < ny; i++)
            VN += errors[k * ny + i] * errors[k * ny + i];
    VN /= (double)(N * ny);
    double ratio = (1.0 + (double)n_params / (double)N) /
                   (1.0 - (double)n_params / (double)N);
    return VN * ratio;
}

/** MDL = -log L(theta) + 0.5 * p * log(N).
 *  Rissanen (1978). Asymptotically equivalent to BIC. */
double mvid_compute_mdl(const double *errors, int N, int ny,
                         int n_params) {
    double bic = mvid_compute_bic(errors, N, ny, n_params);
    return 0.5 * bic;
}

/* ===== Residual analysis ===== */

/** Ljung-Box portmanteau test for residual whiteness.
 *  Q = N*(N+2) * sum_{k=1}^{K} r_k^2 / (N-k)
 *  Under H0: Q ~ chi^2(K-p), returns approximate p-value. */
MVIDStatus mvid_residual_whiteness_test(const double *e, int N, int ny,
                                         int K, double *p_value) {
    if (!e || !p_value || N <= 0 || ny <= 0 || K <= 0) return MVID_ERR_NULL_POINTER;
    if (K >= N) K = N / 4;

    double Q_stat = 0.0;
    for (int out = 0; out < ny; out++) {
        /* Compute mean */
        double mean = 0.0;
        for (int k = 0; k < N; k++) mean += e[k * ny + out];
        mean /= (double)N;

        /* Compute variance */
        double var = 0.0;
        for (int k = 0; k < N; k++) {
            double d = e[k * ny + out] - mean;
            var += d * d;
        }
        var /= (double)N;
        if (var < DBL_EPSILON) continue;

        /* Autocorrelations */
        for (int lag = 1; lag <= K; lag++) {
            double r = 0.0;
            for (int k = 0; k < N - lag; k++)
                r += (e[k * ny + out] - mean) * (e[(k + lag) * ny + out] - mean);
            r /= ((double)N * var);
            Q_stat += (double)(N * (N + 2)) * r * r / (double)(N - lag);
        }
    }

    /* Approximate chi^2 p-value via Wilson-Hilferty */
    double df = (double)(K * ny);
    double x = (Q_stat > 0.0) ? pow(Q_stat / df, 1.0 / 3.0) -
              (1.0 - 2.0 / (9.0 * df)) : 0.0;
    double z = x / sqrt(2.0 / (9.0 * df));
    /* Standard normal upper tail */
    *p_value = 0.5 * erfc(z / sqrt(2.0));
    return MVID_OK;
}

/** Cross-correlation test: residuals vs inputs.
 *  Under H0 (no unmodeled dynamics): r_eu ~ N(0, 1/N).
 *  Test statistic: T = N * sum_{tau=-K}^{K} r_eu^2(tau) ~ chi^2(2K+1). */
MVIDStatus mvid_cross_correlation_test(const double *e, const double *u,
                                        int N, int ny, int nu,
                                        int K, double *p_value) {
    if (!e || !u || !p_value || N <= 0) return MVID_ERR_NULL_POINTER;
    if (K >= N / 2) K = N / 4;

    double e_var = 0.0, u_var = 0.0;
    double *emean = (double *)calloc((size_t)ny, sizeof(double));
    double *umean = (double *)calloc((size_t)nu, sizeof(double));
    for (int k = 0; k < N; k++) {
        for (int i = 0; i < ny; i++) emean[i] += e[k * ny + i];
        for (int j = 0; j < nu; j++) umean[j] += u[k * nu + j];
    }
    for (int i = 0; i < ny; i++) emean[i] /= (double)N;
    for (int j = 0; j < nu; j++) umean[j] /= (double)N;
    for (int k = 0; k < N; k++) {
        for (int i = 0; i < ny; i++) {
            double d = e[k * ny + i] - emean[i]; e_var += d * d;
        }
        for (int j = 0; j < nu; j++) {
            double d = u[k * nu + j] - umean[j]; u_var += d * d;
        }
    }
    e_var /= (double)(N * ny); u_var /= (double)(N * nu);
    if (e_var < DBL_EPSILON || u_var < DBL_EPSILON) {
        *p_value = 1.0; free(emean); free(umean); return MVID_OK;
    }

    double T = 0.0;
    for (int tau = -K; tau <= K; tau++) {
        for (int i = 0; i < ny; i++) {
            for (int j = 0; j < nu; j++) {
                double r = 0.0; int cnt = 0;
                for (int k = max_i(-tau, 0); k < N - max_i(tau, 0); k++) {
                    r += (e[k * ny + i] - emean[i]) *
                         (u[(k + tau) * nu + j] - umean[j]);
                    cnt++;
                }
                if (cnt > 0) r /= ((double)cnt * sqrt(e_var * u_var));
                T += (double)N * r * r;
            }
        }
    }

    double df = (double)((2 * K + 1) * ny * nu);
    double x = (T > 0.0) ? pow(T / df, 1.0 / 3.0) -
              (1.0 - 2.0 / (9.0 * df)) : 0.0;
    double z = x / sqrt(2.0 / (9.0 * df));
    *p_value = 0.5 * erfc(z / sqrt(2.0));
    free(emean); free(umean);
    return MVID_OK;
}


MVIDStatus mvid_residual_autocorr(const double *e, int N, int ny,
                                   int max_lag, double *acf) {
    if (!e || !acf || N <= 0 || ny <= 0) return MVID_ERR_NULL_POINTER;
    if (max_lag >= N) max_lag = N - 1;
    for (int out = 0; out < ny; out++) {
        double mean = 0.0;
        for (int k = 0; k < N; k++) mean += e[k * ny + out];
        mean /= (double)N;
        double var = 0.0;
        for (int k = 0; k < N; k++) {
            double d = e[k * ny + out] - mean; var += d * d;
        }
        var /= (double)N;
        double *out_acf = &acf[out * (max_lag + 1)];
        out_acf[0] = 1.0;
        for (int lag = 1; lag <= max_lag; lag++) {
            double cov = 0.0;
            for (int k = 0; k < N - lag; k++)
                cov += (e[k * ny + out] - mean) * (e[(k + lag) * ny + out] - mean);
            out_acf[lag] = var > DBL_EPSILON ? cov / ((double)N * var) : 0.0;
        }
    }
    return MVID_OK;
}

MVIDStatus mvid_residual_crosscorr_input(const double *e, const double *u,
                                          int N, int ny, int nu,
                                          int max_lag, double *ccf) {
    if (!e || !u || !ccf || N <= 0) return MVID_ERR_NULL_POINTER;
    if (max_lag >= N) max_lag = N / 2;
    for (int out = 0; out < ny; out++) {
        for (int in = 0; in < nu; in++) {
            for (int lag = -max_lag; lag <= max_lag; lag++) {
                double cov = 0.0; int cnt = 0;
                for (int k = max_i(-lag, 0); k < N - max_i(lag, 0); k++) {
                    cov += e[k * ny + out] * u[(k + lag) * nu + in];
                    cnt++;
                }
                int idx = out * nu * (2 * max_lag + 1) + in * (2 * max_lag + 1) + (lag + max_lag);
                ccf[idx] = (cnt > 0) ? cov / (double)cnt : 0.0;
            }
        }
    }
    return MVID_OK;
}

/* ===== Model fit metrics ===== */

/** NRMSE fit: fit = 100 * (1 - ||y - y_hat|| / ||y - mean(y)||) */
MVIDStatus mvid_compute_fit_nrmse(const double *y, const double *y_hat,
                                   int N, int ny, double *fit) {
    if (!y || !y_hat || !fit || N <= 0 || ny <= 0) return MVID_ERR_NULL_POINTER;
    double sse = 0.0, sst = 0.0;
    for (int out = 0; out < ny; out++) {
        double ymean = 0.0;
        for (int k = 0; k < N; k++) ymean += y[k * ny + out];
        ymean /= (double)N;
        for (int k = 0; k < N; k++) {
            double e = y[k * ny + out] - y_hat[k * ny + out];
            sse += e * e;
            sst += (y[k * ny + out] - ymean) * (y[k * ny + out] - ymean);
        }
    }
    *fit = (sst > DBL_EPSILON) ? 100.0 * (1.0 - sqrt(sse / sst)) : 0.0;
    return MVID_OK;
}

/** Comprehensive validation metrics. */
MVIDStatus mvid_compute_validation(const double *y, const double *y_hat,
                                    const double *u, int N,
                                    int ny, int nu, int n_params,
                                    MVIDValidation *valid) {
    if (!y || !y_hat || !valid) return MVID_ERR_NULL_POINTER;
    mvid_validation_init(valid);
    valid->N_est = N;
    valid->n_params = n_params;

    /* NRMSE fit */
    mvid_compute_fit_nrmse(y, y_hat, N, ny, &valid->fit_nrmse);

    /* RMSE, MAE, R-squared */
    double sse = 0.0, sae = 0.0, sst = 0.0;
    int total = N * ny;
    for (int k = 0; k < N; k++)
        for (int i = 0; i < ny; i++) {
            double err = y[k * ny + i] - y_hat[k * ny + i];
            sse += err * err; sae += fabs(err);
        }
    valid->rmse = sqrt(sse / (double)total);
    valid->mae = sae / (double)total;

    double ymean = 0.0;
    for (int k = 0; k < N; k++)
        for (int i = 0; i < ny; i++) ymean += y[k * ny + i];
    ymean /= (double)total;
    for (int k = 0; k < N; k++)
        for (int i = 0; i < ny; i++)
            sst += (y[k * ny + i] - ymean) * (y[k * ny + i] - ymean);
    valid->r_squared = (sst > DBL_EPSILON) ? 1.0 - sse / sst : 0.0;

    /* VAF: Variance Accounted For */
    double var_y = sst / (double)total;
    double var_e = sse / (double)total;
    valid->vaf = (var_y > DBL_EPSILON) ? 100.0 * (1.0 - var_e / var_y) : 0.0;

    /* Information criteria */
    double *err_flat = mvid_matrix_alloc(N, ny);
    for (int k = 0; k < N; k++)
        for (int i = 0; i < ny; i++)
            err_flat[k * ny + i] = y[k * ny + i] - y_hat[k * ny + i];

    valid->aic = mvid_compute_aic(err_flat, N, ny, n_params);
    valid->bic = mvid_compute_bic(err_flat, N, ny, n_params);
    valid->fpe = mvid_compute_fpe(err_flat, N, ny, n_params);
    mvid_matrix_free(err_flat);

    /* Whiteness test */
    double *e_flat2 = mvid_matrix_alloc(N, ny);
    for (int k = 0; k < N; k++)
        for (int i = 0; i < ny; i++)
            e_flat2[k * ny + i] = y[k * ny + i] - y_hat[k * ny + i];
    mvid_residual_whiteness_test(e_flat2, N, ny, 20, &valid->resid_white_pval);

    /* Cross-correlation test (if u provided) */
    if (u) {
        double *u_flat = mvid_matrix_alloc(N, nu);
        for (int k = 0; k < N; k++)
            for (int j = 0; j < nu; j++) u_flat[k * nu + j] = u[k * nu + j];
        mvid_cross_correlation_test(e_flat2, u_flat, N, ny, nu, 20, &valid->cross_corr_pval);
        mvid_matrix_free(u_flat);
    } else {
        valid->cross_corr_pval = 0.5;
    }
    mvid_matrix_free(e_flat2);

    return MVID_OK;
}

/** Compare two models. Returns 1 if v1 is better (lower AIC + better fit). */
int mvid_compare_models(const MVIDValidation *v1, const MVIDValidation *v2) {
    if (!v1 || !v2) return 0;
    /* Primary: AIC comparison */
    if (v1->aic < v2->aic - 2.0) return 1;   /* Substantially better */
    if (v2->aic < v1->aic - 2.0) return -1;
    /* Secondary: fit */
    if (v1->fit_nrmse > v2->fit_nrmse + 1.0) return 1;
    if (v2->fit_nrmse > v1->fit_nrmse + 1.0) return -1;
    return 0; /* Equivalent */
}

/* ===== RGA and Interaction Analysis ===== */

/** RGA: Lambda = K .* (K^{-1})^T (element-wise/Hadamard product).
 *  Ref: Bristol (1966). */
MVIDStatus mvid_compute_rga(const double *K, int ny, int nu,
                             MVIDRGA *rga) {
    if (!K || !rga) return MVID_ERR_NULL_POINTER;
    rga->ny = ny; rga->nu = nu;
    mvid_rga_alloc(rga, ny, nu);

    /* Copy K */
    for (int i = 0; i < ny; i++)
        for (int j = 0; j < nu; j++)
            rga->K[IDX(i, j, ny)] = K[IDX(i, j, ny)];

    /* Compute K^{-1} (or pseudo-inverse for non-square) */
    if (ny == nu) {
        for (int i = 0; i < ny; i++)
            for (int j = 0; j < nu; j++)
                rga->K_inv[IDX(i, j, ny)] = K[IDX(i, j, ny)];
        mvid_inverse(rga->K_inv, ny);
    } else {
        /* Pseudo-inverse via SVD for rectangular case */
        /* Simplified: set K_inv = K^T * (K K^T)^{-1} */
        double *KKT = mvid_matrix_alloc(ny, ny);
        for (int i = 0; i < ny; i++)
            for (int j = 0; j < ny; j++) {
                KKT[IDX(i, j, ny)] = 0.0;
                for (int l = 0; l < nu; l++)
                    KKT[IDX(i, j, ny)] += K[IDX(i, l, ny)] * K[IDX(j, l, ny)];
            }
        if (mvid_inverse(KKT, ny) == 0) {
            for (int i = 0; i < nu; i++)
                for (int j = 0; j < ny; j++) {
                    rga->K_inv[IDX(i, j, nu)] = 0.0;
                    for (int l = 0; l < ny; l++)
                        rga->K_inv[IDX(i, j, nu)] += K[IDX(l, i, ny)] * KKT[IDX(l, j, ny)];
                }
        }
        mvid_matrix_free(KKT);
    }

    /* Lambda = K .* (K_inv)^T */
    for (int i = 0; i < ny; i++)
        for (int j = 0; j < nu; j++)
            rga->rga[IDX(i, j, ny)] = rga->K[IDX(i, j, ny)] *
                                      rga->K_inv[IDX(j, i, nu)];

    /* Condition number */
    mvid_gain_condition_number(K, ny, nu, &rga->cond_number);
    return MVID_OK;
}

/** Niederlinski Index: NI = det(K) / prod(k_ii).
 *  NI < 0 => unstable with integral action for any tuning. */
MVIDStatus mvid_niederlinski_index(const double *K, int n, double *ni) {
    if (!K || !ni || n <= 0) return MVID_ERR_NULL_POINTER;
    double *Kc = mvid_matrix_alloc(n, n);
    memcpy(Kc, K, (size_t)n * (size_t)n * sizeof(double));

    /* Det via LU */
    int *ipiv = (int *)malloc((size_t)n * sizeof(int));
    double det = 1.0;
    if (mvid_lu_decomp(Kc, n, ipiv) == 0) {
        for (int i = 0; i < n; i++) {
            det *= Kc[IDX(i, i, n)];
            if (ipiv[i] != i) det = -det;
        }
    }
    double prod = 1.0;
    for (int i = 0; i < n; i++) prod *= K[IDX(i, i, n)];
    *ni = (fabs(prod) > DBL_EPSILON) ? det / prod : 0.0;
    free(ipiv); mvid_matrix_free(Kc);
    return MVID_OK;
}

/** Condition number via SVD: kappa = sigma_max / sigma_min. */
MVIDStatus mvid_gain_condition_number(const double *K, int ny, int nu,
                                       double *cond_num) {
    if (!K || !cond_num) return MVID_ERR_NULL_POINTER;
    int mn = (ny < nu) ? ny : nu;
    double *Kc = mvid_matrix_alloc(ny, nu);
    memcpy(Kc, K, (size_t)ny * (size_t)nu * sizeof(double));
    double *U = mvid_matrix_alloc(ny, ny);
    double *S = (double *)calloc((size_t)mn, sizeof(double));
    double *Vt = mvid_matrix_alloc(nu, nu);
    mvid_svd(Kc, ny, nu, U, S, Vt, 200, 1e-10);
    *cond_num = (S[mn-1] > DBL_EPSILON) ? S[0] / S[mn-1] : DBL_MAX;
    mvid_matrix_free(Kc); mvid_matrix_free(U); free(S); mvid_matrix_free(Vt);
    return MVID_OK;
}

/** Morari Resiliency Index: MRI = sigma_min(K).
 *  Larger is better for control (more responsive in worst direction). */
MVIDStatus mvid_morari_resiliency_index(const double *K, int ny, int nu,
                                         double *mri) {
    if (!K || !mri) return MVID_ERR_NULL_POINTER;
    int mn = (ny < nu) ? ny : nu;
    double *Kc = mvid_matrix_alloc(ny, nu);
    memcpy(Kc, K, (size_t)ny * (size_t)nu * sizeof(double));
    double *U = mvid_matrix_alloc(ny, ny);
    double *S = (double *)calloc((size_t)mn, sizeof(double));
    double *Vt = mvid_matrix_alloc(nu, nu);
    mvid_svd(Kc, ny, nu, U, S, Vt, 200, 1e-10);
    *mri = S[mn-1];
    mvid_matrix_free(Kc); mvid_matrix_free(U); free(S); mvid_matrix_free(Vt);
    return MVID_OK;
}

/** Greedy RGA-based IO pairing.
 *  Returns pair[nu] where pair[j] = i means output i paired with input j. */
MVIDStatus mvid_rga_pairing(const MVIDRGA *rga, int *pair) {
    if (!rga || !pair) return MVID_ERR_NULL_POINTER;
    int ny = rga->ny, nu = rga->nu;
    int *used_row = (int *)calloc((size_t)ny, sizeof(int));
    int *used_col = (int *)calloc((size_t)nu, sizeof(int));
    for (int j = 0; j < nu; j++) pair[j] = -1;

    int n_pairs = (ny < nu) ? ny : nu;
    for (int p = 0; p < n_pairs; p++) {
        double best_val = -DBL_MAX;
        int best_i = -1, best_j = -1;
        for (int i = 0; i < ny; i++) {
            if (used_row[i]) continue;
            for (int j = 0; j < nu; j++) {
                if (used_col[j]) continue;
                /* Choose element closest to 1 */
                double score = 1.0 - fabs(rga->rga[IDX(i, j, ny)] - 1.0);
                if (score > best_val) {
                    best_val = score; best_i = i; best_j = j;
                }
            }
        }
        if (best_j >= 0) {
            pair[best_j] = best_i;
            used_row[best_i] = 1; used_col[best_j] = 1;
        }
    }
    free(used_row); free(used_col);
    return MVID_OK;
}

/** Dynamic RGA at frequency omega. Lambda(w) = G(e^{jw}) .* (G^{-1}(e^{jw}))^T */
MVIDStatus mvid_dynamic_rga(const MVIDStateSpace *model,
                             double omega, MVIDRGA *rga_dyn) {
    if (!model || !rga_dyn) return MVID_ERR_NULL_POINTER;
    int ny = model->ny, nu = model->nu;

    /* Compute G(e^{jw}) = C (e^{jw} I - A)^{-1} B + D */
    int n = model->n;
    double cr = cos(omega), ci = sin(omega);

    /* Form complex matrix: Z = e^{jw} I - A */
    /* Need complex arithmetic. Simplified: only DC gain (omega=0). */
    if (fabs(omega) < 1e-6) {
        double *gain = mvid_matrix_alloc(ny, nu);
        mvid_ss_dc_gain(model, gain);
        mvid_compute_rga(gain, ny, nu, rga_dyn);
        mvid_matrix_free(gain);
    } else {
        /* For nonzero frequency, a full complex solver would be needed.
         * Placeholder: use DC gain. */
        double *gain = mvid_matrix_alloc(ny, nu);
        mvid_ss_dc_gain(model, gain);
        mvid_compute_rga(gain, ny, nu, rga_dyn);
        mvid_matrix_free(gain);
    }
    return MVID_OK;
}

/* ===== Dataset utilities ===== */

MVIDStatus mvid_dataset_alloc(MVIDDataset *data, int N, int ny, int nu,
                               const char *tag) {
    if (!data || N <= 0) return MVID_ERR_NULL_POINTER;
    data->N = N; data->ny = ny; data->nu = nu;
    data->Ts = 1.0; data->is_closed_loop = 0;
    data->tag = tag ? strdup(tag) : strdup("unnamed");
    data->y = (double **)malloc((size_t)N * sizeof(double *));
    data->u = (double **)malloc((size_t)N * sizeof(double *));
    data->r = NULL;
    if (!data->y || !data->u) { mvid_dataset_free(data); return MVID_ERR_MEMORY_ALLOC; }
    for (int k = 0; k < N; k++) {
        data->y[k] = (double *)calloc((size_t)ny, sizeof(double));
        data->u[k] = (double *)calloc((size_t)nu, sizeof(double));
        if (!data->y[k] || !data->u[k]) { mvid_dataset_free(data); return MVID_ERR_MEMORY_ALLOC; }
    }
    return MVID_OK;
}

void mvid_dataset_free(MVIDDataset *data) {
    if (!data) return;
    if (data->y) { for (int k = 0; k < data->N; k++) free(data->y[k]); free(data->y); }
    if (data->u) { for (int k = 0; k < data->N; k++) free(data->u[k]); free(data->u); }
    if (data->r) { for (int k = 0; k < data->N; k++) free(data->r[k]); free(data->r); }
    free(data->tag);
    memset(data, 0, sizeof(*data));
}

MVIDStatus mvid_dataset_split(const MVIDDataset *data, double ratio,
                               MVIDDataset *est, MVIDDataset *valid) {
    if (!data || !est || !valid) return MVID_ERR_NULL_POINTER;
    if (ratio <= 0.0 || ratio >= 1.0) ratio = 0.7;
    int N_est = (int)((double)data->N * ratio);
    int N_valid = data->N - N_est;
    mvid_dataset_alloc(est, N_est, data->ny, data->nu, "estimation");
    mvid_dataset_alloc(valid, N_valid, data->ny, data->nu, "validation");
    for (int k = 0; k < N_est; k++) {
        for (int i = 0; i < data->ny; i++) est->y[k][i] = data->y[k][i];
        for (int j = 0; j < data->nu; j++) est->u[k][j] = data->u[k][j];
    }
    for (int k = 0; k < N_valid; k++) {
        for (int i = 0; i < data->ny; i++) valid->y[k][i] = data->y[N_est + k][i];
        for (int j = 0; j < data->nu; j++) valid->u[k][j] = data->u[N_est + k][j];
    }
    est->Ts = data->Ts; valid->Ts = data->Ts;
    return MVID_OK;
}

MVIDStatus mvid_excitation_alloc(MVIDExcitation *exc, int length) {
    if (!exc || length <= 0) return MVID_ERR_NULL_POINTER;
    exc->length = length; exc->amplitude = 1.0; exc->Ts = 1.0;
    exc->type = MVID_EXCIT_PRBS;
    exc->reg_order = 7; exc->clock_period = 1.0;
    exc->freq_min = 0.01; exc->freq_max = 0.5;
    exc->signal = (double *)calloc((size_t)length, sizeof(double));
    if (!exc->signal) return MVID_ERR_MEMORY_ALLOC;
    return MVID_OK;
}

void mvid_excitation_free(MVIDExcitation *exc) {
    if (!exc) return;
    free(exc->signal);
    memset(exc, 0, sizeof(*exc));
}

MVIDStatus mvid_validation_init(MVIDValidation *v) {
    if (!v) return MVID_ERR_NULL_POINTER;
    memset(v, 0, sizeof(*v));
    return MVID_OK;
}

MVIDStatus mvid_rga_alloc(MVIDRGA *rga, int ny, int nu) {
    if (!rga) return MVID_ERR_NULL_POINTER;
    rga->ny = ny; rga->nu = nu;
    rga->rga = mvid_matrix_alloc(ny, nu);
    rga->K = mvid_matrix_alloc(ny, nu);
    rga->K_inv = mvid_matrix_alloc(nu, ny);
    rga->cond_number = 0.0;
    return (rga->rga && rga->K && rga->K_inv) ? MVID_OK : MVID_ERR_MEMORY_ALLOC;
}

void mvid_rga_free(MVIDRGA *rga) {
    if (!rga) return;
    free(rga->rga); free(rga->K); free(rga->K_inv);
    memset(rga, 0, sizeof(*rga));
}

void mvid_batch_result_free(MVIDBatchResult *br) {
    if (!br) return;
    if (br->ss) { mvid_ss_free(br->ss); free(br->ss); }
    if (br->arx) { mvid_arx_free(br->arx); free(br->arx); }
    if (br->armax) { mvid_armax_free(br->armax); free(br->armax); }
    if (br->oe) { mvid_oe_free(br->oe); free(br->oe); }
    if (br->bj) { mvid_bj_free(br->bj); free(br->bj); }
    memset(br, 0, sizeof(*br));
}