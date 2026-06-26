/**
 * dmc_identification.c - System Identification for DMC Model Building
 *
 * Step testing is the cornerstone of DMC model identification. A step
 * change is applied to the manipulated variable and the resulting output
 * response is recorded to build the step response model.
 *
 * Knowledge:
 *   L1: Step test - fundamental experiment for DMC
 *   L2: Open-loop identification; convolution model estimation
 *   L3: PRBS excitation design for persistent excitation
 *   L4: Persistence of excitation and identifiability conditions
 *   L5: Least-squares, IV, PEM identification methods
 *   L6: Model order selection (AIC, cross-validation)
 *
 * Ref: Ljung, "System Identification: Theory for the User", 2nd ed, 1999.
 *      Cutler & Ramaker, "Dynamic Matrix Control", 1979.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/dmc_model.h"
#include "../include/dmc_identification.h"

/* ====================================================================
 * L5: PRBS (Pseudo-Random Binary Sequence) signal generation.
 *
 * PRBS is generated using a linear feedback shift register (LFSR).
 * A maximal-length PRBS of period 2^n - 1 has desirable properties:
 *   1. Flat power spectrum (approximates white noise in band)
 *   2. Persistently exciting of all orders up to period
 *   3. Simple to generate
 *
 * The LFSR uses a primitive polynomial. For register_bits = 7:
 *   polynomial: x^7 + x^6 + 1  (taps at bits 7 and 6)
 *
 * Reference: Davies, "System Identification for Self-Adaptive Control", 1970.
 * ==================================================================== */
DMCStatus dmc_prbs_generate(int *sequence, int length, int register_bits, int seed)
{
    if (!sequence || length <= 0 || register_bits < 3 || register_bits > 16)
        return DMC_ERR_INVALID_CONFIG;

    unsigned int reg = (unsigned int)(seed & ((1u << register_bits) - 1));
    if (reg == 0) reg = 1;

    /* Primitive polynomial taps for various register lengths.
     * Format: tap positions (1-indexed from MSB).
     * 3: x^3 + x^2 + 1       -> taps [3,2]
     * 4: x^4 + x^3 + 1       -> taps [4,3]
     * 5: x^5 + x^3 + 1       -> taps [5,3]
     * 6: x^6 + x^5 + 1       -> taps [6,5]
     * 7: x^7 + x^6 + 1       -> taps [7,6]
     * 8: x^8 + x^6 + x^5 + x^4 + 1 -> taps [8,6,5,4]
     * 9: x^9 + x^5 + 1       -> taps [9,5]
     * 10: x^10 + x^7 + 1     -> taps [10,7]
     */
    int taps[16] = {0};
    switch (register_bits) {
        case 3:  taps[2] = 1; taps[1] = 1; break;
        case 4:  taps[3] = 1; taps[2] = 1; break;
        case 5:  taps[4] = 1; taps[2] = 1; break;
        case 6:  taps[5] = 1; taps[4] = 1; break;
        case 7:  taps[6] = 1; taps[5] = 1; break;
        case 8:  taps[7] = 1; taps[5] = 1; taps[4] = 1; taps[3] = 1; break;
        case 9:  taps[8] = 1; taps[4] = 1; break;
        case 10: taps[9] = 1; taps[6] = 1; break;
        default:
            taps[register_bits - 1] = 1;
            taps[register_bits - 2] = 1;
            break;
    }

    for (int k = 0; k < length; k++) {
        /* Output is the MSB */
        sequence[k] = (reg >> (register_bits - 1)) & 1;

        /* Compute feedback bit (XOR of tap positions) */
        unsigned int feedback = 0;
        for (int i = 0; i < register_bits; i++) {
            if (taps[i]) feedback ^= (reg >> i) & 1;
        }

        /* Shift left and insert feedback */
        reg = ((reg << 1) | feedback) & ((1u << register_bits) - 1);
    }

    return DMC_OK;
}

/* ====================================================================
 * L5: Step test design.
 *
 * Designs a sequence of step changes for model identification.
 *
 * Best practices (Cutler & Ramaker; Seborg et al.):
 *   1. Start from steady state
 *   2. Apply step of sufficient magnitude (>= 5% of range)
 *   3. Wait for process to reach ~95-98% of new steady state
 *   4. Multiple steps in alternating directions for MIMO
 *   5. Avoid violation of process constraints
 *
 * The designed profile alternates step directions to ensure
 * identifiability and reduce process drift.
 * ==================================================================== */
DMCStatus dmc_step_test_design(double *u_profile, double *t_points, int n_steps,
                                double u_min, double u_max, double t_total,
                                double step_min_duration)
{
    if (!u_profile || !t_points || n_steps <= 0 || t_total <= 0.0 || step_min_duration <= 0.0)
        return DMC_ERR_INVALID_CONFIG;

    double range = u_max - u_min;
    if (range <= 0.0) return DMC_ERR_INVALID_CONFIG;

    /* Design a sequence with alternating steps */
    double step_size = 0.3 * range;
    double u_current = u_min + 0.5 * range;

    /* First step: go up */
    for (int i = 0; i < n_steps; i++) {
        double t = t_total * (double)i / (double)(n_steps - 1);
        t_points[i] = t;

        if (i == 0) {
            u_profile[i] = u_current;
        } else {
            /* Alternate step direction */
            if (i % 2 == 1) {
                u_current += step_size;
                if (u_current > u_max - step_size * 0.5) u_current = u_max - step_size * 0.5;
            } else {
                u_current -= step_size;
                if (u_current < u_min + step_size * 0.5) u_current = u_min + step_size * 0.5;
            }
            u_profile[i] = u_current;
        }
    }

    return DMC_OK;
}

/* ====================================================================
 * L5: FIR model identification using least-squares.
 *
 * The FIR model is:
 *   y(k) = sum_{j=0}^{N-1} h_j * u(k-j) + e(k)
 *
 * Given input-output data {u(k), y(k)}, k=0..n-1, the problem is:
 *   Y = U * h + e
 *
 * where U is a Toeplitz matrix of input data:
 *   U(i,j) = u(i-j)   for i >= j
 *
 * LS solution: h = (U^T U)^{-1} U^T Y.
 *
 * For persistent excitation of order >= N, U^T U is invertible.
 * ==================================================================== */
DMCStatus dmc_fir_identify_ls(const double *u, const double *y, int n_samples,
                               double *h, int h_len)
{
    if (!u || !y || !h || n_samples < h_len + 5 || h_len <= 0)
        return DMC_ERR_INVALID_CONFIG;

    /* Number of equations: n_samples - h_len */
    int n_eq = n_samples - h_len;

    /* Build Toeplitz matrix U and solve via normal equations */
    double *UTU = (double *)calloc((size_t)(h_len * h_len), sizeof(double));
    double *UTY = (double *)calloc((size_t)h_len, sizeof(double));
    if (!UTU || !UTY) { free(UTU); free(UTY); return DMC_ERR_NULL_POINTER; }

    for (int i = 0; i < n_eq; i++) {
        double yi = y[i + h_len];
        for (int j = 0; j < h_len; j++) {
            UTU[j * h_len + j] += u[i + h_len - j] * u[i + h_len - j];
            for (int k = j + 1; k < h_len; k++) {
                double prod = u[i + h_len - j] * u[i + h_len - k];
                UTU[j * h_len + k] += prod;
                UTU[k * h_len + j] += prod;
            }
            UTY[j] += u[i + h_len - j] * yi;
        }
    }

    /* Solve UTU * h = UTY using Cholesky */
    double *L = (double *)calloc((size_t)(h_len * h_len), sizeof(double));
    if (!L) { free(UTU); free(UTY); return DMC_ERR_NULL_POINTER; }

    DMCStatus st = DMC_OK;
    for (int j = 0; j < h_len; j++) {
        double sd = UTU[j * h_len + j];
        for (int k = 0; k < j; k++) sd -= L[j * h_len + k] * L[j * h_len + k];
        if (sd <= 1e-14) { st = DMC_ERR_SINGULAR_MATRIX; sd = 1e-6; }
        L[j * h_len + j] = sqrt(sd);
        for (int i = j + 1; i < h_len; i++) {
            double so = UTU[i * h_len + j];
            for (int k = 0; k < j; k++) so -= L[i * h_len + k] * L[j * h_len + k];
            L[i * h_len + j] = so / L[j * h_len + j];
        }
    }

    /* Forward/backward substitution */
    double *z = (double *)calloc((size_t)h_len, sizeof(double));
    for (int i = 0; i < h_len; i++) {
        double s = UTY[i];
        for (int j = 0; j < i; j++) s -= L[i * h_len + j] * z[j];
        z[i] = s / L[i * h_len + i];
    }
    for (int i = h_len - 1; i >= 0; i--) {
        double s = z[i];
        for (int j = i + 1; j < h_len; j++) s -= L[j * h_len + i] * h[j];
        h[i] = s / L[i * h_len + i];
    }

    free(UTU); free(UTY); free(L); free(z);
    return st;
}

/* ====================================================================
 * L5: ARX model identification.
 *
 * ARX model: A(q) y(k) = B(q) u(k-nk) + e(k)
 *   A(q) = 1 + a_1 q^{-1} + ... + a_na q^{-na}
 *   B(q) = b_0 + b_1 q^{-1} + ... + b_nb q^{-nb}
 *
 * The regression form:
 *   y(k) = -sum_{i=1}^{na} a_i y(k-i) + sum_{j=0}^{nb} b_j u(k-nk-j) + e(k)
 *        = phi(k)^T * theta + e(k)
 *
 * where theta = [a_1, ..., a_na, b_0, ..., b_nb]^T.
 *
 * LS solution: theta = (sum phi*phi^T)^{-1} (sum phi*y).
 *
 * Ref: Ljung, "System Identification", 1999, Ch.10.
 * ==================================================================== */
DMCStatus dmc_arx_identify_ls(const double *u, const double *y, int n_samples,
                               double *A, int na, double *B, int nb, int nk)
{
    if (!u || !y || !A || !B || n_samples <= na + nb + nk + 5 || na < 0 || nb < 0)
        return DMC_ERR_INVALID_CONFIG;

    int n_theta = na + nb + 1;
    int n_eq = n_samples - na - nb - nk;
    if (n_eq < n_theta) return DMC_ERR_DIMENSION_MISMATCH;

    double *PhiTPhi = (double *)calloc((size_t)(n_theta * n_theta), sizeof(double));
    double *PhiTY   = (double *)calloc((size_t)n_theta, sizeof(double));
    if (!PhiTPhi || !PhiTY) { free(PhiTPhi); free(PhiTY); return DMC_ERR_NULL_POINTER; }

    for (int k = na + nb + nk; k < n_samples; k++) {
        double reg[n_theta];
        int idx = 0;

        /* -y(k-1), -y(k-2), ..., -y(k-na) */
        for (int i = 1; i <= na; i++) reg[idx++] = -y[k - i];

        /* u(k-nk), u(k-nk-1), ..., u(k-nk-nb) */
        for (int j = 0; j <= nb; j++) reg[idx++] = u[k - nk - j];

        for (int i = 0; i < n_theta; i++) {
            for (int j = 0; j < n_theta; j++) {
                PhiTPhi[i * n_theta + j] += reg[i] * reg[j];
            }
            PhiTY[i] += reg[i] * y[k];
        }
    }

    /* Solve via Cholesky */
    double *L = (double *)calloc((size_t)(n_theta * n_theta), sizeof(double));
    double *theta = (double *)calloc((size_t)n_theta, sizeof(double));
    if (!L || !theta) { free(PhiTPhi); free(PhiTY); free(L); free(theta); return DMC_ERR_NULL_POINTER; }

    DMCStatus st = DMC_OK;
    for (int j = 0; j < n_theta; j++) {
        double sd = PhiTPhi[j * n_theta + j];
        for (int k = 0; k < j; k++) sd -= L[j * n_theta + k] * L[j * n_theta + k];
        if (sd <= 1e-14) { st = DMC_ERR_SINGULAR_MATRIX; sd = 1e-6; }
        L[j * n_theta + j] = sqrt(sd);
        for (int i = j + 1; i < n_theta; i++) {
            double so = PhiTPhi[i * n_theta + j];
            for (int k = 0; k < j; k++) so -= L[i * n_theta + k] * L[j * n_theta + k];
            L[i * n_theta + j] = so / L[j * n_theta + j];
        }
    }
    double *z = (double *)calloc((size_t)n_theta, sizeof(double));
    for (int i = 0; i < n_theta; i++) {
        double s = PhiTY[i];
        for (int j = 0; j < i; j++) s -= L[i * n_theta + j] * z[j];
        z[i] = s / L[i * n_theta + i];
    }
    for (int i = n_theta - 1; i >= 0; i--) {
        double s = z[i];
        for (int j = i + 1; j < n_theta; j++) s -= L[j * n_theta + i] * theta[j];
        theta[i] = s / L[i * n_theta + i];
    }

    /* Extract A and B */
    for (int i = 0; i < na; i++) A[i] = theta[i];
    for (int j = 0; j <= nb; j++) B[j] = theta[na + j];

    free(PhiTPhi); free(PhiTY); free(L); free(z); free(theta);
    return st;
}

/* One-step-ahead ARX predictor */
double dmc_arx_predict(const double *u, const double *y, int n,
                        const double *A, int na, const double *B, int nb, int nk)
{
    if (!u || !y || !A || !B || n < na + nb + nk) return 0.0;

    double yp = 0.0;
    for (int i = 0; i < na; i++) yp -= A[i] * y[n - 1 - i];
    for (int j = 0; j <= nb; j++) yp += B[j] * u[n - nk - j];
    return yp;
}

/* ARX model simulation (output error) */
double dmc_arx_simulate(const double *u, int n, const double *A, int na,
                         const double *B, int nb, int nk)
{
    if (!u || !A || !B || n < nk) return 0.0;
    (void)na; /* AR part: full simulation requires past outputs feedback */

    double y_sim = 0.0;
    /* Simplified: just compute the FIR part for now */
    for (int j = 0; j <= nb; j++) {
        int idx = n - nk - j;
        if (idx >= 0) y_sim += B[j] * u[idx];
    }
    return y_sim;
}

/* ====================================================================
 * L5: Convert FIR estimate to step response model.
 * h[j] = s_{j+1} - s_j (impulse response = difference of step response).
 * Therefore: s_k = sum_{j=0}^{k-1} h_j.
 * ==================================================================== */
DMCStatus dmc_identify_to_step_model(const double *h, int h_len, double Ts,
                                      StepResponseModel *model)
{
    if (!h || !model || h_len <= 0 || Ts <= 0.0) return DMC_ERR_INVALID_CONFIG;

    DMCStatus st = step_model_alloc(model, h_len);
    if (st != DMC_OK) return st;

    model->Ts = Ts;
    model->type = STEPMODEL_HIGHER_ORDER;

    for (int k = 0; k < h_len; k++) {
        model->coeff[k] = 0.0;
        for (int j = 0; j <= k; j++) {
            model->coeff[k] += h[j];
        }
    }
    model->steady_gain = model->coeff[h_len - 1];
    model->fit_rmse = 0.0;

    return DMC_OK;
}

/* ====================================================================
 * L6: Model order selection using AIC.
 *
 * AIC(k) = n * log(RSS(k)/n) + 2*k
 *
 * where k = model order and RSS = residual sum of squares.
 * The order minimizing AIC is selected.
 * ==================================================================== */
DMCStatus dmc_model_order_selection(const double *u, const double *y,
                                     int n_samples, int N_min, int N_max,
                                     int *best_N, double *aic_values)
{
    if (!u || !y || !best_N || N_min < 1 || N_max <= N_min || n_samples <= N_max)
        return DMC_ERR_INVALID_CONFIG;

    double best_aic = DBL_MAX;
    *best_N = N_min;

    StepResponseModel model;
    for (int N = N_min; N <= N_max; N++) {
        DMCStatus st = step_model_identify_ls(&model, u, y, n_samples, N, 1.0);
        if (st != DMC_OK) continue;

        double aic = step_model_aic(&model, u, y, n_samples);
        if (aic_values) aic_values[N - N_min] = aic;

        if (aic < best_aic) {
            best_aic = aic;
            *best_N = N;
        }
        step_model_free(&model);
    }

    return DMC_OK;
}

/* ====================================================================
 * L6: Cross-validation RMSE.
 *
 * Splits data into training and validation sets. The model is identified
 * on training data and evaluated on validation data.
 * ==================================================================== */
double dmc_cross_validate(const StepResponseModel *model,
                           const double *u_val, const double *y_val, int n_val)
{
    if (!model || !u_val || !y_val || n_val <= 0) return DBL_MAX;
    return step_model_rmse(model, u_val, y_val, n_val);
}

/* ====================================================================
 * L5: Instrumental Variable method.
 *
 * For noisy data where u and e are correlated (feedback), LS is biased.
 * IV uses an instrument z that is correlated with u but uncorrelated with e.
 *
 * IV estimator: theta_iv = (Z^T Phi)^{-1} Z^T Y
 *
 * Common instruments: delayed inputs (u(k-2), u(k-3), ...).
 * Ref: Soderstrom & Stoica, "Instrumental Variable Methods for System
 * Identification", 1983.
 * ==================================================================== */
DMCStatus dmc_instrumental_variable(const double *u, const double *y,
                                     int n_samples, const double *z,
                                     double *h, int h_len)
{
    if (!u || !y || !z || !h || n_samples < h_len + 5 || h_len <= 0)
        return DMC_ERR_INVALID_CONFIG;

    int n_eq = n_samples - h_len;

    /* Build Z^T Phi and Z^T Y */
    double *ZPhi = (double *)calloc((size_t)(h_len * h_len), sizeof(double));
    double *ZY   = (double *)calloc((size_t)h_len, sizeof(double));
    if (!ZPhi || !ZY) { free(ZPhi); free(ZY); return DMC_ERR_NULL_POINTER; }

    for (int i = 0; i < n_eq; i++) {
        double yi = y[i + h_len];
        for (int j = 0; j < h_len; j++) {
            for (int k = 0; k < h_len; k++) {
                ZPhi[j * h_len + k] += z[i] * u[i + h_len - k];
            }
            ZY[j] += z[i] * yi;
        }
    }

    /* Solve ZPhi * h = ZY via LU decomposition (with pivoting) */
    /* Simple Gaussian elimination with partial pivoting */
    for (int col = 0; col < h_len; col++) {
        /* Find pivot */
        int pivot = col;
        double max_val = fabs(ZPhi[col * h_len + col]);
        for (int row = col + 1; row < h_len; row++) {
            if (fabs(ZPhi[row * h_len + col]) > max_val) {
                max_val = fabs(ZPhi[row * h_len + col]);
                pivot = row;
            }
        }

        /* Swap rows */
        if (pivot != col) {
            for (int j = 0; j < h_len; j++) {
                double tmp = ZPhi[col * h_len + j];
                ZPhi[col * h_len + j] = ZPhi[pivot * h_len + j];
                ZPhi[pivot * h_len + j] = tmp;
            }
            double tmp = ZY[col];
            ZY[col] = ZY[pivot];
            ZY[pivot] = tmp;
        }

        if (fabs(ZPhi[col * h_len + col]) < 1e-14) {
            free(ZPhi); free(ZY);
            return DMC_ERR_SINGULAR_MATRIX;
        }

        /* Eliminate below */
        for (int row = col + 1; row < h_len; row++) {
            double factor = ZPhi[row * h_len + col] / ZPhi[col * h_len + col];
            for (int j = col; j < h_len; j++) {
                ZPhi[row * h_len + j] -= factor * ZPhi[col * h_len + j];
            }
            ZY[row] -= factor * ZY[col];
        }
    }

    /* Back substitution */
    for (int i = h_len - 1; i >= 0; i--) {
        double s = ZY[i];
        for (int j = i + 1; j < h_len; j++) s -= ZPhi[i * h_len + j] * h[j];
        h[i] = s / ZPhi[i * h_len + i];
    }

    free(ZPhi); free(ZY);
    return DMC_OK;
}

/* ====================================================================
 * L5: Simplified Prediction Error Method (PEM).
 *
 * PEM minimizes the sum of squared prediction errors:
 *   V(theta) = sum e^2(k, theta)
 *
 * where e(k,theta) = y(k) - y_pred(k|k-1, theta).
 *
 * Optimization via iterative Gauss-Newton search.
 * ==================================================================== */
DMCStatus dmc_pem_identify(const double *u, const double *y, int n_samples,
                            StepResponseModel *model, int N_max, double Ts,
                            int max_iter)
{
    if (!u || !y || !model || n_samples <= N_max + 10 || N_max <= 0)
        return DMC_ERR_INVALID_CONFIG;

    /* Initialize with LS estimate */
    DMCStatus st = step_model_identify_ls(model, u, y, n_samples, N_max, Ts);
    if (st != DMC_OK) return st;

    /* Gauss-Newton iterations */
    double *residual = (double *)calloc((size_t)n_samples, sizeof(double));
    double *J = (double *)calloc((size_t)(n_samples * N_max), sizeof(double));
    double *delta = (double *)calloc((size_t)N_max, sizeof(double));
    if (!residual || !J || !delta) {
        free(residual); free(J); free(delta);
        return DMC_ERR_NULL_POINTER;
    }

    double lambda_gn = 1e-3; /* Levenberg-Marquardt damping */
    double prev_cost = DBL_MAX;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Compute residuals and Jacobian */
        double cost = 0.0;
        for (int k = 1; k < n_samples; k++) {
            double yp = 0.0;
            for (int j = 0; j < N_max && j <= k; j++) {
                double du = (j == 0) ? u[k-j] : u[k-j] - u[k-j-1];
                yp += model->coeff[j] * du;
            }
            residual[k] = y[k] - yp;
            cost += residual[k] * residual[k];

            /* Jacobian: dr/ds_j = -du(k-j) */
            for (int j = 0; j < N_max && j <= k; j++) {
                double du = (j == 0) ? u[k-j] : u[k-j] - u[k-j-1];
                J[k * N_max + j] = -du;
            }
        }

        if (cost >= prev_cost) {
            lambda_gn *= 10.0;
        } else {
            lambda_gn = (lambda_gn > 1e-6) ? lambda_gn * 0.1 : 1e-6;
        }
        prev_cost = cost;

        /* Normal equations: (J^T J + lambda*I) * delta = J^T r */
        double *JTJ = (double *)calloc((size_t)(N_max * N_max), sizeof(double));
        double *JTr = (double *)calloc((size_t)N_max, sizeof(double));
        if (!JTJ || !JTr) { free(JTJ); free(JTr); continue; }

        for (int i = 0; i < N_max; i++) {
            for (int j = 0; j < N_max; j++) {
                double s = 0.0;
                for (int k = 0; k < n_samples; k++) s += J[k * N_max + i] * J[k * N_max + j];
                JTJ[i * N_max + j] = s;
            }
            JTJ[i * N_max + i] += lambda_gn;
        }

        for (int i = 0; i < N_max; i++) {
            double s = 0.0;
            for (int k = 0; k < n_samples; k++) s += J[k * N_max + i] * residual[k];
            JTr[i] = s;
        }

        /* Solve via Cholesky and update */
        double *L = (double *)calloc((size_t)(N_max * N_max), sizeof(double));
        if (L) {
            int ok = 1;
            for (int jj = 0; jj < N_max; jj++) {
                double sd = JTJ[jj * N_max + jj];
                for (int kk = 0; kk < jj; kk++) sd -= L[jj * N_max + kk] * L[jj * N_max + kk];
                if (sd <= 1e-14) { ok = 0; break; }
                L[jj * N_max + jj] = sqrt(sd);
                for (int ii = jj + 1; ii < N_max; ii++) {
                    double so = JTJ[ii * N_max + jj];
                    for (int kk = 0; kk < jj; kk++) so -= L[ii * N_max + kk] * L[jj * N_max + kk];
                    L[ii * N_max + jj] = so / L[jj * N_max + jj];
                }
            }
            if (ok) {
                /* Solve L * L^T * delta = J^T r */
                double *z = (double *)calloc((size_t)N_max, sizeof(double));
                for (int ii = 0; ii < N_max; ii++) {
                    double s = JTr[ii];
                    for (int jj = 0; jj < ii; jj++) s -= L[ii * N_max + jj] * z[jj];
                    z[ii] = s / L[ii * N_max + ii];
                }
                for (int ii = N_max - 1; ii >= 0; ii--) {
                    double s = z[ii];
                    for (int jj = ii + 1; jj < N_max; jj++) s -= L[jj * N_max + ii] * delta[jj];
                    delta[ii] = s / L[ii * N_max + ii];
                }
                free(z);

                /* Update model */
                for (int jj = 0; jj < N_max; jj++) model->coeff[jj] += delta[jj];
            }
            free(L);
        }
        free(JTJ); free(JTr);
    }

    model->fit_rmse = step_model_rmse(model, u, y, n_samples);
    model->steady_gain = model->coeff[N_max - 1];

    free(residual); free(J); free(delta);
    return DMC_OK;
}
