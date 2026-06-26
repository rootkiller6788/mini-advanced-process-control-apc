/**
 * dmc_model.c - Step Response Model Implementation
 * Dynamic Matrix Control (DMC) - Cutler & Ramaker, Shell Oil, 1979.
 *
 * Knowledge: L1 step response coefficients, L2 free/forced decomposition,
 * L3 convolution representation, L4 truncation error bounds,
 * L5 transfer function conversion, LS identification,
 * L6 FOPDT/second-order canonical process models.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/dmc_model.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ==================================================================== */
DMCStatus step_model_alloc(StepResponseModel *model, int N)
{
    if (!model || N <= 0 || N > DMC_MAX_N) {
        return DMC_ERR_INVALID_CONFIG;
    }
    model->coeff = (double *)calloc((size_t)N, sizeof(double));
    if (!model->coeff) {
        return DMC_ERR_NULL_POINTER;
    }
    model->N = N;
    model->steady_gain = 0.0;
    model->Ts = 0.0;
    model->deadtime = 0.0;
    model->type = STEPMODEL_HIGHER_ORDER;
    model->fit_rmse = DBL_MAX;
    return DMC_OK;
}

void step_model_free(StepResponseModel *model)
{
    if (model && model->coeff) {
        free(model->coeff);
        model->coeff = NULL;
        model->N = 0;
    }
}

/* ====================================================================
 * L5: Generate step response from first-order plus deadtime (FOPDT).
 * G(s) = Kp * exp(-theta*s) / (tau*s + 1)
 * y(t) = Kp * (1 - exp(-(t-theta)/tau)) for t >= theta, 0 otherwise.
 * ==================================================================== */
DMCStatus step_model_from_first_order(StepResponseModel *model,
                                       double Kp, double tau, double theta, double Ts)
{
    if (!model || tau <= 0.0 || Ts <= 0.0) {
        return DMC_ERR_INVALID_CONFIG;
    }
    int dead_samples = (int)ceil(theta / Ts);
    int N = dead_samples + (int)ceil(5.0 * tau / Ts) + 10;
    if (N > DMC_MAX_N) N = DMC_MAX_N;
    if (N < 10) N = 10;
    DMCStatus status = step_model_alloc(model, N);
    if (status != DMC_OK) return status;
    model->Ts = Ts;
    model->deadtime = (double)dead_samples;
    model->type = STEPMODEL_FIRST_ORDER;
    for (int k = 0; k < N; k++) {
        double t = (k + 1) * Ts;
        if (t <= theta) {
            model->coeff[k] = 0.0;
        } else {
            model->coeff[k] = Kp * (1.0 - exp(-(t - theta) / tau));
        }
    }
    model->steady_gain = Kp;
    model->fit_rmse = 0.0;
    return DMC_OK;
}

/* ====================================================================
 * L5: Generate step response from second-order transfer function.
 * Underdamped: y = Kp*[1 - exp(-z*wn*t)*(cos(wd*t) + z*sin(wd*t)/sqrt(1-z^2))]
 * Critically damped: y = Kp*[1 - (1+wn*t)*exp(-wn*t)]
 * Overdamped: y = Kp*[1 - (p2*exp(-p1*t) - p1*exp(-p2*t))/(p2-p1)]
 * Ref: Seborg, Edgar, Mellichamp, "Process Dynamics and Control", 4th ed, Ch.5.
 * ==================================================================== */
DMCStatus step_model_from_second_order(StepResponseModel *model,
                                        double Kp, double tau1, double tau2,
                                        double zeta, double theta, double Ts)
{
    if (!model || tau1 <= 0.0 || tau2 <= 0.0 || Ts <= 0.0 || zeta <= 0.0) {
        return DMC_ERR_INVALID_CONFIG;
    }
    double tau = sqrt(tau1 * tau2);
    double wn = 1.0 / tau;
    int dead_samples = (int)ceil(theta / Ts);
    double settle_time;
    if (zeta >= 1.0) {
        double tmax = (tau1 > tau2) ? tau1 : tau2;
        settle_time = 5.0 * tmax;
    } else {
        settle_time = 5.0 / (zeta * wn);
    }
    int N = dead_samples + (int)ceil(settle_time / Ts) + 10;
    if (N > DMC_MAX_N) N = DMC_MAX_N;
    if (N < 10) N = 10;
    DMCStatus status = step_model_alloc(model, N);
    if (status != DMC_OK) return status;
    model->Ts = Ts;
    model->deadtime = (double)dead_samples;
    model->type = STEPMODEL_SECOND_ORDER;
    model->steady_gain = Kp;
    for (int k = 0; k < N; k++) {
        double t = (k + 1) * Ts;
        if (t <= theta) {
            model->coeff[k] = 0.0;
            continue;
        }
        double tp = t - theta;
        double y;
        if (zeta < 1.0) {
            double wd = wn * sqrt(1.0 - zeta * zeta);
            double decay = exp(-zeta * wn * tp);
            double ratio = zeta / sqrt(1.0 - zeta * zeta);
            y = Kp * (1.0 - decay * (cos(wd * tp) + ratio * sin(wd * tp)));
        } else if (zeta == 1.0) {
            y = Kp * (1.0 - (1.0 + wn * tp) * exp(-wn * tp));
        } else {
            double xi = sqrt(zeta * zeta - 1.0);
            double p1 = wn * (zeta - xi);
            double p2 = wn * (zeta + xi);
            y = Kp * (1.0 - (p2 * exp(-p1 * tp) - p1 * exp(-p2 * tp)) / (p2 - p1));
        }
        model->coeff[k] = y;
    }
    model->fit_rmse = 0.0;
    return DMC_OK;
}

/* ====================================================================
 * L5: Transfer function to step response via numerical inverse Laplace.
 * Uses the Dubner-Abate (1968) Fourier series method:
 *   y(t) = (2/pi) * integral_0^inf Re{G(jw)} * sin(wt)/w dw
 * Implemented with trapezoidal quadrature.
 * ==================================================================== */
DMCStatus step_model_from_transfer_function(StepResponseModel *model,
                                             TransferFuncEval G, void *params,
                                             double Ts, int N_max, double tol)
{
    if (!model || !G || Ts <= 0.0 || N_max <= 0) {
        return DMC_ERR_INVALID_CONFIG;
    }
    (void)tol; /* Convergence tolerance for iterative Laplace inversion */
    DMCStatus status = step_model_alloc(model, N_max);
    if (status != DMC_OK) return status;
    model->Ts = Ts;
    model->type = STEPMODEL_HIGHER_ORDER;
    int n_freq = 2048;
    double omega_max = 50.0 / Ts;
    double domega = omega_max / n_freq;
    for (int k = 0; k < N_max; k++) {
        double t = (k + 1) * Ts;
        double sum = 0.0;
        for (int j = 0; j < n_freq; j++) {
            double omega = (j + 0.5) * domega;
            double re = G(omega, params);
            double sinc_term;
            if (omega < 1e-12) {
                sinc_term = t;
            } else {
                sinc_term = sin(omega * t) / omega;
            }
            sum += re * sinc_term * domega;
        }
        model->coeff[k] = (2.0 / M_PI) * sum;
    }
    model->steady_gain = model->coeff[N_max - 1];
    if (N_max >= 5) {
        double avg = 0.0;
        for (int k = N_max - 5; k < N_max; k++) avg += model->coeff[k];
        model->steady_gain = avg / 5.0;
    }
    model->fit_rmse = 0.0;
    return DMC_OK;
}

/* ====================================================================
 * L4: Model truncation. For stable systems, s_k converges to Kp.
 * Truncation error bound: |y_pred_full - y_pred_trunc| <= eps*max|du|.
 * ==================================================================== */
DMCStatus step_model_truncate(StepResponseModel *model, int N_new)
{
    if (!model || !model->coeff || N_new <= 0) return DMC_ERR_INVALID_CONFIG;
    if (N_new >= model->N) return DMC_OK;
    double *new_coeff = (double *)realloc(model->coeff, (size_t)N_new * sizeof(double));
    if (!new_coeff) return DMC_ERR_NULL_POINTER;
    model->coeff = new_coeff;
    model->N = N_new;
    model->steady_gain = model->coeff[N_new - 1];
    return DMC_OK;
}

/* ====================================================================
 * L5: Least-squares identification of FIR/step-response model.
 * Solves: y = Phi*theta via Cholesky decomposition of Phi^T Phi.
 * theta = step response coefficients, Phi built from du history.
 * Ref: Ljung, "System Identification", 2nd ed, 1999, Ch.7.
 * ==================================================================== */
DMCStatus step_model_identify_ls(StepResponseModel *model,
                                  const double *u, const double *y,
                                  int n_samples, int N_max, double Ts)
{
    if (!model || !u || !y || n_samples < N_max + 10 || N_max <= 0 || Ts <= 0.0)
        return DMC_ERR_INVALID_CONFIG;
    int n_eq = n_samples - N_max;
    if (n_eq < N_max) return DMC_ERR_DIMENSION_MISMATCH;
    double *Phi = (double *)calloc((size_t)(n_eq * N_max), sizeof(double));
    double *Yvec = (double *)calloc((size_t)n_eq, sizeof(double));
    if (!Phi || !Yvec) { free(Phi); free(Yvec); return DMC_ERR_NULL_POINTER; }
    for (int i = 0; i < n_eq; i++) {
        int y_idx = i + N_max;
        Yvec[i] = y[y_idx];
        for (int j = 0; j < N_max; j++) {
            int u_idx = y_idx - j - 1;
            double du = (u_idx == 0) ? u[0] : (u[u_idx] - u[u_idx - 1]);
            Phi[i * N_max + j] = du;
        }
    }
    double *H = (double *)calloc((size_t)(N_max * N_max), sizeof(double));
    double *rhs = (double *)calloc((size_t)N_max, sizeof(double));
    if (!H || !rhs) { free(Phi); free(Yvec); free(H); free(rhs); return DMC_ERR_NULL_POINTER; }
    for (int i = 0; i < N_max; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            for (int k = 0; k < n_eq; k++) s += Phi[k * N_max + i] * Phi[k * N_max + j];
            H[i * N_max + j] = s;
            H[j * N_max + i] = s;
        }
    }
    for (int i = 0; i < N_max; i++) {
        double s = 0.0;
        for (int k = 0; k < n_eq; k++) s += Phi[k * N_max + i] * Yvec[k];
        rhs[i] = s;
    }
    double *L = (double *)calloc((size_t)(N_max * N_max), sizeof(double));
    if (!L) { free(Phi); free(Yvec); free(H); free(rhs); return DMC_ERR_NULL_POINTER; }
    DMCStatus st = DMC_OK;
    for (int j = 0; j < N_max; j++) {
        double sd = H[j * N_max + j];
        for (int k = 0; k < j; k++) sd -= L[j * N_max + k] * L[j * N_max + k];
        if (sd <= 1e-12) { sd = 1e-6; st = DMC_ERR_SINGULAR_MATRIX; }
        L[j * N_max + j] = sqrt(sd);
        for (int i = j + 1; i < N_max; i++) {
            double so = H[i * N_max + j];
            for (int k = 0; k < j; k++) so -= L[i * N_max + k] * L[j * N_max + k];
            L[i * N_max + j] = so / L[j * N_max + j];
        }
    }
    double *z = (double *)calloc((size_t)N_max, sizeof(double));
    double *theta = (double *)calloc((size_t)N_max, sizeof(double));
    if (!z || !theta) { free(Phi); free(Yvec); free(H); free(rhs); free(L); free(z); free(theta); return DMC_ERR_NULL_POINTER; }
    for (int i = 0; i < N_max; i++) {
        double s = rhs[i];
        for (int j = 0; j < i; j++) s -= L[i * N_max + j] * z[j];
        z[i] = s / L[i * N_max + i];
    }
    for (int i = N_max - 1; i >= 0; i--) {
        double s = z[i];
        for (int j = i + 1; j < N_max; j++) s -= L[j * N_max + i] * theta[j];
        theta[i] = s / L[i * N_max + i];
    }
    DMCStatus as = step_model_alloc(model, N_max);
    if (as == DMC_OK) {
        for (int k = 0; k < N_max; k++) model->coeff[k] = theta[k];
        model->Ts = Ts;
        model->steady_gain = theta[N_max - 1];
        model->type = STEPMODEL_HIGHER_ORDER;
        model->fit_rmse = step_model_rmse(model, u, y, n_samples);
    }
    free(Phi); free(Yvec); free(H); free(rhs); free(L); free(z); free(theta);
    return (st == DMC_OK) ? as : st;
}

/* ====================================================================
 * L1: Model property extraction.
 * ==================================================================== */
double step_model_gain(const StepResponseModel *model)
{
    if (!model || !model->coeff || model->N <= 0) return 0.0;
    return model->coeff[model->N - 1];
}

double step_model_tau63(const StepResponseModel *model)
{
    if (!model || !model->coeff || model->N <= 0) return 0.0;
    double g = step_model_gain(model);
    if (fabs(g) < 1e-10) return 0.0;
    double target = 0.632 * g;
    for (int k = 0; k < model->N; k++) {
        if (model->coeff[k] >= target) {
            if (k > 0 && model->coeff[k] > model->coeff[k-1]) {
                double frac = (target - model->coeff[k-1]) / (model->coeff[k] - model->coeff[k-1]);
                return ((double)k + frac) * model->Ts;
            }
            return (double)(k + 1) * model->Ts;
        }
    }
    return (double)model->N * model->Ts;
}

double step_model_settling_time(const StepResponseModel *model, double tol)
{
    if (!model || !model->coeff || model->N <= 0) return 0.0;
    double g = step_model_gain(model);
    for (int k = model->N - 1; k >= 0; k--) {
        if (fabs(model->coeff[k] - g) > tol * fabs(g))
            return (double)(k + 2) * model->Ts;
    }
    return (double)model->N * model->Ts;
}

/* ====================================================================
 * L2-L3: Convolution-based prediction with step response model.
 * y(k) = sum_{i=1}^{N} s_i * du(k-i)
 * ==================================================================== */
double step_model_predict(const StepResponseModel *model,
                           const double *du_history, int n_history, int k)
{
    if (!model || !model->coeff || !du_history || k < 0) return 0.0;
    double y_pred = 0.0;
    for (int i = 0; i < model->N; i++) {
        int u_idx = k - i;
        if (u_idx >= 0 && u_idx < n_history)
            y_pred += model->coeff[i] * du_history[u_idx];
    }
    return y_pred;
}

/* ====================================================================
 * L6: MIMO step response model.
 * ==================================================================== */
DMCStatus mimo_step_alloc(MIMOStepModel *mimo, int ny, int nu)
{
    if (!mimo || ny <= 0 || nu <= 0 || ny > DMC_MAX_CV || nu > DMC_MAX_MV)
        return DMC_ERR_INVALID_CONFIG;
    mimo->models = (StepResponseModel **)calloc((size_t)(ny * nu), sizeof(StepResponseModel *));
    if (!mimo->models) return DMC_ERR_NULL_POINTER;
    mimo->ny = ny; mimo->nu = nu;
    mimo->gains = (double *)calloc((size_t)(ny * nu), sizeof(double));
    if (!mimo->gains) { free(mimo->models); return DMC_ERR_NULL_POINTER; }
    for (int i = 0; i < ny * nu; i++) mimo->models[i] = NULL;
    return DMC_OK;
}

void mimo_step_free(MIMOStepModel *mimo)
{
    if (!mimo) return;
    if (mimo->models) {
        for (int i = 0; i < mimo->ny * mimo->nu; i++) {
            if (mimo->models[i]) {
                step_model_free(mimo->models[i]);
                free(mimo->models[i]);
                mimo->models[i] = NULL;
            }
        }
        free(mimo->models); mimo->models = NULL;
    }
    free(mimo->gains); mimo->gains = NULL;
    mimo->ny = 0; mimo->nu = 0;
}

DMCStatus mimo_step_set_model(MIMOStepModel *mimo, int i_out, int j_in,
                               const StepResponseModel *model)
{
    if (!mimo || !model || i_out < 0 || i_out >= mimo->ny || j_in < 0 || j_in >= mimo->nu)
        return DMC_ERR_INVALID_CONFIG;
    int idx = i_out * mimo->nu + j_in;
    if (mimo->models[idx]) { step_model_free(mimo->models[idx]); free(mimo->models[idx]); }
    mimo->models[idx] = (StepResponseModel *)malloc(sizeof(StepResponseModel));
    if (!mimo->models[idx]) return DMC_ERR_NULL_POINTER;
    DMCStatus s = step_model_alloc(mimo->models[idx], model->N);
    if (s != DMC_OK) { free(mimo->models[idx]); mimo->models[idx] = NULL; return s; }
    memcpy(mimo->models[idx]->coeff, model->coeff, (size_t)model->N * sizeof(double));
    mimo->models[idx]->steady_gain = model->steady_gain;
    mimo->models[idx]->Ts = model->Ts;
    mimo->models[idx]->type = model->type;
    mimo->gains[idx] = model->steady_gain;
    return DMC_OK;
}

DMCStatus mimo_step_get_gain_matrix(MIMOStepModel *mimo)
{
    if (!mimo) return DMC_ERR_NULL_POINTER;
    for (int i = 0; i < mimo->ny; i++)
        for (int j = 0; j < mimo->nu; j++) {
            int idx = i * mimo->nu + j;
            mimo->gains[idx] = mimo->models[idx] ? mimo->models[idx]->steady_gain : 0.0;
        }
    return DMC_OK;
}

/* ====================================================================
 * L4: Model quality metrics - RMSE and AIC.
 * ==================================================================== */
double step_model_rmse(const StepResponseModel *model, const double *u,
                        const double *y, int n)
{
    if (!model || !u || !y || n <= 1) return DBL_MAX;
    double *du_hist = (double *)malloc((size_t)n * sizeof(double));
    if (!du_hist) return DBL_MAX;
    du_hist[0] = u[0];
    for (int k = 1; k < n; k++) du_hist[k] = u[k] - u[k-1];
    double sse = 0.0;
    int count = 0;
    for (int k = 1; k < n; k++) {
        double yp = step_model_predict(model, du_hist, n, k);
        double err = y[k] - yp;
        sse += err * err;
        count++;
    }
    free(du_hist);
    return sqrt(sse / (count > 0 ? (double)count : 1.0));
}

double step_model_aic(const StepResponseModel *model, const double *u,
                       const double *y, int n)
{
    if (!model || !u || !y || n <= 1) return DBL_MAX;
    double *du_hist = (double *)malloc((size_t)n * sizeof(double));
    if (!du_hist) return DBL_MAX;
    du_hist[0] = u[0];
    for (int k = 1; k < n; k++) du_hist[k] = u[k] - u[k-1];
    double rss = 0.0;
    int count = 0;
    for (int k = 1; k < n; k++) {
        double yp = step_model_predict(model, du_hist, n, k);
        double err = y[k] - yp;
        rss += err * err;
        count++;
    }
    free(du_hist);
    if (count <= 0) return DBL_MAX;
    double sigma2 = rss / (double)count;
    if (sigma2 <= 0.0) sigma2 = 1e-12;
    return (double)count * log(sigma2) + 2.0 * (double)model->N;
}
