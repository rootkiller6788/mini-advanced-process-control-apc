/**
 * @file model_identification.c
 * Core Model Identification Implementations (FOPDT/SOPDT/IPDT).
 *
 * L1: Buffer management, model struct access
 * L2: Area method, two-point, inflection point
 * L3: Data buffer architecture, online/offline processing
 * L4: Area method proof (Astrom 1995), two-point derivation (Sundaresan 1978)
 * L5: Area, two-point, Smith 3-point, inflection, Harriott SOPDT,
 *     underdamped SOPDT, IPDT identification
 * L6: FOPDT/SOPDT from noisy step test, model comparison
 */
#define _USE_MATH_DEFINES
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <float.h>
#include "model_identification.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * Buffer Management
 * ================================================================ */

MIDataBuffer *mi_buffer_alloc(size_t capacity, double Ts) {
    if (capacity == 0 || Ts <= 0.0) return NULL;
    MIDataBuffer *buf = (MIDataBuffer *)malloc(sizeof(MIDataBuffer));
    if (!buf) return NULL;
    buf->u_data = (double *)malloc(capacity * sizeof(double));
    buf->y_data = (double *)malloc(capacity * sizeof(double));
    buf->t_data = NULL;
    if (!buf->u_data || !buf->y_data) {
        free(buf->u_data); free(buf->y_data); free(buf);
        return NULL;
    }
    buf->capacity = capacity;
    buf->length = 0;
    buf->Ts = Ts;
    buf->u0 = 0.0;
    buf->y0 = 0.0;
    buf->step_time = 0.0;
    buf->step_amp = 0.0;
    return buf;
}

void mi_buffer_free(MIDataBuffer *buf) {
    if (!buf) return;
    free(buf->u_data); free(buf->y_data); free(buf->t_data);
    free(buf);
}

int mi_buffer_append(MIDataBuffer *buf, double u, double y) {
    if (!buf || buf->length >= buf->capacity) return -1;
    buf->u_data[buf->length] = u;
    buf->y_data[buf->length] = y;
    buf->length++;
    return 0;
}

int mi_buffer_append_timed(MIDataBuffer *buf, double t, double u, double y) {
    if (!buf || buf->length >= buf->capacity) return -1;
    if (!buf->t_data && buf->length == 0) {
        buf->t_data = (double *)malloc(buf->capacity * sizeof(double));
        if (!buf->t_data) return -1;
        size_t i;
        for (i = 0; i < buf->length; i++)
            buf->t_data[i] = (double)i * buf->Ts;
    }
    buf->u_data[buf->length] = u;
    buf->y_data[buf->length] = y;
    if (buf->t_data) buf->t_data[buf->length] = t;
    buf->length++;
    return 0;
}

size_t mi_buffer_trim_to_step(MIDataBuffer *buf) {
    if (!buf || buf->length == 0) return 0;
    size_t step_idx = (size_t)(buf->step_time / buf->Ts);
    if (step_idx >= buf->length) return buf->length;
    size_t new_len = buf->length - step_idx;
    if (new_len == 0) return 0;
    memmove(buf->u_data, buf->u_data + step_idx, new_len * sizeof(double));
    memmove(buf->y_data, buf->y_data + step_idx, new_len * sizeof(double));
    if (buf->t_data)
        memmove(buf->t_data, buf->t_data + step_idx, new_len * sizeof(double));
    buf->length = new_len;
    buf->u0 = buf->u_data[0];
    buf->y0 = buf->y_data[0];
    buf->step_time = 0.0;
    return new_len;
}

size_t mi_buffer_index_at_time(const MIDataBuffer *buf, double t_after) {
    if (!buf || t_after < 0.0) return SIZE_MAX;
    size_t idx = (size_t)(t_after / buf->Ts);
    if (idx >= buf->length) return SIZE_MAX;
    return idx;
}

int mi_buffer_detrend(MIDataBuffer *buf) {
    if (!buf || buf->length < 2) return -1;
    size_t n = buf->length;
    double slope = (buf->y_data[n-1] - buf->y_data[0]) / (double)(n - 1);
    size_t i;
    for (i = 0; i < n; i++)
        buf->y_data[i] -= slope * (double)i;
    return 0;
}

double mi_buffer_steady_state(const MIDataBuffer *buf, size_t n_tail) {
    if (!buf || buf->length == 0 || n_tail == 0) return 0.0;
    if (n_tail > buf->length) n_tail = buf->length;
    size_t start = buf->length - n_tail;
    double sum = 0.0;
    size_t i;
    for (i = start; i < buf->length; i++) sum += buf->y_data[i];
    return sum / (double)n_tail;
}

double mi_buffer_snr(const MIDataBuffer *buf) {
    if (!buf || buf->length < 10) return 0.0;
    double y_mean = 0.0;
    size_t i;
    for (i = 0; i < buf->length; i++) y_mean += buf->y_data[i];
    y_mean /= (double)buf->length;
    size_t n_pre = buf->length / 10;
    if (n_pre < 5) n_pre = 5;
    double pre_mean = 0.0, pre_var = 0.0;
    for (i = 0; i < n_pre; i++) pre_mean += buf->y_data[i];
    pre_mean /= (double)n_pre;
    for (i = 0; i < n_pre; i++) {
        double d = buf->y_data[i] - pre_mean;
        pre_var += d * d;
    }
    pre_var /= (double)(n_pre - 1);
    if (pre_var < 1e-15) return 100.0;
    double sig_var = 0.0;
    for (i = 0; i < buf->length; i++) {
        double d = buf->y_data[i] - y_mean;
        sig_var += d * d;
    }
    sig_var /= (double)(buf->length - 1);
    return sig_var / pre_var;
}

int mi_buffer_fill_fopdt_sim(MIDataBuffer *buf, const MIFOPDT *fopdt,
                             double du, double noise_std) {
    if (!buf || !fopdt || buf->capacity == 0) return -1;
    size_t i;
    size_t n_pre = buf->capacity / 10;
    if (n_pre < 5) n_pre = 5;
    for (i = 0; i < n_pre && i < buf->capacity; i++) {
        double noise = noise_std * ((double)rand() / RAND_MAX - 0.5) * 2.0;
        buf->u_data[i] = 0.0;
        buf->y_data[i] = noise;
    }
    buf->u0 = 0.0; buf->y0 = 0.0;
    buf->step_time = (double)n_pre * buf->Ts;
    buf->step_amp = du;
    for (i = n_pre; i < buf->capacity; i++) {
        double t = (double)(i - n_pre) * buf->Ts;
        double y_model = (t >= fopdt->theta) ?
            fopdt->K * du * (1.0 - exp(-(t - fopdt->theta) / fopdt->tau)) : 0.0;
        double noise = noise_std * ((double)rand() / RAND_MAX - 0.5) * 2.0;
        buf->u_data[i] = du;
        buf->y_data[i] = y_model + noise;
    }
    buf->length = buf->capacity;
    return 0;
}

/* ================================================================
 * L4/L5: FOPDT Area Method (Astrom & Hagglund, 1995, Ch.2.4)
 *
 * Theory: Unit step of FOPDT: y(t)=K*(1-exp(-(t-theta)/tau)), t>=theta.
 * Normalized: h(t)=1-y/(K*du)=exp(-(t-theta)/tau).
 * A0 = integral h(t) dt = tau + theta  (avg residence time)
 * A1 = integral t*h(t) dt = tau*(tau+theta) + theta^2/2
 * From these: tau = sqrt(2*A1 - A0^2), theta = A0 - tau.
 * ================================================================ */

static void compute_quality(MIModelResult *result, const MIDataBuffer *data,
                            MIModelType mtype, const void *model_ptr,
                            double du, double y0) {
    size_t n = data->length;
    double ss_res = 0.0, ss_tot = 0.0, y_mean = 0.0;
    size_t k;
    for (k = 0; k < n; k++) y_mean += data->y_data[k];
    y_mean /= (double)n;
    for (k = 0; k < n; k++) {
        double t = (double)k * data->Ts;
        double yh = mi_evaluate_step_response(mtype, model_ptr, du, t) + y0;
        if (mtype == MI_MODEL_FOPDT) {
            const MIFOPDT *m = (const MIFOPDT *)model_ptr;
            yh = y0 + (t < m->theta ? 0.0 :
                 m->K * du * (1.0 - exp(-(t - m->theta) / m->tau)));
        }
        double e = data->y_data[k] - yh;
        ss_res += e * e;
        double d = data->y_data[k] - y_mean;
        ss_tot += d * d;
    }
    result->ss_residual = ss_res;
    result->ss_total = ss_tot;
    result->rmse = sqrt(ss_res / (double)n);
    result->r_squared = (ss_tot > 1e-15) ? (1.0 - ss_res / ss_tot) : 0.0;
    result->fit_percent = 100.0 * (1.0 - sqrt(ss_res) / (sqrt(ss_tot) + 1e-10));
    if (result->fit_percent < 0.0) result->fit_percent = 0.0;
    if (result->fit_percent > 100.0) result->fit_percent = 100.0;
    double rss_n = ss_res / (double)n;
    result->aic = (double)n * log(rss_n + 1e-15) + 2.0 * (double)result->n_params;
    result->bic = (double)n * log(rss_n + 1e-15)
                  + (double)result->n_params * log((double)n);
}

int mi_identify_fopdt_area(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 10) return -1;
    double du = data->step_amp, y0 = data->y_data[0];
    if (fabs(du) < 1e-15) return -1;
    size_t n = data->length;
    size_t n_ss = n / 5; if (n_ss < 3) n_ss = 3;
    double y_ss = mi_buffer_steady_state(data, n_ss);
    double dy = y_ss - y0;
    double K = dy / du;
    if (K <= 0.0) return -1;

    /* Compute integral areas */
    double A0 = 0.0, A1 = 0.0;
    size_t k;
    for (k = 0; k < n; k++) {
        double y = data->y_data[k];
        double h = 1.0 - (y - y0) / (K * du);
        if (h < 0.0) h = 0.0;
        if (h > 1.0) h = 1.0;
        A0 += h;
        A1 += (double)k * h;
    }
    A0 *= data->Ts;
    A1 *= data->Ts * data->Ts;

    double disc = 2.0 * A1 - A0 * A0;
    double tau, theta;
    if (disc <= 0.0) { tau = 0.1 * A0; theta = A0 - tau; }
    else { tau = sqrt(disc); theta = A0 - tau; }
    if (tau < data->Ts) tau = data->Ts;
    if (theta < 0.0) theta = 0.0;

    result->model_type = MI_MODEL_FOPDT;
    result->model.fopdt.K = K;
    result->model.fopdt.tau = tau;
    result->model.fopdt.theta = theta;
    result->converged = 1;
    result->n_params = 3;
    compute_quality(result, data, MI_MODEL_FOPDT, &result->model.fopdt, du, y0);
    return 0;
}

/* ================================================================
 * L4/L5: FOPDT Two-Point Method (Sundaresan & Krishnaswamy, 1978)
 *
 * For pure FOPDT: t_f = -tau*ln(1-f) + theta.
 * t_28 = theta + tau/3, t_63 = theta + tau.
 * Hence: tau = 1.5*(t_63 - t_28), theta = t_63 - tau.
 * ================================================================ */

int mi_identify_fopdt_twopoint(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 10) return -1;
    double du = data->step_amp, y0 = data->y_data[0];
    if (fabs(du) < 1e-15) return -1;
    size_t n = data->length;
    size_t n_ss = n / 5; if (n_ss < 3) n_ss = 3;
    double y_ss = mi_buffer_steady_state(data, n_ss);
    double dy = y_ss - y0;
    double K = dy / du;
    if (K < 0.0) return -1;

    double t28 = -1.0, t63 = -1.0;
    double target_28 = y0 + 0.283 * dy;
    double target_63 = y0 + 0.632 * dy;
    size_t k;
    for (k = 0; k < n; k++) {
        if (t28 < 0.0 && data->y_data[k] >= target_28) {
            if (k > 0) {
                double f = (target_28 - data->y_data[k-1])
                         / (data->y_data[k] - data->y_data[k-1] + 1e-15);
                t28 = ((double)(k-1) + f) * data->Ts;
            } else t28 = (double)k * data->Ts;
        }
        if (t63 < 0.0 && data->y_data[k] >= target_63) {
            if (k > 0) {
                double f = (target_63 - data->y_data[k-1])
                         / (data->y_data[k] - data->y_data[k-1] + 1e-15);
                t63 = ((double)(k-1) + f) * data->Ts;
            } else t63 = (double)k * data->Ts;
            break;
        }
    }
    if (t28 < 0.0 || t63 < 0.0 || t63 <= t28) return -1;

    double tau = 1.5 * (t63 - t28);
    double theta = t63 - tau;
    if (theta < 0.0) theta = 0.0;
    if (tau < data->Ts) tau = data->Ts;

    result->model_type = MI_MODEL_FOPDT;
    result->model.fopdt.K = K;
    result->model.fopdt.tau = tau;
    result->model.fopdt.theta = theta;
    result->converged = 1;
    result->n_params = 3;
    compute_quality(result, data, MI_MODEL_FOPDT, &result->model.fopdt, du, y0);
    return 0;
}

/* ================================================================
 * L5: FOPDT Smith 3-Point Method (Smith, 1957)
 * Uses t20, t60, t90: (t90-t20)/tau = ln(0.8/0.1) = 2.079.
 * ================================================================ */

int mi_identify_fopdt_smith(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 10) return -1;
    double du = data->step_amp, y0 = data->y_data[0];
    if (fabs(du) < 1e-15) return -1;
    size_t n = data->length;
    size_t n_ss = n / 5; if (n_ss < 3) n_ss = 3;
    double y_ss = mi_buffer_steady_state(data, n_ss);
    double dy = y_ss - y0, K = dy / du;
    if (K < 0.0) return -1;

    double t20 = -1.0, t60 = -1.0, t90 = -1.0;
    size_t k;
    for (k = 0; k < n; k++) {
        double t = (double)k * data->Ts;
        if (t20 < 0 && data->y_data[k] >= y0 + 0.20*dy) t20 = t;
        if (t60 < 0 && data->y_data[k] >= y0 + 0.60*dy) t60 = t;
        if (t90 < 0 && data->y_data[k] >= y0 + 0.90*dy) { t90 = t; break; }
    }
    if (t20 < 0 || t60 < 0 || t90 < 0) return -1;

    double tau = (t90 - t20) / (log(0.8) - log(0.1));
    double theta = t60 - tau * log(1.0/0.4);
    if (theta < 0.0) theta = 0.0;
    if (tau < data->Ts) tau = data->Ts;

    result->model_type = MI_MODEL_FOPDT;
    result->model.fopdt.K = K;
    result->model.fopdt.tau = tau;
    result->model.fopdt.theta = theta;
    result->converged = 1;
    result->n_params = 3;
    compute_quality(result, data, MI_MODEL_FOPDT, &result->model.fopdt, du, y0);
    return 0;
}

/* ================================================================
 * L5: Inflection Point Method
 * Find max slope (inflection of S-curve). Tangent gives theta and tau.
 * ================================================================ */

int mi_identify_fopdt_inflection(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 10) return -1;
    double du = data->step_amp, y0 = data->y_data[0];
    if (fabs(du) < 1e-15) return -1;
    size_t n = data->length;
    size_t n_ss = n / 5; if (n_ss < 3) n_ss = 3;
    double y_ss = mi_buffer_steady_state(data, n_ss);
    double dy = y_ss - y0, K = dy / du;
    if (K < 0.0) return -1;

    /* Find index of maximum slope */
    size_t k, kmax = 0;
    double max_slope = 0.0;
    for (k = 1; k < n - 1; k++) {
        double s = (data->y_data[k+1] - data->y_data[k-1]) / (2.0 * data->Ts);
        if (s > max_slope) { max_slope = s; kmax = k; }
    }
    if (max_slope < 1e-15) return -1;

    double tmax = (double)kmax * data->Ts;
    double ymax = data->y_data[kmax];
    double theta = tmax - (ymax - y0) / max_slope;
    if (theta < 0.0) theta = 0.0;
    double t_ss_tan = tmax + (y_ss - ymax) / max_slope;
    double tau = t_ss_tan - theta;
    if (tau < data->Ts) tau = data->Ts;

    result->model_type = MI_MODEL_FOPDT;
    result->model.fopdt.K = K;
    result->model.fopdt.tau = tau;
    result->model.fopdt.theta = theta;
    result->converged = 1;
    result->n_params = 3;
    compute_quality(result, data, MI_MODEL_FOPDT, &result->model.fopdt, du, y0);
    return 0;
}

/* ================================================================
 * L5: FOPDT via Least Squares (ARX discretization)
 * Discretized: y[k] = a*y[k-1] + b*u[k-d-1], a=exp(-Ts/tau), b=K*(1-a).
 * ================================================================ */

int mi_identify_fopdt_ls(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 10) return -1;
    double du = data->step_amp, y0 = data->y_data[0];
    if (fabs(du) < 1e-15) return -1;
    size_t n = data->length;

    /* Detect dead time via threshold crossing */
    double thresh = 0.02 * fabs(du);
    double theta_est = mi_estimate_deadtime(data, thresh);
    int delay = (int)(theta_est / data->Ts);
    if (delay < 0) delay = 0;

    /* LS estimation of ARX(1,1,delay+1) */
    double s00 = 0.0, s01 = 0.0, s11 = 0.0, r0 = 0.0, r1 = 0.0;
    size_t count = 0;
    size_t k;
    for (k = (size_t)(delay + 1); k < n; k++) {
        double ym = data->y_data[k] - y0;
        double y_lag = data->y_data[k-1] - y0;
        double u_lag = (k >= (size_t)(delay + 1)) ? du : 0.0;
        if (k == (size_t)(delay + 1)) u_lag = du;
        s00 += y_lag * y_lag;
        s01 += y_lag * u_lag;
        s11 += u_lag * u_lag;
        r0  += y_lag * ym;
        r1  += u_lag * ym;
        count++;
    }

    if (count < 3) return -1;
    double det = s00 * s11 - s01 * s01;
    if (fabs(det) < 1e-15) return -1;
    double a_hat = (s11 * r0 - s01 * r1) / det;
    double b_hat = (s00 * r1 - s01 * r0) / det;

    if (a_hat <= 0.0 || a_hat >= 1.0 || b_hat <= 0.0) return -1;
    double tau = -data->Ts / log(a_hat);
    double K = b_hat / (1.0 - a_hat);

    result->model_type = MI_MODEL_FOPDT;
    result->model.fopdt.K = K;
    result->model.fopdt.tau = tau;
    result->model.fopdt.theta = theta_est;
    result->converged = 1;
    result->n_params = 3;
    compute_quality(result, data, MI_MODEL_FOPDT, &result->model.fopdt, du, y0);
    return 0;
}

/* ================================================================
 * L5: SOPDT Overdamped - Harriott Method (Harriott, 1964)
 *
 * For overdamped SOPDT, the shape between 20%-60% of final value
 * identifies tau2/tau1 ratio. Uses t73 (time to 73%):
 *   tau_sum = t73 / 0.5
 *   Ratio tau2/tau1 from Harriott correlation.
 * ================================================================ */

int mi_identify_sopdt_harriott(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 10) return -1;
    double du = data->step_amp, y0 = data->y_data[0];
    if (fabs(du) < 1e-15) return -1;
    size_t n = data->length;
    size_t n_ss = n / 5; if (n_ss < 3) n_ss = 3;
    double y_ss = mi_buffer_steady_state(data, n_ss);
    double dy = y_ss - y0, K = dy / du;
    if (K < 0.0) return -1;

    /* Find t73 and t46 (46% is approximate inflection for SOPDT) */
    double t73 = -1.0, t46 = -1.0;
    size_t k;
    for (k = 0; k < n; k++) {
        double t = (double)k * data->Ts;
        if (t46 < 0 && data->y_data[k] >= y0 + 0.46*dy) t46 = t;
        if (t73 < 0 && data->y_data[k] >= y0 + 0.73*dy) { t73 = t; break; }
    }
    if (t73 < 0 || t46 < 0) return -1;

    /* Harriott's empirical correlation */
    double ratio = t46 / (t73 + 1e-15);
    double tau_sum = t73 / 0.5;
    double tau1, tau2;

    /* Ratio-parameter lookup (discrete approximation of Harriott chart) */
    if (ratio < 0.30) {
        /* Nearly equal time constants */
        tau1 = tau_sum * 0.55; tau2 = tau_sum * 0.45;
    } else if (ratio < 0.40) {
        tau1 = tau_sum * 0.70; tau2 = tau_sum * 0.30;
    } else if (ratio < 0.52) {
        tau1 = tau_sum * 0.85; tau2 = tau_sum * 0.15;
    } else {
        /* tau2 very small: approaches FOPDT */
        tau1 = tau_sum * 0.95; tau2 = tau_sum * 0.05;
    }

    /* Dead time from initial delay */
    double theta = 0.0;
    for (k = 0; k < n; k++) {
        if (data->y_data[k] > y0 + 0.02 * dy) {
            theta = (double)k * data->Ts;
            break;
        }
    }

    result->model_type = MI_MODEL_SOPDT_OVER;
    result->model.sopdt_over.K = K;
    result->model.sopdt_over.tau1 = tau1;
    result->model.sopdt_over.tau2 = tau2;
    result->model.sopdt_over.theta = theta;
    result->converged = 1;
    result->n_params = 4;

    /* Quality */
    double ss_res = 0.0, ss_tot = 0.0, y_mean = 0.0;
    for (k = 0; k < n; k++) y_mean += data->y_data[k];
    y_mean /= (double)n;
    for (k = 0; k < n; k++) {
        double t = (double)k * data->Ts;
        double te = t - theta;
        double yh;
        if (te <= 0.0) {
            yh = y0;
        } else {
            if (fabs(tau1 - tau2) < 1e-10) {
                /* Repeated poles: y = K*(1 - (1+t/tau)*exp(-t/tau)) */
                double r = te / tau1;
                yh = y0 + K * du * (1.0 - (1.0 + r) * exp(-r));
            } else {
                yh = y0 + K * du * (1.0 - (tau1*exp(-te/tau1) - tau2*exp(-te/tau2))/(tau1-tau2));
            }
        }
        double e = data->y_data[k] - yh;
        ss_res += e * e;
        double d = data->y_data[k] - y_mean;
        ss_tot += d * d;
    }
    result->ss_residual = ss_res;
    result->ss_total = ss_tot;
    result->rmse = sqrt(ss_res / (double)n);
    result->r_squared = (ss_tot > 1e-15) ? (1.0 - ss_res / ss_tot) : 0.0;
    result->fit_percent = 100.0 * (1.0 - sqrt(ss_res)/(sqrt(ss_tot)+1e-10));
    double rss_n = ss_res / (double)n;
    result->aic = (double)n * log(rss_n+1e-15) + 2.0*4.0;
    result->bic = (double)n * log(rss_n+1e-15) + 4.0*log((double)n);
    return 0;
}

/* ================================================================
 * L5: Underdamped SOPDT from Peak Analysis
 *
 * zeta = -ln(OS) / sqrt(pi^2 + ln^2(OS))
 * wn = pi / (Tp * sqrt(1-zeta^2))
 * where OS = overshoot ratio, Tp = peak time.
 * ================================================================ */

int mi_identify_sopdt_underdamped(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 10) return -1;
    double du = data->step_amp, y0 = data->y_data[0];
    if (fabs(du) < 1e-15) return -1;
    size_t n = data->length;
    size_t n_ss = n / 5; if (n_ss < 3) n_ss = 3;
    double y_ss = mi_buffer_steady_state(data, n_ss);
    double dy = y_ss - y0, K = dy / du;
    if (K < 0.0) return -1;

    /* Find first peak (maximum value) after step */
    double y_peak = y0;
    size_t k_peak = 0;
    size_t k;
    for (k = 0; k < n; k++) {
        if (data->y_data[k] > y_peak) {
            y_peak = data->y_data[k];
            k_peak = k;
        }
    }
    double t_peak = (double)k_peak * data->Ts;
    double OS = (y_peak - y_ss) / dy;
    /* OS should be positive for underdamped */
    if (OS < 0.01) return -1; /* Not underdamped */

    /* Damping ratio from log-decrement */
    double ln_os = log(OS);
    double zeta = -ln_os / sqrt(M_PI * M_PI + ln_os * ln_os);
    if (zeta <= 0.0 || zeta >= 1.0) return -1;

    /* Natural frequency from peak time */
    double wn = M_PI / (t_peak * sqrt(1.0 - zeta * zeta));

    /* Dead time from initial delay */
    double theta = 0.0;
    for (k = 0; k < n; k++) {
        if (data->y_data[k] > y0 + 0.02 * dy) {
            theta = (double)k * data->Ts;
            break;
        }
    }

    result->model_type = MI_MODEL_SOPDT_UNDER;
    result->model.sopdt_under.K = K;
    result->model.sopdt_under.wn = wn;
    result->model.sopdt_under.zeta = zeta;
    result->model.sopdt_under.theta = theta;
    result->converged = 1;
    result->n_params = 4;

    /* Quality */
    double ss_res = 0.0, ss_tot = 0.0, y_mean = 0.0;
    for (k = 0; k < n; k++) y_mean += data->y_data[k];
    y_mean /= (double)n;
    for (k = 0; k < n; k++) {
        double t = (double)k * data->Ts;
        double te = t - theta;
        double yh = y0;
        if (te > 0.0) {
            double wd = wn * sqrt(1.0 - zeta*zeta);
            double phi = acos(zeta);
            yh = y0 + K * du * (1.0 - (1.0/sqrt(1.0-zeta*zeta))
                 * exp(-zeta*wn*te) * sin(wd*te + phi));
        }
        double e = data->y_data[k] - yh;
        ss_res += e * e;
        double d = data->y_data[k] - y_mean;
        ss_tot += d * d;
    }
    result->ss_residual = ss_res;
    result->ss_total = ss_tot;
    result->rmse = sqrt(ss_res / (double)n);
    result->r_squared = (ss_tot > 1e-15) ? (1.0 - ss_res / ss_tot) : 0.0;
    result->fit_percent = 100.0 * (1.0 - sqrt(ss_res)/(sqrt(ss_tot)+1e-10));
    double rss_n = ss_res / (double)n;
    result->aic = (double)n * log(rss_n+1e-15) + 8.0;
    result->bic = (double)n * log(rss_n+1e-15) + 4.0*log((double)n);
    return 0;
}

/* ================================================================
 * L3/L5: Model Simulation Functions
 * ================================================================ */

void mi_simulate_fopdt(const MIFOPDT *fopdt, double du,
                       double dt, size_t n_steps, double *y_out) {
    if (!fopdt || !y_out || n_steps == 0) return;
    size_t k;
    for (k = 0; k < n_steps; k++) {
        double t = (double)k * dt;
        y_out[k] = (t < fopdt->theta) ? 0.0
            : fopdt->K * du * (1.0 - exp(-(t - fopdt->theta) / fopdt->tau));
        if (y_out[k] != y_out[k]) y_out[k] = 0.0; /* NaN guard */
    }
}

void mi_simulate_sopdt_over(const MISOPDTOver *sopdt, double du,
                            double dt, size_t n_steps, double *y_out) {
    if (!sopdt || !y_out || n_steps == 0) return;
    size_t k;
    double t1 = sopdt->tau1, t2 = sopdt->tau2, th = sopdt->theta;
    for (k = 0; k < n_steps; k++) {
        double t = (double)k * dt;
        if (t < th) { y_out[k] = 0.0; continue; }
        double te = t - th;
        if (fabs(t1 - t2) < 1e-10) {
            double r = te / t1;
            y_out[k] = sopdt->K * du * (1.0 - (1.0 + r) * exp(-r));
        } else {
            y_out[k] = sopdt->K * du * (1.0
                - (t1 * exp(-te/t1) - t2 * exp(-te/t2)) / (t1 - t2));
        }
        if (y_out[k] != y_out[k]) y_out[k] = 0.0;
    }
}

void mi_simulate_sopdt_under(const MISOPDTUnder *sopdt, double du,
                             double dt, size_t n_steps, double *y_out) {
    if (!sopdt || !y_out || n_steps == 0) return;
    size_t k;
    double wn = sopdt->wn, z = sopdt->zeta, th = sopdt->theta;
    double wd = wn * sqrt(1.0 - z*z);
    double phi = acos(z);
    for (k = 0; k < n_steps; k++) {
        double t = (double)k * dt;
        if (t < th) { y_out[k] = 0.0; continue; }
        double te = t - th;
        y_out[k] = sopdt->K * du * (1.0 - (1.0/sqrt(1.0-z*z))
                   * exp(-z*wn*te) * sin(wd*te + phi));
        if (y_out[k] != y_out[k]) y_out[k] = 0.0;
    }
}

void mi_simulate_ipdt(const MIIPDT *ipdt, double du,
                      double dt, size_t n_steps, double *y_out) {
    if (!ipdt || !y_out || n_steps == 0) return;
    size_t k;
    for (k = 0; k < n_steps; k++) {
        double t = (double)k * dt;
        y_out[k] = (t < ipdt->theta) ? 0.0 : ipdt->Ki * du * (t - ipdt->theta);
    }
}

double mi_evaluate_step_response(MIModelType model_type, const void *model_ptr,
                                 double du, double t) {
    if (!model_ptr || du == 0.0) return 0.0;
    if (t < 0.0) return 0.0;

    switch (model_type) {
    case MI_MODEL_FOPDT: {
        const MIFOPDT *m = (const MIFOPDT *)model_ptr;
        return (t < m->theta) ? 0.0
            : m->K * du * (1.0 - exp(-(t - m->theta) / m->tau));
    }
    case MI_MODEL_SOPDT_OVER: {
        const MISOPDTOver *m = (const MISOPDTOver *)model_ptr;
        if (t < m->theta) return 0.0;
        double te = t - m->theta;
        if (fabs(m->tau1 - m->tau2) < 1e-10) {
            double r = te / m->tau1;
            return m->K * du * (1.0 - (1.0+r)*exp(-r));
        }
        return m->K * du * (1.0
            - (m->tau1*exp(-te/m->tau1) - m->tau2*exp(-te/m->tau2))
              / (m->tau1 - m->tau2));
    }
    case MI_MODEL_SOPDT_UNDER: {
        const MISOPDTUnder *m = (const MISOPDTUnder *)model_ptr;
        if (t < m->theta) return 0.0;
        double te = t - m->theta;
        double wd = m->wn * sqrt(1.0 - m->zeta*m->zeta);
        double phi = acos(m->zeta);
        return m->K * du * (1.0 - (1.0/sqrt(1.0-m->zeta*m->zeta))
               * exp(-m->zeta*m->wn*te) * sin(wd*te + phi));
    }
    case MI_MODEL_IPDT: {
        const MIIPDT *m = (const MIIPDT *)model_ptr;
        return (t < m->theta) ? 0.0 : m->Ki * du * (t - m->theta);
    }
    case MI_MODEL_DIPDT: {
        const MIDIPDT *m = (const MIDIPDT *)model_ptr;
        if (t < m->theta) return 0.0;
        double te = t - m->theta;
        return 0.5 * m->Kii * du * te * te;
    }
    default:
        return 0.0;
    }
}

double mi_fopdt_normalized_response(const MIFOPDT *fopdt, double t) {
    if (!fopdt) return 0.0;
    if (t < fopdt->theta) return 0.0;
    return 1.0 - exp(-(t - fopdt->theta) / fopdt->tau);
}

double mi_fopdt_time_at_fraction(const MIFOPDT *fopdt, double fraction) {
    if (!fopdt || fraction <= 0.0 || fraction >= 1.0) return -1.0;
    return fopdt->theta - fopdt->tau * log(1.0 - fraction);
}

double mi_estimate_deadtime(const MIDataBuffer *data, double threshold) {
    if (!data || data->length == 0) return 0.0;
    double y0 = data->y_data[0];
    size_t k;
    for (k = 0; k < data->length; k++) {
        if (fabs(data->y_data[k] - y0) > threshold * fabs(data->step_amp) + 1e-10)
            return (double)k * data->Ts;
    }
    return 0.0;
}

/* ================================================================
 * Model Comparison and Selection
 * ================================================================ */

int mi_model_compare(const MIModelResult *a, const MIModelResult *b) {
    if (!a || !b) return 0;
    if (a->aic < b->aic - 2.0) return -1;
    if (b->aic < a->aic - 2.0) return 1;
    return 0;
}

double mi_compute_iae(const MIDataBuffer *data, const MIModelResult *result) {
    if (!data || !result || data->length == 0) return -1.0;
    double iae = 0.0, du = data->step_amp, y0 = data->y_data[0];
    size_t k;
    for (k = 0; k < data->length; k++) {
        double t = (double)k * data->Ts;
        double yh = y0 + mi_evaluate_step_response(result->model_type,
                       &result->model, du, t);
        iae += fabs(data->y_data[k] - yh);
    }
    return iae / (double)data->length;
}

double mi_compute_ise(const MIDataBuffer *data, const MIModelResult *result) {
    if (!data || !result || data->length == 0) return -1.0;
    double ise = 0.0, du = data->step_amp, y0 = data->y_data[0];
    size_t k;
    for (k = 0; k < data->length; k++) {
        double t = (double)k * data->Ts;
        double yh = y0 + mi_evaluate_step_response(result->model_type,
                       &result->model, du, t);
        double e = data->y_data[k] - yh;
        ise += e * e;
    }
    return ise;
}

double mi_compute_itae(const MIDataBuffer *data, const MIModelResult *result) {
    if (!data || !result || data->length == 0) return -1.0;
    double itae = 0.0, du = data->step_amp, y0 = data->y_data[0];
    size_t k;
    for (k = 0; k < data->length; k++) {
        double t = (double)k * data->Ts;
        double yh = y0 + mi_evaluate_step_response(result->model_type,
                       &result->model, du, t);
        itae += t * fabs(data->y_data[k] - yh);
    }
    return itae;
}

void mi_result_print(const MIModelResult *result, FILE *fp) {
    if (!result || !fp) return;
    const char *tnames[] = {"NONE","FOPDT","SOPDT_OVER","SOPDT_UNDER",
                            "IPDT","DIPDT","FOPDT_ITAE"};
    const char *tn = (result->model_type < MI_MODEL_COUNT)
        ? tnames[result->model_type] : "UNKNOWN";
    fprintf(fp, "=== Model Identification Result ===\n");
    fprintf(fp, "  Model: %s  Converged: %s\n",
            tn, result->converged ? "YES" : "NO");
    switch (result->model_type) {
    case MI_MODEL_FOPDT:
        fprintf(fp, "  K=%.4f tau=%.4f theta=%.4f\n",
                result->model.fopdt.K, result->model.fopdt.tau,
                result->model.fopdt.theta); break;
    case MI_MODEL_SOPDT_OVER:
        fprintf(fp, "  K=%.4f tau1=%.4f tau2=%.4f theta=%.4f\n",
                result->model.sopdt_over.K, result->model.sopdt_over.tau1,
                result->model.sopdt_over.tau2, result->model.sopdt_over.theta);
        break;
    case MI_MODEL_SOPDT_UNDER:
        fprintf(fp, "  K=%.4f wn=%.4f zeta=%.4f theta=%.4f\n",
                result->model.sopdt_under.K, result->model.sopdt_under.wn,
                result->model.sopdt_under.zeta, result->model.sopdt_under.theta);
        break;
    case MI_MODEL_IPDT:
        fprintf(fp, "  Ki=%.4f theta=%.4f\n",
                result->model.ipdt.Ki, result->model.ipdt.theta); break;
    case MI_MODEL_DIPDT:
        fprintf(fp, "  Kii=%.4f theta=%.4f\n",
                result->model.dipdt.Kii, result->model.dipdt.theta); break;
    default: break;
    }
    fprintf(fp, "  RMSE=%.4f R2=%.4f Fit%%=%.1f AIC=%.2f BIC=%.2f\n",
            result->rmse, result->r_squared, result->fit_percent,
            result->aic, result->bic);
}


double mi_gain_confidence_interval(const MIDataBuffer *data,
                                   const MIModelResult *result) {
    if (!data || !result || data->length < 3) return -1.0;
    size_t n = data->length;
    double sigma2_hat = result->ss_residual / (double)(n - result->n_params);
    double u_mean = 0.0;
    size_t i;
    for (i = 0; i < n; i++) u_mean += data->u_data[i];
    u_mean /= (double)n;
    double su = 0.0;
    for (i = 0; i < n; i++) {
        double d = data->u_data[i] - u_mean;
        su += d * d;
    }
    if (su < 1e-15) return -1.0;
    double se_K = sqrt(sigma2_hat) / sqrt(su);
    return 1.96 * se_K;
}

int mi_cross_validate(const MIDataBuffer *data, MIModelResult *result) {
    if (!data || !result || data->length < 20) return -1;
    size_t n_train = data->length / 2;
    MIDataBuffer train_buf = *data;
    train_buf.length = n_train;
    MIModelResult train_result;
    int ret = mi_identify_fopdt_area(&train_buf, &train_result);
    if (ret != 0) return -1;
    size_t k;
    double du = data->step_amp, y0 = data->y_data[0];
    double ss_test = 0.0;
    size_t n_test = data->length - n_train;
    for (k = n_train; k < data->length; k++) {
        double t = (double)k * data->Ts;
        double yh = y0 + mi_evaluate_step_response(MI_MODEL_FOPDT,
                       &train_result.model.fopdt, du, t);
        ss_test += (data->y_data[k] - yh) * (data->y_data[k] - yh);
    }
    result->rmse = sqrt(ss_test / (double)n_test);
    return 0;
}

int mi_residual_dof(const MIDataBuffer *data, const MIModelResult *result) {
    if (!data || !result) return -1;
    return (int)data->length - result->n_params;
}

double mi_f_test(const MIModelResult *simple, const MIModelResult *complex,
                 int n_data) {
    if (!simple || !complex || n_data <= complex->n_params) return 0.0;
    int df1 = complex->n_params - simple->n_params;
    int df2 = n_data - complex->n_params;
    if (df1 <= 0 || df2 <= 1) return 0.0;
    double num = (simple->ss_residual - complex->ss_residual) / (double)df1;
    double den = complex->ss_residual / (double)df2;
    return (den < 1e-15) ? 1e10 : num / den;
}

int mi_residual_whiteness_test(const MIDataBuffer *data,
                               const MIModelResult *result,
                               int max_lag, double *lb_stat) {
    if (!data || !result || max_lag < 1 || !lb_stat) return -1;
    size_t n = data->length;
    if (n < (size_t)(max_lag + 10)) return -1;
    double *e = (double *)malloc(n * sizeof(double));
    if (!e) return -1;
    size_t k;
    double du = data->step_amp, y0 = data->y_data[0];
    for (k = 0; k < n; k++) {
        double t = (double)k * data->Ts;
        double yh = y0 + mi_evaluate_step_response(result->model_type,
                       &result->model, du, t);
        e[k] = data->y_data[k] - yh;
    }
    double e_var = 0.0;
    for (k = 0; k < n; k++) e_var += e[k] * e[k];
    if (e_var < 1e-15) { free(e); return -1; }
    double Q = 0.0;
    int lag;
    for (lag = 1; lag <= max_lag; lag++) {
        double r = 0.0;
        for (k = (size_t)lag; k < n; k++) r += e[k] * e[k - (size_t)lag];
        r /= e_var;
        Q += r * r / (double)(n - (size_t)lag);
    }
    Q *= (double)n * ((double)n + 2.0);
    *lb_stat = Q;
    free(e);
    return 0;
}

int mi_identify_online(const MIDataBuffer *data, const MIModelResult *prev,
                       MIModelResult *result, double lambda) {
    (void)prev; /* unused — reserved for warm-start */
    if (!data || !result || lambda < 0.8 || lambda > 1.0) return -1;
    if (data->length < 3) return -1;
    double a = 0.9, b = 0.1;
    double p11 = 1000.0, p12 = 0.0, p22 = 1000.0;
    double du = data->step_amp, y0 = data->y_data[0];
    size_t k, n = data->length;
    for (k = 1; k < n; k++) {
        double ym = data->y_data[k] - y0;
        double y_lag = data->y_data[k-1] - y0;
        double yh = a * y_lag + b * du;
        double err = ym - yh;
        double s = p11*y_lag*y_lag + 2.0*p12*y_lag*du + p22*du*du;
        double denom = lambda + s;
        if (denom < 1e-15) continue;
        double k1 = (p11*y_lag + p12*du) / denom;
        double k2 = (p12*y_lag + p22*du) / denom;
        a += k1 * err; b += k2 * err;
        double p11n = (p11 - k1*(p11*y_lag + p12*du)) / lambda;
        double p12n = (p12 - k1*(p12*y_lag + p22*du)) / lambda;
        double p22n = (p22 - k2*(p12*y_lag + p22*du)) / lambda;
        p11 = p11n; p12 = p12n; p22 = p22n;
    }
    if (a <= 0.0 || a >= 1.0 || b <= 0.0) return -1;
    double tau = -data->Ts / log(a);
    double K = b / (1.0 - a);
    result->model_type = MI_MODEL_FOPDT;
    result->model.fopdt.K = K;
    result->model.fopdt.tau = tau;
    result->model.fopdt.theta = 0.0;
    result->converged = 1; result->n_params = 3;
    double ss_res = 0.0, y_mean = 0.0;
    for (k = 0; k < n; k++) y_mean += data->y_data[k];
    y_mean /= (double)n;
    double ss_tot = 0.0;
    for (k = 0; k < n; k++) {
        double t = (double)k * data->Ts;
        double yh = y0 + mi_evaluate_step_response(MI_MODEL_FOPDT,
                       &result->model.fopdt, du, t);
        double e = data->y_data[k] - yh;
        ss_res += e*e;
        double d = data->y_data[k] - y_mean;
        ss_tot += d*d;
    }
    result->ss_residual = ss_res; result->ss_total = ss_tot;
    result->rmse = sqrt(ss_res/(double)n);
    result->r_squared = (ss_tot>1e-15) ? (1.0-ss_res/ss_tot) : 0.0;
    return 0;
}
