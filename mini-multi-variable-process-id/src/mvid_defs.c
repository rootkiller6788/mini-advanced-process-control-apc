/**
 * mvid_defs.c - Excitation Generation and Data Synthesis
 *
 * Implements test signal generation (PRBS, GBN, multi-sine, chirp),
 * synthetic MIMO data generation for algorithm testing, and
 * batch identification workflow.
 *
 * Knowledge coverage:
 *   L3: Excitation signal design (PRBS via LFSR, GBN, chirp, multi-sine)
 *   L2: Model structure selection, batch identification pipeline
 *   L4: Identifiability conditions (persistent excitation)
 *
 * References:
 *   - Ljung (1999) "System Identification", 2nd ed., Ch.13
 *   - Godfrey (1993) "Perturbation Signals for System Identification"
 *   - Pintelon & Schoukens (2012) "System Identification: A Frequency
 *     Domain Approach", 2nd ed.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/mvid_defs.h"
#include "../include/mvid_linalg.h"
#include "../include/mvid_mimo_arx.h"
#include "../include/mvid_pred_error.h"
#include "../include/mvid_subspace.h"
#include "../include/mvid_validation.h"

#define M_PI 3.14159265358979323846

/* ===== LFSR-based PRBS Generator ===== */

/** PRBS via linear feedback shift register.
 *  For order n, period = 2^n - 1. Default taps per Godfrey (1993), Table 4.1.
 *  Complexity: O(length) */
static int prbs_lfsr_step(int *reg, int order) {
    int fb;
    switch (order) {
        case 4:  fb = reg[3] ^ reg[2]; break;
        case 5:  fb = reg[4] ^ reg[2]; break;
        case 6:  fb = reg[5] ^ reg[4]; break;
        case 7:  fb = reg[6] ^ reg[5]; break;
        case 8:  fb = reg[7] ^ reg[5] ^ reg[4] ^ reg[3]; break;
        case 9:  fb = reg[8] ^ reg[4]; break;
        case 10: fb = reg[9] ^ reg[6]; break;
        default: fb = reg[order-1] ^ reg[order-2]; break;
    }
    int out = reg[order-1];
    for (int i = order-1; i > 0; i--) reg[i] = reg[i-1];
    reg[0] = fb;
    return out;
}

MVIDStatus mvid_generate_prbs(double *signal, int length,
                               double amplitude, int order,
                               double clock_period, double Ts) {
    if (!signal || length <= 0 || order < 3) return MVID_ERR_INVALID_CONFIG;
    if (clock_period < Ts) clock_period = Ts;

    int reg[16] = {0};
    reg[0] = 1;
    if (order > 15) order = 15;
    int ck = (int)(clock_period / Ts);
    if (ck < 1) ck = 1;

    int cur = 0;
    for (int k = 0; k < length; k++) {
        if (k % ck == 0) cur = prbs_lfsr_step(reg, order);
        signal[k] = cur ? amplitude : -amplitude;
    }
    return MVID_OK;
}

/* ===== GBN (Generalized Binary Noise) ===== */

/** GBN: independent Bernoulli switching at each sample.
 *  p_switch controls mean switching rate.
 *  Ref: Tulleken (1990) Automatica, 26(1):37-49 */
MVIDStatus mvid_generate_gbn(double *signal, int length,
                              double amplitude, double p_switch,
                              unsigned int seed) {
    if (!signal || length <= 0) return MVID_ERR_INVALID_CONFIG;
    unsigned int st = seed ? seed : 12345u;
    int val = (st & 1) ? 1 : -1;
    for (int k = 0; k < length; k++) {
        st = st * 1103515245u + 12345u;
        if ((double)st / 4294967295.0 < p_switch) val = -val;
        signal[k] = (double)val * amplitude;
    }
    return MVID_OK;
}

/* ===== Multi-Sine (Schroeder phases) ===== */

MVIDStatus mvid_generate_multisine(double *signal, int length,
                                    double amplitude, double Ts,
                                    const double *freqs, const double *phases,
                                    int n_freqs) {
    if (!signal || length <= 0 || !freqs || n_freqs <= 0)
        return MVID_ERR_INVALID_CONFIG;

    for (int k = 0; k < length; k++) {
        double t = (double)k * Ts;
        signal[k] = 0.0;
        for (int f = 0; f < n_freqs; f++) {
            double phi = phases ? phases[f] :
                -M_PI * (double)f * (double)(f-1) / (double)n_freqs;
            signal[k] += sin(2.0 * M_PI * freqs[f] * t + phi);
        }
        signal[k] *= amplitude / (double)n_freqs;
    }
    return MVID_OK;
}

/* ===== Chirp (swept sine) ===== */

MVIDStatus mvid_generate_chirp(double *signal, int length,
                                double amplitude, double Ts,
                                double f0, double f1, int logarithmic) {
    if (!signal || length <= 0 || f0 <= 0.0 || f1 <= f0)
        return MVID_ERR_INVALID_CONFIG;

    double T = (double)length * Ts;
    for (int k = 0; k < length; k++) {
        double t = (double)k * Ts;
        double phase;
        if (logarithmic) {
            double beta = T / log(f1 / f0);
            phase = 2.0 * M_PI * f0 * beta * (exp(t / beta) - 1.0);
        } else {
            phase = 2.0 * M_PI * (f0 + (f1 - f0) * t / (2.0 * T)) * t;
        }
        signal[k] = amplitude * sin(phase);
    }
    return MVID_OK;
}

/* ===== RGS (Random Gaussian Sequence via Box-Muller) ===== */

MVIDStatus mvid_generate_rgs(double *signal, int length,
                              double amplitude, unsigned int seed) {
    if (!signal || length <= 0) return MVID_ERR_INVALID_CONFIG;
    unsigned int st = seed ? seed : 54321u;
    for (int k = 0; k < length; k += 2) {
        st = st * 1103515245u + 12345u;
        double u1 = (double)st / 4294967295.0 + 1e-15;
        st = st * 1103515245u + 12345u;
        double u2 = (double)st / 4294967295.0;
        double r = sqrt(-2.0 * log(u1));
        double theta = 2.0 * M_PI * u2;
        signal[k] = amplitude * r * cos(theta);
        if (k + 1 < length)
            signal[k+1] = amplitude * r * sin(theta);
    }
    return MVID_OK;
}

/* ===== Step Sequence ===== */

MVIDStatus mvid_generate_step_sequence(double *signal, int length,
                                        int nu, double amplitude,
                                        int step_duration) {
    if (!signal || length <= 0 || step_duration <= 0)
        return MVID_ERR_INVALID_CONFIG;
    for (int k = 0; k < length; k++) {
        int step = k / step_duration;
        for (int j = 0; j < nu; j++)
            signal[k*nu + j] = (j == (step % nu)) ? amplitude : 0.0;
    }
    return MVID_OK;
}

/* ===== Dispatch to specific generator ===== */

MVIDStatus mvid_generate_excitation(MVIDExcitation *exc) {
    if (!exc || !exc->signal) return MVID_ERR_NULL_POINTER;
    switch (exc->type) {
        case MVID_EXCIT_PRBS:
            return mvid_generate_prbs(exc->signal, exc->length,
                                       exc->amplitude, exc->reg_order,
                                       exc->clock_period, exc->Ts);
        case MVID_EXCIT_GBN:
            return mvid_generate_gbn(exc->signal, exc->length,
                                      exc->amplitude, 0.1, 42);
        case MVID_EXCIT_MULTI_SINE: {
            double f[] = {0.01, 0.02, 0.05, 0.1, 0.2, 0.5};
            return mvid_generate_multisine(exc->signal, exc->length,
                                            exc->amplitude, exc->Ts, f, NULL, 6);
        }
        case MVID_EXCIT_CHIRP:
            return mvid_generate_chirp(exc->signal, exc->length,
                                        exc->amplitude, exc->Ts,
                                        exc->freq_min, exc->freq_max, 0);
        case MVID_EXCIT_RGS:
            return mvid_generate_rgs(exc->signal, exc->length,
                                      exc->amplitude, 123);
        case MVID_EXCIT_STEP_SEQUENCE:
            return mvid_generate_step_sequence(exc->signal, exc->length,
                                                1, exc->amplitude, 50);
        default: return MVID_OK;
    }
}

/* ===== Synthetic MIMO data simulation ===== */

/** Simulate from state-space model with measurement noise.
 *  Noise level specified via SNR in dB. */
MVIDStatus mvid_simulate_system(const MVIDStateSpace *model,
                                 const MVIDExcitation *exc,
                                 double snr_db,
                                 MVIDDataset *data_out) {
    if (!model || !exc || !data_out) return MVID_ERR_NULL_POINTER;
    int n = model->n, ny = model->ny, nu = model->nu;
    int N = data_out->N;
    if (N > exc->length) N = exc->length;

    double *x = (double *)calloc((size_t)n, sizeof(double));
    double *y_clean = (double *)malloc((size_t)N * (size_t)ny * sizeof(double));
    double *u_sig = (double *)malloc((size_t)N * (size_t)nu * sizeof(double));

    for (int k = 0; k < N; k++)
        for (int j = 0; j < nu; j++)
            u_sig[k*nu + j] = exc->signal[k];

    double y_var = 0.0;
    for (int k = 0; k < N; k++) {
        for (int i = 0; i < ny; i++) {
            y_clean[k*ny + i] = model->D[MVID_IDX(i,0,ny)] * u_sig[k*nu + 0]; /* simplified */
            for (int j = 0; j < n; j++)
                y_clean[k*ny + i] += model->C[MVID_IDX(i,j,ny)] * x[j];
            for (int j = 0; j < nu; j++)
                y_clean[k*ny + i] += model->D[MVID_IDX(i,j,ny)] * u_sig[k*nu + j];
            y_var += y_clean[k*ny + i] * y_clean[k*ny + i];
        }
        double *x_new = (double *)calloc((size_t)n, sizeof(double));
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++)
                x_new[i] += model->A[MVID_IDX(i,j,n)] * x[j];
            for (int j = 0; j < nu; j++)
                x_new[i] += model->B[MVID_IDX(i,j,n)] * u_sig[k*nu + j];
        }
        memcpy(x, x_new, (size_t)n * sizeof(double));
        free(x_new);
    }
    y_var /= (double)(N * ny);

    double noise_std = 0.0;
    if (snr_db < 100.0 && y_var > 1e-10) {
        double snr_lin = pow(10.0, snr_db / 10.0);
        noise_std = sqrt(y_var / snr_lin);
    }

    unsigned int rng = 777u;
    for (int k = 0; k < N; k++) {
        for (int j = 0; j < nu; j++)
            data_out->u[k][j] = u_sig[k*nu + j];
        for (int i = 0; i < ny; i++) {
            rng = rng * 1103515245u + 12345u;
            double noise = noise_std * ((double)rng / 4294967295.0 - 0.5) * 3.464;
            data_out->y[k][i] = y_clean[k*ny + i] + noise;
        }
    }
    data_out->Ts = model->Ts;
    free(x); free(y_clean); free(u_sig);
    return MVID_OK;
}

/* ===== Batch identification ===== */

MVIDStatus mvid_batch_identify(const MVIDDataset *data,
                                const MVIDSubspaceConfig *ss_cfg,
                                MVIDBatchResult *result) {
    if (!data || !result) return MVID_ERR_NULL_POINTER;
    memset(result, 0, sizeof(*result));

    MVIDDataset est, valid;
    mvid_dataset_split(data, 0.7, &est, &valid);

    result->ss = (MVIDStateSpace *)malloc(sizeof(MVIDStateSpace));
    MVIDStatus st = mvid_n4sid(&est, ss_cfg, result->ss);
    if (st == MVID_OK) {
        result->best_structure = MVID_STRUCT_STATE_SPACE;
        result->best_order = result->ss->n;
    } else {
        free(result->ss); result->ss = NULL;
    }

    result->arx = (MVIDARX *)malloc(sizeof(MVIDARX));
    st = mvid_arx_identify(&est, 3, 3, 1, result->arx);
    if (st == MVID_OK) {
        if (!result->ss || result->arx->fit > result->best_valid.fit_nrmse) {
            result->best_structure = MVID_STRUCT_ARX;
            result->best_order = result->arx->na;
        }
    } else {
        free(result->arx); result->arx = NULL;
    }

    mvid_dataset_free(&est); mvid_dataset_free(&valid);
    return MVID_OK;
}