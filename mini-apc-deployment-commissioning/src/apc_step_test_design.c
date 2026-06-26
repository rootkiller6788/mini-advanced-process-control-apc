/**
 * @file apc_step_test_design.c
 * @brief Implementation: APC Step Test Signal Generation and Data Quality
 *
 * Implements PRBS, GBN, staircase, multisine, and chirp signal generators.
 * Each function implements an independent knowledge point.
 */

#define _USE_MATH_DEFINES
#include "apc_step_test_design.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ==========================================================================
 * L5: PRBS Generation — LFSR-based Maximum-Length Sequence
 * ========================================================================== */

/**
 * Primitive polynomial tap positions for Galois LFSR.
 *
 * Knowledge: For a maximum-length sequence of length 2^n-1,
 * the feedback polynomial must be primitive in GF(2).
 *
 * Taps are stored as bitmask: bit i indicates tap at position i.
 * Only one primitive polynomial per register length is used.
 *
 * Reference: Golomb, S.W. (1982) "Shift Register Sequences", Aegean Park Press.
 */
static uint32_t prbs_taps(uint32_t reg_len)
{
    switch (reg_len) {
        case 4:  return 0x9;    /* x^4 + x + 1       → taps: bits 0,3 */
        case 5:  return 0x12;   /* x^5 + x^2 + 1     → taps: bits 0,2 */
        case 6:  return 0x21;   /* x^6 + x + 1       → taps: bits 0,5 */
        case 7:  return 0x41;   /* x^7 + x + 1       → taps: bits 0,6 */
        case 8:  return 0x8E;   /* x^8 + x^4 + x^3 + x^2 + 1 */
        case 9:  return 0x108;  /* x^9 + x^4 + 1     → taps: bits 0,4 */
        case 10: return 0x204;  /* x^10 + x^3 + 1    → taps: bits 0,3 */
        case 11: return 0x402;  /* x^11 + x^2 + 1    → taps: bits 0,2 */
        case 12: return 0x829;  /* x^12 + x^6 + x^4 + x + 1 */
        case 13: return 0x100D; /* x^13 + x^4 + x^3 + x + 1 */
        case 14: return 0x2015; /* x^14 + x^5 + x^3 + x + 1 */
        case 15: return 0x4001; /* x^15 + x + 1 */
        case 16: return 0x8016; /* x^16 + x^5 + x^3 + x^2 + 1 */
        default: return 0x0;    /* Unsupported length */
    }
}

uint32_t apc_prbs_generate(const ApcSignalConfig *config, double *output)
{
    if (!config || !output) return 0;
    if (config->register_length < 4 || config->register_length > 16) return 0;
    if (config->num_samples == 0) return 0;

    uint32_t taps = prbs_taps(config->register_length);
    if (taps == 0) return 0;

    /* Initialize shift register with seed (must be non-zero) */
    uint32_t reg = config->seed;
    if (reg == 0) reg = 0xACE1;  /* Default non-zero seed */
    reg &= ((1u << config->register_length) - 1);  /* Mask to reg length */

    uint32_t seq_len = (1u << config->register_length) - 1;
    uint32_t max_n = config->num_samples;

    /* Discard settling samples */
    for (uint32_t s = 0; s < config->settling_samples && s < seq_len; s++) {
        uint32_t feedback = 0;
        for (uint32_t b = 0; b < config->register_length; b++) {
            if (taps & (1u << b)) {
                feedback ^= (reg >> b) & 1u;
            }
        }
        reg = ((reg << 1) | feedback) & ((1u << config->register_length) - 1);
    }

    /* Generate PRBS sequence */
    for (uint32_t i = 0; i < max_n; i++) {
        /* Output: LSB determines sign */
        double sample = (reg & 1u) ? config->amplitude : -config->amplitude;
        output[i] = sample + config->bias;

        /* Galois LFSR: shift and XOR feedback */
        uint32_t feedback = 0;
        for (uint32_t b = 0; b < config->register_length; b++) {
            if (taps & (1u << b)) {
                feedback ^= (reg >> b) & 1u;
            }
        }
        reg = ((reg << 1) | feedback) & ((1u << config->register_length) - 1);
    }

    return max_n;
}

/* ==========================================================================
 * L5: GBN Generation — Generalized Binary Noise
 * ========================================================================== */

/**
 * Simple LCG pseudo-random number generator for portability.
 * Uses constants from Numerical Recipes.
 */
static uint32_t lcg_state = 123456789;

static void lcg_seed(uint32_t seed)
{
    lcg_state = seed;
    if (lcg_state == 0) lcg_state = 123456789;
}

static double lcg_rand(void)
{
    lcg_state = lcg_state * 1103515245u + 12345u;
    return (double)(lcg_state & 0x7FFFFFFF) / (double)0x7FFFFFFF;
}

uint32_t apc_gbn_generate(const ApcSignalConfig *config, double *output)
{
    if (!config || !output) return 0;
    if (config->num_samples == 0) return 0;

    lcg_seed(config->seed);

    /* GBN state: binary signal level */
    int state = (lcg_rand() > 0.5) ? 1 : -1;
    double switch_prob = config->switch_prob;
    if (switch_prob <= 0.0) switch_prob = APC_GBN_SWITCH_PROB_MED;
    if (switch_prob > 1.0)  switch_prob = 1.0;

    /* Discard settling samples */
    uint32_t total_samples = config->num_samples + config->settling_samples;

    for (uint32_t s = 0; s < total_samples; s++) {
        /* Switch state with probability p */
        if (lcg_rand() < switch_prob) {
            state = -state;
        }

        double sample = (double)state * config->amplitude + config->bias;

        if (s >= config->settling_samples) {
            output[s - config->settling_samples] = sample;
        }
    }

    return config->num_samples;
}

/* ==========================================================================
 * L5: Staircase Signal Generation
 * ========================================================================== */

uint32_t apc_staircase_generate(const ApcSignalConfig *config, double *output)
{
    if (!config || !output) return 0;
    if (config->num_samples == 0) return 0;

    uint32_t n_levels = config->num_levels;
    if (n_levels < 2) n_levels = 5;
    if (n_levels > 20) n_levels = 20;

    /* Samples per level (dwell time) */
    uint32_t dwell = config->num_samples / n_levels;
    if (dwell < 1) dwell = 1;

    double level_step = 2.0 * config->amplitude / (double)(n_levels - 1);
    double start = -config->amplitude;

    /* Discard settling samples */
    uint32_t idx = config->settling_samples;
    uint32_t output_idx = 0;

    for (uint32_t i = 0; i < n_levels && output_idx < config->num_samples; i++) {
        double level = start + (double)i * level_step;
        for (uint32_t d = 0; d < dwell && output_idx < config->num_samples; d++) {
            if (idx >= config->settling_samples) {
                output[output_idx++] = level + config->bias;
            }
            idx++;
        }
    }

    /* Fill any remaining samples with last level */
    double last_level = start + (double)(n_levels - 1) * level_step;
    while (output_idx < config->num_samples) {
        output[output_idx++] = last_level + config->bias;
    }

    return output_idx;
}

/* ==========================================================================
 * L5: Multisine Signal Generation
 * ========================================================================== */

/**
 * Schroeder phase design for low crest factor multisine.
 *
 * Schroeder phases minimize the peak-to-RMS ratio (crest factor)
 * of the multisine signal, which is important for respecting
 * actuator constraints while maximizing signal power.
 *
 * φ_k = -π·k·(k-1)/K
 *
 * where K = number of harmonics.
 *
 * Reference: Schroeder, M.R. (1970) "Synthesis of Low-Peak-Factor
 *   Signals and Binary Sequences with Low Autocorrelation",
 *   IEEE Trans. Info. Theory, 16(1), 85-89.
 */
static double schroeder_phase(uint32_t k, uint32_t K)
{
    return -M_PI * (double)(k * (k - 1)) / (double)K;
}

uint32_t apc_multisine_generate(const ApcSignalConfig *config, double *output)
{
    if (!config || !output) return 0;
    if (config->num_samples == 0) return 0;

    double f_min = config->min_freq_hz;
    double f_max = config->max_freq_hz;
    if (f_min <= 0.0) f_min = 0.001;
    if (f_max <= f_min) f_max = f_min * 10.0;

    double Ts = config->sample_interval;
    if (Ts <= 0.0) Ts = 1.0;

    /* Determine fundamental frequency and number of harmonics */
    double f0 = f_min;
    uint32_t K = (uint32_t)(f_max / f0);
    if (K < 1) K = 1;
    if (K > 50) K = 50;  /* Limit for computational efficiency */

    double A_k = config->amplitude / sqrt((double)K);  /* Equal power per harmonic */

    uint32_t total = config->num_samples + config->settling_samples;
    for (uint32_t i = 0; i < total; i++) {
        double t = (double)i * Ts;
        double sum = 0.0;
        for (uint32_t k = 1; k <= K; k++) {
            double f_k = f0 * (double)k;
            double phi_k = schroeder_phase(k, K);
            sum += A_k * sin(2.0 * M_PI * f_k * t + phi_k);
        }
        double sample = sum + config->bias;

        if (i >= config->settling_samples) {
            output[i - config->settling_samples] = sample;
        }
    }

    return config->num_samples;
}

/* ==========================================================================
 * L5: Chirp Signal Generation
 * ========================================================================== */

uint32_t apc_chirp_generate(const ApcSignalConfig *config, double *output)
{
    if (!config || !output) return 0;
    if (config->num_samples == 0) return 0;

    double f_min = config->min_freq_hz;
    double f_max = config->max_freq_hz;
    if (f_min <= 0.0) f_min = 0.001;
    if (f_max <= f_min) f_max = f_min * 10.0;

    double Ts = config->sample_interval;
    if (Ts <= 0.0) Ts = 1.0;

    double T_total = (double)(config->num_samples - 1) * Ts;

    /* Linear chirp: instantaneous frequency sweeps from f_min to f_max.
     * Phase(t) = 2π·f_min·t + π·(f_max-f_min)/T_total·t²
     * Signal(t) = A·sin(Phase(t))
     */
    double sweep_rate = (f_max - f_min) / T_total;

    uint32_t total = config->num_samples + config->settling_samples;
    for (uint32_t i = 0; i < total; i++) {
        double t = (double)i * Ts;
        double phase = 2.0 * M_PI * (f_min * t + 0.5 * sweep_rate * t * t);
        double sample = config->amplitude * sin(phase) + config->bias;

        if (i >= config->settling_samples) {
            output[i - config->settling_samples] = sample;
        }
    }

    return config->num_samples;
}

/* ==========================================================================
 * L5: Data Quality Analysis
 * ========================================================================== */

/**
 * Quick median calculation for small windows.
 *
 * Uses insertion sort for small arrays (Hampel window typically 5-7).
 */
static double median_small(double *arr, uint32_t n)
{
    /* Simple insertion sort for small n */
    for (uint32_t i = 1; i < n; i++) {
        double key = arr[i];
        int32_t j = (int32_t)i - 1;
        while (j >= 0 && arr[j] > key) {
            arr[j + 1] = arr[j];
            j--;
        }
        arr[j + 1] = key;
    }
    return arr[n / 2];
}

int apc_data_quality_check(const double *mv_data, const double *cv_data,
                            uint32_t num_mvs, uint32_t num_cvs,
                            uint32_t num_samples, ApcDataQuality *quality)
{
    if (!mv_data || !cv_data || !quality) return -1;
    if (num_mvs == 0 || num_cvs == 0 || num_samples < 10) return -1;

    memset(quality, 0, sizeof(ApcDataQuality));

    /* --- SNR estimation: use first CV as representative --- */
    double cv_mean = 0.0, cv_var = 0.0;
    for (uint32_t i = 0; i < num_samples; i++) {
        cv_mean += cv_data[i];
    }
    cv_mean /= (double)num_samples;
    for (uint32_t i = 0; i < num_samples; i++) {
        double d = cv_data[i] - cv_mean;
        cv_var += d * d;
    }
    cv_var /= (double)(num_samples - 1);

    /* Noise variance estimation via median-filter residual */
    const uint32_t filt_half = 3;
    double noise_var = 0.0;
    uint32_t count = 0;
    double window[7];  /* 2*3+1 = 7 */

    for (uint32_t i = filt_half; i < num_samples - filt_half; i++) {
        for (uint32_t j = 0; j < 2 * filt_half + 1; j++) {
            window[j] = cv_data[i - filt_half + j];
        }
        double med = median_small(window, 2 * filt_half + 1);
        double resid = cv_data[i] - med;
        noise_var += resid * resid;
        count++;
    }
    if (count > 0) noise_var /= (double)count;

    double signal_var = cv_var - noise_var;
    if (signal_var > 0.0 && noise_var > 0.0) {
        quality->snr_db = 10.0 * log10(signal_var / noise_var);
    } else if (signal_var <= 0.0) {
        quality->snr_db = -100.0;  /* No signal */
    } else {
        quality->snr_db = 100.0;  /* No noise */
    }

    /* --- Outlier detection: Hampel identifier (3×MAD) --- */
    /* Compute MAD (Median Absolute Deviation) */
    double *cv_copy = (double *)malloc(num_samples * sizeof(double));
    if (!cv_copy) return -1;
    memcpy(cv_copy, cv_data, num_samples * sizeof(double));

    double cv_median = median_small(cv_copy, num_samples);

    /* Absolute deviations from median */
    for (uint32_t i = 0; i < num_samples; i++) {
        cv_copy[i] = fabs(cv_data[i] - cv_median);
    }
    double mad = median_small(cv_copy, num_samples);
    double mad_scaled = 1.4826 * mad;  /* Consistency factor for normal dist */
    free(cv_copy);

    uint32_t outlier_count = 0;
    double threshold = 3.0 * mad_scaled;
    if (mad_scaled > 0.0) {
        for (uint32_t i = 0; i < num_samples; i++) {
            if (fabs(cv_data[i] - cv_median) > threshold) {
                outlier_count++;
            }
        }
    }
    quality->outlier_fraction = (double)outlier_count / (double)num_samples;

    /* --- Condition number estimation --- */
    /* Use trace/norm approximation: cond ≈ max(eig)/min(eig) */
    /* Simplified: compute norm of Toeplitz-like data matrix */
    double trace_val = 0.0;
    for (uint32_t i = 0; i < num_samples; i++) {
        trace_val += cv_data[i] * cv_data[i];
    }
    double norm2 = sqrt(trace_val);
    /* Estimate condition number from data spread */
    if (cv_var > 0.0) {
        quality->condition_number = norm2 / sqrt(cv_var * (double)num_samples);
    } else {
        quality->condition_number = INFINITY;
    }

    /* --- Cross-correlation between MVs --- */
    if (num_mvs > 1) {
        quality->mv_correlation_max = 0.0;
        for (uint32_t m1 = 0; m1 < num_mvs; m1++) {
            for (uint32_t m2 = m1 + 1; m2 < num_mvs; m2++) {
                double mx1 = 0.0, mx2 = 0.0;
                for (uint32_t s = 0; s < num_samples; s++) {
                    mx1 += mv_data[m1 * num_samples + s];
                    mx2 += mv_data[m2 * num_samples + s];
                }
                mx1 /= (double)num_samples;
                mx2 /= (double)num_samples;

                double num = 0.0, den1 = 0.0, den2 = 0.0;
                for (uint32_t s = 0; s < num_samples; s++) {
                    double d1 = mv_data[m1 * num_samples + s] - mx1;
                    double d2 = mv_data[m2 * num_samples + s] - mx2;
                    num  += d1 * d2;
                    den1 += d1 * d1;
                    den2 += d2 * d2;
                }
                double corr = (den1 > 0.0 && den2 > 0.0)
                              ? fabs(num / sqrt(den1 * den2)) : 0.0;
                if (corr > quality->mv_correlation_max) {
                    quality->mv_correlation_max = corr;
                }
            }
        }
    }

    /* --- Determine persistent excitation order --- */
    if (quality->snr_db >= APC_MIN_SNR_DB &&
        quality->condition_number <= APC_MAX_CONDITION_NUMBER) {
        quality->is_exciting = true;
        quality->pe_order = APC_PE_FULL;
    } else {
        quality->is_exciting = false;
        quality->pe_order = APC_PE_NONE;
    }

    return 0;
}

/* ==========================================================================
 * L5: MV Correlation Matrix
 * ========================================================================== */

int apc_mv_correlation_matrix(const double *mv_data, uint32_t num_mvs,
                               uint32_t num_samples, double *corr_out)
{
    if (!mv_data || !corr_out) return -1;
    if (num_mvs < 2 || num_samples < 3) return -1;

    /* Compute means for each MV */
    double *means = (double *)malloc(num_mvs * sizeof(double));
    if (!means) return -1;

    for (uint32_t m = 0; m < num_mvs; m++) {
        double sum = 0.0;
        for (uint32_t s = 0; s < num_samples; s++) {
            sum += mv_data[m * num_samples + s];
        }
        means[m] = sum / (double)num_samples;
    }

    /* Compute correlation matrix (upper triangular, row-major) */
    for (uint32_t i = 0; i < num_mvs; i++) {
        corr_out[i * num_mvs + i] = 1.0;  /* Diagonal = 1.0 */
        for (uint32_t j = i + 1; j < num_mvs; j++) {
            double num = 0.0, den1 = 0.0, den2 = 0.0;
            for (uint32_t s = 0; s < num_samples; s++) {
                double d1 = mv_data[i * num_samples + s] - means[i];
                double d2 = mv_data[j * num_samples + s] - means[j];
                num  += d1 * d2;
                den1 += d1 * d1;
                den2 += d2 * d2;
            }
            double r = (den1 > 0.0 && den2 > 0.0)
                       ? num / sqrt(den1 * den2) : 0.0;
            corr_out[i * num_mvs + j] = r;
            corr_out[j * num_mvs + i] = r;  /* Symmetric */
        }
    }

    free(means);
    return 0;
}

/* ==========================================================================
 * L5: Campaign Design
 * ========================================================================== */

int apc_campaign_design(ApcStepTestCampaign *campaign,
                         const char **mv_tags,
                         const double *mv_nominal,
                         const double *mv_min,
                         const double *mv_max,
                         uint32_t num_mvs,
                         bool is_sequential)
{
    if (!campaign || !mv_tags || !mv_nominal || !mv_min || !mv_max) return -1;
    if (num_mvs == 0 || num_mvs > 20) return -1;

    memset(campaign, 0, sizeof(ApcStepTestCampaign));

    campaign->mvs = (ApcMvStepDesign *)calloc(num_mvs, sizeof(ApcMvStepDesign));
    if (!campaign->mvs) return -1;

    campaign->num_mvs = num_mvs;
    campaign->is_sequential = is_sequential;

    /* Default: 48-hour test, 1-minute sampling */
    campaign->test_duration_h = is_sequential ? 48.0 * (double)num_mvs : 48.0;
    campaign->total_samples = (uint32_t)(campaign->test_duration_h * 3600.0 / 60.0);
    campaign->step_count = 0;
    campaign->target_snr_db = APC_MIN_SNR_DB;

    for (uint32_t m = 0; m < num_mvs; m++) {
        ApcMvStepDesign *mv = &campaign->mvs[m];
        strncpy(mv->mv_tag, mv_tags[m], 31);
        mv->mv_tag[31] = '\0';
        mv->nominal_value = mv_nominal[m];
        mv->min_limit     = mv_min[m];
        mv->max_limit     = mv_max[m];

        /* Step size: 5% of MV range (industry standard for step tests) */
        double range = mv_max[m] - mv_min[m];
        mv->step_size = range * 0.05;

        /* Default: PRBS with register length 8 (255-sample sequence) */
        mv->signal_config.type            = APC_SIGNAL_PRBS;
        mv->signal_config.amplitude       = mv->step_size;
        mv->signal_config.bias            = mv_nominal[m];
        mv->signal_config.sample_interval = 60.0;  /* 1 minute */
        mv->signal_config.num_samples     = campaign->total_samples;
        mv->signal_config.register_length = APC_PRBS_REG_LEN_8;
        mv->signal_config.switch_prob     = APC_GBN_SWITCH_PROB_MED;
        mv->signal_config.min_freq_hz     = 0.0001;
        mv->signal_config.max_freq_hz     = 0.0083;  /* Nyquist for 1-min sample */
        mv->signal_config.num_levels      = 5;
        mv->signal_config.seed            = 12345 + m * 1000;
        mv->signal_config.settling_samples= 5;

        mv->generated_signal = NULL;
        mv->active = true;
    }

    return 0;
}
