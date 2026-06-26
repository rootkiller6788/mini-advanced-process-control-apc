/**
 * @file step_test_design.h
 * Step Test Design and Signal Generation for Process Identification.
 *
 * L1: Step amplitude, duration, Ts, PRBS, chirp, multi-sine
 * L2: Persistent excitation, D-optimal design, identifiability
 * L3: Signal generation, information matrix, persistence conditions
 * L4: Nyquist-Shannon, Fisher information, D-optimality theorem
 * L5: D/A/E-optimal design, PRBS generator (LFSR), chirp design
 * L6: Optimal step test for FOPDT/SOPDT
 * L7: APC step test protocols (Honeywell Profit, AspenTech DMC)
 * L8: Optimal experiment design, adaptive step tests
 * L9: AI-driven experiment design
 *
 * Refs: Ljung (1999), Goodwin & Payne (1977)
 */

#ifndef STEP_TEST_DESIGN_H
#define STEP_TEST_DESIGN_H

#include <stddef.h>
#include <stdint.h>

typedef struct {
    double amplitude;
    double duration;
    double sampling_time;
    double pre_step_time;
    int    num_steps;
    int    bidirectional;
} MIStepTestConfig;

typedef struct {
    double d_optimality;
    double a_optimality;
    double e_optimality;
    double min_snr_required;
    double expected_tau_error;
    double expected_K_error;
    double test_efficiency;
} MIStepTestQuality;

typedef struct {
    int    register_length;
    int    clock_period;
    double amplitude;
    double offset;
    int    seed;
} MIPRBSConfig;

typedef struct {
    double *frequencies;
    double *amplitudes;
    double *phases;
    int     n_freqs;
    double  offset;
} MIMultiSineConfig;

typedef struct {
    double f_start;
    double f_end;
    double duration;
    double amplitude;
    double offset;
} MIChirpConfig;

void mi_steptest_config_init(MIStepTestConfig *cfg);
double mi_min_step_duration(double tau, double theta, double settling_fraction);
double mi_optimal_sampling_time(double tau);
double mi_compute_snr(const double *y_pre, size_t n_pre, double delta_y_ss);
void mi_generate_step_signal(double *u, size_t n, size_t k_step,
                             double u0, double amplitude);
int mi_generate_prbs(double *prbs, size_t n, const MIPRBSConfig *cfg);
int mi_generate_chirp(double *signal, size_t n, double Ts,
                      const MIChirpConfig *cfg);
int mi_generate_multisine(double *signal, size_t n, double Ts,
                           const MIMultiSineConfig *cfg);
double mi_d_optimality(const double *X, size_t n, size_t p, double sigma2);
int mi_evaluate_step_test_quality(const MIStepTestConfig *cfg,
                                  const void *fopdt, MIStepTestQuality *qual);
void mi_recommend_step_test(double tau_est, double theta_est,
                            double noise_std, MIStepTestConfig *cfg);
double mi_fim_condition_number(double a, double b, double d);
int mi_fopdt_fim(const void *fopdt, double du,
                 size_t n_pts, const double *t_pts, double sigma2,
                 double F[9]);

#endif
