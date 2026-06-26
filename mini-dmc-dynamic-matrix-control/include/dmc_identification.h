#ifndef DMC_IDENTIFICATION_H
#define DMC_IDENTIFICATION_H

#include "dmc_defs.h"
#include "dmc_model.h"

/**
 * dmc_identification.h — Step Test and Model Identification API
 *
 * L1: Step test — the fundamental experiment for DMC model building
 * L2: Open-loop identification via step response
 * L3: PRBS (Pseudo-Random Binary Sequence) excitation design
 * L4: Persistence of excitation condition for identifiability
 * L5: Least-squares, instrumental variable, and subspace identification methods
 */

#ifdef __cplusplus
extern "C" {
#endif

DMCStatus dmc_prbs_generate(int *sequence, int length, int register_bits, int seed);
DMCStatus dmc_step_test_design(double *u_profile, double *t_points, int n_steps, double u_min, double u_max, double t_total, double step_min_duration);

DMCStatus dmc_fir_identify_ls(const double *u, const double *y, int n_samples, double *h, int h_len);

DMCStatus dmc_arx_identify_ls(const double *u, const double *y, int n_samples, double *A, int na, double *B, int nb, int nk);
double     dmc_arx_predict(const double *u, const double *y, int n, const double *A, int na, const double *B, int nb, int nk);
double     dmc_arx_simulate(const double *u, int n, const double *A, int na, const double *B, int nb, int nk);

DMCStatus dmc_identify_to_step_model(const double *h, int h_len, double Ts, StepResponseModel *model);

DMCStatus dmc_model_order_selection(const double *u, const double *y, int n_samples, int N_min, int N_max, int *best_N, double *aic_values);
double     dmc_cross_validate(const StepResponseModel *model, const double *u_val, const double *y_val, int n_val);

DMCStatus dmc_instrumental_variable(const double *u, const double *y, int n_samples, const double *z, double *h, int h_len);

DMCStatus dmc_pem_identify(const double *u, const double *y, int n_samples, StepResponseModel *model, int N_max, double Ts, int max_iter);

#ifdef __cplusplus
}
#endif
#endif
