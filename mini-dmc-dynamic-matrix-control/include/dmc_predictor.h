#ifndef DMC_PREDICTOR_H
#define DMC_PREDICTOR_H

#include "dmc_defs.h"
#include "dmc_model.h"

#ifdef __cplusplus
extern "C" {
#endif

DMCStatus dmc_build_dynamic_matrix(const StepResponseModel *model, int P, int M, DynamicMatrix *A);
void      dmc_free_dynamic_matrix(DynamicMatrix *A);
double    dmc_dynamic_matrix_element(const DynamicMatrix *A, int i, int j);
DMCStatus dmc_matrix_vector_mul(const DynamicMatrix *A, const double *x, double *y);

DMCStatus dmc_predict_free_response(const StepResponseModel *model, const DMCState *state, double *y_free);
DMCStatus dmc_predict_forced_response(const DynamicMatrix *A, const double *du, double *y_forced);
DMCStatus dmc_predict_total_response(const StepResponseModel *model, const DMCState *state, const DynamicMatrix *A, const double *du, double *y_total);

DMCStatus dmc_state_init(DMCState *state, const DMCConfig *config);
void      dmc_state_free(DMCState *state);
DMCStatus dmc_state_update(DMCState *state, const StepResponseModel *model, double u_new, double y_new);

double    dmc_estimate_disturbance(double y_measured, double y_predicted);
DMCStatus dmc_calculate_error_trajectory(DMCState *state, double setpoint, const DMCConfig *config, double *error);

DMCStatus dmc_compute_singular_values(DynamicMatrix *A);
double    dmc_condition_number(const DynamicMatrix *A);

DMCStatus dmc_build_mimo_dynamic_matrix(const MIMOStepModel *mimo, int P, int M, DynamicMatrix *A_mimo);

DMCStatus dmc_cholesky_decompose(int n, const double *H, double *L);
DMCStatus dmc_cholesky_solve(int n, const double *L, const double *b, double *x);

DMCStatus dmc_qr_decompose(const double *A_data, int P, int M, double *Q, double *R);
DMCStatus dmc_householder_reflector(int n, double *x, double *v, double *beta);
DMCStatus dmc_qr_solve(const double *A_data, int P, int M, const double *b, double *x);

#ifdef __cplusplus
}
#endif
#endif
