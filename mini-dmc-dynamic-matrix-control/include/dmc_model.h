#ifndef DMC_MODEL_H
#define DMC_MODEL_H

#include "dmc_defs.h"

/**
 * dmc_model.h — Step Response Model API
 *
 * L1: StepResponseModel struct definition (in dmc_defs.h)
 * L2: Free response / forced response decomposition
 * L3: Step response coefficient array as convolution kernel
 * L4: Model truncation error bounds
 * L5: Least-squares identification, transfer function to step response conversion
 */

#ifdef __cplusplus
extern "C" {
#endif

DMCStatus step_model_alloc(StepResponseModel *model, int N);
void      step_model_free(StepResponseModel *model);

DMCStatus step_model_from_first_order(StepResponseModel *model, double Kp, double tau, double theta, double Ts);
DMCStatus step_model_from_second_order(StepResponseModel *model, double Kp, double tau1, double tau2, double zeta, double theta, double Ts);

typedef double (*TransferFuncEval)(double s, void *params);
DMCStatus step_model_from_transfer_function(StepResponseModel *model, TransferFuncEval G, void *params, double Ts, int N_max, double tol);

DMCStatus step_model_truncate(StepResponseModel *model, int N_new);

DMCStatus step_model_identify_ls(StepResponseModel *model, const double *u, const double *y, int n_samples, int N_max, double Ts);

double step_model_gain(const StepResponseModel *model);
double step_model_tau63(const StepResponseModel *model);
double step_model_settling_time(const StepResponseModel *model, double tol);
double step_model_predict(const StepResponseModel *model, const double *du_history, int n_history, int k);

DMCStatus mimo_step_alloc(MIMOStepModel *mimo, int ny, int nu);
void      mimo_step_free(MIMOStepModel *mimo);
DMCStatus mimo_step_set_model(MIMOStepModel *mimo, int i_out, int j_in, const StepResponseModel *model);
DMCStatus mimo_step_get_gain_matrix(MIMOStepModel *mimo);

double     step_model_rmse(const StepResponseModel *model, const double *u, const double *y, int n);
double     step_model_aic(const StepResponseModel *model, const double *u, const double *y, int n);

#ifdef __cplusplus
}
#endif
#endif
