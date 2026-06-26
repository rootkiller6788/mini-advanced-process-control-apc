#ifndef DMC_CONTROLLER_H
#define DMC_CONTROLLER_H

#include "dmc_defs.h"
#include "dmc_model.h"
#include "dmc_predictor.h"

#ifdef __cplusplus
extern "C" {
#endif

DMCStatus dmc_config_init(DMCConfig *config, int P, int M, double lambda, double Ts);
DMCStatus dmc_config_validate(const DMCConfig *config);

DMCStatus dmc_gain_matrix_compute(const DynamicMatrix *A, double lambda, double **K_out, int *K_rows, int *K_cols);
void      dmc_gain_matrix_free(double *K);

DMCStatus dmc_unconstrained_solve(const DynamicMatrix *A, const double *error, double lambda, DMCSolution *sol);
DMCStatus dmc_unconstrained_solve_cholesky(const DynamicMatrix *A, const double *error, double lambda, DMCSolution *sol);

DMCStatus dmc_online_step(DMCState *state, const StepResponseModel *model, const DMCConfig *config, double setpoint, double *u_new, DMCPerformance *perf);
DMCStatus dmc_setpoint_trajectory_generate(double y_current, double setpoint, double alpha, int P, double Ts, double *traj);

double dmc_compute_cost(const DynamicMatrix *A, const double *error, const double *du, double lambda);
DMCStatus dmc_calculate_move_single(const DynamicMatrix *A, const double *error, double lambda, double *du_first);
double dmc_move_suppression_sweep(const DynamicMatrix *A, const double *error, double lambda_min, double lambda_max, int n_points, double *du_norm_out);

DMCStatus dmc_performance_init(DMCPerformance *perf);
void      dmc_performance_update(DMCPerformance *perf, double error, double du, double Ts);

DMCStatus dmc_simulate_step_response(const StepResponseModel *model, const DMCConfig *config, double y0, double setpoint, int n_steps, double *u_out, double *y_out);

DMCStatus dmc_stability_eigenvalues(const DynamicMatrix *A, double lambda, double *eig_real, double *eig_imag, int M);
DMCStatus dmc_lyapunov_construct(int n, const double *A_cl, const double *Q, double *P);
DMCStatus dmc_terminal_cost_design(const StepResponseModel *model, double lambda, double *P, int *n);
DMCStatus dmc_monte_carlo_stability(const StepResponseModel *nominal_model, const DMCConfig *config, int n_trials, double gain_std, double tau_std, double *prob_stable, double *mean_ise);
DMCStatus dmc_adaptive_lambda(double *lambda_current, double y, double setpoint, double du_prev, double lambda_0, double beta, double gamma, double lambda_max);
DMCStatus dmc_robustness_margins(const StepResponseModel *model, const DMCConfig *config, double *gain_margin, double *phase_margin);
DMCStatus dmc_simulate_disturbance_rejection(const StepResponseModel *model, const DMCConfig *config, double y0, double setpoint, double disturbance_mag, int dist_step, int n_steps, double *u_out, double *y_out);

#ifdef __cplusplus
}
#endif
#endif
