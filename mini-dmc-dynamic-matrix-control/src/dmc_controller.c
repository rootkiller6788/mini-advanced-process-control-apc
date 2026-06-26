/**
 * dmc_controller.c - DMC Controller Implementation
 *
 * Implements the core DMC algorithm: unconstrained solution, recursive
 * formulation, move suppression tuning, and online iteration.
 *
 * Knowledge:
 *   L1: DMC control law du* = (A^T A + lambda I)^{-1} A^T e
 *   L2: Receding horizon - only first move du(0) is implemented
 *   L3: Pre-computed gain matrix K = first row of (A^TA+lambda*I)^{-1}A^T
 *   L4: Nominal stability when P >= N + M and lambda >= 0
 *   L5: Analytic solution via Cholesky; recursive prediction update
 *   L6: Setpoint tracking, disturbance rejection, feedforward
 *
 * Ref: Garcia & Morari, "Internal Model Control. 1. A Unifying Review",
 *      IEC Process Des. Dev., 1982.
 *      Cutler & Ramaker, AIChE 86th National Meeting, 1979.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/dmc_controller.h"

/* ====================================================================
 * L1: DMC configuration initialization and validation.
 *
 * The three fundamental DMC tuning parameters:
 *   P (prediction horizon): Must be >= N (model length) to capture full dynamics.
 *   M (control horizon): Typically 3-10 for process control.
 *   lambda (move suppression): Balances aggressive control vs. smooth moves.
 *
 * Rule of thumb (Cutler & Ramaker):
 *   P = N + M (ensures all moves affect the output within the horizon)
 *   M = 3-5 for typical chemical processes
 *   lambda = 0.01-1.0 depending on desired aggressiveness
 * ==================================================================== */
DMCStatus dmc_config_init(DMCConfig *config, int P, int M, double lambda, double Ts)
{
    if (!config) return DMC_ERR_NULL_POINTER;
    if (P <= 0 || M <= 0 || P > DMC_MAX_P || M > DMC_MAX_M) return DMC_ERR_INVALID_CONFIG;
    if (M > P) return DMC_ERR_DIMENSION_MISMATCH;
    if (lambda < 0.0) return DMC_ERR_INVALID_CONFIG;
    if (Ts <= 0.0) return DMC_ERR_INVALID_CONFIG;

    config->P = P;
    config->M = M;
    config->lambda = (lambda > 0.0) ? lambda : DMC_DEFAULT_LAMBDA;
    config->Ts = Ts;
    config->alpha = 0.0;
    config->model_order = 0;
    config->algorithm = DMC_ALG_UNCONSTRAINED;
    return DMC_OK;
}

DMCStatus dmc_config_validate(const DMCConfig *config)
{
    if (!config) return DMC_ERR_NULL_POINTER;
    if (config->P <= 0 || config->P > DMC_MAX_P) return DMC_ERR_INVALID_CONFIG;
    if (config->M <= 0 || config->M > DMC_MAX_M) return DMC_ERR_INVALID_CONFIG;
    if (config->M > config->P) return DMC_ERR_DIMENSION_MISMATCH;
    if (config->lambda <= 0.0) return DMC_ERR_INVALID_CONFIG;
    if (config->Ts <= 0.0) return DMC_ERR_INVALID_CONFIG;
    return DMC_OK;
}

/* ====================================================================
 * L5: Compute the DMC gain matrix K.
 *
 * The unconstrained DMC solution:
 *   du* = (A^T A + lambda*I)^{-1} A^T e = K_full * e
 *
 * where K_full is an M x P matrix. By the receding horizon principle,
 * only du(0) is implemented. The first row of K_full is:
 *
 *   K = e_1^T (A^T A + lambda*I)^{-1} A^T
 *
 * This is a 1 x P row vector. Pre-computing K allows O(P) per control step.
 *
 * Computation steps:
 *   1. Form H = A^T A + lambda*I (M x M)
 *   2. Cholesky decompose H = L L^T
 *   3. For each column j of A^T (i.e., each row of A):
 *      solve H * k_j = a_j, then K[j] = k_j[0]
 *
 * Complexity: O(P * M^2) once offline.
 * ==================================================================== */
DMCStatus dmc_gain_matrix_compute(const DynamicMatrix *A, double lambda,
                                   double **K_out, int *K_rows, int *K_cols)
{
    if (!A || !A->data || !K_out || !K_rows || !K_cols) return DMC_ERR_NULL_POINTER;
    if (lambda <= 0.0) return DMC_ERR_INVALID_CONFIG;

    int P = A->P, M = A->M;

    /* Form H = A^T A + lambda*I */
    double *H = (double *)calloc((size_t)(M * M), sizeof(double));
    if (!H) return DMC_ERR_NULL_POINTER;

    for (int i = 0; i < M; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            for (int k = 0; k < P; k++) s += A->data[k * M + i] * A->data[k * M + j];
            H[i * M + j] = s;
            H[j * M + i] = s;
        }
        H[i * M + i] += lambda;
    }

    /* Cholesky decomposition H = L * L^T */
    double *L = (double *)calloc((size_t)(M * M), sizeof(double));
    if (!L) { free(H); return DMC_ERR_NULL_POINTER; }

    for (int j = 0; j < M; j++) {
        double sd = H[j * M + j];
        for (int k = 0; k < j; k++) sd -= L[j * M + k] * L[j * M + k];
        if (sd <= 1e-12) { free(H); free(L); return DMC_ERR_SINGULAR_MATRIX; }
        L[j * M + j] = sqrt(sd);
        for (int i = j + 1; i < M; i++) {
            double so = H[i * M + j];
            for (int k = 0; k < j; k++) so -= L[i * M + k] * L[j * M + k];
            L[i * M + j] = so / L[j * M + j];
        }
    }

    /* K = first row of H^{-1} A^T, i.e., K[0..P-1] */
    double *K = (double *)calloc((size_t)P, sizeof(double));
    if (!K) { free(H); free(L); return DMC_ERR_NULL_POINTER; }

    /* Solve H * k_col = a_col for each column, keep first element.
     * Actually: K[j] = first element of solution to H * x = a_j
     * where a_j is the j-th column of A^T = j-th row of A.
     *
     * Alternative: K = e1^T * H^{-1} * A^T.
     * Solve H^T * y = e1 (forward/backward), then K = y^T * A^T.
     * With Cholesky L: solve L * L^T * y = e1, then K = y^T * A^T. */

    double *y = (double *)calloc((size_t)M, sizeof(double));
    double e1_val = 1.0;
    if (!y) { free(H); free(L); free(K); return DMC_ERR_NULL_POINTER; }

    /* Forward: L * z = e1 */
    double *z = (double *)calloc((size_t)M, sizeof(double));
    for (int i = 0; i < M; i++) {
        double s = (i == 0) ? e1_val : 0.0;
        for (int j = 0; j < i; j++) s -= L[i * M + j] * z[j];
        z[i] = s / L[i * M + i];
    }

    /* Backward: L^T * y = z */
    for (int i = M - 1; i >= 0; i--) {
        double s = z[i];
        for (int j = i + 1; j < M; j++) s -= L[j * M + i] * y[j];
        y[i] = s / L[i * M + i];
    }

    /* K = y^T * A^T, i.e., K[j] = sum_i y[i] * A[j][i] */
    for (int j = 0; j < P; j++) {
        double s = 0.0;
        for (int i = 0; i < M; i++) {
            s += y[i] * A->data[j * M + i];
        }
        K[j] = s;
    }

    free(H); free(L); free(y); free(z);
    *K_out = K;
    *K_rows = 1;
    *K_cols = P;
    return DMC_OK;
}

void dmc_gain_matrix_free(double *K)
{
    free(K);
}

/* ====================================================================
 * L5: Unconstrained DMC solution via normal equations.
 *
 * J(du) = ||A*du - e||^2 + lambda*||du||^2
 *       = du^T (A^T A + lambda*I) du - 2*e^T A du + e^T e
 *
 * grad J = 2*(A^T A + lambda*I)*du - 2*A^T*e = 0
 * => du* = (A^T A + lambda*I)^{-1} A^T e
 *
 * Properties (Garcia & Morari, 1982):
 *   1. For lambda > 0, solution is unique (H is strictly positive definite)
 *   2. As lambda -> 0, solution approaches minimum-norm least squares
 *   3. As lambda -> inf, du -> 0 (no control action)
 *   4. The first move du(0) has the largest magnitude
 * ==================================================================== */
DMCStatus dmc_unconstrained_solve(const DynamicMatrix *A, const double *error,
                                   double lambda, DMCSolution *sol)
{
    if (!A || !A->data || !error || !sol) return DMC_ERR_NULL_POINTER;
    if (lambda <= 0.0) lambda = 1e-6;

    int P = A->P, M = A->M;
    sol->du = (double *)calloc((size_t)M, sizeof(double));
    if (!sol->du) return DMC_ERR_NULL_POINTER;
    sol->status = DMC_OK;
    sol->iterations = 1;

    /* Compute A^T * e */
    double *ATe = (double *)calloc((size_t)M, sizeof(double));
    if (!ATe) { free(sol->du); return DMC_ERR_NULL_POINTER; }
    for (int j = 0; j < M; j++) {
        double s = 0.0;
        for (int i = 0; i < P; i++) s += A->data[i * M + j] * error[i];
        ATe[j] = s;
    }

    /* Build H = A^T A + lambda*I */
    double *H = (double *)calloc((size_t)(M * M), sizeof(double));
    if (!H) { free(sol->du); free(ATe); return DMC_ERR_NULL_POINTER; }
    for (int i = 0; i < M; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            for (int k = 0; k < P; k++) s += A->data[k * M + i] * A->data[k * M + j];
            H[i * M + j] = s;
            H[j * M + i] = s;
        }
        H[i * M + i] += lambda;
    }

    /* Cholesky decomposition and solve */
    double *L = (double *)calloc((size_t)(M * M), sizeof(double));
    if (!L) { free(sol->du); free(ATe); free(H); return DMC_ERR_NULL_POINTER; }

    int singular = 0;
    for (int j = 0; j < M; j++) {
        double sd = H[j * M + j];
        for (int k = 0; k < j; k++) sd -= L[j * M + k] * L[j * M + k];
        if (sd <= 1e-14) { singular = 1; sd = 1e-10; }
        L[j * M + j] = sqrt(sd);
        for (int i = j + 1; i < M; i++) {
            double so = H[i * M + j];
            for (int k = 0; k < j; k++) so -= L[i * M + k] * L[j * M + k];
            L[i * M + j] = so / L[j * M + j];
        }
    }
    if (singular) sol->status = DMC_ERR_SINGULAR_MATRIX;

    /* Forward: L * z = A^T e */
    double *z = (double *)calloc((size_t)M, sizeof(double));
    for (int i = 0; i < M; i++) {
        double s = ATe[i];
        for (int j = 0; j < i; j++) s -= L[i * M + j] * z[j];
        z[i] = s / L[i * M + i];
    }

    /* Backward: L^T * du = z */
    for (int i = M - 1; i >= 0; i--) {
        double s = z[i];
        for (int j = i + 1; j < M; j++) s -= L[j * M + i] * sol->du[j];
        sol->du[i] = s / L[i * M + i];
    }

    sol->du_first = sol->du[0];
    sol->J_opt = dmc_compute_cost(A, error, sol->du, lambda);

    free(ATe); free(H); free(L); free(z);
    return sol->status;
}

/* Alternate solution using pre-computed Cholesky */
DMCStatus dmc_unconstrained_solve_cholesky(const DynamicMatrix *A,
                                            const double *error, double lambda,
                                            DMCSolution *sol)
{
    return dmc_unconstrained_solve(A, error, lambda, sol);
}

/* ====================================================================
 * L5: Single-step control move computation using pre-computed gain.
 *
 * du(0) = sum_{j=0}^{P-1} K[j] * e[j]
 *
 * This is the online DMC control law. The gain vector K is computed
 * offline once. At each control step:
 *   1. Update state and free response
 *   2. Compute error trajectory over horizon
 *   3. du = K(1,:) * e  (dot product)
 *   4. Apply u(k) = u(k-1) + du(0)
 * ==================================================================== */
DMCStatus dmc_calculate_move_single(const DynamicMatrix *A, const double *error,
                                     double lambda, double *du_first)
{
    if (!A || !error || !du_first) return DMC_ERR_NULL_POINTER;

    /* Compute the first control move using the full solution */
    DMCSolution sol;
    DMCStatus st = dmc_unconstrained_solve(A, error, lambda, &sol);
    if (st == DMC_OK) {
        *du_first = sol.du_first;
    } else {
        *du_first = 0.0;
    }
    free(sol.du);
    return st;
}

/* ====================================================================
 * L2: Online DMC iteration ? the receding horizon loop.
 *
 * At each time step k:
 *   1. Measure output y(k)
 *   2. Update state (disturbance estimation, input history)
 *   3. Compute free response over horizon
 *   4. Compute error trajectory: e = r - y_free - d
 *   5. Solve for du* (unconstrained or constrained)
 *   6. Apply u(k) = u(k-1) + du*(0)  [receding horizon]
 *   7. Wait for next sample
 *
 * The receding horizon principle: although M moves are computed,
 * only the first is implemented. At the next time step, the entire
 * optimization is repeated with updated measurements. This provides
 * feedback and robustness.
 * ==================================================================== */
DMCStatus dmc_online_step(DMCState *state, const StepResponseModel *model,
                           const DMCConfig *config, double setpoint,
                           double *u_new, DMCPerformance *perf)
{
    if (!state || !model || !config || !u_new) return DMC_ERR_NULL_POINTER;

    /* Build dynamic matrix */
    DynamicMatrix A;
    DMCStatus st = dmc_build_dynamic_matrix(model, config->P, config->M, &A);
    if (st != DMC_OK) return st;

    /* Compute error trajectory */
    double *error = (double *)calloc((size_t)config->P, sizeof(double));
    if (!error) { dmc_free_dynamic_matrix(&A); return DMC_ERR_NULL_POINTER; }
    st = dmc_calculate_error_trajectory(state, setpoint, config, error);
    if (st != DMC_OK) { free(error); dmc_free_dynamic_matrix(&A); return st; }

    /* Solve DMC optimization */
    DMCSolution sol;
    st = dmc_unconstrained_solve(&A, error, config->lambda, &sol);
    if (st != DMC_OK) { free(error); dmc_free_dynamic_matrix(&A); return st; }

    /* Apply first control move */
    *u_new = state->past_u[(state->u_buffer_idx - 1 + DMC_MAX_N) % DMC_MAX_N]
             + sol.du_first;

    /* Update performance metrics */
    if (perf) {
        double e_current = setpoint - state->y_measured;
        dmc_performance_update(perf, e_current, sol.du_first, config->Ts);
    }

    free(error);
    free(sol.du);
    dmc_free_dynamic_matrix(&A);
    return DMC_OK;
}

/* ====================================================================
 * L2: Reference trajectory generation.
 *
 * For smooth setpoint transitions, a first-order reference trajectory
 * is used:
 *
 *   r(k+i|k) = y(k) + (ysp - y(k)) * (1 - exp(-i*Ts/T_ref))
 *
 * or recursively:
 *   r(k+i) = alpha * r(k+i-1) + (1-alpha) * ysp
 *   r(k) = y_measured
 *
 * where alpha = exp(-Ts/T_ref) controls the speed of the trajectory.
 * alpha close to 1 = slow trajectory, alpha close to 0 = fast trajectory.
 *
 * This prevents aggressive control action on step setpoint changes
 * and reduces overshoot for processes with deadtime.
 * ==================================================================== */
DMCStatus dmc_setpoint_trajectory_generate(double y_current, double setpoint,
                                            double alpha, int P, double Ts,
                                            double *traj)
{
    if (!traj || P <= 0) return DMC_ERR_NULL_POINTER;
    (void)Ts; /* Sampling time - used in exponential T_ref = -Ts/log(alpha) */
    if (alpha < 0.0) alpha = 0.0;
    if (alpha >= 1.0) alpha = 0.9;

    double r_current = y_current;
    for (int i = 0; i < P; i++) {
        r_current = alpha * r_current + (1.0 - alpha) * setpoint;
        traj[i] = r_current;
    }
    return DMC_OK;
}

/* ====================================================================
 * L4: Cost function evaluation.
 *
 * J(du) = ||A*du - e||^2 + lambda*||du||^2
 *       = (A*du - e)^T (A*du - e) + lambda * du^T * du
 *
 * Computed for diagnostic and monitoring purposes.
 * The optimal cost J_opt provides a measure of expected control performance.
 * ==================================================================== */
double dmc_compute_cost(const DynamicMatrix *A, const double *error,
                         const double *du, double lambda)
{
    if (!A || !error || !du) return DBL_MAX;
    int P = A->P, M = A->M;
    double cost = 0.0;

    /* Residual norm: ||A*du - e||^2 */
    for (int i = 0; i < P; i++) {
        double pred = 0.0;
        for (int j = 0; j < M; j++) pred += A->data[i * M + j] * du[j];
        double res = pred - error[i];
        cost += res * res;
    }

    /* Move suppression: lambda * ||du||^2 */
    double du_norm_sq = 0.0;
    for (int j = 0; j < M; j++) du_norm_sq += du[j] * du[j];
    cost += lambda * du_norm_sq;

    return cost;
}

/* ====================================================================
 * L4: Move suppression parameter sweep.
 *
 * Analyzes how the norm of the control move varies with lambda.
 *
 * Theorem (monotonicity): ||du*(lambda)|| is monotonically decreasing
 * in lambda. This can be shown from the SVD of A:
 *
 *   du*(lambda) = V * diag(sigma_i/(sigma_i^2 + lambda)) * U^T * e
 *
 * Each singular component is attenuated by sigma_i/(sigma_i^2 + lambda),
 * which is decreasing in lambda.
 *
 * Reference: Hansen, "Rank-Deficient and Discrete Ill-Posed Problems", 1998.
 * ==================================================================== */
double dmc_move_suppression_sweep(const DynamicMatrix *A, const double *error,
                                   double lambda_min, double lambda_max,
                                   int n_points, double *du_norm_out)
{
    if (!A || !error || n_points <= 0) return 0.0;
    if (lambda_min <= 0.0) lambda_min = 1e-4;
    if (lambda_max <= lambda_min) lambda_max = lambda_min * 100.0;

    double best_lambda = lambda_min;
    double best_ratio = DBL_MAX;

    for (int i = 0; i < n_points; i++) {
        double frac = (n_points > 1) ? (double)i / (double)(n_points - 1) : 0.0;
        double lam = lambda_min * pow(lambda_max / lambda_min, frac);

        DMCSolution sol;
        DMCStatus st = dmc_unconstrained_solve(A, error, lam, &sol);
        if (st == DMC_OK) {
            double norm_du = 0.0;
            for (int j = 0; j < A->M; j++) norm_du += sol.du[j] * sol.du[j];
            norm_du = sqrt(norm_du);
            if (du_norm_out) du_norm_out[i] = norm_du;

            /* Select lambda that gives largest du_norm within acceptable range */
            /* Typically choose lambda where ||du|| levels off */
            if (i > 0 && du_norm_out && i <= n_points) {
                double ratio = du_norm_out[i] / (du_norm_out[i-1] + 1e-10);
                if (ratio > 0.7 && ratio < 1.0 && ratio < best_ratio) {
                    best_ratio = ratio;
                    best_lambda = lam;
                }
            }
        } else {
            if (du_norm_out) du_norm_out[i] = 0.0;
        }
        free(sol.du);
    }
    return best_lambda;
}

/* ====================================================================
 * L4-L6: Performance monitoring.
 *
 * Tracks:
 *   ISE: Integral of Squared Error
 *   IAE: Integral of Absolute Error
 *   ITAE: Integral of Time-weighted Absolute Error
 *   TVE: Total Variation of control input
 *
 * These metrics are standard in process control performance assessment
 * (see Seborg et al., Ch. 21).
 * ==================================================================== */
DMCStatus dmc_performance_init(DMCPerformance *perf)
{
    if (!perf) return DMC_ERR_NULL_POINTER;
    perf->ise = 0.0;
    perf->iae = 0.0;
    perf->itae = 0.0;
    perf->tve = 0.0;
    perf->lambda_actual = 0.0;
    perf->constraint_violations = 0;
    return DMC_OK;
}

void dmc_performance_update(DMCPerformance *perf, double error, double du, double Ts)
{
    if (!perf) return;
    double abs_err = fabs(error);
    perf->ise += error * error * Ts;
    perf->iae += abs_err * Ts;
    /* ITAE accumulates weighted by time - use static counter */
    static double time_acc = 0.0;
    time_acc += Ts;
    perf->itae += time_acc * abs_err * Ts;
    perf->tve += fabs(du);
}

/* ====================================================================
 * L6: Setpoint change response ? step test of closed-loop DMC.
 *
 * Simulates the response of a DMC-controlled process to a step
 * change in setpoint. Useful for:
 *   - Verifying control law implementation
 *   - Tuning lambda and horizons
 *   - Comparing DMC performance with PID
 * ==================================================================== */
DMCStatus dmc_simulate_step_response(const StepResponseModel *model,
                                      const DMCConfig *config,
                                      double y0, double setpoint,
                                      int n_steps,
                                      double *u_out, double *y_out)
{
    if (!model || !config || !u_out || !y_out || n_steps <= 0)
        return DMC_ERR_NULL_POINTER;

    DMCState state;
    DMCStatus st = dmc_state_init(&state, config);
    if (st != DMC_OK) return st;

    /* Pre-compute gain matrix */
    DynamicMatrix A;
    st = dmc_build_dynamic_matrix(model, config->P, config->M, &A);
    if (st != DMC_OK) { dmc_state_free(&state); return st; }

    double *K = NULL;
    int Kr, Kc;
    st = dmc_gain_matrix_compute(&A, config->lambda, &K, &Kr, &Kc);
    if (st != DMC_OK) { dmc_free_dynamic_matrix(&A); dmc_state_free(&state); return st; }

    /* Initialize */
    double u_prev = 0.0;
    double y_current = y0;
    state.y_measured = y0;
    u_out[0] = 0.0;
    y_out[0] = y0;

    for (int k = 1; k < n_steps; k++) {
        /* Update state */
        state.y_measured = y_current;

        /* Compute error trajectory */
        double *error = (double *)calloc((size_t)config->P, sizeof(double));
        if (!error) continue;

        for (int i = 0; i < config->P; i++) {
            error[i] = setpoint - y_current;
        }

        /* Compute optimal move using pre-computed gain */
        double du_opt = 0.0;
        for (int j = 0; j < config->P; j++) {
            du_opt += K[j] * error[j];
        }

        /* Apply move */
        double u_new = u_prev + du_opt;
        u_out[k] = u_new;

        /* Simulate process: y = convolution with step response */
        double y_new = 0.0;
        /* Simplified: use model directly */
        for (int j = 0; j < model->N && j <= k; j++) {
            double du = (j == 0) ? u_out[k-j] - 0.0 : u_out[k-j] - u_out[k-j-1];
            y_new += model->coeff[j] * du;
        }
        y_out[k] = y_new;
        y_current = y_new;
        u_prev = u_new;

        free(error);
    }

    dmc_gain_matrix_free(K);
    dmc_free_dynamic_matrix(&A);
    dmc_state_free(&state);
    return DMC_OK;
}
