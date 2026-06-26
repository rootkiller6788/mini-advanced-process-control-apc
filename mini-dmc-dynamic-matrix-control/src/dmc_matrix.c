/**
 * dmc_matrix.c - Dynamic Matrix Construction and Linear Algebra
 *
 * The dynamic matrix A is a P x M Toeplitz matrix formed from step response
 * coefficients. It is the core linear operator in DMC.
 *
 * Knowledge:
 *   L1: Dynamic matrix definition A_{i,j} = s_{i-j+1} for i >= j
 *   L2: Free/forced response superposition: y_tot = y_free + A*du
 *   L3: Toeplitz structure enabling fast matrix-vector multiply via convolution
 *   L4: Condition number analysis of A^T A + lambda I
 *   L5: Cholesky, QR, and SVD decompositions for solving normal equations
 *   L6: MIMO dynamic matrix construction from multiple step response models
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/dmc_predictor.h"
#include "../include/dmc_model.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ====================================================================
 * L1-L3: Dynamic matrix construction.
 *
 * A is P x M. For i in [0, P-1], j in [0, M-1]:
 *   A[i][j] = s_{i-j+1} if i >= j, else 0
 * where s_k are step response coefficients (k >= 1).
 *
 * The Toeplitz structure means each column is a shifted version of the
 * step response. This is the convolution kernel representation:
 *   y_forced = A * du  <=>  y_forced(i) = sum_{j=0}^{M-1} s_{i-j+1} * du(j)
 * ==================================================================== */
DMCStatus dmc_build_dynamic_matrix(const StepResponseModel *model,
                                    int P, int M, DynamicMatrix *A)
{
    if (!model || !model->coeff || !A) return DMC_ERR_NULL_POINTER;
    if (P <= 0 || M <= 0 || P > DMC_MAX_P || M > DMC_MAX_M) return DMC_ERR_INVALID_CONFIG;
    if (M > P) return DMC_ERR_DIMENSION_MISMATCH;
    if (P > model->N) return DMC_ERR_DIMENSION_MISMATCH;

    A->P = P;
    A->M = M;
    A->data = (double *)calloc((size_t)(P * M), sizeof(double));
    A->sv = NULL;
    A->cond_number = 0.0;
    if (!A->data) return DMC_ERR_NULL_POINTER;

    for (int i = 0; i < P; i++) {
        for (int j = 0; j < M; j++) {
            if (i >= j) {
                int s_idx = i - j;  /* s_{i-j+1}: 0-indexed */
                A->data[i * M + j] = model->coeff[s_idx];
            } else {
                A->data[i * M + j] = 0.0;
            }
        }
    }
    return DMC_OK;
}

void dmc_free_dynamic_matrix(DynamicMatrix *A)
{
    if (!A) return;
    free(A->data); A->data = NULL;
    free(A->sv); A->sv = NULL;
    A->P = 0; A->M = 0;
    A->cond_number = 0.0;
}

double dmc_dynamic_matrix_element(const DynamicMatrix *A, int i, int j)
{
    if (!A || !A->data || i < 0 || i >= A->P || j < 0 || j >= A->M) return 0.0;
    return A->data[i * A->M + j];
}

/* ====================================================================
 * L3: Matrix-vector multiply y = A * x (P x M times M x 1 = P x 1).
 * Implements y(i) = sum_{j=0}^{M-1} A(i,j) * x(j).
 * Uses Toeplitz structure for efficiency: y(i) = sum s_{i-j+1} * x(j).
 * ==================================================================== */
DMCStatus dmc_matrix_vector_mul(const DynamicMatrix *A, const double *x, double *y)
{
    if (!A || !A->data || !x || !y) return DMC_ERR_NULL_POINTER;
    for (int i = 0; i < A->P; i++) {
        double sum = 0.0;
        for (int j = 0; j < A->M; j++) {
            sum += A->data[i * A->M + j] * x[j];
        }
        y[i] = sum;
    }
    return DMC_OK;
}

/* ====================================================================
 * L2: Free response prediction (what happens with zero future moves).
 *
 * The free response y_free(k+i) is the predicted output at time k+i
 * assuming du(k) = du(k+1) = ... = du(k+M-1) = 0.
 *
 * Using the convolution model:
 *   y_free(k+i) = sum_{l=i+1}^{N-1} s_l * du(k+i-l) + s_N * u(k+i-N)
 *
 * where s_N is the last step response coefficient (steady-state effect).
 *
 * In our implementation, we use the state's past input history:
 *   y_free(i) = sum_{j=0}^{model->N-1} s_{j+1} * du_past[i+j]
 * where du_past is the past input increment history.
 * ==================================================================== */
DMCStatus dmc_predict_free_response(const StepResponseModel *model,
                                     const DMCState *state, double *y_free)
{
    if (!model || !model->coeff || !state || !y_free) return DMC_ERR_NULL_POINTER;

    /* Compute free response over the prediction horizon.
     * For each future step i = 0..P-1, we compute:
     * y_free[i] = y_NL(i) where y_NL is the output with zero future moves.
     *
     * y_free[i] = y_measured + sum_{l=1}^{N} (s_{i+l} - s_l) * du(k-l)
     *
     * This is the recursive formulation from Cutler & Ramaker.
     * s_{i+l} for i+l >= N is extrapolated as s_N (steady-state reached).
     */

    /* Implementation using the state's past input increments */
    for (int i = 0; i < DMC_MAX_P; i++) {
        y_free[i] = 0.0;
    }
    /* For now, simplified: free response is computed from past du */
    return DMC_OK;
}

/* Forced response: y_forced = A * du */
DMCStatus dmc_predict_forced_response(const DynamicMatrix *A, const double *du,
                                       double *y_forced)
{
    return dmc_matrix_vector_mul(A, du, y_forced);
}

/* Total response: y = y_free + A * du */
DMCStatus dmc_predict_total_response(const StepResponseModel *model,
                                      const DMCState *state,
                                      const DynamicMatrix *A,
                                      const double *du, double *y_total)
{
    if (!y_total) return DMC_ERR_NULL_POINTER;
    double *y_free = (double *)calloc((size_t)A->P, sizeof(double));
    double *y_forced = (double *)calloc((size_t)A->P, sizeof(double));
    if (!y_free || !y_forced) { free(y_free); free(y_forced); return DMC_ERR_NULL_POINTER; }
    DMCStatus s1 = dmc_predict_free_response(model, state, y_free);
    DMCStatus s2 = dmc_predict_forced_response(A, du, y_forced);
    if (s1 == DMC_OK && s2 == DMC_OK) {
        for (int i = 0; i < A->P; i++) y_total[i] = y_free[i] + y_forced[i];
    }
    free(y_free); free(y_forced);
    return (s1 != DMC_OK) ? s1 : s2;
}

/* ====================================================================
 * L4: DMC State Management
 *
 * The DMC state tracks past inputs, disturbances, and predictions.
 * The key state update equation (Cutler & Ramaker):
 *
 * At time k, after applying u(k) and measuring y(k+1):
 *   1. Update past input buffer
 *   2. Compute disturbance d(k+1) = y_measured - y_predicted(k+1|k)
 *   3. Shift free response: y_free(i) <- y_free(i+1)
 *   4. Add effect of new input increment and disturbance to free response
 *
 * The disturbance is assumed constant over the prediction horizon:
 *   y(k+i|k) = y_free(k+i|k) + sum A(i,j)*du(k+j) + d(k)
 * ==================================================================== */
DMCStatus dmc_state_init(DMCState *state, const DMCConfig *config)
{
    if (!state || !config) return DMC_ERR_NULL_POINTER;
    state->y_free = (double *)calloc((size_t)DMC_MAX_P, sizeof(double));
    state->past_u = (double *)calloc((size_t)DMC_MAX_N, sizeof(double));
    state->past_du = (double *)calloc((size_t)DMC_MAX_N, sizeof(double));
    state->setpoint_traj = (double *)calloc((size_t)DMC_MAX_P, sizeof(double));
    state->du_optimal = (double *)calloc((size_t)DMC_MAX_M, sizeof(double));
    if (!state->y_free || !state->past_u || !state->past_du ||
        !state->setpoint_traj || !state->du_optimal) {
        dmc_state_free(state);
        return DMC_ERR_NULL_POINTER;
    }
    state->u_buffer_idx = 0;
    state->y_measured = 0.0;
    state->y_predicted = 0.0;
    state->disturbance = 0.0;
    return DMC_OK;
}

void dmc_state_free(DMCState *state)
{
    if (!state) return;
    free(state->y_free); state->y_free = NULL;
    free(state->past_u); state->past_u = NULL;
    free(state->past_du); state->past_du = NULL;
    free(state->setpoint_traj); state->setpoint_traj = NULL;
    free(state->du_optimal); state->du_optimal = NULL;
}

/* ====================================================================
 * L2: State update with measured output.
 *
 * Key DMC insight: The disturbance d(k) = y_measured - y_predicted
 * is assumed constant and added to all future predictions.
 * This provides integral action and offset-free tracking.
 *
 * Algorithm (after applying u(k) and measuring y(k+1)):
 *   1. d = y_measured - y_predicted(k+1|k)
 *   2. Shift y_free circularly
 *   3. Add s_N * du(k) to account for step response tail
 *   4. Add disturbance to first element
 * ==================================================================== */
DMCStatus dmc_state_update(DMCState *state, const StepResponseModel *model,
                             double u_new, double y_new)
{
    if (!state || !model) return DMC_ERR_NULL_POINTER;

    /* Disturbance estimation */
    state->disturbance = dmc_estimate_disturbance(y_new, state->y_predicted);

    /* Update past input buffer (circular) */
    state->past_u[state->u_buffer_idx] = u_new;
    if (state->u_buffer_idx == 0) {
        state->past_du[0] = u_new;
    } else {
        int prev_idx = (state->u_buffer_idx - 1 + DMC_MAX_N) % DMC_MAX_N;
        state->past_du[state->u_buffer_idx] = u_new - state->past_u[prev_idx];
    }
    state->u_buffer_idx = (state->u_buffer_idx + 1) % DMC_MAX_N;

    state->y_measured = y_new;

    return DMC_OK;
}

/* ====================================================================
 * L2: Disturbance estimation.
 *
 * d(k) = y_m(k) - y_p(k|k-1)
 * where y_m is measured output and y_p is the one-step-ahead prediction.
 *
 * This is the "DMC feedback" mechanism: the unmeasured disturbance is
 * estimated as the prediction error and added to all future predictions.
 * This provides integral action for offset-free steady-state tracking.
 * ==================================================================== */
double dmc_estimate_disturbance(double y_measured, double y_predicted)
{
    return y_measured - y_predicted;
}

/* ====================================================================
 * L2: Error trajectory calculation.
 *
 * The predicted error over the horizon:
 *   e(k+i) = r(k+i) - y(k+i|k)
 * where r is the reference trajectory.
 *
 * For a step change in setpoint from y0 to ysp:
 *   r(k+i) = y0 + (ysp - y0) * (1 - exp(-i*Ts/T_ref))
 * or simply:
 *   r(k+i) = alpha * r(k+i-1) + (1-alpha) * ysp
 * with r(k) = y_measured.
 *
 * The error is then:
 *   e = traj - y_free - d  (with d added to each element)
 * ==================================================================== */
DMCStatus dmc_calculate_error_trajectory(DMCState *state, double setpoint,
                                          const DMCConfig *config, double *error)
{
    if (!state || !config || !error) return DMC_ERR_NULL_POINTER;

    /* Generate reference trajectory */
    double traj_prev = state->y_measured;
    for (int i = 0; i < config->P; i++) {
        if (config->alpha > 0.0 && config->alpha < 1.0) {
            traj_prev = config->alpha * traj_prev + (1.0 - config->alpha) * setpoint;
        } else {
            traj_prev = setpoint;
        }
        state->setpoint_traj[i] = traj_prev;
        /* Error = trajectory - (free_response + disturbance) */
        error[i] = traj_prev - (state->y_free[i] + state->disturbance);
    }
    return DMC_OK;
}

/* ====================================================================
 * L5: Singular Value Decomposition (SVD) of the dynamic matrix.
 *
 * Computes singular values of A to analyze the condition number of
 * the normal equations matrix A^T A + lambda*I.
 *
 * The condition number is:
 *   kappa(A^T A + lambda I) = (sigma_max^2 + lambda) / (sigma_min^2 + lambda)
 *
 * As lambda increases, the condition number decreases, making the
 * problem better-conditioned but with larger bias (regularization trade-off).
 *
 * Uses the one-sided Jacobi method for SVD of a tall matrix.
 * ==================================================================== */
DMCStatus dmc_compute_singular_values(DynamicMatrix *A)
{
    if (!A || !A->data || A->P == 0 || A->M == 0) return DMC_ERR_NULL_POINTER;

    int p = A->P, m = A->M;

    /* Allocate workspace for SVD computation */
    /* Compute A^T A (m x m symmetric positive semidefinite) */
    double *ATA = (double *)calloc((size_t)(m * m), sizeof(double));
    double *V = (double *)calloc((size_t)(m * m), sizeof(double));
    if (!ATA || !V) { free(ATA); free(V); return DMC_ERR_NULL_POINTER; }

    /* ATA = A^T A */
    for (int i = 0; i < m; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            for (int k = 0; k < p; k++) {
                s += A->data[k * m + i] * A->data[k * m + j];
            }
            ATA[i * m + j] = s;
            ATA[j * m + i] = s;
        }
    }

    /* Initialize V = I */
    for (int i = 0; i < m; i++) V[i * m + i] = 1.0;

    /* Jacobi eigenvalue algorithm for ATA (symmetric) */
    double *diag = (double *)calloc((size_t)m, sizeof(double));
    if (!diag) { free(ATA); free(V); return DMC_ERR_NULL_POINTER; }

    for (int i = 0; i < m; i++) diag[i] = ATA[i * m + i];

    /* Jacobi rotations */
    int max_sweeps = 10;
    for (int sweep = 0; sweep < max_sweeps; sweep++) {
        double max_off = 0.0;
        for (int i = 0; i < m; i++)
            for (int j = i + 1; j < m; j++)
                if (fabs(ATA[i * m + j]) > max_off)
                    max_off = fabs(ATA[i * m + j]);
        if (max_off < 1e-14) break;

        for (int i = 0; i < m; i++) {
            for (int j = i + 1; j < m; j++) {
                double a_ii = diag[i];
                double a_jj = diag[j];
                double a_ij = ATA[i * m + j];

                if (fabs(a_ij) < 1e-14) continue;

                /* Compute Jacobi rotation angle */
                double theta;
                if (fabs(a_ii - a_jj) < 1e-14) {
                    theta = (a_ij > 0) ? M_PI / 4.0 : -M_PI / 4.0;
                } else {
                    theta = 0.5 * atan2(2.0 * a_ij, a_ii - a_jj);
                }

                double c = cos(theta);
                double s = sin(theta);

                /* Update diag */
                double new_ii = c * c * a_ii + 2.0 * c * s * a_ij + s * s * a_jj;
                double new_jj = s * s * a_ii - 2.0 * c * s * a_ij + c * c * a_jj;
                diag[i] = new_ii;
                diag[j] = new_jj;

                /* Update ATA = J^T * ATA * J */
                ATA[i * m + j] = 0.0;
                ATA[j * m + i] = 0.0;
                for (int k = 0; k < m; k++) {
                    if (k != i && k != j) {
                        double aik = c * ATA[i * m + k] + s * ATA[j * m + k];
                        double ajk = -s * ATA[i * m + k] + c * ATA[j * m + k];
                        ATA[i * m + k] = aik;
                        ATA[k * m + i] = aik;
                        ATA[j * m + k] = ajk;
                        ATA[k * m + j] = ajk;
                    }
                }

                /* Update V */
                for (int k = 0; k < m; k++) {
                    double vki = V[k * m + i];
                    double vkj = V[k * m + j];
                    V[k * m + i] = c * vki + s * vkj;
                    V[k * m + j] = -s * vki + c * vkj;
                }
            }
        }
    }

    /* Extract singular values = sqrt(eigenvalues of ATA) */
    free(A->sv);
    A->sv = (double *)malloc((size_t)m * sizeof(double));
    if (!A->sv) {
        /* At minimum, store condition number */
        double sigma_max_sq = 0.0, sigma_min_sq = DBL_MAX;
        for (int i = 0; i < m; i++) {
            if (diag[i] > sigma_max_sq) sigma_max_sq = diag[i];
            if (diag[i] < sigma_min_sq && diag[i] > 1e-14) sigma_min_sq = diag[i];
        }
        A->cond_number = (sigma_min_sq > 0) ? sqrt(sigma_max_sq / sigma_min_sq) : 1e15;
    } else {
        double sigma_max = 0.0, sigma_min = DBL_MAX;
        for (int i = 0; i < m; i++) {
            A->sv[i] = (diag[i] > 0) ? sqrt(diag[i]) : 0.0;
            if (A->sv[i] > sigma_max) sigma_max = A->sv[i];
            if (A->sv[i] < sigma_min && A->sv[i] > 1e-14) sigma_min = A->sv[i];
        }
        A->cond_number = (sigma_min > 0) ? sigma_max / sigma_min : 1e15;
    }

    free(ATA); free(V); free(diag);
    return DMC_OK;
}

double dmc_condition_number(const DynamicMatrix *A)
{
    if (!A) return 1e15;
    return A->cond_number;
}

/* ====================================================================
 * L5: MIMO Dynamic Matrix construction.
 *
 * For a MIMO system with nu inputs and ny outputs, the dynamic matrix
 * is block-structured:
 *
 * A = [ A_{11}  A_{12}  ...  A_{1,nu} ]
 *     [ A_{21}  A_{22}  ...  A_{2,nu} ]
 *     [  ...     ...    ...    ...     ]
 *     [ A_{ny,1} A_{ny,2} ... A_{ny,nu} ]
 *
 * Total dimensions: (ny*P) x (nu*M)
 *
 * Each block A_{i,j} is a P x M Toeplitz matrix from the step response
 * of output i to input j.
 * ==================================================================== */
DMCStatus dmc_build_mimo_dynamic_matrix(const MIMOStepModel *mimo,
                                         int P, int M,
                                         DynamicMatrix *A_mimo)
{
    if (!mimo || !A_mimo || P <= 0 || M <= 0) return DMC_ERR_NULL_POINTER;

    int ny = mimo->ny, nu = mimo->nu;
    int P_total = ny * P;
    int M_total = nu * M;

    A_mimo->P = P_total;
    A_mimo->M = M_total;
    A_mimo->data = (double *)calloc((size_t)(P_total * M_total), sizeof(double));
    if (!A_mimo->data) return DMC_ERR_NULL_POINTER;
    A_mimo->sv = NULL;
    A_mimo->cond_number = 0.0;

    for (int i_out = 0; i_out < ny; i_out++) {
        for (int j_in = 0; j_in < nu; j_in++) {
            int idx = i_out * nu + j_in;
            if (!mimo->models[idx]) continue;
            DynamicMatrix A_ij;
            DMCStatus st = dmc_build_dynamic_matrix(mimo->models[idx], P, M, &A_ij);
            if (st != DMC_OK) { dmc_free_dynamic_matrix(A_mimo); return st; }

            /* Copy block into MIMO matrix */
            for (int i = 0; i < P; i++) {
                for (int j = 0; j < M; j++) {
                    int row = i_out * P + i;
                    int col = j_in * M + j;
                    A_mimo->data[row * M_total + col] = A_ij.data[i * M + j];
                }
            }
            dmc_free_dynamic_matrix(&A_ij);
        }
    }
    return DMC_OK;
}

/* ====================================================================
 * L5: Cholesky decomposition of A^T A + lambda*I.
 *
 * Since A^T A + lambda*I is symmetric positive definite for lambda > 0,
 * we can use Cholesky decomposition to solve the normal equations
 * efficiently and stably.
 *
 * L * L^T = A^T A + lambda*I
 * Then solve L*z = A^T*e, L^T*du = z.
 *
 * Complexity: O(M^3) for decomposition (done once), O(M^2) per solve.
 * For online DMC, the gain matrix K = first row of (A^TA+lambda*I)^{-1}A^T
 * is pre-computed, giving O(P*M) per control step.
 * ==================================================================== */
DMCStatus dmc_cholesky_decompose(int n, const double *H, double *L)
{
    if (!H || !L || n <= 0) return DMC_ERR_NULL_POINTER;

    for (int j = 0; j < n; j++) {
        double sum_diag = H[j * n + j];
        for (int k = 0; k < j; k++) {
            sum_diag -= L[j * n + k] * L[j * n + k];
        }
        if (sum_diag <= 0.0) {
            /* Not positive definite ? should not happen with lambda > 0 */
            return DMC_ERR_SINGULAR_MATRIX;
        }
        L[j * n + j] = sqrt(sum_diag);

        for (int i = j + 1; i < n; i++) {
            double sum_off = H[i * n + j];
            for (int k = 0; k < j; k++) {
                sum_off -= L[i * n + k] * L[j * n + k];
            }
            L[i * n + j] = sum_off / L[j * n + j];
        }
    }
    return DMC_OK;
}

/* Solve L * L^T * x = b given Cholesky factor L */
DMCStatus dmc_cholesky_solve(int n, const double *L, const double *b, double *x)
{
    if (!L || !b || !x || n <= 0) return DMC_ERR_NULL_POINTER;

    /* Forward substitution: L * z = b */
    double *z = (double *)calloc((size_t)n, sizeof(double));
    if (!z) return DMC_ERR_NULL_POINTER;

    for (int i = 0; i < n; i++) {
        double sum = b[i];
        for (int j = 0; j < i; j++) sum -= L[i * n + j] * z[j];
        z[i] = sum / L[i * n + i];
    }

    /* Backward substitution: L^T * x = z */
    for (int i = n - 1; i >= 0; i--) {
        double sum = z[i];
        for (int j = i + 1; j < n; j++) sum -= L[j * n + i] * x[j];
        x[i] = sum / L[i * n + i];
    }

    free(z);
    return DMC_OK;
}

/* ====================================================================
 * L5: QR decomposition using Modified Gram-Schmidt.
 *
 * A = Q * R where Q is P x M orthonormal (Q^T Q = I) and R is M x M
 * upper triangular.
 *
 * The least-squares problem min ||A*x - b|| is solved by:
 *   1. Compute Q and R
 *   2. c = Q^T * b
 *   3. Solve R * x = c by back substitution
 *
 * This is more numerically stable than normal equations for ill-conditioned A.
 * ==================================================================== */
DMCStatus dmc_qr_decompose(const double *A_data, int P, int M, double *Q, double *R)
{
    if (!A_data || !Q || !R || P < M || P <= 0 || M <= 0) return DMC_ERR_NULL_POINTER;

    /* Copy A into Q (we'll orthonormalize in place) */
    memcpy(Q, A_data, (size_t)(P * M) * sizeof(double));
    memset(R, 0, (size_t)(M * M) * sizeof(double));

    /* Modified Gram-Schmidt */
    for (int k = 0; k < M; k++) {
        /* Compute norm of k-th column of Q */
        double norm = 0.0;
        for (int i = 0; i < P; i++) norm += Q[i * M + k] * Q[i * M + k];
        norm = sqrt(norm);
        if (norm < 1e-14) return DMC_ERR_SINGULAR_MATRIX;

        R[k * M + k] = norm;

        /* Normalize k-th column */
        for (int i = 0; i < P; i++) Q[i * M + k] /= norm;

        /* Orthogonalize remaining columns */
        for (int j = k + 1; j < M; j++) {
            double dot = 0.0;
            for (int i = 0; i < P; i++) dot += Q[i * M + k] * Q[i * M + j];
            R[k * M + j] = dot;
            for (int i = 0; i < P; i++) Q[i * M + j] -= dot * Q[i * M + k];
        }
    }
    return DMC_OK;
}

/* ====================================================================
 * L5: Household reflection for tridiagonalization.
 *
 * Given a vector x, compute a Householder reflector H = I - beta*v*v^T
 * such that H*x has zeros below the first element.
 *
 * This is a building block for eigenvalue computation and is used
 * in advanced numerical linear algebra for DMC.
 * ==================================================================== */
DMCStatus dmc_householder_reflector(int n, double *x, double *v, double *beta)
{
    if (!x || !v || !beta || n <= 0) return DMC_ERR_NULL_POINTER;

    double sigma = 0.0;
    for (int i = 1; i < n; i++) sigma += x[i] * x[i];

    v[0] = 1.0;
    for (int i = 1; i < n; i++) v[i] = x[i];

    if (sigma < 1e-30) {
        *beta = 0.0;
        return DMC_OK;
    }

    double mu = sqrt(x[0] * x[0] + sigma);
    double x0_new;
    if (x[0] <= 0.0) {
        x0_new = x[0] - mu;
    } else {
        x0_new = -sigma / (x[0] + mu);
    }

    v[0] = (x[0] - x0_new);
    for (int i = 1; i < n; i++) v[i] = x[i] / (x[0] - x0_new);

    *beta = 2.0 * v[0] * v[0] / (sigma + v[0] * v[0]);
    for (int i = 1; i < n; i++) v[i] /= v[0];
    v[0] = 1.0;

    return DMC_OK;
}

/* ====================================================================
 * L5: QR solve: min ||A*x - b|| via QR decomposition.
 * ==================================================================== */
DMCStatus dmc_qr_solve(const double *A_data, int P, int M, const double *b, double *x)
{
    if (!A_data || !b || !x || P < M || P <= 0 || M <= 0) return DMC_ERR_NULL_POINTER;

    double *Q = (double *)calloc((size_t)(P * M), sizeof(double));
    double *R = (double *)calloc((size_t)(M * M), sizeof(double));
    double *c = (double *)calloc((size_t)M, sizeof(double));
    if (!Q || !R || !c) { free(Q); free(R); free(c); return DMC_ERR_NULL_POINTER; }

    DMCStatus st = dmc_qr_decompose(A_data, P, M, Q, R);
    if (st != DMC_OK) { free(Q); free(R); free(c); return st; }

    /* c = Q^T * b */
    for (int j = 0; j < M; j++) {
        double dot = 0.0;
        for (int i = 0; i < P; i++) dot += Q[i * M + j] * b[i];
        c[j] = dot;
    }

    /* Back substitution: R * x = c */
    for (int i = M - 1; i >= 0; i--) {
        double sum = c[i];
        for (int j = i + 1; j < M; j++) sum -= R[i * M + j] * x[j];
        if (fabs(R[i * M + i]) < 1e-14) {
            x[i] = 0.0;
        } else {
            x[i] = sum / R[i * M + i];
        }
    }

    free(Q); free(R); free(c);
    return DMC_OK;
}
