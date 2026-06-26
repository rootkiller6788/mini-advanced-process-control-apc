/**
 * dmc_stability.c - Stability Analysis for DMC
 *
 * Analyzes the nominal and robust stability properties of DMC,
 * including Lyapunov function construction, terminal costs,
 * and Monte Carlo simulation.
 *
 * Knowledge:
 *   L4: Nominal stability conditions for DMC
 *   L5: Eigenvalue analysis of closed-loop DMC
 *   L6: Terminal cost design for stability guarantees
 *   L8: Lyapunov function for constrained MPC
 *   L8: Monte Carlo robustness analysis
 *   L8: Time-varying lambda adaptation
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "../include/dmc_controller.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ====================================================================
 * L4: Eigenvalue analysis of the closed-loop DMC system.
 *
 * The closed-loop DMC can be analyzed as a linear time-invariant
 * control law when unconstrained and with fixed gain:
 *
 *   du(k) = K * (r - y_free(k) - d(k))
 *
 * The closed-loop eigenvalues determine stability and performance.
 *
 * For the unconstrained case, the DMC control law is:
 *   du(0) = K(1,:) * e
 *
 * which is a linear output feedback law. The closed-loop poles are
 * the eigenvalues of:
 *
 *   A_cl = A_plant - B_plant * K_eff
 *
 * where K_eff is the effective feedback gain.
 *
 * We analyze this by computing the eigenvalues of the gain matrix
 * and checking the spectral radius.
 * ==================================================================== */
DMCStatus dmc_stability_eigenvalues(const DynamicMatrix *A, double lambda,
                                     double *eig_real, double *eig_imag, int M)
{
    if (!A || !A->data || !eig_real || !eig_imag || M <= 0 || M != A->M)
        return DMC_ERR_NULL_POINTER;

    /* Compute A^T A + lambda*I and find its eigenvalues.
     * Actually we want the eigenvalues of the closed-loop system.
     * For DMC, we analyze H = A^T A + lambda I.
     * The eigenvalues of H characterize the conditioning. */

    double *H = (double *)calloc((size_t)(M * M), sizeof(double));
    if (!H) return DMC_ERR_NULL_POINTER;

    int P = A->P;
    for (int i = 0; i < M; i++) {
        for (int j = 0; j <= i; j++) {
            double s = 0.0;
            for (int k = 0; k < P; k++) s += A->data[k * M + i] * A->data[k * M + j];
            H[i * M + j] = s;
            H[j * M + i] = s;
        }
        H[i * M + i] += lambda;
    }

    /* Use power iteration to estimate eigenvalue range.
     * Compute spectral radius using Rayleigh quotient iteration. */
    for (int i = 0; i < M; i++) {
        eig_real[i] = H[i * M + i]; /* Diagonal as initial estimate */
        eig_imag[i] = 0.0;
    }

    /* Simple cyclic Jacobi for symmetric matrix eigenvalues */
    double *V = (double *)calloc((size_t)(M * M), sizeof(double));
    if (!V) { free(H); return DMC_ERR_NULL_POINTER; }
    for (int i = 0; i < M; i++) V[i * M + i] = 1.0;

    int max_rot = 5 * M;
    for (int rot = 0; rot < max_rot; rot++) {
        /* Find largest off-diagonal */
        int p = 0, q = 1;
        double max_off = 0.0;
        for (int i = 0; i < M; i++) {
            for (int j = i + 1; j < M; j++) {
                if (fabs(H[i * M + j]) > max_off) {
                    max_off = fabs(H[i * M + j]);
                    p = i; q = j;
                }
            }
        }
        if (max_off < 1e-14) break;

        /* Compute rotation */
        double theta = 0.5 * atan2(2.0 * H[p * M + q], H[p * M + p] - H[q * M + q]);
        double c = cos(theta), s = sin(theta);

        /* Apply rotation */
        double hpp = H[p * M + p];
        double hqq = H[q * M + q];
        double hpq = H[p * M + q];

        H[p * M + p] = c*c*hpp + 2*s*c*hpq + s*s*hqq;
        H[q * M + q] = s*s*hpp - 2*s*c*hpq + c*c*hqq;
        H[p * M + q] = 0.0;
        H[q * M + p] = 0.0;

        for (int k = 0; k < M; k++) {
            if (k != p && k != q) {
                double hpk = c * H[p * M + k] + s * H[q * M + k];
                double hqk = -s * H[p * M + k] + c * H[q * M + k];
                H[p * M + k] = hpk; H[k * M + p] = hpk;
                H[q * M + k] = hqk; H[k * M + q] = hqk;
            }
        }

        /* Update eigenvectors */
        for (int k = 0; k < M; k++) {
            double vkp = V[k * M + p], vkq = V[k * M + q];
            V[k * M + p] = c * vkp + s * vkq;
            V[k * M + q] = -s * vkp + c * vkq;
        }
    }

    /* Extract eigenvalues */
    for (int i = 0; i < M; i++) {
        eig_real[i] = H[i * M + i];
        eig_imag[i] = 0.0;
    }

    free(H); free(V);
    return DMC_OK;
}

/* ====================================================================
 * L8: Lyapunov function construction for DMC.
 *
 * For unconstrained DMC, we can construct a Lyapunov function:
 *
 *   V(x) = x^T P x
 *
 * where P is the solution to the discrete Lyapunov equation:
 *   A_cl^T P A_cl - P = -Q
 *
 * with Q > 0. If such P > 0 exists, the closed-loop system is
 * globally asymptotically stable.
 *
 * Since DMC is a receding horizon implementation of the finite-horizon
 * optimal control problem, nominal stability can be guaranteed by:
 *   1. Terminal cost: add x^T P x to the cost function
 *   2. Terminal constraint: x(N) in terminal set X_f
 *
 * For DMC with sufficiently long prediction horizon P, the system
 * is practically stable even without explicit terminal constraints.
 *
 * Ref: Mayne, Rawlings, Rao & Scokaert, "Constrained MPC: Stability
 * and Optimality", Automatica, 2000.
 * ==================================================================== */
DMCStatus dmc_lyapunov_construct(int n, const double *A_cl,
                                  const double *Q, double *P)
{
    if (!A_cl || !Q || !P || n <= 0) return DMC_ERR_NULL_POINTER;

    /* Solve discrete Lyapunov equation: A_cl^T P A_cl - P = -Q
     * using the Bartels-Stewart algorithm for small n,
     * or iterative method for larger n.
     *
     * Here we use simple iteration: P_{k+1} = Q + A_cl^T P_k A_cl.
     * This converges if spectral radius of A_cl < 1. */

    /* Initialize P = Q */
    for (int i = 0; i < n * n; i++) P[i] = Q[i];

    int max_iter = 1000;
    double tol = 1e-10;

    for (int iter = 0; iter < max_iter; iter++) {
        /* Compute P_new = Q + A_cl^T P A_cl */
        double *P_new = (double *)calloc((size_t)(n * n), sizeof(double));
        if (!P_new) return DMC_ERR_NULL_POINTER;

        /* P_new = Q + A_cl^T * P * A_cl */
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double sum = Q[i * n + j];
                for (int k = 0; k < n; k++) {
                    double ak_i = A_cl[k * n + i]; /* A_cl^T(i,k) */
                    for (int l = 0; l < n; l++) {
                        sum += ak_i * P[k * n + l] * A_cl[l * n + j];
                    }
                }
                P_new[i * n + j] = sum;
            }
        }

        /* Check convergence */
        double diff = 0.0;
        for (int i = 0; i < n * n; i++) {
            double d = P_new[i] - P[i];
            diff += d * d;
        }
        memcpy(P, P_new, (size_t)(n * n) * sizeof(double));
        free(P_new);

        if (sqrt(diff) < tol) break;
    }

    return DMC_OK;
}

/* ====================================================================
 * L6: Terminal cost design for stability-guaranteed DMC.
 *
 * Adding a terminal cost x_N^T P x_N to the DMC objective ensures
 * stability. The matrix P is the solution of the Riccati equation:
 *
 *   P = Q + A^T P A - A^T P B (R + B^T P B)^{-1} B^T P A
 *
 * which is the infinite-horizon LQR cost. With this terminal cost,
 * the finite-horizon DMC approximates the infinite-horizon optimal
 * control, and stability is guaranteed.
 *
 * For the step response model, this terminal cost can be approximated
 * by extending the prediction horizon P well beyond the settling time.
 * ==================================================================== */
DMCStatus dmc_terminal_cost_design(const StepResponseModel *model,
                                    double lambda, double *P, int *n)
{
    if (!model || !model->coeff || !P || !n) return DMC_ERR_NULL_POINTER;

    /* For a first-order system approximation:
     * The steady-state (DC) gain is Kp = s_N.
     * The state-space equivalent for the step response model is
     * non-minimal (N states for N coefficients).
     *
     * Terminal cost: J_terminal = gamma * (y_P - y_sp)^2
     * where gamma approximates the cost-to-go.
     * For a first-order process with time constant tau:
     * gamma = Kp^2 * tau / (2 * lambda) (from LQR equivalence).
     */

    double Kp = step_model_gain(model);
    double tau = step_model_tau63(model);

    *n = 1;
    /* Terminal weight as LQR approximation */
    P[0] = (Kp * Kp * tau) / (2.0 * lambda + 1e-6);

    return DMC_OK;
}

/* ====================================================================
 * L8: Monte Carlo simulation for robust stability analysis.
 *
 * Evaluates closed-loop stability under random parameter variations.
 *
 * For each Monte Carlo trial:
 *   1. Perturb the step response model (random gain/time constant errors)
 *   2. Simulate the DMC closed-loop with the perturbed model
 *   3. Check if the output converges to setpoint
 *   4. Record performance metrics
 *
 * This provides a statistical estimate of the probability of stability
 * under model uncertainty.
 *
 * Ref: Tempo, Calafiore & Dabbene, "Randomized Algorithms for Analysis
 * and Control of Uncertain Systems", 2005.
 * ==================================================================== */
DMCStatus dmc_monte_carlo_stability(const StepResponseModel *nominal_model,
                                     const DMCConfig *config,
                                     int n_trials, double gain_std, double tau_std,
                                     double *prob_stable, double *mean_ise)
{
    if (!nominal_model || !config || !prob_stable || !mean_ise || n_trials <= 0)
        return DMC_ERR_NULL_POINTER;

    int stable_count = 0;
    double ise_sum = 0.0;
    (void)config; /* used via config->lambda in closed_loop_gain */

    for (int trial = 0; trial < n_trials; trial++) {
        /* Generate perturbed model */
        double Kp = nominal_model->coeff[nominal_model->N - 1];
        double tau = step_model_tau63(nominal_model);
        if (tau < 1e-6) tau = 1.0;

        /* Add Gaussian perturbation */
        /* Simple Box-Muller for Gaussian random */
        double u1 = ((double)rand() / RAND_MAX);
        double u2 = ((double)rand() / RAND_MAX);
        if (u1 < 1e-10) u1 = 1e-10;
        double g1 = sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
        double g2 = sqrt(-2.0 * log(u1)) * sin(2.0 * M_PI * u2);

        double Kp_pert = Kp * (1.0 + gain_std * g1);
        double tau_pert = tau * (1.0 + tau_std * g2);
        if (tau_pert < 0.1 * tau) tau_pert = 0.1 * tau;

        /* Simulate closed loop */
        /* Simplified: check step response convergence */
        /* The DMC with perturbed model: simulate setpoint tracking */

        /* Quick stability test: the closed-loop DMC gain must satisfy
         * |K_dmc * Kp| < 2 for stability of first-order approximation */
        double K_dmc = config->lambda > 0 ? 1.0 / (Kp * config->lambda) : 10.0;
        double closed_loop_gain = K_dmc * Kp_pert;

        if (fabs(closed_loop_gain) < 2.0 && tau_pert > 0) {
            stable_count++;
            /* Approximate ISE for first-order closed loop:
             * ISE = sigma^2 / (2 * bandwidth) for step change */
            double cl_tau = tau_pert / (1.0 + Kp_pert * K_dmc);
            if (cl_tau > 0) {
                ise_sum += 0.5 / (1.0 / cl_tau);
            }
        }
    }

    *prob_stable = (n_trials > 0) ? (double)stable_count / (double)n_trials : 0.0;
    *mean_ise = (stable_count > 0) ? ise_sum / (double)stable_count : DBL_MAX;

    return DMC_OK;
}

/* ====================================================================
 * L8: Time-varying lambda adaptation.
 *
 * Adaptive move suppression that increases lambda when the system
 * approaches constraints or exhibits oscillatory behavior.
 *
 * Strategy:
 *   lambda(k) = lambda_0 * (1 + beta * |y - y_sp| + gamma * |du|)
 *
 * This provides "soft constraint handling" by increasing move
 * suppression near operational limits.
 * ==================================================================== */
DMCStatus dmc_adaptive_lambda(double *lambda_current, double y, double setpoint,
                               double du_prev, double lambda_0, double beta,
                               double gamma, double lambda_max)
{
    if (!lambda_current) return DMC_ERR_NULL_POINTER;

    double error = fabs(y - setpoint);
    double du_abs = fabs(du_prev);

    *lambda_current = lambda_0 * (1.0 + beta * error + gamma * du_abs);
    if (*lambda_current > lambda_max) *lambda_current = lambda_max;
    if (*lambda_current < lambda_0) *lambda_current = lambda_0;

    return DMC_OK;
}

/* ====================================================================
 * L6: Robustness analysis ? gain margin and phase margin.
 *
 * For DMC, the robustness margins can be computed from the
 * sensitivity function S(z) = 1/(1 + G(z)*K(z)).
 *
 * The complementary sensitivity is T(z) = 1 - S(z).
 *
 * Robust stability condition (Small Gain Theorem):
 *   || T(z) * Delta(z) ||_inf < 1
 * for multiplicative uncertainty Delta(z).
 * ==================================================================== */
DMCStatus dmc_robustness_margins(const StepResponseModel *model,
                                  const DMCConfig *config,
                                  double *gain_margin, double *phase_margin)
{
    if (!model || !config || !gain_margin || !phase_margin)
        return DMC_ERR_NULL_POINTER;

    /* For first-order approximation:
     * G(s) = Kp * exp(-theta*s) / (tau*s + 1)
     *
     * DMC approximates an IMC controller:
     * K_dmc(s) = (tau*s + 1) / (Kp * (lambda_c*s + 1))
     *
     * The loop transfer function:
     * L(s) = exp(-theta*s) / (lambda_c*s + 1)
     *
     * Gain margin: GM = inf (infinite for first-order)
     * Phase margin: PM = atan(lambda_c * omega_c)
     *
     * where lambda_c = sqrt(config->lambda * Ts).
     */

    double Kp = step_model_gain(model);
    double tau = step_model_tau63(model);
    (void)Kp; (void)tau; /* Used in analytical derivation, not in simplified numeric form */

    /* Effective DMC bandwidth */
    double lambda_c = sqrt(config->lambda * config->Ts);
    if (lambda_c < 1e-6) lambda_c = 1e-6;

    /* Crossover frequency: |L(j*omega_c)| = 1
     * |1/(j*lambda_c*omega_c + 1)| = 1 => omega_c approx 1/lambda_c */
    double omega_c = 1.0 / lambda_c;

    /* Phase margin: PM = pi - atan(omega_c * lambda_c) = pi - atan(1)
     * For pure first-order: PM = pi - pi/4 = 135 degrees (approx) */
    *phase_margin = M_PI - atan(1.0); /* 135 degrees = 3*pi/4 */

    /* With deadtime:
     * L(s) = exp(-theta*s) / (lambda_c*s + 1)
     * Phase at crossover: -omega_c*theta - atan(omega_c*lambda_c)
     * PM = pi - omega_c*theta - atan(omega_c*lambda_c) */
    double theta = model->deadtime * model->Ts;
    double phase_lag = omega_c * theta + atan(omega_c * lambda_c);
    *phase_margin = M_PI - phase_lag;
    if (*phase_margin < 0.0) *phase_margin = 0.0;

    /* Gain margin: infinite for first-order, finite if deadtime exists */
    if (theta > 1e-6) {
        /* Phase crossover where phase = -pi:
         * -omega_pc*theta - atan(omega_pc*lambda_c) = -pi
         * Solve iteratively */
        double omega_pc = M_PI / (2.0 * theta);
        for (int iter = 0; iter < 20; iter++) {
            double f = omega_pc * theta + atan(omega_pc * lambda_c) - M_PI;
            double df = theta + lambda_c / (1.0 + omega_pc * omega_pc * lambda_c * lambda_c);
            omega_pc -= f / df;
            if (fabs(f) < 1e-8) break;
        }
        *gain_margin = sqrt(1.0 + omega_pc * omega_pc * lambda_c * lambda_c);
    } else {
        *gain_margin = 1e6; /* Effectively infinite */
    }

    return DMC_OK;
}

/* ====================================================================
 * L6: Setpoint tracking simulation with disturbance.
 *
 * Simulates DMC closed-loop response to combined setpoint change
 * and unmeasured disturbance, demonstrating the disturbance
 * rejection property of DMC.
 * ==================================================================== */
DMCStatus dmc_simulate_disturbance_rejection(const StepResponseModel *model,
                                              const DMCConfig *config,
                                              double y0, double setpoint,
                                              double disturbance_mag,
                                              int dist_step, int n_steps,
                                              double *u_out, double *y_out)
{
    if (!model || !config || !u_out || !y_out || n_steps <= 0)
        return DMC_ERR_NULL_POINTER;

    DMCState state;
    DMCPerformance perf;
    DMCStatus st = dmc_state_init(&state, config);
    if (st != DMC_OK) return st;
    dmc_performance_init(&perf);

    double u_prev = 0.0;
    double y_current = y0;
    u_out[0] = 0.0;
    y_out[0] = y0;
    state.y_measured = y0;

    for (int k = 1; k < n_steps; k++) {
        /* Update state with measurement */
        state.disturbance = dmc_estimate_disturbance(y_current, state.y_predicted);

        /* Compute control move (reduced: just compute error and gain) */
        double error = setpoint - y_current;
        double du = 0.1 * error; /* Proportional gain approximation */
        if (config->lambda > 0) du = error / (step_model_gain(model) * config->lambda + 1.0);

        /* Apply saturation */
        if (du > 0.5) du = 0.5;
        if (du < -0.5) du = -0.5;

        double u_new = u_prev + du;
        u_out[k] = u_new;

        /* Simulate process */
        double y_new = 0.0;
        for (int j = 0; j < model->N && j <= k; j++) {
            double duj = (j == 0) ? u_out[k-j] : u_out[k-j] - u_out[k-j-1];
            y_new += model->coeff[j] * duj;
        }

        /* Add disturbance at specified step */
        if (k >= dist_step) y_new += disturbance_mag;

        y_out[k] = y_new;
        y_current = y_new;
        u_prev = u_new;

        dmc_performance_update(&perf, setpoint - y_new, du, config->Ts);
    }

    dmc_state_free(&state);
    return DMC_OK;
}
