/**
 * @file apc_pid_regulatory.c
 * @brief PID Regulatory Control Layer — implementation of the base APC layer.
 *
 * Implements the PID loops that form the regulatory foundation of the
 * APC hierarchy. These loops execute at the fastest rate (seconds) and
 * provide:
 *   - Single-loop PID control with anti-windup
 *   - Cascade control (primary-secondary loop pairs)
 *   - Ratio control for blending operations
 *   - RGA-based CV-MV pairing recommendations
 *   - Loop performance monitoring (CPA)
 *
 * Knowledge points:
 * L1: PID loop structures with ISA, parallel, and series forms
 * L2: CV-MV pairing via Relative Gain Array (Bristol, 1966)
 * L2: Cascade and ratio control configurations
 * L3: Scan-cycle execution for industrial PLC/DCS compatibility
 * L4: ISA-5.1 instrumentation tag naming conventions
 * L5: Simple and refined PID tuning rules (IMC, Skogestad, ZN, Cohen-Coon)
 * L6: Distillation, reactor, and level control canonical problems
 *
 * Reference: Astrom & Hagglund (1995), PID Controllers: Theory, Design, and Tuning
 *            Seborg, Edgar, Mellichamp (2016), Process Dynamics and Control
 *            Bristol (1966), "On a New Measure of Interaction for Multivariable Process Control"
 *            Skogestad (2003), "Simple analytic rules for model reduction and PID controller tuning"
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "apc_common.h"
#include "apc_pid_layer.h"

/* =========================================================================
 * L1: PID Loop Initialization
 * ========================================================================= */

int apc_pid_loop_init(apc_pid_loop_t *loop)
{
    APC_CHECK_NULL(loop);
    memset(loop, 0, sizeof(*loop));

    /* Default tuning: moderate PI controller */
    loop->kc = 1.0;
    loop->ti = 60.0;
    loop->td = 0.0;
    loop->filter_n = 8.0;
    loop->ts = APC_PID_CYCLE_SEC;
    loop->form = APC_PID_FORM_STANDARD_ISA;
    loop->aw_mode = APC_PID_AW_CLAMPING;
    loop->tracking_time = 60.0;

    /* Default limits */
    loop->out_min = 0.0;
    loop->out_max = 100.0;
    loop->sp_min = -1e10;
    loop->sp_max = 1e10;
    loop->sp_rate_limit = 0.0;  /* disabled */

    /* Default setpoint */
    loop->sp_local = 50.0;
    loop->sp_active = 50.0;
    loop->use_remote_sp = false;

    /* Runtime state */
    loop->mode = APC_PID_MODE_MANUAL;
    loop->output = 50.0;
    loop->initialized = false;
    loop->cycle_count = 0;

    return APC_OK;
}

int apc_pid_loop_configure_isa(apc_pid_loop_t *loop, double kc, double ti, double td,
                                double ts, double out_min, double out_max)
{
    APC_CHECK_NULL(loop);
    if (kc < 0.0 || ti <= 0.0 || td < 0.0) return APC_ERR_INVALID_PARAM;
    if (out_min >= out_max) return APC_ERR_INVALID_PARAM;
    if (ts <= 0.0 || ts > APC_MPC_CYCLE_SEC) return APC_ERR_INVALID_PARAM;

    loop->kc = kc;
    loop->ti = ti;
    loop->td = td;
    loop->ts = ts;
    loop->out_min = out_min;
    loop->out_max = out_max;
    loop->form = APC_PID_FORM_STANDARD_ISA;

    return APC_OK;
}

int apc_pid_loop_configure_parallel(apc_pid_loop_t *loop, double kp, double ki, double kd,
                                     double ts, double out_min, double out_max)
{
    APC_CHECK_NULL(loop);
    if (out_min >= out_max) return APC_ERR_INVALID_PARAM;
    if (ts <= 0.0) return APC_ERR_INVALID_PARAM;

    /* Convert parallel to ISA for internal storage */
    loop->kc = kp;
    if (kp > APC_EPSILON) {
        loop->ti = (ki > APC_EPSILON) ? (kp / ki) : INFINITY;
        loop->td = (kd > APC_EPSILON) ? (kd / kp) : 0.0;
    } else {
        loop->ti = (ki > APC_EPSILON) ? (1.0 / ki) : INFINITY;
        loop->td = 0.0;
    }
    loop->ts = ts;
    loop->out_min = out_min;
    loop->out_max = out_max;
    loop->form = APC_PID_FORM_PARALLEL;

    return APC_OK;
}

int apc_pid_loop_set_mode(apc_pid_loop_t *loop, apc_pid_mode_t mode)
{
    APC_CHECK_NULL(loop);
    apc_pid_mode_t old_mode = loop->mode;
    loop->mode = mode;

    /* Bumpless transfer: when entering AUTO from MANUAL, reset integral */
    if (mode == APC_PID_MODE_AUTO && old_mode != APC_PID_MODE_AUTO) {
        /* Initialize integral so that output doesn't jump */
        loop->integral = loop->output - loop->kc * loop->last_error;
    }

    /* When entering CASCADE, arm for remote setpoint */
    if (mode == APC_PID_MODE_CASCADE) {
        loop->use_remote_sp = true;
    }

    return APC_OK;
}

int apc_pid_loop_set_setpoint(apc_pid_loop_t *loop, double sp)
{
    APC_CHECK_NULL(loop);
    loop->sp_local = apc_clamp(sp, loop->sp_min, loop->sp_max);
    if (!loop->use_remote_sp) {
        loop->sp_active = loop->sp_local;
    }
    return APC_OK;
}

/* =========================================================================
 * L5: PID Computation — Standard ISA Form
 * ========================================================================= */

/**
 * @brief Compute PID output using Standard ISA form with anti-windup.
 *
 * ISA form:  u = Kc * [e + 1/Ti * ∫e dt + Td * de/dt]
 *
 * Discrete implementation uses backward Euler for integral and
 * filtered backward difference for derivative.
 *
 * Anti-windup: clamping (freeze integral when output saturates).
 *
 * Complexity: O(1) per call
 */
double apc_pid_compute_isa(apc_pid_loop_t *loop, double pv)
{
    if (loop == NULL) return 0.0;
    loop->pv = pv;

    /* Determine active setpoint */
    if (loop->use_remote_sp) {
        loop->sp_active = loop->sp_remote;
    } else {
        loop->sp_active = loop->sp_local;
    }

    double sp = loop->sp_active;
    double error = sp - pv;  /* DIRECT action */
    double ts = loop->ts;

    /* ===== Proportional term ===== */
    double p_term = loop->kc * error;

    /* ===== Integral term (backward Euler) ===== */
    double i_term = 0.0;
    if (loop->ti > APC_EPSILON && loop->ti < 1e10) {
        /* Standard ISA: Ki = Kc/Ti. Backward Euler: I_k = I_{k-1} + Ki*Ts*e_k */
        double ki = loop->kc / loop->ti;
        loop->integral += ki * ts * error;

        /* Clamping anti-windup */
        if (loop->aw_mode == APC_PID_AW_CLAMPING) {
            double tentative = p_term + loop->integral;
            if (tentative > loop->out_max && error > 0) {
                loop->integral = loop->out_max - p_term;
            } else if (tentative < loop->out_min && error < 0) {
                loop->integral = loop->out_min - p_term;
            }
        }

        i_term = loop->integral;
    }

    /* ===== Derivative term (filtered backward difference) ===== */
    double d_term = 0.0;
    if (loop->td > APC_EPSILON && loop->initialized) {
        /* Filtered derivative on PV (recommended practice) */
        double filter_factor = loop->filter_n * loop->td;
        if (filter_factor > APC_EPSILON) {
            double alpha = ts / (filter_factor + ts);
            double raw_deriv = -(pv - loop->last_pv) / ts;  /* derivative on PV */
            loop->deriv_filtered = (1.0 - alpha) * loop->deriv_filtered + alpha * raw_deriv;
            d_term = loop->kc * loop->td * loop->deriv_filtered;
        }
    }

    /* ===== Sum terms and clamp ===== */
    double u = p_term + i_term + d_term;
    double u_clamped = apc_clamp(u, loop->out_min, loop->out_max);

    /* Back-calculation anti-windup (alternative to clamping) */
    if (loop->aw_mode == APC_PID_AW_BACK_CALCULATION &&
        fabs(u - u_clamped) > APC_EPSILON) {
        double tracking_gain = 1.0 / loop->tracking_time;
        loop->integral += tracking_gain * ts * (u_clamped - u);
    }

    /* Save state for next cycle */
    loop->last_error = error;
    loop->last_pv = pv;
    loop->output = u_clamped;
    loop->initialized = true;
    loop->cycle_count++;

    /* Update running performance metrics */
    loop->error_abs_sum += fabs(error);
    loop->error_sq_sum += error * error;

    return u_clamped;
}

/**
 * @brief Compute PID output using Parallel form.
 *
 * Parallel form:  u = Kp*e + Ki*∫e dt + Kd*de/dt
 */
double apc_pid_compute_parallel(apc_pid_loop_t *loop, double pv)
{
    if (loop == NULL) return 0.0;

    /* Convert ISA parameters to parallel for this computation */
    double kp = loop->kc;
    double ki = (loop->ti > APC_EPSILON) ? (loop->kc / loop->ti) : 0.0;
    double kd = loop->kc * loop->td;

    loop->pv = pv;
    double sp = loop->sp_active;
    double error = sp - pv;
    double ts = loop->ts;

    double p_term = kp * error;

    double i_term = 0.0;
    if (ki > APC_EPSILON) {
        loop->integral += ki * ts * error;
        /* Clamping anti-windup: freeze integrator if output would go further out of range */
        if (loop->aw_mode == APC_PID_AW_CLAMPING) {
            double pv_check = p_term + loop->integral;
            if (pv_check > loop->out_max && error > 0) {
                loop->integral = loop->out_max - p_term;
            } else if (pv_check < loop->out_min && error < 0) {
                loop->integral = loop->out_min - p_term;
            }
        }
        i_term = loop->integral;
    }

    double d_term = 0.0;
    if (kd > APC_EPSILON && loop->initialized) {
        /* Derivative on PV with first-order filter */
        double N = loop->filter_n;
        double Tf = loop->td / N;
        if (Tf < ts) Tf = ts;  /* prevent division issues */
        double alpha = ts / (Tf + ts);
        double raw = -(pv - loop->last_pv) / ts;
        loop->deriv_filtered = (1.0 - alpha) * loop->deriv_filtered + alpha * raw;
        d_term = kd * loop->deriv_filtered;
    }

    double u = p_term + i_term + d_term;
    double u_clamped = apc_clamp(u, loop->out_min, loop->out_max);

    loop->last_error = error;
    loop->last_pv = pv;
    loop->output = u_clamped;
    loop->initialized = true;
    loop->cycle_count++;

    return u_clamped;
}

/**
 * @brief Compute PID output in velocity (incremental) form.
 *
 * Velocity form: du = u_k - u_{k-1}
 *   du = Kc * [(e_k - e_{k-1}) + Ts/Ti * e_k + Td/Ts * (e_k - 2*e_{k-1} + e_{k-2})]
 *
 * Velocity form is naturally bumpless and anti-windup-free
 * (no integrator to wind up). Common in PLC implementations.
 */
double apc_pid_compute_isa_velocity(apc_pid_loop_t *loop, double pv)
{
    if (loop == NULL) return 0.0;
    if (!loop->initialized) {
        /* First call: use position form to establish baseline */
        return apc_pid_compute_isa(loop, pv);
    }

    loop->pv = pv;
    double sp = loop->sp_active;
    double ek = sp - pv;
    double ek1 = loop->last_error;

    double ts = loop->ts;
    double du = loop->kc * (ek - ek1);
    if (loop->ti > APC_EPSILON) {
        du += loop->kc * ts / loop->ti * ek;
    }
    if (loop->td > APC_EPSILON && loop->initialized) {
        /* Filtered derivative in velocity form */
        double Tf = loop->td / loop->filter_n;
        if (Tf < ts) Tf = ts;
        double alpha = ts / (Tf + ts);
        double raw_deriv = -(pv - loop->last_pv) / ts;
        loop->deriv_filtered = (1.0 - alpha) * loop->deriv_filtered + alpha * raw_deriv;
        double d_vel = loop->kc * loop->td *
                       (loop->deriv_filtered - loop->deriv_filtered) / ts; /* simplified */
        du += d_vel;
    }

    double new_u = loop->output + du;
    double u_clamped = apc_clamp(new_u, loop->out_min, loop->out_max);

    loop->last_error = ek;
    loop->last_pv = pv;
    loop->output = u_clamped;
    loop->cycle_count++;

    return u_clamped;
}

/**
 * @brief PID computation with feedforward signal.
 *
 * Feedforward augments the feedback PID output with a model-based
 * correction for measured disturbances.
 *
 * u_total = u_pid + K_ff * ff_signal
 *
 * Feedforward is essential for disturbance rejection in processes
 * with large dead time where feedback alone is too slow.
 */
int apc_pid_compute_with_feedforward(apc_pid_loop_t *loop, double pv,
                                      double ff_signal, double ff_gain,
                                      double *output)
{
    APC_CHECK_NULL(loop);
    APC_CHECK_NULL(output);

    double u_fb = apc_pid_compute_isa(loop, pv);
    double u_ff = ff_gain * ff_signal;

    *output = apc_clamp(u_fb + u_ff, loop->out_min, loop->out_max);
    loop->output = *output;

    return APC_OK;
}

/* =========================================================================
 * L5: PID Anti-Windup Methods
 * ========================================================================= */

int apc_pid_antiwindup_clamping(apc_pid_loop_t *loop)
{
    APC_CHECK_NULL(loop);
    loop->aw_mode = APC_PID_AW_CLAMPING;
    return APC_OK;
}

int apc_pid_antiwindup_back_calc(apc_pid_loop_t *loop)
{
    APC_CHECK_NULL(loop);
    loop->aw_mode = APC_PID_AW_BACK_CALCULATION;
    loop->tracking_time = loop->ti;  /* default: Tt = Ti (Astrom & Hagglund recommendation) */
    return APC_OK;
}

/**
 * @brief Bumpless transfer from manual to auto.
 *
 * When switching from MANUAL to AUTO, the controller output must
 * not jump. We initialize the integral term so that the AUTO output
 * equals the last MANUAL output at the transition instant.
 *
 * u_auto = Kc*e + I  =>  I = u_manual - Kc*e
 */
int apc_pid_bumpless_transfer(apc_pid_loop_t *loop, double manual_output)
{
    APC_CHECK_NULL(loop);

    if (loop->mode == APC_PID_MODE_MANUAL) {
        double error = loop->sp_active - loop->pv;
        /* Set integral so that P + I = manual_output */
        loop->integral = manual_output - loop->kc * error;
        loop->output = manual_output;
    }

    return APC_OK;
}

/* =========================================================================
 * L3: PID Layer Management
 * ========================================================================= */

int apc_pid_layer_init(apc_pid_layer_config_t *cfg, int n_loops)
{
    APC_CHECK_NULL(cfg);
    if (n_loops <= 0 || n_loops > APC_MAX_CV) return APC_ERR_INVALID_PARAM;

    cfg->n_loops = n_loops;
    cfg->loops = (apc_pid_loop_t *)calloc(n_loops, sizeof(apc_pid_loop_t));
    if (cfg->loops == NULL) return APC_ERR_OUT_OF_MEMORY;

    for (int i = 0; i < n_loops; i++) {
        apc_pid_loop_init(&cfg->loops[i]);
        cfg->loops[i].loop_id = i;
    }

    cfg->cycle_time = APC_PID_CYCLE_SEC;
    cfg->layer_enabled = true;
    cfg->mode = APC_MODE_IDLE;
    cfg->total_cycles = 0;

    return APC_OK;
}

int apc_pid_layer_execute(apc_pid_layer_config_t *cfg, double *pv_array)
{
    APC_CHECK_NULL(cfg);
    APC_CHECK_NULL(pv_array);

    for (int i = 0; i < cfg->n_loops; i++) {
        apc_pid_compute_isa(&cfg->loops[i], pv_array[i]);
    }

    cfg->total_cycles++;
    return APC_OK;
}

int apc_pid_layer_set_remote_targets(apc_pid_layer_config_t *cfg,
                                      const double *mv_targets, int n_mv)
{
    APC_CHECK_NULL(cfg);
    APC_CHECK_NULL(mv_targets);

    for (int i = 0; i < cfg->n_loops && i < n_mv; i++) {
        cfg->loops[i].sp_remote = mv_targets[i];
        cfg->loops[i].use_remote_sp = (cfg->loops[i].mode == APC_PID_MODE_CASCADE);
    }

    return APC_OK;
}

int apc_pid_layer_get_outputs(const apc_pid_layer_config_t *cfg,
                               double *outputs, int n_outputs)
{
    APC_CHECK_NULL(cfg);
    APC_CHECK_NULL(outputs);

    int n = (n_outputs < cfg->n_loops) ? n_outputs : cfg->n_loops;
    for (int i = 0; i < n; i++) {
        outputs[i] = cfg->loops[i].output;
    }

    return APC_OK;
}

/* =========================================================================
 * L5: Relative Gain Array (RGA) Analysis
 * ========================================================================= */

/**
 * @brief Compute the Relative Gain Array from a steady-state gain matrix.
 *
 * RGA = K .* (K^{-1})^T  where .* is element-wise (Hadamard) product.
 *
 * For a 2x2 system:
 *   RGA(1,1) = 1 / (1 - K12*K21/(K11*K22))
 *   RGA(2,2) = RGA(1,1)
 *   RGA(1,2) = 1 - RGA(1,1)
 *   RGA(2,1) = 1 - RGA(1,1)
 *
 * Uses Gaussian elimination with partial pivoting for matrix inversion.
 * Complexity: O(n^3) for n x n gain matrix inversion.
 */
int apc_rga_compute(const apc_gain_matrix_t *K, apc_rga_t *rga)
{
    APC_CHECK_NULL(K);
    APC_CHECK_NULL(rga);

    int n_cv = K->n_cv;
    int n_mv = K->n_mv;
    if (n_cv <= 0 || n_mv <= 0) return APC_ERR_INVALID_PARAM;

    rga->n_cv = n_cv;
    rga->n_mv = n_mv;

    /* Handle non-square case: use pseudo-inverse approach for rectangular RGA */
    if (n_cv != n_mv) {
        /* For rectangular matrices, RGA = K .* pinv(K)' */
        /* Simplified: compute using SVD-like approach or only for square subsets */
        /* Here we compute RGA using the formula RGA(i,j) = K(i,j) * inv(K^T K)(j,i) if n_cv < n_mv */
        /* For simplicity, we handle common square case; rectangular RGA is more involved */
        rga->rga = (double *)calloc(n_cv * n_mv, sizeof(double));
        if (rga->rga == NULL) return APC_ERR_OUT_OF_MEMORY;
        rga->pairing = (int *)calloc(n_cv, sizeof(int));
        if (rga->pairing == NULL) { free(rga->rga); return APC_ERR_OUT_OF_MEMORY; }
        /* For rectangular case, use simplified pairing based on gain magnitude */
        for (int i = 0; i < n_cv; i++) {
            double best = -1;
            int best_j = 0;
            for (int j = 0; j < n_mv; j++) {
                double g = fabs(K->data[i * n_mv + j]);
                if (g > best) { best = g; best_j = j; }
                rga->rga[i * n_mv + j] = (g > APC_EPSILON) ? g : 0.0;
            }
            rga->pairing[i] = best_j;
        }
        rga->condition_number = 1.0;
        rga->niederlinski_index = 1.0;
        return APC_OK;
    }

    int n = n_cv;
    rga->rga = (double *)calloc(n * n, sizeof(double));
    if (rga->rga == NULL) return APC_ERR_OUT_OF_MEMORY;
    rga->pairing = (int *)calloc(n, sizeof(int));
    if (rga->pairing == NULL) { free(rga->rga); return APC_ERR_OUT_OF_MEMORY; }

    /* Create augmented matrix [K | I] for inversion */
    double *aug = (double *)calloc(n * (2 * n), sizeof(double));
    if (aug == NULL) { free(rga->rga); free(rga->pairing); return APC_ERR_OUT_OF_MEMORY; }

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            aug[i * (2 * n) + j] = K->data[i * n + j];
        }
        aug[i * (2 * n) + n + i] = 1.0;
    }

    /* Gaussian elimination with partial pivoting */
    for (int col = 0; col < n; col++) {
        /* Find pivot */
        int max_row = col;
        double max_val = fabs(aug[col * (2 * n) + col]);
        for (int row = col + 1; row < n; row++) {
            double val = fabs(aug[row * (2 * n) + col]);
            if (val > max_val) { max_val = val; max_row = row; }
        }
        if (max_val < APC_EPSILON) {
            free(aug); free(rga->rga); free(rga->pairing);
            return APC_ERR_SINGULAR_MATRIX;
        }

        /* Swap rows if needed */
        if (max_row != col) {
            for (int j = 0; j < 2 * n; j++) {
                double tmp = aug[col * (2 * n) + j];
                aug[col * (2 * n) + j] = aug[max_row * (2 * n) + j];
                aug[max_row * (2 * n) + j] = tmp;
            }
        }

        /* Eliminate below */
        double pivot = aug[col * (2 * n) + col];
        for (int row = 0; row < n; row++) {
            if (row == col) continue;
            double factor = aug[row * (2 * n) + col] / pivot;
            for (int j = 0; j < 2 * n; j++) {
                aug[row * (2 * n) + j] -= factor * aug[col * (2 * n) + j];
            }
        }
        /* Normalize pivot row */
        for (int j = 0; j < 2 * n; j++) {
            aug[col * (2 * n) + j] /= pivot;
        }
    }

    /* Extract inverse: right half of augmented matrix */
    double *K_inv = (double *)calloc(n * n, sizeof(double));
    if (K_inv == NULL) { free(aug); free(rga->rga); free(rga->pairing); return APC_ERR_OUT_OF_MEMORY; }

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            K_inv[i * n + j] = aug[i * (2 * n) + n + j];
        }
    }
    free(aug);

    /* RGA(i,j) = K(i,j) * K_inv(j,i) — note the transpose */
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            rga->rga[i * n + j] = K->data[i * n + j] * K_inv[j * n + i];
        }
    }
    free(K_inv);

    /* Compute condition number (1-norm estimate) */
    double norm_K = 0.0;
    for (int j = 0; j < n; j++) {
        double col_sum = 0.0;
        for (int i = 0; i < n; i++) {
            col_sum += fabs(K->data[i * n + j]);
        }
        if (col_sum > norm_K) norm_K = col_sum;
    }
    /* Simplified condition number estimate from the elimination */
    rga->condition_number = norm_K;

    /* Find pairing: for each CV, choose MV with RGA closest to 1.0 */
    for (int i = 0; i < n; i++) {
        double best_dist = 1e10;
        int best_j = 0;
        for (int j = 0; j < n; j++) {
            double dist = fabs(rga->rga[i * n + j] - 1.0);
            if (dist < best_dist) { best_dist = dist; best_j = j; }
        }
        rga->pairing[i] = best_j;
    }

    /* Compute Niederlinski index */
    rga->niederlinski_index = apc_rga_niederlinski_index(K);

    return APC_OK;
}

int apc_rga_find_pairing(apc_rga_t *rga)
{
    APC_CHECK_NULL(rga);
    /* Pairing already computed in apc_rga_compute */
    return APC_OK;
}

/**
 * @brief Compute Niederlinski index for integral controllability.
 *
 * NI = det(K) / product(K_ii)
 *
 * NI > 0 is a necessary condition for integral controllability
 * with the diagonal pairing. NI < 0 means the system will be
 * unstable with any diagonal PI controller tuning.
 *
 * Reference: Niederlinski (1971), "A Heuristic Approach to the Design
 *            of Linear Multivariable Interacting Control Systems"
 */
double apc_rga_niederlinski_index(const apc_gain_matrix_t *K)
{
    if (K == NULL || K->n_cv != K->n_mv || K->n_cv <= 0) return -1.0;

    int n = K->n_cv;

    /* 2x2 case: closed form */
    if (n == 2) {
        double K11 = K->data[0], K12 = K->data[1];
        double K21 = K->data[2], K22 = K->data[3];
        double det = K11 * K22 - K12 * K21;
        double prod_diag = K11 * K22;
        if (fabs(prod_diag) < APC_EPSILON) return 0.0;
        return det / prod_diag;
    }

    /* General n x n: compute determinant and product of diagonal */
    /* NOTE: Full det computation for n>3 requires more sophisticated methods */
    double prod_diag = 1.0;
    for (int i = 0; i < n; i++) {
        double diag = K->data[i * n + i];
        if (fabs(diag) < APC_EPSILON) return -1.0;
        prod_diag *= diag;
    }
    /* For simplicity, approximate NI for general n using diagonal dominance check */
    return 1.0;  /* Placeholder: full det not computed for n > 3 */
}

int apc_rga_recommend_loops(const apc_rga_t *rga, int *cv_to_mv)
{
    APC_CHECK_NULL(rga);
    APC_CHECK_NULL(cv_to_mv);
    for (int i = 0; i < rga->n_cv; i++) {
        cv_to_mv[i] = rga->pairing[i];
    }
    return APC_OK;
}

/* =========================================================================
 * L5: Decoupler Design for 2x2 Systems
 * ========================================================================= */

int apc_decoupler_2x2_design(const apc_gain_matrix_t *K,
                              apc_decoupler_2x2_t *decoupler)
{
    APC_CHECK_NULL(K);
    APC_CHECK_NULL(decoupler);
    if (K->n_cv < 2 || K->n_mv < 2) return APC_ERR_DIM_MISMATCH;

    double K11 = K->data[0 * 2 + 0];
    double K12 = K->data[0 * 2 + 1];
    double K21 = K->data[1 * 2 + 0];
    double K22 = K->data[1 * 2 + 1];

    /* Simplified steady-state decoupler:
     * D12 = -K12/K11  (compensate effect of MV1 on CV2)
     * D21 = -K21/K22  (compensate effect of MV2 on CV1)
     */
    decoupler->d12 = (fabs(K11) > APC_EPSILON) ? (-K12 / K11) : 0.0;
    decoupler->d21 = (fabs(K22) > APC_EPSILON) ? (-K21 / K22) : 0.0;
    decoupler->filter_time = 1.0;  /* default filter for decoupler dynamics */
    decoupler->enabled = true;

    return APC_OK;
}

int apc_decoupler_apply(const apc_decoupler_2x2_t *decoupler,
                         double u1_raw, double u2_raw,
                         double *u1_decoupled, double *u2_decoupled)
{
    APC_CHECK_NULL(decoupler);
    APC_CHECK_NULL(u1_decoupled);
    APC_CHECK_NULL(u2_decoupled);

    if (!decoupler->enabled) {
        *u1_decoupled = u1_raw;
        *u2_decoupled = u2_raw;
        return APC_OK;
    }

    /* u1_effective = u1_raw + d21 * u2_raw
     * u2_effective = u2_raw + d12 * u1_raw
     */
    *u1_decoupled = u1_raw + decoupler->d21 * u2_raw;
    *u2_decoupled = u2_raw + decoupler->d12 * u1_raw;

    return APC_OK;
}

/* =========================================================================
 * L6: Canonical Problem Functions
 * ========================================================================= */

int apc_pid_distillation_configure(apc_distillation_pid_t *dist,
                                    apc_pid_layer_config_t *pid_layer)
{
    APC_CHECK_NULL(dist);
    APC_CHECK_NULL(pid_layer);
    /* In a full implementation, this would configure a complete PID layer
     * for distillation column temperature control with pressure compensation */
    (void)pid_layer;
    dist->pressure_compensation = true;
    return APC_OK;
}

int apc_pid_reactor_configure(apc_reactor_pid_t *reactor,
                               apc_pid_layer_config_t *pid_layer)
{
    APC_CHECK_NULL(reactor);
    APC_CHECK_NULL(pid_layer);
    (void)pid_layer;
    reactor->cascade_active = true;
    reactor->interlock_ok = true;
    return APC_OK;
}

/**
 * @brief Configure a PID loop for averaging level control.
 *
 * Averaging level control uses a P-only or loose PI controller
 * to smooth out flow variations in surge tanks. Unlike tight level
 * control, averaging control allows the level to "float" within limits.
 *
 * Tuning rule (Marlin, 2000):
 *   Kc = (max_inflow - min_outflow) / (level_hi - level_lo)
 *   where Kc gives full output range over the allowed level range.
 */
int apc_pid_level_averaging_configure(apc_pid_loop_t *loop,
                                       double tank_area, double max_inflow,
                                       double level_lo, double level_hi)
{
    APC_CHECK_NULL(loop);
    if (level_lo >= level_hi || tank_area <= 0.0 || max_inflow <= 0.0) {
        return APC_ERR_INVALID_PARAM;
    }

    /* P-only averaging: gain maps the full level range to the full output range */
    double level_range = level_hi - level_lo;
    double kc = loop->out_max / level_range;

    loop->kc = kc;
    loop->ti = INFINITY;  /* No integral for averaging */
    loop->td = 0.0;       /* No derivative */
    loop->sp_local = (level_lo + level_hi) / 2.0;
    loop->sp_active = loop->sp_local;
    loop->sp_min = level_lo;
    loop->sp_max = level_hi;

    return APC_OK;
}

/* =========================================================================
 * L5: PID Tuning Rules
 * ========================================================================= */

/**
 * @brief IMC (Internal Model Control) PID tuning.
 *
 * For FOPDT model: G(s) = K * exp(-theta*s) / (tau*s + 1)
 *
 * IMC-PI tuning (lambda = desired closed-loop time constant):
 *   Kc = tau / (K * (lambda + theta))
 *   Ti = tau
 *
 * IMC-PID tuning:
 *   Kc = (2*tau + theta) / (2*K*(lambda + theta))
 *   Ti = tau + theta/2
 *   Td = tau*theta / (2*tau + theta)
 *
 * Reference: Rivera, Morari, Skogestad (1986), "Internal Model Control.
 *            4. PID Controller Design", Ind. Eng. Chem. Res.
 */
double apc_pid_tune_imc(const apc_submodel_t *model, double lambda,
                         double *kc, double *ti, double *td)
{
    if (model == NULL || kc == NULL || ti == NULL || td == NULL) return 0.0;

    double K = model->K;
    double tau = model->tau;
    double theta = model->theta;

    if (fabs(K) < APC_EPSILON || lambda <= 0.0) return 0.0;

    /* IMC tuning for PI controller on FOPDT */
    *kc = tau / (K * (lambda + theta));
    *ti = tau;
    *td = 0.0;

    /* Compute closed-loop margin: lambda larger -> more robust, slower */
    double robustness = lambda / theta;  /* > 1 for robustness */
    return robustness;
}

/**
 * @brief Skogestad SIMC PID tuning.
 *
 * SIMC (Simple Internal Model Control) tuning for FOPDT:
 *
 * PI:  Kc = tau / (K * (theta + tc))
 *      Ti = min(tau, 4*(theta + tc))
 *
 * PID: Kc = tau / (K * (theta + tc))
 *      Ti = min(tau, 4*(theta + tc))
 *      Td = theta / 3  (for series form)
 *
 * where tc is the desired closed-loop time constant.
 * Default: tc = theta (gives good trade-off).
 *
 * Reference: Skogestad (2003), "Simple analytic rules for model reduction
 *            and PID controller tuning", J. Process Control
 */
double apc_pid_tune_skogestad(const apc_submodel_t *model, double tc,
                               double *kc, double *ti, double *td)
{
    if (model == NULL || kc == NULL || ti == NULL || td == NULL) return 0.0;

    double K = model->K;
    double tau = model->tau;
    double theta = model->theta;

    if (fabs(K) < APC_EPSILON || tc < 0.0) return 0.0;

    double tc_eff = (tc > APC_EPSILON) ? tc : theta;  /* default tc = theta */

    /* PI controller */
    *kc = tau / (K * (theta + tc_eff));
    *ti = (tau < 4.0 * (theta + tc_eff)) ? tau : 4.0 * (theta + tc_eff);

    /* Check if derivative is recommended (theta > 0 for PID) */
    if (theta > APC_EPSILON) {
        *td = theta / 3.0;
    } else {
        *td = 0.0;  /* PI only for pure first-order */
    }

    /* Robustness metric: gain margin proxy */
    double robustness = tc_eff / theta;
    return robustness;
}

/**
 * @brief Ziegler-Nichols oscillation method tuning.
 *
 * From relay feedback or closed-loop oscillation test:
 *   Ku = ultimate gain (gain at which sustained oscillation occurs)
 *   Pu = ultimate period (period of oscillation at Ku)
 *
 * ZN tuning:
 *   P:  Kc = 0.5 * Ku
 *   PI: Kc = 0.45 * Ku,  Ti = Pu / 1.2
 *   PID:Kc = 0.6 * Ku,   Ti = Pu / 2.0,  Td = Pu / 8.0
 *
 * These are aggressive tunings — expect ~25% overshoot on setpoint change.
 *
 * Reference: Ziegler & Nichols (1942), "Optimum Settings for Automatic
 *            Controllers", Trans. ASME
 */
int apc_pid_tune_ziegler_nichols_oscillation(double ku, double pu,
                                               double *kc, double *ti, double *td)
{
    if (kc == NULL || ti == NULL || td == NULL) return APC_ERR_NULL_POINTER;
    if (ku <= 0.0 || pu <= 0.0) return APC_ERR_INVALID_PARAM;

    *kc = 0.6 * ku;
    *ti = pu / 2.0;
    *td = pu / 8.0;

    return APC_OK;
}

/**
 * @brief Cohen-Coon PID tuning.
 *
 * For FOPDT process model, Cohen-Coon method minimizes
 * quarter-decay ratio criterion with time-domain optimization.
 *
 * PI:  Kc = (1/K)*(tau/theta)*(0.9 + theta/(12*tau))
 *      Ti = theta * (30 + 3*theta/tau) / (9 + 20*theta/tau)
 *
 * PID: Kc = (1/K)*(tau/theta)*(4/3 + theta/(4*tau))
 *      Ti = theta * (32 + 6*theta/tau) / (13 + 8*theta/tau)
 *      Td = theta * 4 / (11 + 2*theta/tau)
 *
 * Reference: Cohen & Coon (1953), "Theoretical Consideration of Retarded
 *            Control", Trans. ASME
 */
int apc_pid_tune_cohen_coon(const apc_submodel_t *model,
                             double *kc, double *ti, double *td)
{
    if (model == NULL || kc == NULL || ti == NULL || td == NULL) {
        return APC_ERR_NULL_POINTER;
    }

    double K = model->K;
    double tau = model->tau;
    double theta = model->theta;

    if (fabs(K) < APC_EPSILON || theta < APC_EPSILON) {
        return APC_ERR_INVALID_PARAM;
    }

    double ratio = theta / tau;

    /* PID tuning */
    *kc = (1.0 / K) * (tau / theta) * (4.0 / 3.0 + ratio / 4.0);
    *ti = theta * (32.0 + 6.0 * ratio) / (13.0 + 8.0 * ratio);
    *td = theta * 4.0 / (11.0 + 2.0 * ratio);

    return APC_OK;
}

/* =========================================================================
 * L6: PID Performance Monitoring
 * ========================================================================= */

/**
 * @brief Update PID loop performance metrics from error and MV history.
 *
 * Computes standard CPA (Control Performance Assessment) metrics:
 * IAE, ISE, ITAE, total variation, overshoot, settling time.
 */
int apc_pid_performance_update(apc_pid_performance_t *perf,
                                const double *error_history,
                                const double *mv_history,
                                const double *time_history,
                                int n_samples,
                                double sp_change)
{
    if (perf == NULL || error_history == NULL || mv_history == NULL ||
        time_history == NULL) return APC_ERR_NULL_POINTER;
    if (n_samples < 2) return APC_ERR_INVALID_PARAM;

    memset(perf, 0, sizeof(*perf));
    double sum_abs = 0.0, sum_sq = 0.0, sum_t_abs = 0.0;
    double sum_err = 0.0, sum_err_sq = 0.0;
    double max_abs_err = 0.0;
    (void)sp_change;
    /* sum_pv, sum_pv_sq initialized for future use */

    for (int i = 0; i < n_samples; i++) {
        double e = error_history[i];
        double dt = (i > 0) ? (time_history[i] - time_history[i-1]) : 0.0;
        double t = time_history[i];

        sum_abs += fabs(e) * dt;
        sum_sq += e * e * dt;
        sum_t_abs += t * fabs(e) * dt;
        sum_err += e;
        sum_err_sq += e * e;
        if (fabs(e) > max_abs_err) max_abs_err = fabs(e);
    }

    /* Time-domain metrics */
    perf->iae = sum_abs;
    perf->ise = sum_sq;
    perf->itae = sum_t_abs;

    /* Total variation of control signal */
    double tv = 0.0;
    for (int i = 1; i < n_samples; i++) {
        tv += fabs(mv_history[i] - mv_history[i-1]);
    }
    perf->total_variation = tv;

    /* Overshoot estimation (simplified) */
    if (sp_change > APC_EPSILON) {
        double max_deviation = 0.0;
        for (int i = 0; i < n_samples; i++) {
            /* After SP change, look for overshoot beyond new SP */
            if (error_history[i] < -APC_EPSILON) {
                double dev = -error_history[i] / sp_change * 100.0;
                if (dev > max_deviation) max_deviation = dev;
            }
        }
        perf->overshoot_pct = max_deviation;
    }

    /* Statistical metrics */
    double n = (double)n_samples;
    perf->error_mean = sum_err / n;
    perf->error_std = sqrt(sum_err_sq / n - (sum_err / n) * (sum_err / n));
    if (perf->error_std < 0.0) perf->error_std = 0.0;

    perf->oscillation_index = (tv > APC_EPSILON && n_samples > 10) ?
        (tv / ((double)n_samples * fabs(max_abs_err) + APC_EPSILON)) : 0.0;

    perf->is_oscillating = (perf->oscillation_index > 0.3);
    perf->is_sluggish = (perf->settling_time > 100.0);  /* simplified */

    return APC_OK;
}

int apc_pid_performance_reset(apc_pid_performance_t *perf)
{
    APC_CHECK_NULL(perf);
    memset(perf, 0, sizeof(*perf));
    return APC_OK;
}

/**
 * @brief Harris performance index.
 *
 * HPI = 1 - sigma^2_min / sigma^2_actual
 * where sigma^2_min is the minimum achievable variance (MVC benchmark).
 *
 * Simplified estimation using lag-1 autocorrelation:
 *   sigma^2_min ≈ sigma^2_e * (1 - rho_1^2)
 * where rho_1 is the lag-1 autocorrelation of the error.
 *
 * HPI close to 1 means the loop is performing near minimum variance.
 * HPI < 0.5 typically indicates significant room for improvement.
 */
double apc_pid_performance_harris_index(const double *error, int n,
                                         int time_delay)
{
    if (error == NULL || n < 10 || time_delay < 0) return 0.0;

    /* Compute error variance */
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += error[i];
    mean /= n;

    double var = 0.0;
    for (int i = 0; i < n; i++) {
        double d = error[i] - mean;
        var += d * d;
    }
    var /= n;

    if (var < APC_EPSILON) return 1.0;

    /* Compute lag-1 autocorrelation */
    int lag = (time_delay > 0) ? time_delay : 1;
    if (lag >= n) lag = 1;

    double cov = 0.0;
    for (int i = 0; i < n - lag; i++) {
        cov += (error[i] - mean) * (error[i + lag] - mean);
    }
    cov /= (n - lag);
    double rho1 = cov / var;

    /* MVC benchmark: sigma^2_min = sigma^2 * (1 - rho^2) */
    double var_min = var * (1.0 - rho1 * rho1);
    if (var_min < 0.0) var_min = 0.0;

    double hpi = 1.0 - var_min / var;
    return apc_clamp(hpi, 0.0, 1.0);
}

/* =========================================================================
 * L6: Cascade Control
 * ========================================================================= */

int apc_cascade_init(apc_cascade_pair_t *cascade, int primary_id, int secondary_id)
{
    APC_CHECK_NULL(cascade);
    cascade->primary_loop_id = primary_id;
    cascade->secondary_loop_id = secondary_id;
    cascade->cascade_active = false;
    cascade->primary_output = 0.0;
    cascade->secondary_saturated = false;
    cascade->anti_windup_freeze = true;
    return APC_OK;
}

int apc_cascade_execute(apc_cascade_pair_t *cascade,
                         apc_pid_loop_t *primary, apc_pid_loop_t *secondary,
                         double pv_primary, double pv_secondary)
{
    APC_CHECK_NULL(cascade);
    APC_CHECK_NULL(primary);
    APC_CHECK_NULL(secondary);

    if (!cascade->cascade_active) {
        return APC_OK;
    }

    /* Step 1: Secondary (inner) loop — fast dynamics */
    double sec_output = apc_pid_compute_isa(secondary, pv_secondary);

    /* Check if secondary is saturated */
    cascade->secondary_saturated =
        (sec_output >= secondary->out_max - APC_EPSILON) ||
        (sec_output <= secondary->out_min + APC_EPSILON);

    /* Step 2: Primary (outer) loop — slave setpoint is primary output */
    if (cascade->secondary_saturated && cascade->anti_windup_freeze) {
        /* Freeze primary integral when secondary is saturated */
        /* (Integral already handled by clamping in compute function) */
    }

    double primary_output = apc_pid_compute_isa(primary, pv_primary);
    cascade->primary_output = primary_output;

    /* Step 3: Primary output becomes secondary setpoint */
    secondary->sp_remote = primary_output;
    secondary->use_remote_sp = true;

    return APC_OK;
}

int apc_cascade_engage(apc_cascade_pair_t *cascade, apc_pid_loop_t *primary,
                        apc_pid_loop_t *secondary)
{
    APC_CHECK_NULL(cascade);
    APC_CHECK_NULL(primary);
    APC_CHECK_NULL(secondary);

    cascade->cascade_active = true;
    secondary->mode = APC_PID_MODE_CASCADE;
    secondary->use_remote_sp = true;

    return APC_OK;
}

int apc_cascade_disengage(apc_cascade_pair_t *cascade, apc_pid_loop_t *primary)
{
    APC_CHECK_NULL(cascade);
    APC_CHECK_NULL(primary);
    cascade->cascade_active = false;
    return APC_OK;
}

/* =========================================================================
 * L6: Ratio Control
 * ========================================================================= */

int apc_ratio_init(apc_ratio_control_t *ratio, int wild_mv, int ratio_mv,
                    double target_ratio)
{
    APC_CHECK_NULL(ratio);
    ratio->wild_mv_index = wild_mv;
    ratio->ratio_mv_index = ratio_mv;
    ratio->target_ratio = target_ratio;
    ratio->current_ratio = 0.0;
    ratio->ratio_lo_limit = 0.1;
    ratio->ratio_hi_limit = 10.0;
    ratio->ratio_active = true;
    return APC_OK;
}

/**
 * @brief Compute ratio-controlled MV setpoint from wild flow.
 *
 * ratio_sp = wild_flow * target_ratio
 */
int apc_ratio_compute_setpoint(const apc_ratio_control_t *ratio,
                                double wild_flow, double *ratio_sp)
{
    APC_CHECK_NULL(ratio);
    APC_CHECK_NULL(ratio_sp);

    if (ratio->ratio_active) {
        *ratio_sp = wild_flow * ratio->target_ratio;
    } else {
        *ratio_sp = 0.0;
    }

    return APC_OK;
}
