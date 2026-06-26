/**
 * @file apc_commissioning.c
 * @brief Implementation: APC Controller Commissioning State Machine
 *
 * Implements the commissioning lifecycle from OFF through OPTIMIZATION,
 * including bumpless transfer, constraint management, and safety checks.
 */

#define _USE_MATH_DEFINES
#include "apc_commissioning.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ==========================================================================
 * L3: State Transition Table
 * ========================================================================== */

/**
 * Knowledge: The commissioning state machine enforces legal transitions.
 * Illegal transitions are rejected. This is a safety-critical design:
 * an APC controller must never transition directly from OFF to CLOSED_LOOP
 * without going through the intermediate warmup and open-loop phases.
 *
 * The transition matrix encodes all legal (source, target) pairs.
 * Rows = source state, columns = target state.
 */
static bool legal_transition[APC_COMM_COUNT][APC_COMM_COUNT] = {
    /* FROM \ TO: OFF, INIT, WARM, OPEN, CLOSED, OPT, HOLD, ESD */
    [APC_COMM_OFF]                = {0, 1, 0, 0, 0, 0, 0, 1},
    [APC_COMM_INITIALIZE]         = {1, 0, 1, 0, 0, 0, 1, 1},
    [APC_COMM_WARMUP]             = {0, 0, 0, 1, 0, 0, 1, 1},
    [APC_COMM_OPEN_LOOP]          = {0, 0, 0, 0, 1, 0, 1, 1},
    [APC_COMM_CLOSED_LOOP]        = {0, 0, 0, 1, 0, 1, 1, 1},
    [APC_COMM_OPTIMIZATION]       = {0, 0, 0, 0, 1, 0, 1, 1},
    [APC_COMM_HOLD]               = {0, 0, 0, 0, 0, 0, 0, 1},
    [APC_COMM_EMERGENCY_SHUTDOWN] = {1, 0, 0, 0, 0, 0, 0, 0}
};

/* Internal struct for active constraint tracking */
struct apc_con_info { uint32_t idx; int is_mv; double distance; };

/* ==========================================================================
 * L3: Commissioning Initialization and Lifecycle
 * ========================================================================== */

int apc_commissioner_init(ApcCommissioner *comm, const char *name,
                           uint32_t num_mvs, uint32_t num_cvs,
                           uint32_t num_dvs, uint32_t scan_period)
{
    if (!comm || !name) return -1;
    if (num_mvs == 0 || num_cvs == 0) return -1;

    memset(comm, 0, sizeof(ApcCommissioner));
    strncpy(comm->controller_name, name, 63);
    comm->controller_name[63] = '\0';

    comm->state      = APC_COMM_OFF;
    comm->prev_state = APC_COMM_OFF;
    comm->num_mvs    = num_mvs;
    comm->num_cvs    = num_cvs;
    comm->num_dvs    = num_dvs;
    comm->scan_period_sec = scan_period;

    /* Allocate MV arrays */
    comm->mv_current      = (double *)calloc(num_mvs, sizeof(double));
    comm->mv_previous     = (double *)calloc(num_mvs, sizeof(double));
    comm->mv_target       = (double *)calloc(num_mvs, sizeof(double));
    comm->mv_dcs          = (double *)calloc(num_mvs, sizeof(double));
    comm->mv_lower_limit  = (double *)calloc(num_mvs, sizeof(double));
    comm->mv_upper_limit  = (double *)calloc(num_mvs, sizeof(double));
    comm->mv_rate_limit   = (double *)calloc(num_mvs, sizeof(double));

    /* Allocate CV arrays */
    comm->cv_current      = (double *)calloc(num_cvs, sizeof(double));
    comm->cv_predicted    = (double *)calloc(num_cvs, sizeof(double));
    comm->cv_setpoint     = (double *)calloc(num_cvs, sizeof(double));
    comm->cv_lower_limit  = (double *)calloc(num_cvs, sizeof(double));
    comm->cv_upper_limit  = (double *)calloc(num_cvs, sizeof(double));

    /* Check allocations */
    if (!comm->mv_current || !comm->mv_previous || !comm->mv_target ||
        !comm->mv_dcs || !comm->mv_lower_limit || !comm->mv_upper_limit ||
        !comm->mv_rate_limit || !comm->cv_current || !comm->cv_predicted ||
        !comm->cv_setpoint || !comm->cv_lower_limit || !comm->cv_upper_limit) {
        apc_commissioner_free(comm);
        return -1;
    }

    /* Default commissioning parameters */
    comm->cutover_mode      = APC_CUTOVER_BUMPS;
    comm->warmup_samples    = APC_COMM_WARMUP_SAMPLES;
    comm->openloop_samples  = APC_COMM_OPENLOOP_SAMPLES;
    comm->mv_step_limit     = APC_COMM_MAX_MV_STEP_PCT;

    /* Set default limits for MVs */
    for (uint32_t i = 0; i < num_mvs; i++) {
        comm->mv_lower_limit[i] = 0.0;
        comm->mv_upper_limit[i] = 100.0;
        comm->mv_rate_limit[i]  = 5.0;  /* Default: 5% change per scan */
    }

    /* Set default limits for CVs */
    for (uint32_t i = 0; i < num_cvs; i++) {
        comm->cv_lower_limit[i] = 0.0;
        comm->cv_upper_limit[i] = 100.0;
        comm->cv_setpoint[i]    = 50.0;
    }

    comm->operator_approved = false;
    comm->safety_interlock  = true;

    return 0;
}

void apc_commissioner_free(ApcCommissioner *comm)
{
    if (!comm) return;

    free(comm->mv_current);
    free(comm->mv_previous);
    free(comm->mv_target);
    free(comm->mv_dcs);
    free(comm->mv_lower_limit);
    free(comm->mv_upper_limit);
    free(comm->mv_rate_limit);
    free(comm->cv_current);
    free(comm->cv_predicted);
    free(comm->cv_setpoint);
    free(comm->cv_lower_limit);
    free(comm->cv_upper_limit);

    memset(comm, 0, sizeof(ApcCommissioner));
}

int apc_commissioner_transition(ApcCommissioner *comm, ApcCommState new_state)
{
    if (!comm) return -1;
    if (new_state >= APC_COMM_COUNT) return -1;

    /* Check if transition is legal */
    if (!legal_transition[comm->state][new_state]) {
        comm->fault_code = 1000 + (uint32_t)comm->state * 100 + (uint32_t)new_state;
        return -1;
    }

    /* Minimum time in current state.
     * Exempt: transitions FROM OFF (initial state has no minimum time),
     * transitions TO emergency shutdown or OFF (always allowed). */
    if (comm->state != APC_COMM_OFF &&
        new_state != APC_COMM_EMERGENCY_SHUTDOWN &&
        new_state != APC_COMM_OFF) {
        if (comm->sample_count < APC_COMM_MIN_STATE_SAMPLES) {
            return -1;  /* Too soon to transition */
        }
    }

    /* Entry actions for new state */
    switch (new_state) {
    case APC_COMM_INITIALIZE:
        comm->model_valid = false;
        comm->operator_approved = false;
        break;
    case APC_COMM_WARMUP:
        /* Reset sample counter for warmup period */
        comm->sample_count = 0;
        break;
    case APC_COMM_OPEN_LOOP:
        /* Capture current DCS values for bumpless tracking */
        apc_bumpless_capture(comm);
        comm->sample_count = 0;
        break;
    case APC_COMM_CLOSED_LOOP:
        /* Verify model validity and operator approval */
        if (!comm->model_valid || !comm->operator_approved) {
            return -1;
        }
        comm->sample_count = 0;
        break;
    case APC_COMM_HOLD:
        /* Freeze current MV values */
        memcpy(comm->mv_target, comm->mv_dcs, comm->num_mvs * sizeof(double));
        break;
    case APC_COMM_EMERGENCY_SHUTDOWN:
        /* Immediate: zero out targets, disengage */
        memset(comm->mv_target, 0, comm->num_mvs * sizeof(double));
        comm->safety_interlock = false;
        break;
    default:
        break;
    }

    comm->prev_state = comm->state;
    comm->state = new_state;
    comm->sample_count = 0;

    return 0;
}

int apc_commissioner_execute(ApcCommissioner *comm)
{
    if (!comm) return -1;

    comm->sample_count++;

    switch (comm->state) {
    case APC_COMM_OFF:
    case APC_COMM_INITIALIZE:
        /* No action in these states */
        break;

    case APC_COMM_WARMUP:
        /* Accumulate stable data for bias estimation.
         * In a real implementation, this would read from DCS and
         * accumulate statistics. Here we update the EWMA bias. */
        {
            double lambda = 0.1;
            for (uint32_t i = 0; i < comm->num_cvs; i++) {
                /* Bias = filtered difference between actual and initial prediction */
                double err = comm->cv_current[i] - comm->cv_predicted[i];
                /* Store bias in cv_predicted temporarily (reused for open-loop) */
                comm->cv_predicted[i] = lambda * err
                    + (1.0 - lambda) * comm->cv_predicted[i];
            }
        }
        /* Auto-advance to open-loop after warmup period */
        if (comm->sample_count >= comm->warmup_samples) {
            apc_commissioner_transition(comm, APC_COMM_OPEN_LOOP);
        }
        break;

    case APC_COMM_OPEN_LOOP:
        /* Compute predictions and compare with actual CVs.
         * Check if safe for closed-loop transition. */
        if (comm->sample_count >= comm->openloop_samples) {
            if (apc_ready_for_closed_loop(comm)) {
                apc_commissioner_transition(comm, APC_COMM_CLOSED_LOOP);
            }
        }
        break;

    case APC_COMM_CLOSED_LOOP:
        /* Full closed-loop control:
         * 1. Read current MVs from DCS (mv_dcs populated externally)
         * 2. Apply rate limiting
         * 3. Write APC targets to DCS
         */
        apc_mv_rate_limit_check(comm);
        /* Track MVs for next cycle */
        memcpy(comm->mv_previous, comm->mv_current, comm->num_mvs * sizeof(double));
        break;

    case APC_COMM_OPTIMIZATION:
        /* Optimization layer active — same as closed-loop but with
         * LP/QP steering for target optimization. */
        apc_mv_rate_limit_check(comm);
        memcpy(comm->mv_previous, comm->mv_current, comm->num_mvs * sizeof(double));
        break;

    case APC_COMM_HOLD:
        /* Frozen — maintain current MV values, no writes */
        break;

    case APC_COMM_EMERGENCY_SHUTDOWN:
        /* Safety — all MVs at safe values */
        break;

    default:
        break;
    }

    return 0;
}

const char *apc_comm_state_name(ApcCommState state)
{
    static const char *names[] = {
        "OFF", "INITIALIZE", "WARMUP", "OPEN_LOOP",
        "CLOSED_LOOP", "OPTIMIZATION", "HOLD", "EMERGENCY_SHUTDOWN"
    };
    if (state < APC_COMM_COUNT) return names[state];
    return "UNKNOWN";
}

/* ==========================================================================
 * L2: Bumpless Transfer
 * ========================================================================== */

int apc_bumpless_capture(ApcCommissioner *comm)
{
    if (!comm) return -1;

    /* Set APC targets equal to current DCS values */
    memcpy(comm->mv_target, comm->mv_dcs, comm->num_mvs * sizeof(double));
    memcpy(comm->mv_previous, comm->mv_dcs, comm->num_mvs * sizeof(double));
    comm->mv_bumpless_ready = true;

    return 0;
}

int apc_mv_rate_limit_check(ApcCommissioner *comm)
{
    if (!comm) return -1;

    int rate_limited = 0;
    for (uint32_t i = 0; i < comm->num_mvs; i++) {
        double max_delta = comm->mv_rate_limit[i];
        double desired_delta = comm->mv_target[i] - comm->mv_previous[i];

        if (fabs(desired_delta) > max_delta && max_delta > 0.0) {
            /* Clip to rate limit */
            double clipped = (desired_delta > 0.0) ? max_delta : -max_delta;
            comm->mv_target[i] = comm->mv_previous[i] + clipped;
            rate_limited++;
        }

        /* Hard clamp to MV range */
        if (comm->mv_target[i] < comm->mv_lower_limit[i]) {
            comm->mv_target[i] = comm->mv_lower_limit[i];
        }
        if (comm->mv_target[i] > comm->mv_upper_limit[i]) {
            comm->mv_target[i] = comm->mv_upper_limit[i];
        }
    }

    return rate_limited;
}

int apc_mv_ramp(ApcCommissioner *comm, const double *mv_final,
                 uint32_t ramp_scans)
{
    if (!comm || !mv_final) return -1;
    if (ramp_scans == 0) return -1;

    double fraction = (double)(comm->sample_count + 1) / (double)ramp_scans;
    if (fraction > 1.0) fraction = 1.0;

    for (uint32_t i = 0; i < comm->num_mvs; i++) {
        comm->mv_target[i] = comm->mv_dcs[i]
            + fraction * (mv_final[i] - comm->mv_dcs[i]);
    }

    return 0;
}

/* ==========================================================================
 * L5: Constraint Management
 * ========================================================================== */

int apc_constraint_check(const ApcCommissioner *comm,
                          double *cv_violations, double *mv_violations)
{
    if (!comm) return -1;

    int violation_count = 0;

    /* Check CV constraints */
    if (cv_violations) {
        for (uint32_t i = 0; i < comm->num_cvs; i++) {
            if (comm->cv_current[i] < comm->cv_lower_limit[i]) {
                cv_violations[i] = comm->cv_current[i] - comm->cv_lower_limit[i];
                violation_count++;
            } else if (comm->cv_current[i] > comm->cv_upper_limit[i]) {
                cv_violations[i] = comm->cv_current[i] - comm->cv_upper_limit[i];
                violation_count++;
            } else {
                cv_violations[i] = 0.0;
            }
        }
    }

    /* Check MV constraints */
    if (mv_violations) {
        for (uint32_t i = 0; i < comm->num_mvs; i++) {
            if (comm->mv_current[i] < comm->mv_lower_limit[i]) {
                mv_violations[i] = comm->mv_current[i] - comm->mv_lower_limit[i];
                violation_count++;
            } else if (comm->mv_current[i] > comm->mv_upper_limit[i]) {
                mv_violations[i] = comm->mv_current[i] - comm->mv_upper_limit[i];
                violation_count++;
            } else {
                mv_violations[i] = 0.0;
            }
        }
    }

    return violation_count;
}

/**
 * Compare function for sorting constraint indices by priority.
 * Simple insertion-based priority sort (small N, expect ≤20 constraints).
 */
int apc_active_constraints(ApcCommissioner *comm,
                            uint32_t *active_indices, uint32_t max_count)
{
    if (!comm || !active_indices) return -1;

    uint32_t count = 0;

    /* Check all CV and MV constraints */
    struct apc_con_info constraints[40];
    uint32_t n_con = 0;

    for (uint32_t i = 0; i < comm->num_cvs && n_con < 40; i++) {
        double d_upper = comm->cv_upper_limit[i] - comm->cv_current[i];
        double d_lower = comm->cv_current[i] - comm->cv_lower_limit[i];
        double min_dist = (d_upper < d_lower) ? d_upper : d_lower;
        if (min_dist < comm->cv_upper_limit[i] * 0.10) {  /* Within 10% of limit */
            constraints[n_con].idx = i;
            constraints[n_con].is_mv = 0;
            constraints[n_con].distance = min_dist;
            n_con++;
        }
    }

    for (uint32_t i = 0; i < comm->num_mvs && n_con < 40; i++) {
        double d_upper = comm->mv_upper_limit[i] - comm->mv_current[i];
        double d_lower = comm->mv_current[i] - comm->mv_lower_limit[i];
        double min_dist = (d_upper < d_lower) ? d_upper : d_lower;
        if (min_dist < comm->mv_upper_limit[i] * 0.05) {  /* Within 5% of limit */
            constraints[n_con].idx = i;
            constraints[n_con].is_mv = 1;
            constraints[n_con].distance = min_dist;
            n_con++;
        }
    }

    /* Sort by distance (closest to constraint = highest priority) */
    for (uint32_t i = 1; i < n_con; i++) {
        for (uint32_t j = i; j > 0; j--) {
            if (constraints[j].distance < constraints[j-1].distance) {
                /* Swap using temporary struct */
                struct apc_con_info tmp;
                tmp = constraints[j];
                constraints[j] = constraints[j-1];
                constraints[j-1] = tmp;
            }
        }
    }

    /* Return indices */
    count = (n_con < max_count) ? n_con : max_count;
    for (uint32_t i = 0; i < count; i++) {
        /* Encode: bit 0 = is_mv flag */
        active_indices[i] = (constraints[i].idx << 1) | (uint32_t)constraints[i].is_mv;
    }

    return (int)count;
}

/* ==========================================================================
 * L6: Canonical — Bias Estimation and Safety Checks
 * ========================================================================== */

int apc_bias_estimate(ApcCommissioner *comm, double lambda, double *bias)
{
    if (!comm || !bias) return -1;
    if (lambda < 0.0 || lambda > 1.0) return -1;

    for (uint32_t i = 0; i < comm->num_cvs; i++) {
        double prediction_error = comm->cv_current[i] - comm->cv_predicted[i];
        /* bias[k] = λ·error + (1-λ)·bias[k-1] */
        bias[i] = lambda * prediction_error + (1.0 - lambda) * bias[i];
    }

    return 0;
}

bool apc_ready_for_closed_loop(const ApcCommissioner *comm)
{
    if (!comm) return false;

    /* Safety interlock must be satisfied */
    if (!comm->safety_interlock) return false;

    /* Operator must approve */
    if (!comm->operator_approved) return false;

    /* Model must be validated */
    if (!comm->model_valid) return false;

    /* All CVs must be within operating limits */
    for (uint32_t i = 0; i < comm->num_cvs; i++) {
        if (comm->cv_current[i] < comm->cv_lower_limit[i] ||
            comm->cv_current[i] > comm->cv_upper_limit[i]) {
            return false;
        }
    }

    /* Prediction error check for each CV */
    for (uint32_t i = 0; i < comm->num_cvs; i++) {
        double cv_range = comm->cv_upper_limit[i] - comm->cv_lower_limit[i];
        if (cv_range > 1e-10) {
            double pred_err_pct = fabs(comm->cv_current[i] - comm->cv_predicted[i])
                                  / cv_range * 100.0;
            if (pred_err_pct > APC_COMM_CV_PRED_ERR_PCT) {
                return false;
            }
        }
    }

    /* Minimum open-loop observation complete */
    if (comm->sample_count < comm->openloop_samples) return false;

    /* Minimum scans in current state */
    if (comm->sample_count < APC_COMM_MIN_STATE_SAMPLES) return false;

    return true;
}

int apc_controller_utilization(const ApcCommissioner *comm,
                                double total_hours,
                                double closed_loop_hours,
                                double *utilization)
{
    if (!comm || !utilization) return -1;
    if (total_hours <= 0.0) return -1;

    *utilization = closed_loop_hours / total_hours;
    return 0;
}
