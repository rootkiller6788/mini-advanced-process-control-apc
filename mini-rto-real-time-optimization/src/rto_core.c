/**
 * @file rto_core.c
 * @brief Implementation of RTO Core: state machine, KKT verification, configuration.
 *
 * Real-Time Optimization core functions including the RTO lifecycle state
 * machine, KKT condition verification, and configuration management.
 *
 * Knowledge Coverage:
 *   L1-L4: See rto_core.h for full knowledge-level mapping
 */

#include "rto_core.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * L4: KKT Condition Verification
 * ========================================================================== */

double rto_kkt_stationarity(
    const double *grad_obj,
    const double *jacobian_eq,
    const double *jacobian_ineq,
    const double *lambda_eq,
    const double *lambda_ineq,
    int n_vars, int n_eq, int n_ineq)
{
    double norm_sq = 0.0;
    int i, j;

    if (!grad_obj || n_vars <= 0) return 0.0;

    /* Compute ∇L = ∇f + Σ λ_eq_i · ∇h_i + Σ λ_ineq_j · ∇g_j */
    for (i = 0; i < n_vars; i++) {
        double stationarity_i = grad_obj[i];

        /* Add equality constraint contributions: Σ λ_eq_j · ∇h_j[i] */
        for (j = 0; j < n_eq; j++) {
            if (jacobian_eq && lambda_eq) {
                stationarity_i += lambda_eq[j] * jacobian_eq[j * n_vars + i];
            }
        }

        /* Add inequality constraint contributions: Σ λ_ineq_k · ∇g_k[i] */
        for (j = 0; j < n_ineq; j++) {
            if (jacobian_ineq && lambda_ineq) {
                stationarity_i += lambda_ineq[j] * jacobian_ineq[j * n_vars + i];
            }
        }

        norm_sq += stationarity_i * stationarity_i;
    }

    return sqrt(norm_sq);
}

double rto_kkt_complementarity(
    const double *constraint_values,
    const double *multipliers,
    int n_ineq)
{
    double max_complementarity = 0.0;
    int i;

    if (!constraint_values || !multipliers || n_ineq <= 0) return 0.0;

    for (i = 0; i < n_ineq; i++) {
        /* Complementary slackness: λ_i · g_i(x*) = 0
         * For g_i(x) ≤ 0 form: λ_i ≥ 0, λ_i · g_i = 0 */
        double complementarity = fabs(multipliers[i] * constraint_values[i]);
        if (complementarity > max_complementarity) {
            max_complementarity = complementarity;
        }
    }

    return max_complementarity;
}

RtoKKTResidual rto_kkt_full_residual(
    const double *grad_obj,
    const double *jacobian_eq,
    const double *jacobian_ineq,
    const double *eq_values,
    const double *ineq_values,
    const double *lambda_eq,
    const double *lambda_ineq,
    int n_vars, int n_eq, int n_ineq)
{
    RtoKKTResidual res;
    double max_primal = 0.0;
    double max_dual = 0.0;
    int i;

    memset(&res, 0, sizeof(res));

    /* Stationarity */
    res.stationarity_residual = rto_kkt_stationarity(
        grad_obj, jacobian_eq, jacobian_ineq,
        lambda_eq, lambda_ineq, n_vars, n_eq, n_ineq);

    /* Primal feasibility: max violation of equality and inequality constraints */
    for (i = 0; i < n_eq; i++) {
        if (eq_values) {
            double violation = fabs(eq_values[i]);
            if (violation > max_primal) max_primal = violation;
        }
    }
    for (i = 0; i < n_ineq; i++) {
        if (ineq_values) {
            /* For inequality g(x) ≤ 0: violation = max(0, g(x)) */
            double violation = ineq_values[i] > 0.0 ? ineq_values[i] : 0.0;
            if (violation > max_primal) max_primal = violation;
        }
    }
    res.feasibility_primal = max_primal;

    /* Dual feasibility: all inequality multipliers must be ≥ 0 */
    for (i = 0; i < n_ineq; i++) {
        if (lambda_ineq) {
            double violation = lambda_ineq[i] < 0.0 ? -lambda_ineq[i] : 0.0;
            if (violation > max_dual) max_dual = violation;
        }
    }
    res.feasibility_dual = max_dual;

    /* Complementarity */
    res.complementarity_residual = rto_kkt_complementarity(
        ineq_values, lambda_ineq, n_ineq);

    /* Total optimality gap = max of all four components */
    res.total_optimality_gap = res.stationarity_residual;
    if (res.feasibility_primal > res.total_optimality_gap)
        res.total_optimality_gap = res.feasibility_primal;
    if (res.feasibility_dual > res.total_optimality_gap)
        res.total_optimality_gap = res.feasibility_dual;
    if (res.complementarity_residual > res.total_optimality_gap)
        res.total_optimality_gap = res.complementarity_residual;

    return res;
}

int rto_kkt_converged(const RtoKKTResidual *res, double tol)
{
    if (!res) return 0;
    return (res->stationarity_residual <= tol &&
            res->feasibility_primal <= tol &&
            res->feasibility_dual <= tol &&
            res->complementarity_residual <= tol);
}

/* ==========================================================================
 * L2: State Machine
 * ========================================================================== */

int rto_state_transition_valid(RtoState from, RtoState to)
{
    /* Valid transitions per RTO lifecycle state machine */
    switch (from) {
    case RTO_STATE_IDLE:
        return (to == RTO_STATE_SS_DETECTION ||
                to == RTO_STATE_FAULT ||
                to == RTO_STATE_HOLD);

    case RTO_STATE_SS_DETECTION:
        return (to == RTO_STATE_IDLE ||
                to == RTO_STATE_DATA_RECONCILIATION ||
                to == RTO_STATE_FAULT);

    case RTO_STATE_DATA_RECONCILIATION:
        return (to == RTO_STATE_PARAMETER_ESTIMATION ||
                to == RTO_STATE_FAULT ||
                to == RTO_STATE_IDLE);

    case RTO_STATE_PARAMETER_ESTIMATION:
        return (to == RTO_STATE_OPTIMIZATION ||
                to == RTO_STATE_FAULT ||
                to == RTO_STATE_IDLE);

    case RTO_STATE_OPTIMIZATION:
        return (to == RTO_STATE_RESULT_VALIDATION ||
                to == RTO_STATE_FAULT ||
                to == RTO_STATE_IDLE);

    case RTO_STATE_RESULT_VALIDATION:
        return (to == RTO_STATE_DEPLOYMENT ||
                to == RTO_STATE_IDLE ||
                to == RTO_STATE_FAULT);

    case RTO_STATE_DEPLOYMENT:
        return (to == RTO_STATE_MONITORING ||
                to == RTO_STATE_FAULT);

    case RTO_STATE_MONITORING:
        return (to == RTO_STATE_IDLE ||
                to == RTO_STATE_SS_DETECTION ||
                to == RTO_STATE_FAULT);

    case RTO_STATE_FAULT:
        return (to == RTO_STATE_IDLE ||
                to == RTO_STATE_HOLD);

    case RTO_STATE_HOLD:
        return (to == RTO_STATE_IDLE ||
                to == RTO_STATE_FAULT);

    default:
        return 0;
    }
}

const char *rto_state_name(RtoState state)
{
    switch (state) {
    case RTO_STATE_IDLE:                  return "IDLE";
    case RTO_STATE_SS_DETECTION:          return "STEADY_STATE_DETECTION";
    case RTO_STATE_DATA_RECONCILIATION:   return "DATA_RECONCILIATION";
    case RTO_STATE_PARAMETER_ESTIMATION:  return "PARAMETER_ESTIMATION";
    case RTO_STATE_OPTIMIZATION:          return "OPTIMIZATION";
    case RTO_STATE_RESULT_VALIDATION:     return "RESULT_VALIDATION";
    case RTO_STATE_DEPLOYMENT:            return "DEPLOYMENT";
    case RTO_STATE_MONITORING:            return "MONITORING";
    case RTO_STATE_FAULT:                 return "FAULT";
    case RTO_STATE_HOLD:                  return "HOLD";
    default:                              return "UNKNOWN";
    }
}

const char *rto_solution_status_name(RtoSolutionStatus status)
{
    switch (status) {
    case RTO_SOL_OPTIMAL:         return "OPTIMAL";
    case RTO_SOL_FEASIBLE:        return "FEASIBLE";
    case RTO_SOL_INFEASIBLE:      return "INFEASIBLE";
    case RTO_SOL_UNBOUNDED:       return "UNBOUNDED";
    case RTO_SOL_MAX_ITER:        return "MAX_ITERATIONS";
    case RTO_SOL_NUMERICAL_ERROR: return "NUMERICAL_ERROR";
    case RTO_SOL_NOT_SOLVED:      return "NOT_SOLVED";
    case RTO_SOL_LOCAL_OPTIMAL:   return "LOCAL_OPTIMAL";
    case RTO_SOL_GLOBAL_OPTIMAL:  return "GLOBAL_OPTIMAL";
    default:                      return "UNKNOWN";
    }
}

int rto_degrees_of_freedom(int n_mvs, int n_active_eq_constraints)
{
    int dof = n_mvs - n_active_eq_constraints;
    return (dof > 0) ? dof : 0;
}

/* ==========================================================================
 * Configuration and Initialization
 * ========================================================================== */

void rto_config_init(RtoConfig *cfg)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->execution_period          = 1.0;   /* hourly RTO cycle */
    cfg->ss_detection_window      = 2.0;   /* 2 hours of data */
    cfg->ss_confidence_threshold  = 0.95;
    cfg->ss_f_test_alpha          = 0.05;
    cfg->ss_t_test_alpha          = 0.05;
    cfg->max_ss_samples           = 120;   /* 1 sample/min × 2 hours */
    cfg->max_optimization_iter    = 100;
    cfg->opt_tolerance            = 1e-6;
    cfg->constraint_tolerance     = 1e-6;
    cfg->min_improvement          = 1e-4;  /* 0.01% improvement threshold */
    cfg->max_setpoint_change      = 0.10;  /* 10% max change per cycle */
    cfg->result_filter_gain       = 0.3;
    cfg->deploy_mode              = RTO_DEPLOY_RAMPED;
    cfg->enable_modifier_adaptation = 1;
    cfg->enable_data_reconciliation = 1;
    cfg->enable_result_validation   = 1;
}

void rto_results_init(RtoResults *res, int num_mvs, int num_cvs)
{
    if (!res) return;
    memset(res, 0, sizeof(*res));
    res->status = RTO_SOL_NOT_SOLVED;
    res->num_mvs = num_mvs;
    res->num_cvs = num_cvs;

    if (num_mvs > 0) {
        res->optimal_mvs = (double *)calloc((size_t)num_mvs, sizeof(double));
        res->shadow_prices = (double *)calloc((size_t)num_mvs, sizeof(double));
    }
    if (num_cvs > 0) {
        res->optimal_cvs = (double *)calloc((size_t)num_cvs, sizeof(double));
    }
}

void rto_results_free(RtoResults *res)
{
    if (!res) return;
    free(res->optimal_mvs);
    free(res->optimal_cvs);
    free(res->shadow_prices);
    res->optimal_mvs = NULL;
    res->optimal_cvs = NULL;
    res->shadow_prices = NULL;
}

void rto_mpc_interface_init(RtoMpcInterface *iface, int num_mvs, int num_cvs)
{
    if (!iface) return;
    memset(iface, 0, sizeof(*iface));
    iface->num_mvs = num_mvs;
    iface->num_cvs = num_cvs;
    iface->valid = 0;

    if (num_mvs > 0) {
        iface->mv_targets = (double *)calloc((size_t)num_mvs, sizeof(double));
        iface->mv_lower_limits = (double *)calloc((size_t)num_mvs, sizeof(double));
        iface->mv_upper_limits = (double *)calloc((size_t)num_mvs, sizeof(double));
        iface->lp_optimum_costs = (double *)calloc((size_t)num_mvs, sizeof(double));
    }
    if (num_cvs > 0) {
        iface->cv_targets = (double *)calloc((size_t)num_cvs, sizeof(double));
        iface->cv_lower_limits = (double *)calloc((size_t)num_cvs, sizeof(double));
        iface->cv_upper_limits = (double *)calloc((size_t)num_cvs, sizeof(double));
    }
}

int rto_config_validate(const RtoConfig *cfg, char *err_msg, size_t err_msg_len)
{
    if (!cfg || !err_msg) return -1;

    if (cfg->execution_period <= 0.0) {
        snprintf(err_msg, err_msg_len,
                 "execution_period must be positive, got %.3f",
                 cfg->execution_period);
        return -1;
    }
    if (cfg->ss_detection_window <= 0.0) {
        snprintf(err_msg, err_msg_len,
                 "ss_detection_window must be positive");
        return -1;
    }
    if (cfg->ss_confidence_threshold < 0.0 || cfg->ss_confidence_threshold > 1.0) {
        snprintf(err_msg, err_msg_len,
                 "ss_confidence_threshold must be in [0,1], got %.3f",
                 cfg->ss_confidence_threshold);
        return -1;
    }
    if (cfg->max_optimization_iter <= 0) {
        snprintf(err_msg, err_msg_len,
                 "max_optimization_iter must be positive, got %d",
                 cfg->max_optimization_iter);
        return -1;
    }
    if (cfg->opt_tolerance <= 0.0) {
        snprintf(err_msg, err_msg_len,
                 "opt_tolerance must be positive, got %.3e",
                 cfg->opt_tolerance);
        return -1;
    }
    if (cfg->max_setpoint_change <= 0.0 || cfg->max_setpoint_change > 1.0) {
        snprintf(err_msg, err_msg_len,
                 "max_setpoint_change must be in (0,1], got %.3f",
                 cfg->max_setpoint_change);
        return -1;
    }
    return 0;
}
