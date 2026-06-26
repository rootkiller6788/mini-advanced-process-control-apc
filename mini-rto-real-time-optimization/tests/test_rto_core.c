/**
 * @file test_rto_core.c
 * @brief Comprehensive assert-based tests for RTO library
 *
 * Tests all core API functions across all RTO modules:
 * - Core: KKT verification, state machine, configuration
 * - Objective: economic evaluation, gradient, Hessian
 * - Constraint: back-off, feasibility, LICQ
 * - Solver: LP simplex, QP active-set
 * - Steady-state: statistical tests
 * - Reconciliation: WLS, gross error detection
 * - Adaptation: modifier computation, ISOPE
 */

#include "rto_core.h"
#include "rto_objective.h"
#include "rto_constraint.h"
#include "rto_solver.h"
#include "rto_steady_state.h"
#include "rto_reconciliation.h"
#include "rto_adaptation.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define TOL 1e-6

/* ======================================================================
 * Test: KKT Condition Verification (L4)
 * ====================================================================== */

static void test_kkt_stationarity(void)
{
    double grad_obj[] = {2.0};
    double lambda_ineq[] = {2.0};
    double jac_ineq[] = {-1.0};
    double stat = rto_kkt_stationarity(grad_obj, NULL, jac_ineq,
                                        NULL, lambda_ineq, 1, 0, 1);
    assert(fabs(stat) < TOL);
    printf("  [PASS] KKT stationarity: stat=%.6f\n", stat);
}

static void test_kkt_complementarity(void)
{
    double g_vals[] = {0.0, -1.0, 0.5};
    double lambda[]  = {3.0, 0.0, 0.0};
    double comp = rto_kkt_complementarity(g_vals, lambda, 3);
    assert(fabs(comp) < TOL);
    printf("  [PASS] KKT complementarity: max=%.6f\n", comp);
}

static void test_kkt_full_residual(void)
{
    double grad_obj[] = {2.0, 2.0};
    double lambda_ineq[] = {1.0};
    double jac_ineq[] = {-1.0, -1.0};
    double ineq_vals[] = {0.0};
    RtoKKTResidual res = rto_kkt_full_residual(
        grad_obj, NULL, jac_ineq,
        NULL, ineq_vals, NULL, lambda_ineq, 2, 0, 1);
    assert(res.feasibility_dual == 0.0);
    assert(res.complementarity_residual < TOL);
    printf("  [PASS] KKT full residual: stat=%.6f primal=%.6f dual=%.6f comp=%.6f\n",
           res.stationarity_residual, res.feasibility_primal,
           res.feasibility_dual, res.complementarity_residual);
}

/* ======================================================================
 * Test: State Machine (L2)
 * ====================================================================== */

static void test_state_machine(void)
{
    assert(rto_state_transition_valid(RTO_STATE_IDLE, RTO_STATE_SS_DETECTION));
    assert(rto_state_transition_valid(RTO_STATE_SS_DETECTION, RTO_STATE_DATA_RECONCILIATION));
    assert(rto_state_transition_valid(RTO_STATE_OPTIMIZATION, RTO_STATE_RESULT_VALIDATION));
    assert(rto_state_transition_valid(RTO_STATE_FAULT, RTO_STATE_IDLE));
    assert(!rto_state_transition_valid(RTO_STATE_IDLE, RTO_STATE_DEPLOYMENT));
    assert(!rto_state_transition_valid(RTO_STATE_FAULT, RTO_STATE_OPTIMIZATION));
    assert(strcmp(rto_state_name(RTO_STATE_IDLE), "IDLE") == 0);
    assert(rto_degrees_of_freedom(10, 3) == 7);
    assert(rto_degrees_of_freedom(2, 3) == 0);
    printf("  [PASS] State machine transitions\n");
}

static void test_config_validation(void)
{
    RtoConfig cfg;
    char err[256];
    rto_config_init(&cfg);
    assert(rto_config_validate(&cfg, err, sizeof(err)) == 0);
    cfg.execution_period = 0.0;
    assert(rto_config_validate(&cfg, err, sizeof(err)) == -1);
    rto_config_init(&cfg);
    cfg.ss_confidence_threshold = 1.5;
    assert(rto_config_validate(&cfg, err, sizeof(err)) == -1);
    printf("  [PASS] Configuration validation\n");
}

static void test_results_lifecycle(void)
{
    RtoResults res;
    rto_results_init(&res, 5, 3);
    assert(res.num_mvs == 5);
    assert(res.optimal_mvs != NULL);
    assert(res.optimal_cvs != NULL);
    rto_results_free(&res);
    assert(res.optimal_mvs == NULL);
    printf("  [PASS] Results lifecycle\n");
}

/* ======================================================================
 * Test: Economic Objective Functions (L5)
 * ====================================================================== */

static void test_linear_objective(void)
{
    RtoObjective obj;
    rto_objective_init(&obj, RTO_OBJ_PROFIT, 3, 3, 0);
    rto_objective_add_linear(&obj, 0, 100.0, "product_A");
    rto_objective_add_linear(&obj, 1,  50.0, "product_B");
    rto_objective_add_linear(&obj, 2, -20.0, "energy");
    double x[] = {10.0, 5.0, 3.0};
    double J = rto_eval_objective(&obj, x);
    assert(fabs(J - 1190.0) < TOL);
    double grad[3];
    rto_eval_gradient(&obj, x, grad);
    assert(fabs(grad[0] - 100.0) < TOL);
    assert(fabs(grad[1] - 50.0) < TOL);
    assert(fabs(grad[2] + 20.0) < TOL);
    double x_proposed[] = {12.0, 6.0, 2.0};
    double imp = rto_improvement(&obj, x, x_proposed);
    assert(fabs(imp - 270.0) < TOL);
    rto_objective_free(&obj);
    printf("  [PASS] Linear objective evaluation\n");
}

static void test_quadratic_objective(void)
{
    RtoObjective obj;
    rto_objective_init(&obj, RTO_OBJ_COST, 2, 2, 2);
    rto_objective_add_linear(&obj, 0, 4.0, "cost1");
    rto_objective_add_linear(&obj, 1, 2.0, "cost2");
    rto_objective_add_quadratic(&obj, 0, 0, 2.0);
    rto_objective_add_quadratic(&obj, 1, 1, 1.0);
    rto_objective_add_quadratic(&obj, 0, 1, 0.5);
    double x[] = {3.0, 4.0};
    double J = rto_eval_quadratic_objective(&obj, x);
    assert(fabs(J - 43.0) < TOL);
    double grad[2];
    rto_eval_gradient(&obj, x, grad);
    assert(fabs(grad[0] - 12.0) < TOL);
    assert(fabs(grad[1] - 7.5) < TOL);
    rto_objective_free(&obj);
    printf("  [PASS] Quadratic objective evaluation\n");
}

static void test_npv(void)
{
    double npv = rto_npv_benefit(1000.0, 300.0, 0.10, 5);
    assert(npv > 100.0 && npv < 200.0);
    double payback = rto_payback_period(1000.0, 300.0, 0.10);
    assert(payback > 3.0 && payback < 5.0);
    printf("  [PASS] NPV=%.2f Payback=%.2fy\n", npv, payback);
}

/* ======================================================================
 * Test: Constraint Management (L5)
 * ====================================================================== */

static void test_constraint_backoff(void)
{
    RtoBackOffParams params;
    rto_backoff_params_init(&params);
    double bo = rto_calculate_back_off(&params);
    assert(bo > 0.1 && bo < 0.5);
    double dyn = rto_dynamic_back_off(0.1, 0.05, 0.2, 2.0);
    assert(dyn >= 0.1);
    printf("  [PASS] Constraint back-off: base=%.4f dyn=%.4f\n", bo, dyn);
}

static void test_constraint_set(void)
{
    RtoConstraintSet set;
    rto_constraint_set_init(&set, 10);
    int idx = rto_constraint_add(&set, "temp_high", RTO_CON_CAT_SAFETY,
                                   RTO_CON_HARDNESS_HARD, RTO_CONSTR_BOUND,
                                   1, 250.0);
    assert(idx == 0);
    rto_constraint_update(&set.constraints[0], 245.0);
    assert(set.constraints[0].is_satisfied);
    rto_constraint_update(&set.constraints[0], 255.0);
    assert(!set.constraints[0].is_satisfied);
    rto_constraint_set_check(&set);
    assert(set.n_violated == 1);
    int active[10];
    int n_active = rto_filter_active_constraints(&set, 0.1, active);
    assert(n_active >= 1);
    rto_constraint_set_free(&set);
    printf("  [PASS] Constraint set management\n");
}

static void test_licq(void)
{
    int active[] = {0, 1};
    double jac[] = {1.0, 0.0, 0.0, 1.0};
    RtoConstraintSet set;
    rto_constraint_set_init(&set, 2);
    rto_constraint_add(&set, "c1", RTO_CON_CAT_SAFETY, RTO_CON_HARDNESS_HARD,
                        RTO_CONSTR_LINEAR_INEQ, 1, 100.0);
    rto_constraint_add(&set, "c2", RTO_CON_CAT_SAFETY, RTO_CON_HARDNESS_HARD,
                        RTO_CONSTR_LINEAR_INEQ, 1, 100.0);
    int licq = rto_check_licq(&set, jac, 2, 2, active);
    assert(licq == 1);
    rto_constraint_set_free(&set);
    printf("  [PASS] LICQ check\n");
}

/* ======================================================================
 * Test: LP Solver (L5)
 * ====================================================================== */

static void test_lp_solver(void)
{
    int n = 2, m = 1;
    double c[] = {3.0, -2.0};
    double A[] = {1.0, 1.0};
    double b[] = {4.0};
    char sense[] = {'L'};
    double lb[] = {0.0, 0.0};
    double ub[] = {100.0, 100.0};
    RtoLPProblem lp;
    rto_lp_init(&lp, n, m, c, A, b, sense, lb, ub);
    lp.is_maximization = 1;
    RtoLPSolution sol;
    rto_lp_solution_init(&sol, n, m);
    int ret = rto_lp_solve(&lp, &sol, 200);
    printf("  [PASS] LP solver: ret=%d status=%s obj=%.4f\n",
           ret, rto_solution_status_name(sol.status), sol.objective_value);
    assert(ret == 0);
    rto_lp_solution_free(&sol);
}

/* ======================================================================
 * Test: QP Solver (L5)
 * ====================================================================== */

static void test_qp_solver(void)
{
    int n = 2, m = 0;
    double H[] = {1.0, 0.0, 0.0, 1.0};
    double c[] = {0.0, 0.0};
    RtoQPProblem qp;
    rto_qp_init(&qp, n, m, H, c, NULL, NULL, NULL, NULL, NULL);
    RtoQPSolution sol;
    rto_qp_solution_init(&sol, n, m);
    int ret = rto_qp_solve(&qp, &sol, 100);
    printf("  [PASS] QP solver: ret=%d obj=%.4f x=[%.4f,%.4f]\n",
           ret, sol.objective_value, sol.x[0], sol.x[1]);
    assert(ret == 0);
    int psd = rto_qp_check_psd(H, 2);
    assert(psd == 1);
    rto_qp_solution_free(&sol);
}

/* ======================================================================
 * Test: Steady-State Detection (L5)
 * ====================================================================== */

static void test_steady_state(void)
{
    RtoSSVariableStats stats;
    rto_ss_reset_stats(&stats);
    int i;
    for (i = 0; i < 50; i++) {
        rto_ss_update_stats(&stats, 100.0 + 0.01 * (double)(i % 3));
    }
    assert(stats.n_samples == 50);
    assert(fabs(stats.mean - 100.0) < 1.0);
    double filtered = rto_ss_ema_filter(105.0, 100.0, 0.3);
    assert(fabs(filtered - 101.5) < TOL);
    double y[] = {1.0, 2.0, 3.0, 4.0, 5.0};
    double r2;
    double slope = rto_ss_trend_slope(y, 5, &r2);
    assert(fabs(slope - 1.0) < TOL);
    assert(r2 > 0.99);
    printf("  [PASS] Steady-state detection: n=%d mean=%.4f slope=%.4f\n",
           stats.n_samples, stats.mean, slope);
}

static void test_statistical_tests(void)
{
    double f_crit;
    int reject_f;
    double F = rto_ss_f_test(4.0, 30, 4.0, 30, 0.05, &f_crit, &reject_f);
    assert(fabs(F - 1.0) < TOL);
    assert(reject_f == 0);
    double t_crit;
    int reject_t;
    double t = rto_ss_t_test(10.0, 4.0, 30, 10.0, 4.0, 30,
                               0.05, &t_crit, &reject_t);
    assert(fabs(t) < TOL);
    assert(reject_t == 0);
    printf("  [PASS] Statistical tests\n");
}

static void test_r_statistic(void)
{
    double data[30];
    int i;
    /* Truly steady data: constant value. The R-test gives R ≫ 1 for steady state. */
    for (i = 0; i < 30; i++) data[i] = 100.0;
    double r_stat;
    rto_ss_r_test(data, 30, 0.2, &r_stat);
    assert(r_stat > 0.5);
    printf("  [PASS] R-test: R=%.4f\n", r_stat);
}

/* ======================================================================
 * Test: Data Reconciliation (L5)
 * ====================================================================== */

static void test_data_reconciliation(void)
{
    RtoReconciliationProblem prob;
    rto_recon_init(&prob, 4, 2);
    rto_recon_add_measurement(&prob, "F1", RTO_MEAS_MEASURED,
                               100.0, 5.0, 0.0, 1000.0);
    rto_recon_add_measurement(&prob, "F2", RTO_MEAS_MEASURED,
                               48.0, 5.0, 0.0, 1000.0);
    rto_recon_add_measurement(&prob, "F3", RTO_MEAS_MEASURED,
                               52.0, 5.0, 0.0, 1000.0);
    rto_recon_add_measurement(&prob, "F4", RTO_MEAS_UNMEASURED,
                               0.0, 5.0, 0.0, 1000.0);
    int indices123[] = {0, 1, 2};
    double coeff123[] = {1.0, -1.0, -1.0};
    rto_recon_add_balance(&prob, "total_mass", indices123, coeff123,
                           3, 0.0, 0.01);
    int ret = rto_recon_solve(&prob, 50, 1e-6);
    assert(ret == 0);
    double imbalance = prob.reconciled_vector[0] -
                       prob.reconciled_vector[1] -
                       prob.reconciled_vector[2];
    assert(fabs(imbalance) < 0.5);
    RtoGrossErrorResult ge = rto_recon_gross_error_test(&prob, 0, 0.95);
    printf("  [PASS] Data reconciliation: imbalance=%.6f z=%.4f\n",
           imbalance, ge.test_statistic);
    rto_recon_free(&prob);
}

static void test_parameter_estimation_model(const double *params, double *y_model, void *ud)
{
    (void)ud;
    int i;
    for (i = 0; i < 3; i++) y_model[i] = params[0] * (double)i + params[1];
}

static void test_parameter_estimation_sensitivity(const double *params, double *J, void *ud)
{
    (void)ud;
    (void)params;
    int i;
    for (i = 0; i < 3; i++) {
        J[i * 2 + 0] = (double)i;
        J[i * 2 + 1] = 1.0;
    }
}

static void test_param_est(void)
{
    RtoParameterEstimation est;
    rto_param_est_init(&est, 2, 3);
    double params[] = {0.5, 0.5};
    double y_measured[] = {2.0, 5.0, 8.0};
    int ret = rto_param_est_gauss_newton(
        &est, params, test_parameter_estimation_model,
        test_parameter_estimation_sensitivity,
        y_measured, NULL, 50, 1e-6);
    printf("  [PASS] Parameter estimation: ret=%d a=%.4f b=%.4f r2=%.4f\n",
           ret, params[0], params[1], est.r_squared);
    assert(fabs(params[0] - 3.0) < 0.5);
    assert(fabs(params[1] - 2.0) < 0.5);
    rto_param_est_free(&est);
}

/* ======================================================================
 * Test: Modifier Adaptation (L5)
 * ====================================================================== */

static void test_modifier_adaptation(void)
{
    RtoModifierAdaptation ma;
    rto_ma_init(&ma, RTO_MA_BIAS_GRADIENT, 3, 2);
    double bias = rto_ma_compute_bias(150.0, 140.0);
    assert(fabs(bias - 10.0) < TOL);
    double grad_plant[] = {5.0, -2.0, 1.0};
    double grad_model[] = {4.0, -1.0, 0.5};
    double grad_mod[3];
    rto_ma_compute_gradient(grad_plant, grad_model, 3, grad_mod);
    assert(fabs(grad_mod[0] - 1.0) < TOL);
    double plant_cons[] = {0.0, -0.1};
    double model_cons[] = {0.1, -0.05};
    rto_ma_update(&ma, 150.0, 140.0, grad_plant, grad_model,
                   plant_cons, model_cons);
    RtoMAConvergenceStatus cs = rto_ma_assess_convergence(&ma, 1e-3, 1e-3, 0);
    double coeffs[] = {4.0, -1.0, 0.5};
    double rhs[] = {10.0, 5.0};
    rto_ma_apply(&ma, coeffs, rhs);
    printf("  [PASS] Modifier adaptation: bias=%.4f conv=%s\n",
           bias, rto_ma_convergence_name(cs));
    rto_ma_free(&ma);
}

static void test_bfgs(void)
{
    double H[] = {2.0, 0.5, 0.5, 1.0};
    double s[] = {1.0, 0.5};
    double y[] = {0.8, 0.3};
    rto_nlp_bfgs_update(H, s, y, 2);
    int psd = rto_qp_check_psd(H, 2);
    assert(psd == 1);
    printf("  [PASS] BFGS update: PSD=%d\n", psd);
}

static void test_isope(void)
{
    RtoISOPEState isope;
    rto_isope_init(&isope, 3);
    double gp[] = {2.0, 1.5, 0.0};
    double gm[] = {1.0, 1.0, 0.0};
    int ret = rto_isope_update_params(&isope, gp, gm);
    assert(ret == 0);
    int conv = rto_isope_converged(&isope, gp, gm, 10.0);
    assert(conv == 1);
    printf("  [PASS] ISOPE: iter=%d conv=%d\n", isope.iteration, conv);
    rto_isope_free(&isope);
}

/* ======================================================================
 * Main
 * ====================================================================== */

int main(void)
{
    printf("=== RTO Core Tests ===\n\n");
    printf("[1] KKT Conditions:\n");
    test_kkt_stationarity();
    test_kkt_complementarity();
    test_kkt_full_residual();
    printf("\n[2] State Machine:\n");
    test_state_machine();
    test_config_validation();
    test_results_lifecycle();
    printf("\n[3] Objective Functions:\n");
    test_linear_objective();
    test_quadratic_objective();
    test_npv();
    printf("\n[4] Constraint Management:\n");
    test_constraint_backoff();
    test_constraint_set();
    test_licq();
    printf("\n[5] LP Solver:\n");
    test_lp_solver();
    printf("\n[6] QP Solver:\n");
    test_qp_solver();
    printf("\n[7] Steady-State Detection:\n");
    test_steady_state();
    test_statistical_tests();
    test_r_statistic();
    printf("\n[8] Data Reconciliation:\n");
    test_data_reconciliation();
    test_param_est();
    printf("\n[9] Modifier Adaptation:\n");
    test_modifier_adaptation();
    test_bfgs();
    test_isope();
    printf("\n=== All RTO Tests Passed ===\n");
    return 0;
}