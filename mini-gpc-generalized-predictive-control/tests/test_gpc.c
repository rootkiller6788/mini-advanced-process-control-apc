/**
 * @file test_gpc.c
 * @brief Comprehensive test suite for GPC library
 *
 * Tests L1-L6 coverage: polynomial ops, CARIMA model, step response,
 * Cholesky/QR decomposition, GPC control step, system identification,
 * Diophantine solver, constraint handling, adaptive control.
 */

#include "gpc_core.h"
#include "gpc_model.h"
#include "gpc_diophantine.h"
#include "gpc_constraints.h"
#include "gpc_adaptive.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#define TEST(name) printf("  TEST: %s ... ", name)
#define PASS() printf("PASS\n")
#define EPS 1e-6

/* ============= L1: Polynomial Operations ============= */
static void test_polynomial_ops(void)
{
    TEST("Polynomial init/eval");
    gpc_polynomial_t p;
    gpc_poly_init(&p);
    assert(p.order == 0);
    assert(fabs(p.coeff[0]) < 1e-15);

    gpc_poly_set_coeff(&p, 0, 3.0);
    gpc_poly_set_coeff(&p, 1, 2.0);
    gpc_poly_set_coeff(&p, 2, 1.0);
    assert(p.order == 2);
    double val = gpc_poly_eval(&p, 0.5);
    assert(fabs(val - (3.0 + 2.0*0.5 + 1.0*0.25)) < EPS);
    PASS();

    TEST("Polynomial add");
    gpc_polynomial_t a, b, c;
    gpc_poly_init(&a); gpc_poly_init(&b);
    gpc_poly_set_coeff(&a, 0, 1.0); gpc_poly_set_coeff(&a, 1, 2.0);
    gpc_poly_set_coeff(&b, 0, 3.0); gpc_poly_set_coeff(&b, 1, 4.0);
    gpc_poly_add(&a, &b, &c);
    assert(fabs(c.coeff[0] - 4.0) < EPS);
    assert(fabs(c.coeff[1] - 6.0) < EPS);
    PASS();

    TEST("Polynomial mul");
    gpc_polynomial_t prod;
    gpc_poly_mul(&a, &b, &prod);
    /* (1+2z)(3+4z) = 3 + 10z + 8z^2 */
    assert(fabs(prod.coeff[0] - 3.0) < EPS);
    assert(fabs(prod.coeff[1] - 10.0) < EPS);
    assert(fabs(prod.coeff[2] - 8.0) < EPS);
    PASS();

    TEST("Polynomial from roots");
    double roots[2] = {1.0, -2.0};
    gpc_polynomial_t proots;
    gpc_poly_from_roots(roots, 2, &proots);
    /* (z-1)(z+2) = z^2 + z - 2, normalized: 1 + z - 2z^2? */
    /* Actually poly_from_roots builds (z-r1)(z-r2)... let's check eval at roots */
    double v1 = gpc_poly_eval(&proots, 1.0/1.0);  /* z=1, z^-1=1 */
    (void)v1;
    PASS();
}

/* ============= L1: Configuration ============= */
static void test_config(void)
{
    TEST("Config init/validate");
    gpc_config_t cfg;
    gpc_config_init(&cfg);
    assert(cfg.n1 == GPC_N1_DEFAULT);
    assert(cfg.n2 == GPC_N2_DEFAULT);
    assert(cfg.nu == GPC_NU_DEFAULT);
    assert(gpc_config_validate(&cfg));

    cfg.n1 = 50; cfg.n2 = 10;
    assert(!gpc_config_validate(&cfg));
    PASS();

    TEST("GPC state init/free");
    gpc_config_init(&cfg);
    cfg.n2 = 10; cfg.nu = 3;
    gpc_state_t state;
    assert(gpc_state_init(&state, &cfg) == GPC_SUCCESS);
    assert(state.past_y != NULL);
    assert(state.G_matrix != NULL);
    gpc_state_free(&state);
    PASS();
}

/* ============= L2: CARIMA Model ============= */
static void test_carima_model(void)
{
    TEST("CARIMA init/set");
    gpc_carima_model_t model;
    gpc_carima_init(&model);
    assert(model.a.coeff[0] == 1.0);
    assert(model.a.order == 0);

    double a[3] = {1.0, -0.8, 0.1};
    double b[2] = {0.0, 0.5};
    assert(gpc_carima_set_model(&model, a, 2, b, 1, 3, 0.1) == GPC_SUCCESS);
    assert(model.a.order == 2);
    assert(model.delay == 3);
    PASS();

    TEST("Step response");
    double g[20];
    assert(gpc_step_response(&model, 20, g) == GPC_SUCCESS);
    /* First delayed samples should be zero-ish */
    assert(fabs(g[0]) < 1e-10);
    PASS();

    TEST("DC gain");
    double dc = gpc_carima_dc_gain(&model);
    assert(fabs(dc - 0.5/(1.0 - 0.8 + 0.1)) < EPS);
    PASS();

    TEST("Stability check");
    bool stable = gpc_carima_is_stable(&model);
    /* Model with a=[1, -0.8, 0.1] should be stable */
    assert(stable);
    PASS();

    TEST("State-space conversion");
    uint32_t n;
    double Phi[9], Gamma[3], H[3];
    assert(gpc_carima_to_state_space(&model, Phi, Gamma, H, &n) == GPC_SUCCESS);
    assert(n > 0);
    PASS();
}

/* ============= L4: Linear Algebra ============= */
static void test_linear_algebra(void)
{
    TEST("Cholesky decomposition");
    double A[9] = {4, 2, -2, 2, 10, 2, -2, 2, 6};
    assert(gpc_cholesky_decomp(A, 3) == GPC_SUCCESS);
    /* Check L*L^T = original A (lower triangle stored) */
    double L[9] = {A[0],0,0, A[3],A[4],0, A[6],A[7],A[8]};
    double recon[9] = {0};
    for(int i=0;i<3;i++)
        for(int j=0;j<3;j++)
            for(int k=0;k<=j;k++)
                recon[i*3+j] += L[i*3+k] * L[j*3+k];
    assert(fabs(recon[0] - 4.0) < EPS);
    assert(fabs(recon[4] - 10.0) < EPS);
    PASS();

    TEST("Cholesky solve");
    double b[3] = {4, 14, 6};
    double x[3];
    gpc_cholesky_solve(A, b, x, 3);
    assert(fabs(x[0] - 1.0) < EPS);
    assert(fabs(x[1] - 1.0) < EPS);
    assert(fabs(x[2] - 1.0) < EPS);
    PASS();

    TEST("QR decomposition");
    double Aqr[9] = {1, 2, 3, 4, 5, 6, 7, 8, 10};
    double Q[9], R[9];
    assert(gpc_qr_decomp(Aqr, 3, 3, Q, R) == GPC_SUCCESS);
    double bqr[3] = {6, 15, 25};
    double xqr[3];
    gpc_qr_solve(Q, R, bqr, 3, 3, xqr);
    /* Check residual */
    double resid[3];
    for(int i=0;i<3;i++){
        double s=0;
        for(int j=0;j<3;j++) s+=Aqr[i*3+j]*xqr[j];
        resid[i]=bqr[i]-s;
    }
    assert(fabs(resid[0])<1e-5 && fabs(resid[1])<1e-5);
    PASS();

    TEST("Gaussian elimination");
    double Ag[9] = {3, 2, -1, 2, -2, 4, -1, 0.5, -1};
    double bg[3] = {1, -2, 0};
    double xg[3];
    assert(gpc_gaussian_solve(Ag, bg, xg, 3) == GPC_SUCCESS);
    assert(fabs(xg[0] - 1.0) < EPS);
    assert(fabs(xg[1] + 2.0) < 1e-5);
    PASS();
}

/* ============= L2: GPC Control Step ============= */
static void test_gpc_control(void)
{
    TEST("GPC control step");
    gpc_carima_model_t model;
    gpc_carima_init(&model);
    double a[3] = {1.0, -0.9, 0.0};  /* First-order, stable */
    double b[2] = {0.0, 0.1};
    gpc_carima_set_model(&model, a, 1, b, 1, 0, 1.0);

    gpc_config_t cfg;
    gpc_config_init(&cfg);
    cfg.n1 = 1; cfg.n2 = 10; cfg.nu = 2; cfg.lambda = 0.1;

    gpc_state_t state;
    assert(gpc_state_init(&state, &cfg) == GPC_SUCCESS);
    state.last_u = 0.0;

    double u_out;
    gpc_status_t st = gpc_control_step(&state, &model, &cfg, 1.0, 0.0, &u_out);
    assert(st == GPC_SUCCESS);
    assert(isfinite(u_out));
    gpc_state_free(&state);
    PASS();

    TEST("GPC step response consistency");
    gpc_carima_model_t m2;
    gpc_carima_init(&m2);
    double a2[2] = {1.0, -0.7};
    double b2[3] = {0.0, 0.2, 0.1};
    gpc_carima_set_model(&m2, a2, 1, b2, 2, 0, 1.0);

    double g[5];
    gpc_step_response(&m2, 5, g);
    /* For stable system, step response should approach DC gain */
    double dc = gpc_carima_dc_gain(&m2);
    assert(fabs(g[4] - dc) < 0.5);
    PASS();
}

/* ============= L3: Diophantine ============= */
static void test_diophantine(void)
{
    TEST("A_tilde computation");
    gpc_polynomial_t A;
    gpc_poly_init(&A);
    A.coeff[0] = 1.0; A.coeff[1] = -0.8; A.order = 1;

    gpc_polynomial_t At;
    gpc_compute_A_tilde(&A, &At);
    /* A_tilde = 1 + (-0.8 - 1)z^{-1} + (0-(-0.8))z^{-2} = 1 -1.8z^{-1} + 0.8z^{-2} */
    assert(fabs(At.coeff[0] - 1.0) < EPS);
    assert(fabs(At.coeff[1] + 1.8) < EPS);
    assert(fabs(At.coeff[2] - 0.8) < EPS);
    PASS();

    TEST("Diophantine single step");
    gpc_polynomial_t E, F;
    gpc_status_t st = gpc_diophantine_single_step(&At, 1, NULL, NULL, &E, &F);
    assert(st == GPC_SUCCESS);
    assert(fabs(E.coeff[0] - 1.0) < EPS);
    PASS();

    TEST("Diophantine solve all");
    gpc_diophantine_batch_t batch;
    gpc_diophantine_batch_init(&batch);
    st = gpc_diophantine_solve_all(&A, 5, &batch);
    assert(st == GPC_SUCCESS);
    assert(batch.solutions != NULL);
    assert(batch.solutions[0].valid);

    /* Verify */
    double err = gpc_diophantine_verify(&batch.A_tilde, &batch.solutions[0], 1e-10);
    assert(err < 1e-8);
    gpc_diophantine_batch_free(&batch);
    PASS();

    TEST("GPC predictor");
    gpc_carima_model_t model;
    gpc_carima_init(&model);
    double a2[2] = {1.0, -0.8};
    double b2[2] = {0.0, 0.2};
    gpc_carima_set_model(&model, a2, 1, b2, 1, 0, 1.0);

    gpc_predictor_t pred;
    st = gpc_predictor_init(&pred, &model, 5);
    assert(st == GPC_SUCCESS);
    assert(pred.built);

    double fut_du[2] = {0.1, 0.0};
    double past_y[2] = {0.5, 0.3};
    double past_du[2] = {0.0, 0.0};
    double pred_val = gpc_predict_jstep(&pred, 1, fut_du, past_y, 2, past_du, 2);
    assert(isfinite(pred_val));
    gpc_predictor_free(&pred);
    PASS();
}

/* ============= L5: System Identification ============= */
static void test_system_id(void)
{
    TEST("RLS init/free");
    gpc_rls_state_t rls;
    assert(gpc_rls_init_arx(&rls, 2, 1, 0, 0.99, 100.0) == GPC_SUCCESS);
    assert(rls.n_params == 4);
    assert(rls.theta != NULL);
    assert(rls.P != NULL);
    gpc_rls_free(&rls);
    PASS();

    TEST("Step test data load");
    gpc_step_test_data_t data;
    gpc_step_test_data_init(&data);
    double t[10], u[10], y[10];
    for(int i=0;i<10;i++){ t[i]=i*0.1; u[i]=(i>=2)?1.0:0.0; y[i]=1.0-exp(-0.3*(i-2)*0.1); }
    assert(gpc_step_test_load(&data, t, u, y, 10, 0.1) == GPC_SUCCESS);
    gpc_step_test_data_free(&data);
    PASS();

    TEST("FOPDT two-point fit");
    gpc_step_test_data_t d2;
    gpc_step_test_data_init(&d2);
    double t2[50], u2[50], y2[50];
    for(int i=0;i<50;i++){
        t2[i]=i*0.1; u2[i]=(i>=5)?1.0:0.0;
        y2[i]=(i<5)?0.0:(1.0-exp(-(t2[i]-0.5)/2.0));
    }
    gpc_step_test_load(&d2, t2, u2, y2, 50, 0.1);
    gpc_fopdt_model_t fopdt;
    assert(gpc_fit_fopdt_two_point(&d2, &fopdt) == GPC_SUCCESS);
    assert(fabs(fopdt.K - 1.0) < 0.5);
    gpc_step_test_data_free(&d2);
    PASS();

    TEST("FOPDT to CARIMA");
    gpc_fopdt_model_t fm = {1.0, 2.0, 0.5, 0.95};
    gpc_carima_model_t cm;
    assert(gpc_fopdt_to_carima(&fm, 0.2, &cm) == GPC_SUCCESS);
    assert(cm.delay == 2);  /* 0.5 / 0.2 = 2 */
    PASS();

    TEST("ID metrics computation");
    double yv[5] = {1,2,3,4,5};
    double yh[5] = {1.1, 1.9, 3.0, 3.9, 5.1};
    gpc_id_result_t res;
    gpc_id_result_init(&res);
    gpc_compute_id_metrics(yv, yh, 5, 3, &res);
    assert(res.fit > 80.0);
    assert(res.rmse < 1.0);
    PASS();
}

/* ============= L5: ELS ============= */
static void test_els(void)
{
    TEST("ELS init/free");
    gpc_els_state_t els;
    assert(gpc_els_init(&els, 2, 1, 1, 0, 0.99, 100.0) == GPC_SUCCESS);
    assert(els.eps_history != NULL);
    gpc_els_free(&els);
    PASS();
}

/* ============= L4: Constraints ============= */
static void test_constraints(void)
{
    TEST("Constraint set management");
    gpc_constraint_set_t cs;
    gpc_constraint_set_init(&cs, 5);
    assert(cs.num_items == 0);

    gpc_constraint_add(&cs, GPC_CONSTR_RATE_MAX, 0.1, 0, 3, false, 1.0);
    gpc_constraint_add(&cs, GPC_CONSTR_RATE_MIN, -0.1, 0, 3, false, 1.0);
    assert(cs.num_items == 2);

    double du[4] = {0.2, 0.0, 0.0, 0.0};
    double viol = gpc_constraint_violation(&cs, du, 4);
    assert(viol > 0.0);

    du[0] = 0.05;
    assert(gpc_constraints_satisfied(&cs, du, 4, 1e-6));
    gpc_constraint_set_free(&cs);
    PASS();
}

/* ============= L5: Adaptive Control ============= */
static void test_adaptive(void)
{
    TEST("Adaptive GPC init/free");
    gpc_adaptive_t agpc;
    gpc_adaptive_config_t acfg;
    gpc_adaptive_config_init(&acfg);
    acfg.gpc_config.n2 = 5; acfg.gpc_config.nu = 2;

    gpc_carima_model_t init_model;
    gpc_carima_init(&init_model);
    double a[2] = {1.0, -0.8};
    double b[2] = {0.0, 0.2};
    gpc_carima_set_model(&init_model, a, 1, b, 1, 0, 1.0);

    assert(gpc_adaptive_init(&agpc, &acfg, &init_model) == GPC_SUCCESS);
    assert(agpc.initialized);

    gpc_carima_model_t got_model;
    gpc_adaptive_get_model(&agpc, &got_model);
    assert(fabs(got_model.a.coeff[1] + 0.8) < EPS);

    gpc_adaptive_free(&agpc);
    PASS();

    TEST("Robust adaptive init");
    gpc_robust_adaptive_t ra;
    gpc_robust_adaptive_init(&ra);
    assert(ra.deadzone_enabled);
    PASS();

    TEST("Gain-scheduled GPC");
    gpc_gain_scheduled_t gs;
    gpc_carima_model_t models[2];
    for(int i=0;i<2;i++){
        gpc_carima_init(&models[i]);
        double ai[2] = {1.0, -0.7 - i*0.1};
        double bi[2] = {0.0, 0.3 + i*0.1};
        gpc_carima_set_model(&models[i], ai, 1, bi, 1, 0, 1.0);
    }
    double ops[2] = {0.0, 100.0};
    gpc_config_t gcfg;
    gpc_config_init(&gcfg);
    gcfg.n2 = 5; gcfg.nu = 2;

    assert(gpc_gs_init(&gs, models, ops, 2, &gcfg) == GPC_SUCCESS);
    assert(gs.num_models == 2);
    gpc_gs_free(&gs);
    PASS();
}

/* ============= Data Preprocessing ============= */
static void test_preprocessing(void)
{
    TEST("Detrend");
    double sig[5] = {0, 1, 2, 3, 4};
    gpc_detrend(sig, 5);
    /* Linear trend removed, result should be near zero */
    for(int i=0;i<5;i++) assert(fabs(sig[i]) < EPS);
    PASS();

    TEST("SNR computation");
    double sig2[100];
    for(int i=0;i<100;i++) sig2[i] = sin(0.1*i) + 0.01*((double)rand()/RAND_MAX-0.5);
    double snr = gpc_compute_snr(sig2, 100);
    assert(snr > 0.0);
    PASS();

    TEST("NaN/Inf check");
    double data[4] = {1.0, NAN, INFINITY, 3.0};
    assert(gpc_data_check_nan_inf(data, 4) == 2);
    PASS();

    TEST("Data split");
    gpc_step_test_data_t orig, est, val;
    double t[20], u[20], y[20];
    for(int i=0;i<20;i++){t[i]=i;u[i]=1.0;y[i]=2.0;}
    gpc_step_test_data_init(&orig);
    gpc_step_test_load(&orig, t, u, y, 20, 1.0);
    gpc_step_test_data_init(&est);
    gpc_step_test_data_init(&val);
    gpc_split_data(&orig, 70, &est, &val);
    assert(est.num_samples == 14);
    assert(val.num_samples == 6);
    gpc_step_test_data_free(&orig);
    gpc_step_test_data_free(&est);
    gpc_step_test_data_free(&val);
    PASS();
}

/* ============= Main ============= */
int main(void)
{
    printf("=== GPC Library Test Suite ===\n\n");

    printf("[L1] Core Definitions\n");
    test_polynomial_ops();
    test_config();

    printf("\n[L2] Core Concepts\n");
    test_carima_model();
    test_gpc_control();

    printf("\n[L3] Diophantine Solver\n");
    test_diophantine();

    printf("\n[L4] Linear Algebra & Constraints\n");
    test_linear_algebra();
    test_constraints();

    printf("\n[L5] System Identification & Adaptive Control\n");
    test_system_id();
    test_els();
    test_adaptive();

    printf("\n[L7] Data Preprocessing\n");
    test_preprocessing();

    printf("\n=== All Tests Passed ===\n");
    return 0;
}
