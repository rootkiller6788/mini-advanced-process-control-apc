/**
 * @file bench_rto.c
 * @brief Performance Benchmarks for RTO Library
 */

#include "rto_core.h"
#include "rto_objective.h"
#include "rto_constraint.h"
#include "rto_solver.h"
#include "rto_steady_state.h"
#include "rto_reconciliation.h"
#include "rto_adaptation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double elapsed_ms(clock_t start, clock_t end) {
    return 1000.0 * (double)(end - start) / (double)CLOCKS_PER_SEC;
}

int main(void)
{
    printf("=== RTO Performance Benchmarks ===\n\n");
    clock_t t0, t1;
    int i, j;

    /* Bench 1: LP Simplex */
    printf("[B1] LP Simplex (n=10 vars, m=20 cons)\n");
    int n = 10, m = 20;
    double *c = (double *)calloc((size_t)n, sizeof(double));
    double *A = (double *)calloc((size_t)(m * n), sizeof(double));
    double *b_vec = (double *)calloc((size_t)m, sizeof(double));
    char *sense = (char *)calloc((size_t)m, sizeof(char));
    double *lbs = (double *)calloc((size_t)n, sizeof(double));
    double *ubs = (double *)calloc((size_t)n, sizeof(double));
    for (i = 0; i < n; i++) c[i] = (double)((i * 7 + 3) % 20 - 10);
    for (i = 0; i < m; i++) {
        for (j = 0; j < n; j++) A[i*n+j] = (double)((i*3+j*7)%10 - 3);
        b_vec[i] = (double)((i*5+2)%50 + 10);
        sense[i] = (i % 3 == 0) ? 'E' : 'L';
    }
    for (i = 0; i < n; i++) ubs[i] = 1000.0;

    RtoLPProblem lp;
    rto_lp_init(&lp, n, m, c, A, b_vec, sense, lbs, ubs);
    RtoLPSolution lp_sol;
    rto_lp_solution_init(&lp_sol, n, m);

    t0 = clock();
    (void)rto_lp_solve(&lp, &lp_sol, 1000);
    t1 = clock();
    printf("    Status: %s, iter: %d, time: %.2f ms\n",
           rto_solution_status_name(lp_sol.status),
           lp_sol.iterations, elapsed_ms(t0, t1));

    rto_lp_solution_free(&lp_sol);
    free(c); free(A); free(b_vec); free(sense); free(lbs); free(ubs);

    /* Bench 2: QP Active-Set */
    printf("[B2] QP Active-Set (n=5 vars, m=8 cons)\n");
    int qn = 5, qm = 8;
    double *H = (double *)calloc((size_t)(qn * qn), sizeof(double));
    double *qc = (double *)calloc((size_t)qn, sizeof(double));
    double *qA = (double *)calloc((size_t)(qm * qn), sizeof(double));
    double *qb = (double *)calloc((size_t)qm, sizeof(double));
    char *qsense = (char *)calloc((size_t)qm, sizeof(char));
    double *qlb = (double *)calloc((size_t)qn, sizeof(double));
    double *qub = (double *)calloc((size_t)qn, sizeof(double));
    for (i = 0; i < qn; i++) H[i*qn+i] = 2.0 + (double)(i % 3);
    for (i = 0; i < qn; i++) qc[i] = (double)((i*3-5));
    for (i = 0; i < qm; i++) {
        for (j = 0; j < qn; j++) qA[i*qn+j] = (double)((i*j)%5 - 1);
        qb[i] = (double)((i+1)*3);
        qsense[i] = 'L';
    }
    for (i = 0; i < qn; i++) qub[i] = 100.0;

    RtoQPProblem qp;
    rto_qp_init(&qp, qn, qm, H, qc, qA, qb, qsense, qlb, qub);
    RtoQPSolution qp_sol;
    rto_qp_solution_init(&qp_sol, qn, qm);

    t0 = clock();
    (void)rto_qp_solve(&qp, &qp_sol, 200);
    t1 = clock();
    printf("    Status: %s, iter: %d, time: %.2f ms\n",
           rto_solution_status_name(qp_sol.status),
           qp_sol.iterations, elapsed_ms(t0, t1));

    int psd = rto_qp_check_psd(H, qn);
    printf("    Hessian PSD: %s\n", psd ? "YES" : "NO");
    rto_qp_solution_free(&qp_sol);
    free(H); free(qc); free(qA); free(qb); free(qsense); free(qlb); free(qub);

    /* Bench 3: Steady-State Detection */
    printf("[B3] Steady-State Detection (1000 samples)\n");
    RtoSSVariableStats ss;
    rto_ss_reset_stats(&ss);
    t0 = clock();
    for (i = 0; i < 1000; i++) {
        double val = 100.0 + 0.5 * sin((double)i * 0.1);
        rto_ss_update_stats(&ss, val);
    }
    t1 = clock();
    printf("    Samples: %d, Mean: %.4f, Std: %.4f, time: %.2f ms\n",
           ss.n_samples, ss.mean, ss.stddev, elapsed_ms(t0, t1));

    /* Bench 4: Data Reconciliation */
    printf("[B4] Data Reconciliation (20 measurements, 5 balances)\n");
    RtoReconciliationProblem rec;
    rto_recon_init(&rec, 20, 5);
    for (i = 0; i < 20; i++) {
        char tag[16];
        snprintf(tag, sizeof(tag), "F%d", i+1);
        rto_recon_add_measurement(&rec, tag, RTO_MEAS_MEASURED,
                                  100.0 + (double)(i*2), 3.0, 0.0, 500.0);
    }
    int bidx1[] = {0,1,2,3};  double bcoeff1[] = {1,-1,1,-1};
    int bidx2[] = {4,5,6,7};  double bcoeff2[] = {1,1,-1,-1};
    int bidx3[] = {8,9,10};   double bcoeff3[] = {2,-1,-1};
    int bidx4[] = {11,12,13,14}; double bcoeff4[] = {1,1,1,-3};
    int bidx5[] = {15,16,17,18,19}; double bcoeff5[] = {1,1,1,1,-4};
    rto_recon_add_balance(&rec, "B1", bidx1, bcoeff1, 4, 0, 0.01);
    rto_recon_add_balance(&rec, "B2", bidx2, bcoeff2, 4, 0, 0.01);
    rto_recon_add_balance(&rec, "B3", bidx3, bcoeff3, 3, 0, 0.01);
    rto_recon_add_balance(&rec, "B4", bidx4, bcoeff4, 4, 0, 0.01);
    rto_recon_add_balance(&rec, "B5", bidx5, bcoeff5, 5, 0, 0.01);

    t0 = clock();
    int rec_ret = rto_recon_solve(&rec, 50, 1e-6);
    t1 = clock();
    printf("    Status: %s, iter: %d, obj: %.4f, time: %.2f ms\n",
           rec_ret == 0 ? "OK" : "FAIL", rec.n_iterations,
           rec.objective_value, elapsed_ms(t0, t1));
    rto_recon_free(&rec);

    /* Bench 5: Modifier Adaptation */
    printf("[B5] Modifier Adaptation (20 variables, 10 constraints)\n");
    RtoModifierAdaptation ma;
    rto_ma_init(&ma, RTO_MA_BIAS_GRADIENT, 20, 10);
    double *pg = (double *)calloc(20, sizeof(double));
    double *mg = (double *)calloc(20, sizeof(double));
    double *pcc = (double *)calloc(10, sizeof(double));
    double *mcc = (double *)calloc(10, sizeof(double));
    for (i = 0; i < 20; i++) { pg[i] = (double)i*0.5; mg[i] = (double)i*0.4; }
    for (i = 0; i < 10; i++) { pcc[i] = 0.1*(double)i; mcc[i] = 0.09*(double)i; }

    t0 = clock();
    for (i = 0; i < 100; i++) {
        rto_ma_update(&ma, 1000.0+(double)i, 950.0+(double)i,
                       pg, mg, pcc, mcc);
    }
    t1 = clock();
    printf("    Cycles: 100, Converge: %s, time: %.2f ms\n",
           rto_ma_convergence_name(ma.convergence),
           elapsed_ms(t0, t1));
    rto_ma_free(&ma);
    free(pg); free(mg); free(pcc); free(mcc);

    printf("\n=== Benchmarks Complete ===\n");
    return 0;
}
