/**
 * bench_dmc.c - Performance Benchmarks for DMC
 *
 * Benchmarks key DMC operations:
 *   1. Dynamic matrix construction
 *   2. Gain matrix pre-computation
 *   3. Unconstrained solve
 *   4. QP solver
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>
#include "../include/dmc_qp_solver.h"

static double get_time_ms(clock_t start, clock_t end) {
    return 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
}

static void bench_dynamic_matrix(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    int n_runs = 1000;
    clock_t start = clock();
    for (int i = 0; i < n_runs; i++) {
        DynamicMatrix A;
        dmc_build_dynamic_matrix(&model, 30, 5, &A);
        dmc_free_dynamic_matrix(&A);
    }
    clock_t end = clock();
    printf("  Dynamic matrix build (1000x): %.2f ms\n", get_time_ms(start, end));
    step_model_free(&model);
}

static void bench_gain_matrix(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, 60, 5, &A);
    int n_runs = 500;
    clock_t start = clock();
    for (int i = 0; i < n_runs; i++) {
        double *K; int Kr, Kc;
        dmc_gain_matrix_compute(&A, 0.5, &K, &Kr, &Kc);
        dmc_gain_matrix_free(K);
    }
    clock_t end = clock();
    printf("  Gain matrix compute (500x): %.2f ms\n", get_time_ms(start, end));
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);
}

static void bench_unconstrained_solve(void) {
    StepResponseModel model;
    step_model_from_first_order(&model, 1.0, 5.0, 0.0, 1.0);
    DynamicMatrix A;
    dmc_build_dynamic_matrix(&model, 30, 5, &A);
    double error[30];
    for (int i = 0; i < 30; i++) error[i] = 1.0;
    int n_runs = 1000;
    clock_t start = clock();
    for (int i = 0; i < n_runs; i++) {
        DMCSolution sol;
        dmc_unconstrained_solve(&A, error, 0.5, &sol);
        free(sol.du);
    }
    clock_t end = clock();
    printf("  Unconstrained solve (1000x): %.2f ms\n", get_time_ms(start, end));
    dmc_free_dynamic_matrix(&A);
    step_model_free(&model);
}

int main(void) {
    printf("=== DMC Benchmarks ===\n\n");
    bench_dynamic_matrix();
    bench_gain_matrix();
    bench_unconstrained_solve();
    printf("\nBenchmarks completed.\n");
    return 0;
}
