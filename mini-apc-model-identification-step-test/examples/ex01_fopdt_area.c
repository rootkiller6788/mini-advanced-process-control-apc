/**
 * ex01_fopdt_area.c - FOPDT identification via Area Method.
 * Demonstrates: simulate step response, add noise, identify, compare.
 * L6: Canonical problem - FOPDT from noisy step test.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/model_identification.h"

int main(void) {
    printf("=== FOPDT Identification: Area Method ===\n\n");

    MIDataBuffer *buf = mi_buffer_alloc(500, 0.05);
    if (!buf) { fprintf(stderr, "Alloc failed\n"); return 1; }

    /* True model: K=2.5, tau=5.0, theta=1.5 */
    MIFOPDT true_model = {2.5, 5.0, 1.5};
    double du = 1.0;
    double noise_std = 0.05;

    mi_buffer_fill_fopdt_sim(buf, &true_model, du, noise_std);

    printf("True model:   K=%.3f, tau=%.3f, theta=%.3f\n",
           true_model.K, true_model.tau, true_model.theta);

    /* Identify via Area Method */
    MIModelResult area_result;
    if (mi_identify_fopdt_area(buf, &area_result) == 0) {
        printf("\n--- Area Method Result ---\n");
        mi_result_print(&area_result, stdout);
    } else {
        printf("Area method failed.\n");
    }

    /* Identify via Two-Point Method */
    MIModelResult tp_result;
    if (mi_identify_fopdt_twopoint(buf, &tp_result) == 0) {
        printf("\n--- Two-Point Method Result ---\n");
        mi_result_print(&tp_result, stdout);
    }

    /* Identify via Least Squares */
    MIModelResult ls_result;
    if (mi_identify_fopdt_ls(buf, &ls_result) == 0) {
        printf("\n--- Least Squares Result ---\n");
        mi_result_print(&ls_result, stdout);
    }

    /* Compare methods */
    printf("\n--- Comparison (by AIC, lower is better) ---\n");
    printf("  Area method AIC:    %.3f\n", area_result.aic);
    printf("  Two-Point AIC:      %.3f\n", tp_result.aic);
    printf("  LS method AIC:      %.3f\n", ls_result.aic);

    int best = mi_model_compare(&area_result, &tp_result);
    printf("  Area vs Two-Point:  %s\n",
           best < 0 ? "Area better" : best > 0 ? "Two-Point better" : "Equivalent");

    mi_buffer_free(buf);
    printf("\nDone.\n");
    return 0;
}
