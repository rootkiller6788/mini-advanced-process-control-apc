/** @file ex3_adaptive_gpc.c - Adaptive GPC for a time-varying process */

#include "gpc_core.h"
#include "gpc_model.h"
#include "gpc_adaptive.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Example 3: Adaptive GPC ===\n");
    printf("Plant changes gain mid-way through simulation\n\n");

    /* Initial model */
    gpc_carima_model_t init_model;
    gpc_carima_init(&init_model);
    double a[] = {1.0, -0.9};
    double b[] = {0.1};
    gpc_carima_set_model(&init_model, a, 1, b, 0, 0, 1.0);

    /* Adaptive config */
    gpc_adaptive_config_t acfg;
    gpc_adaptive_config_init(&acfg);
    acfg.gpc_config.n1 = 1; acfg.gpc_config.n2 = 8;
    acfg.gpc_config.nu = 2; acfg.gpc_config.lambda = 0.1;
    acfg.na = 1; acfg.nb = 1; acfg.delay = 0;
    acfg.lambda_forgetting = 0.97;
    acfg.initial_covariance = 100.0;
    acfg.enable_covariance_reset = true;
    acfg.covariance_reset_interval = 100;

    gpc_adaptive_t agpc;
    gpc_status_t st = gpc_adaptive_init(&agpc, &acfg, &init_model);
    if (st != GPC_SUCCESS) {
        printf("Failed to init adaptive GPC: %s\n", gpc_status_string(st));
        return 1;
    }

    double y_plant = 0.0, u_ctrl = 0.0, sp = 1.0;
    double plant_gain = 0.1; /* starts at 0.1 */
    double plant_pole = -0.9;

    printf("Step\tGain\tSetpoint\tOutput\t\tControl\n");
    for (int k = 0; k < 60; k++) {
        /* Abrupt gain change at step 30 */
        if (k == 30) {
            plant_gain = 0.3;
            printf("--- Plant gain changed to %.2f ---\n", plant_gain);
        }

        st = gpc_adaptive_step(&agpc, sp, y_plant, &u_ctrl);
        if (st != GPC_SUCCESS) {
            printf("AGPC error: %s\n", gpc_status_string(st));
        }

        /* Simulate plant */
        y_plant = (-plant_pole) * y_plant + plant_gain * u_ctrl;

        printf("%4d\t%.2f\t%8.4f\t%8.4f\t%8.4f\n",
               k, plant_gain, sp, y_plant, u_ctrl);
    }

    /* Report identification quality */
    double rmse, drift;
    gpc_adaptive_get_id_quality(&agpc, &rmse, &drift);
    printf("\nFinal ID RMSE: %.4f, param drift: %.4f\n", rmse, drift);

    gpc_adaptive_free(&agpc);
    return 0;
}