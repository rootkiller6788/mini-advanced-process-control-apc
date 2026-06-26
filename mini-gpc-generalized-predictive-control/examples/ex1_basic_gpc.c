/** @file ex1_basic_gpc.c - GPC control of a first-order process y(t)=0.8y(t-1)+0.2u(t-1) */

#include "gpc_core.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Example 1: Basic GPC Control ===\n");
    printf("Plant: y(k) = 0.8*y(k-1) + 0.2*u(k-1), setpoint=1.0\n\n");

    gpc_carima_model_t model;
    gpc_carima_init(&model);
    double a[] = {1.0, -0.8};
    double b[] = {0.2};  /* B(z)=0.2: y(t) = 0.8*y(t-1) + 0.2*u(t-1) */
    gpc_carima_set_model(&model, a, 1, b, 0, 0, 1.0);
    printf("CARIMA model: A=[1,-0.8], B=[0.2], K_dc=%.4f\n",
           gpc_carima_dc_gain(&model));

    gpc_config_t cfg;
    gpc_config_init(&cfg);
    cfg.n1 = 1; cfg.n2 = 8; cfg.nu = 3; cfg.lambda = 0.1;
    printf("GPC config: N1=%u, N2=%u, NU=%u, lambda=%.3f\n",
           (unsigned)cfg.n1, (unsigned)cfg.n2, (unsigned)cfg.nu, cfg.lambda);

    gpc_state_t state;
    gpc_state_init(&state, &cfg);

    double y = 0.0, u = 0.0, u_prev = 0.0, sp = 1.0;
    printf("\nStep\tSetpoint\tOutput\t\tControl\n");
    printf("----\t--------\t------\t\t-------\n");
    for (int k = 0; k < 30; k++) {
        gpc_control_step(&state, &model, &cfg, sp, y, &u);
        /* Plant: y_k = 0.8*y_{k-1} + 0.2*u_{k-1} */
        y = 0.8 * y + 0.2 * u_prev;
        u_prev = u;
        printf("%4d\t%8.4f\t%8.4f\t%8.4f\n", k, sp, y, u);
    }

    printf("\nSteady-state error: %.4f\n", sp - y);
    gpc_state_free(&state);
    return 0;
}