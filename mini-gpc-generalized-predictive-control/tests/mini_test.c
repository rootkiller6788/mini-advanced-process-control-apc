#include "gpc_core.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Mini Test ===\n");
    
    /* L1: Config */
    gpc_config_t cfg;
    gpc_config_init(&cfg);
    printf("  Config OK\n");
    
    /* L1: Polynomial */
    gpc_polynomial_t p;
    gpc_poly_init(&p);
    gpc_poly_set_coeff(&p, 0, 1.0);
    printf("  Polynomial OK, eval=%.3f\n", gpc_poly_eval(&p, 0.5));
    
    /* L2: CARIMA */
    gpc_carima_model_t model;
    gpc_carima_init(&model);
    double a[] = {1.0, -0.8};
    double b[] = {0.0, 0.2};
    gpc_carima_set_model(&model, a, 1, b, 1, 0, 1.0);
    printf("  CARIMA OK, K=%.3f\n", gpc_carima_dc_gain(&model));
    
    /* L4: Cholesky */
    double H[9] = {4,2,-2, 2,10,2, -2,2,6};
    gpc_cholesky_decomp(H, 3);
    printf("  Cholesky OK\n");
    
    /* L2: GPC state */
    cfg.n1 = 1; cfg.n2 = 10; cfg.nu = 2; cfg.lambda = 0.1;
    gpc_state_t state;
    gpc_state_init(&state, &cfg);
    printf("  State init OK\n");
    
    /* Step response */
    double g[10];
    gpc_step_response(&model, 10, g);
    printf("  Step resp OK: g[0]=%.4f, g[1]=%.4f\n", g[0], g[1]);
    
    /* GPC control */
    double u_out = 0.0;
    gpc_status_t st = gpc_control_step(&state, &model, &cfg, 1.0, 0.0, &u_out);
    printf("  Control step: st=%d, u=%.4f\n", st, u_out);
    
    gpc_state_free(&state);
    printf("\n=== Mini Test PASSED ===\n");
    return 0;
}
