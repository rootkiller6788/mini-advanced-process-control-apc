#include "gpc_core.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    gpc_carima_model_t model;
    gpc_carima_init(&model);
    double a[] = {1.0, -0.8}, b[] = {0.0, 0.2};
    gpc_carima_set_model(&model, a, 1, b, 1, 0, 1.0);
    
    gpc_config_t cfg;
    gpc_config_init(&cfg);
    cfg.n1 = 1; cfg.n2 = 5; cfg.nu = 2; cfg.lambda = 0.1;
    
    gpc_state_t state;
    gpc_state_init(&state, &cfg);
    
    /* Step response */
    double g[10];
    gpc_step_response(&model, 10, g);
    printf("Step response: ");
    for(int i=0;i<8;i++) printf("%.4f ", g[i]);
    printf("\n");
    
    /* Free response */
    double f[5];
    gpc_free_response(&model, &state, cfg.n1, cfg.n2, f);
    printf("Free response: ");
    for(int i=0;i<5;i++) printf("%.4f ", f[i]);
    printf("\n");
    
    /* G matrix */
    double G[10];
    gpc_build_G_matrix(&model, &cfg, G);
    printf("G matrix (5x2):\n");
    for(int i=0;i<5;i++) printf("  [%.4f %.4f]\n", G[i*2], G[i*2+1]);
    
    /* Manually compute gradient and Hessian */
    double H[4] = {0}, grad[2] = {0};
    for(int i=0;i<2;i++) {
        for(int j=0;j<2;j++) {
            double s = 0;
            for(int k=0;k<5;k++) s += G[k*2+i]*G[k*2+j];
            H[i*2+j] = s + (i==j ? 0.1 : 0);
        }
    }
    double ref[5] = {1,1,1,1,1};
    for(int i=0;i<2;i++) {
        double s = 0;
        for(int k=0;k<5;k++) s += G[k*2+i]*(ref[k]-f[k]);
        grad[i] = -s;
    }
    printf("Hessian: [[%.4f %.4f] [%.4f %.4f]]\n", H[0],H[1],H[2],H[3]);
    printf("Gradient: [%.4f %.4f]\n", grad[0], grad[1]);
    
    /* Solve manually via Cramer's rule */
    double det = H[0]*H[3] - H[1]*H[2];
    double du0 = (-grad[0]*H[3] + grad[1]*H[1]) / det;
    double du1 = (grad[0]*H[2] - grad[1]*H[0]) / det;
    printf("Manual du: [%.4f %.4f]\n", du0, du1);
    
    /* Run GPC control step */
    double u_out;
    gpc_control_step(&state, &model, &cfg, 1.0, 0.0, &u_out);
    printf("GPC u_out: %.4f\n", u_out);
    printf("GPC du: [%.4f %.4f]\n", state.future_du[0], state.future_du[1]);
    printf("Hessian stored: [[%.4f %.4f] [%.4f %.4f]]\n", 
           state.hessian[0], state.hessian[1], state.hessian[2], state.hessian[3]);
    printf("Gradient stored: [%.4f %.4f]\n", state.gradient[0], state.gradient[1]);
    
    gpc_state_free(&state);
    return 0;
}
