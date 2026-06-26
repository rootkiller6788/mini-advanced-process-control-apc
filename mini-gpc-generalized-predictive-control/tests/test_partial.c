#include "gpc_core.h"
#include "gpc_model.h"
#include "gpc_diophantine.h"
#include "gpc_constraints.h"
#include "gpc_adaptive.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

#define T printf("  test...");

int main(void) {
    printf("Part 1: L1 (polynomials, config)\n");
    { gpc_polynomial_t p; gpc_poly_init(&p); T printf("poly OK\n"); }
    { gpc_config_t c; gpc_config_init(&c); T printf("cfg OK\n"); }
    { gpc_config_t c; gpc_config_init(&c); c.n2=10;c.nu=2;
      gpc_state_t s; gpc_state_init(&s,&c); T gpc_state_free(&s); printf("state OK\n"); }
    
    printf("Part 2: L2 (CARIMA)\n");
    { gpc_carima_model_t m; gpc_carima_init(&m);
      double a[]={1,-0.8}, b[]={0.2};
      gpc_carima_set_model(&m,a,1,b,0,0,1.0); T printf("carima OK\n"); }
    { gpc_carima_model_t m; gpc_carima_init(&m);
      double a[]={1,-0.8}, b[]={0.2};
      gpc_carima_set_model(&m,a,1,b,0,0,1.0);
      double g[5]; gpc_step_response(&m,5,g); T printf("step OK\n"); }
    
    printf("Part 3: L4 (linear algebra)\n");
    { double A[]={4,2,-2, 2,10,2, -2,2,6}; gpc_cholesky_decomp(A,3); T printf("chol OK\n"); }
    { double A[]={1,2,3, 4,5,6, 7,8,10}, Q[9],R[9]; gpc_qr_decomp(A,3,3,Q,R); T printf("QR OK\n"); }
    { double A[]={3,2,-1, 2,-2,4, -1,0.5,-1}, b[]={1,-2,0}, x[3];
      gpc_gaussian_solve(A,b,x,3); T printf("gauss OK\n"); }
    
    printf("Part 4: L3 (Diophantine)\n");
    { gpc_polynomial_t A; gpc_poly_init(&A); A.coeff[0]=1;A.coeff[1]=-0.8;A.order=1;
      gpc_diophantine_batch_t batch; gpc_diophantine_batch_init(&batch);
      gpc_diophantine_solve_all(&A,5,&batch); T gpc_diophantine_batch_free(&batch); printf("dio OK\n"); }
      
    printf("Part 5: L5 (RLS)\n");
    { gpc_rls_state_t rls; gpc_rls_init_arx(&rls,1,1,0,0.99,100); T gpc_rls_free(&rls); printf("rls OK\n"); }
    
    printf("Part 6: L5 (FOPDT)\n");
    { gpc_step_test_data_t d; gpc_step_test_data_init(&d);
      double t[50], u2[50], y2[50];
      for(int i=0;i<50;i++){t[i]=i*0.1;u2[i]=(i>=5)?1:0;y2[i]=(i<5)?0:(1-exp(-(t[i]-0.5)/2));}
      gpc_step_test_load(&d,t,u2,y2,50,0.1);
      gpc_fopdt_model_t f; gpc_fit_fopdt_two_point(&d,&f); T gpc_step_test_data_free(&d); printf("fopdt OK\n"); }
    
    printf("Part 7: L4 (Constraints)\n");
    { gpc_constraint_set_t cs; gpc_constraint_set_init(&cs,5);
      gpc_constraint_add(&cs,GPC_CONSTR_RATE_MAX,0.1,0,3,0,1); T gpc_constraint_set_free(&cs); printf("constr OK\n"); }
    
    printf("Part 8: L5 (ELS)\n");
    { gpc_els_state_t els; gpc_els_init(&els,1,1,1,0,0.99,100); T gpc_els_free(&els); printf("els OK\n"); }
    
    printf("Part 9: L5 (Adaptive)\n");
    { gpc_adaptive_t agpc; gpc_adaptive_config_t acfg; gpc_adaptive_config_init(&acfg);
      acfg.gpc_config.n2=5; acfg.gpc_config.nu=2;
      gpc_carima_model_t im; gpc_carima_init(&im);
      double a[]={1,-0.8}, b[]={0.2};
      gpc_carima_set_model(&im,a,1,b,0,0,1);
      gpc_adaptive_init(&agpc,&acfg,&im); T gpc_adaptive_free(&agpc); printf("adapt OK\n"); }
    
    printf("Part 10: L7 (Preprocessing)\n");
    { double s[]={0,1,2,3,4}; gpc_detrend(s,5); T printf("detrend OK\n"); }
    { double d[]={1,NAN,INFINITY,3}; assert(gpc_data_check_nan_inf(d,4)==2); T printf("nanchk OK\n"); }
    { double s[50]; for(int i=0;i<50;i++)s[i]=sin(0.1*i); gpc_compute_snr(s,50); T printf("snr OK\n"); }
    
    printf("\n=== All partial tests passed ===\n");
    return 0;
}
