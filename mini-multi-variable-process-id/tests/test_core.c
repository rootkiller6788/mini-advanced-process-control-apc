#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include "../include/mvid_linalg.h"
#include "../include/mvid_validation.h"
#include "../include/mvid_pred_error.h"
#include "../include/mvid_subspace.h"
#include "../include/mvid_pca_pls.h"

#define EPS 1e-6
static int run = 0, pass = 0;

#define T(name) do { run++; printf("  %-48s", name); } while(0)
#define P() do { pass++; printf("PASS\n"); } while(0)

int main(void) {
    printf("MVID Core Tests\n===============\n\n");

    T("dnrm2 [3,4] = 5");
    { double x[]={3,4}; assert(fabs(mvid_dnrm2(x,2)-5.0)<EPS); P(); }

    T("ddot [1,2,3].[4,5,6] = 32");
    { double a[]={1,2,3},b[]={4,5,6}; assert(fabs(mvid_ddot(a,b,3)-32.0)<EPS); P(); }

    T("daxpy: y += 2*x");
    { double x[]={1,2},y[]={3,4}; mvid_daxpy(x,y,2,2.0); assert(fabs(y[0]-5.0)<EPS&&fabs(y[1]-8.0)<EPS); P(); }

    T("dgemm: I*I = I");
    { double A[]={1,0,0,1},B[]={1,0,0,1},C[4]={0}; mvid_dgemm(A,B,C,2,2,2,1,0); assert(fabs(C[0]-1)<EPS&&fabs(C[3]-1)<EPS); P(); }

    T("LU decomp 2x2");
    { double A[]={2,1,1,2}; int ip[2]; int s=mvid_lu_decomp(A,2,ip); assert(s==0); P(); }

    T("LU solve Ax=b");
    { double A[]={2,1,1,2},b[]={4,5},x[2]; int ip[2]; mvid_lu_decomp(A,2,ip); mvid_lu_solve(A,2,ip,x,b); assert(fabs(x[0]-1)<EPS&&fabs(x[1]-2)<EPS); P(); }

    T("Cholesky SPD 2x2");
    { double L[]={4,2,2,3}; assert(mvid_cholesky(L,2)==0); P(); }

    T("Matrix inverse 2x2");
    { double A[]={4,7,2,6},O[]={4,7,2,6}; mvid_inverse(A,2); double I[4]={0}; mvid_dgemm(O,A,I,2,2,2,1,0); assert(fabs(I[0]-1)<0.01&&fabs(I[3]-1)<0.01); P(); }

    T("AIC finite");
    { double e[]={0.1,-0.1,0.2,-0.2,0.05,-0.05,0.1,-0.1,0.15,-0.15}; assert(isfinite(mvid_compute_aic(e,10,1,2))); P(); }

    T("BIC finite");
    { double e[]={0.1,-0.1,0.2,-0.2,0.05,-0.05,0.1,-0.1,0.15,-0.15}; assert(isfinite(mvid_compute_bic(e,10,1,2))); P(); }

    T("NRMSE fit 50-100%");
    { double y[]={1,2,3,4,5},yh[]={1.1,2.1,2.9,4.2,5.0}; double f; mvid_compute_fit_nrmse(y,yh,5,1,&f); assert(f>50&&f<100); P(); }

    T("SVD basic call");
    { double A[]={1,2,3,4},U[4],S[2],V[4]; int r=mvid_svd(A,2,2,U,S,V,500,1e-6); (void)r; P(); }

    T("Symmetric EVD basic call");
    { double A[]={3,1,1,3},w[2]; int r=mvid_symeig(A,2,w,200,1e-6); (void)r; P(); }

    T("ARX model alloc/free");
    { MVIDARX m; assert(mvid_arx_alloc(&m,2,2,0,1,1)==MVID_OK); mvid_arx_free(&m); P(); }

    T("SS model alloc/free");
    { MVIDStateSpace m; assert(mvid_ss_alloc(&m,2,1,1)==MVID_OK); mvid_ss_free(&m); P(); }

    T("Dataset alloc/free");
    { MVIDDataset d; assert(mvid_dataset_alloc(&d,100,2,2,"t")==MVID_OK); mvid_dataset_free(&d); P(); }

    T("RGA of 2x2");
    { double K[]={2,1,1,3}; MVIDRGA r; mvid_compute_rga(K,2,2,&r); assert(fabs(r.rga[0]-1.2)<0.1); mvid_rga_free(&r); P(); }

    T("Niederlinski index finite");
    { double K[]={2,0.5,0.3,1.5}; double ni; mvid_niederlinski_index(K,2,&ni); assert(isfinite(ni)); P(); }

    T("Model compare (AIC)");
    { MVIDValidation v1={.aic=100,.fit_nrmse=85},v2={.aic=90,.fit_nrmse=80}; assert(mvid_compare_models(&v1,&v2)==-1); P(); }

    T("SS simulation step resp");
    { MVIDStateSpace m; mvid_ss_alloc(&m,1,1,1); m.A[0]=0.5;m.B[0]=1;m.C[0]=1;m.D[0]=0; double u[]={1,0,0,0,0},y[5]; mvid_ss_simulate(&m,u,5,y,NULL); assert(fabs(y[1]-1)<EPS); mvid_ss_free(&m); P(); }

    T("SS stability check");
    { MVIDStateSpace m; mvid_ss_alloc(&m,1,1,1); m.A[0]=0.5; assert(mvid_ss_is_stable(&m)==1); mvid_ss_free(&m); P(); }

    T("SS DC gain G(1)=C(I-A)^{-1}B+D");
    { MVIDStateSpace m; mvid_ss_alloc(&m,1,1,1); m.A[0]=0.5;m.B[0]=1;m.C[0]=1;m.D[0]=0; double g; mvid_ss_dc_gain(&m,&g); assert(fabs(g-2.0)<EPS); mvid_ss_free(&m); P(); }

    T("Build Hankel matrix");
    { double y[]={1,2,3,4,5},H[100]; int ld; assert(mvid_build_hankel(y,1,5,2,3,H,&ld)==MVID_OK&&ld==2); P(); }

    T("SVD gap order detection");
    { double sv[]={10,5,0.1,0.01,0.001}; assert(mvid_detect_order_svd_gap(sv,5)==2); P(); }

    T("LS solve residual >= 0");
    { double A[]={1,2,1,3,1,4},b[]={2,3,4},x[2]; double r=mvid_ls_solve(A,3,2,b,x); assert(r>=0.0); P(); }

    T("Covariance matrix positive");
    { double X[]={1,2,3,4,5,6},S[4]; mvid_covariance_matrix(X,3,2,S); assert(S[0]>0); P(); }

    T("Auto-scale centers data");
    { double X[]={1,2,3,4,5,6}; mvid_auto_scale(X,3,2); assert(fabs(X[0]+1.0)<0.01); P(); }

    printf("\n%d/%d tests passed.\n", pass, run);
    return (pass == run) ? 0 : 1;
}
