/**
 * @file model_validation.c
 * Model validation metrics: R^2, RMSE, AIC, BIC, residual analysis.
 *
 * L1: R^2, RMSE, AIC, AICc, BIC, F-test, DW, VIF, MDL
 * L2: Overfitting, parsimony, cross-validation
 * L3: Residual autocorrelation, Ljung-Box, cross-correlation
 * L4: Akaike (1974), Schwarz (1978), Durbin-Watson
 * L5: All criteria computation, k-fold CV, ARX order selection
 * L6: Model selection for step test identification
 */
#define _USE_MATH_DEFINES
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "model_validation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double mi_r_squared(const double *y, const double *y_hat, size_t n) {
    if (!y || !y_hat || n < 2) return 0.0;
    double ym=0,ss_res=0,ss_tot=0;
    size_t i;
    for (i=0;i<n;i++) ym+=y[i];
    ym/=n;
    for (i=0;i<n;i++) {
        double e=y[i]-y_hat[i]; ss_res+=e*e;
        double d=y[i]-ym; ss_tot+=d*d;
    }
    return (ss_tot<1e-15)?0.0:(1.0-ss_res/ss_tot);
}

double mi_rmse(const double *y, const double *y_hat, size_t n) {
    if (!y || !y_hat || n==0) return 0.0;
    double ss=0; size_t i;
    for (i=0;i<n;i++) { double e=y[i]-y_hat[i]; ss+=e*e; }
    return sqrt(ss/n);
}

double mi_fit_percent(const double *y, const double *y_hat, size_t n) {
    if (!y || !y_hat || n<2) return 0.0;
    double ym=0,ne=0,ny=0;
    size_t i;
    for (i=0;i<n;i++) ym+=y[i];
    ym/=n;
    for (i=0;i<n;i++) {
        double e=y[i]-y_hat[i]; ne+=e*e;
        double d=y[i]-ym; ny+=d*d;
    }
    if (ny<1e-15) return 100.0;
    return 100.0*(1.0-sqrt(ne)/sqrt(ny));
}

double mi_aic(size_t n, double rss, int k) {
    if (n<2 || rss<0 || k<1) return 1e15;
    return (double)n*log(rss/(double)n+1e-15)+2.0*(double)k;
}

double mi_aicc(size_t n, double rss, int k) {
    double aic=mi_aic(n,rss,k);
    if ((int)n-k-1<=0) return aic;
    return aic+2.0*(double)k*((double)k+1.0)/((double)n-(double)k-1.0);
}

double mi_bic(size_t n, double rss, int k) {
    if (n<2 || rss<0 || k<1) return 1e15;
    return (double)n*log(rss/(double)n+1e-15)+(double)k*log((double)n);
}

double mi_f_test_statistic(double rss_simple, int df_simple,
                           double rss_complex, int df_complex) {
    int df_diff=df_simple-df_complex;
    if (df_diff<=0 || df_complex<=1) return 0.0;
    double num=(rss_simple-rss_complex)/(double)df_diff;
    double den=rss_complex/(double)df_complex;
    return (den<1e-15)?1e10:num/den;
}

double mi_residual_autocorr(const double *e, size_t n, int lag) {
    if (!e || n<2 || lag<1 || (size_t)lag>=n) return 0.0;
    double se2=0,see=0;
    size_t k;
    for (k=0;k<n;k++) se2+=e[k]*e[k];
    if (se2<1e-15) return 0.0;
    for (k=(size_t)lag;k<n;k++) see+=e[k]*e[k-(size_t)lag];
    return see/se2;
}

double mi_ljung_box_q(const double *e, size_t n, int max_lag) {
    if (!e || n<3 || max_lag<1 || (size_t)max_lag >= n) return 0.0;
    double Q=0.0; int h;
    for (h=1;h<=max_lag;h++) {
        double r=mi_residual_autocorr(e,n,h);
        Q+=r*r/(double)(n-(size_t)h);
    }
    Q*=(double)n*((double)n+2.0);
    return Q;
}

double mi_cross_corr_ue(const double *u, const double *e, size_t n, int lag) {
    if (!u || !e || n<2) return 0.0;
    double su=0,se=0;
    size_t k;
    for (k=0;k<n;k++) { su+=u[k]*u[k]; se+=e[k]*e[k]; }
    if (su<1e-15||se<1e-15) return 0.0;
    double cross=0.0;
    int alag=(lag>=0)?lag:-lag;
    if (lag>=0)
        for (k=(size_t)alag;k<n;k++) cross+=u[k]*e[k-(size_t)alag];
    else
        for (k=0;k+(size_t)alag<n;k++) cross+=u[k]*e[k+(size_t)alag];
    return cross/sqrt(su*se);
}

double mi_durbin_watson(const double *e, size_t n) {
    if (!e || n<3) return 2.0;
    double num=0,den=0;
    size_t k;
    for (k=0;k<n;k++) den+=e[k]*e[k];
    for (k=1;k<n;k++) { double d=e[k]-e[k-1]; num+=d*d; }
    return (den<1e-15)?2.0:num/den;
}

double mi_vif(double r_squared_j) {
    return (r_squared_j>=1.0-1e-15)?1e10:1.0/(1.0-r_squared_j);
}

double mi_mdl(size_t n, double rss, int k) {
    if (n<2||rss<0||k<1) return 1e15;
    double logL=-0.5*(double)n*log(2.0*M_PI*rss/(double)n+1e-15)
                -0.5*rss/(rss/(double)n+1e-15);
    return -logL+0.5*(double)k*log((double)n);
}

int mi_aic_weights(const double *aic, int nm, double *w) {
    if (!aic || !w || nm<1) return -1;
    double ma=aic[0]; int i;
    for (i=1;i<nm;i++) if (aic[i]<ma) ma=aic[i];
    double s=0;
    for (i=0;i<nm;i++) { w[i]=exp(-0.5*(aic[i]-ma)); s+=w[i]; }
    if (s<1e-15) return -1;
    for (i=0;i<nm;i++) w[i]/=s;
    return 0;
}

/* Forward declaration from least_squares.h */
int mi_identify_arx_ls(const double *y, const double *u, size_t N,
                       int na, int nb, int nk, double *a, double *b,
                       double *resid_var);

double mi_cross_validate_rmse(const double *y, const double *u, size_t n,
                              int k_folds, int na, int nb, int nk) {
    if (!y||!u||n<4||k_folds<2||k_folds>10) return -1.0;
    if (na<0||nb<0||nk<1||na+nb<1) return -1.0;
    size_t fs=n/(size_t)k_folds;
    if (fs<3) return -1.0;
    double total=0.0;
    int f;
    for (f=0;f<k_folds;f++) {
        size_t ts=(size_t)f*fs, te=(f==k_folds-1)?n:((size_t)(f+1)*fs);
        size_t nt=te-ts;
        double *a_est=(double*)calloc((size_t)na,sizeof(double));
        double *b_est=(double*)calloc((size_t)nb,sizeof(double));
        double *yt=(double*)malloc(n*sizeof(double));
        double *ut=(double*)malloc(n*sizeof(double));
        if (!a_est||!b_est||!yt||!ut) {
            free(a_est);free(b_est);free(yt);free(ut);return -1.0;
        }
        size_t ti=0,i;
        for (i=0;i<n;i++) {
            if (i>=ts&&i<te) continue;
            yt[ti]=y[i]; ut[ti]=u[i]; ti++;
        }
        double rv;
        mi_identify_arx_ls(yt,ut,ti,na,nb,nk,a_est,b_est,&rv);
        int ml=na; if (nb+nk-1>ml) ml=nb+nk-1;
        if (ml<1) ml=1;
        double ss=0.0; size_t j=0;
        for (i=ts;i<te;i++) {
            double yh=0.0;
            if (i>=(size_t)ml) {
                int p;
                for (p=0;p<na;p++) yh-=a_est[p]*y[i-1-(size_t)p];
                for (p=0;p<nb;p++) yh+=b_est[p]*u[i-(size_t)nk-(size_t)p];
            } else yh=y[i];
            double e=y[i]-yh; ss+=e*e;
            j++;
        }
        total+=sqrt(ss/(double)nt);
        free(a_est);free(b_est);free(yt);free(ut);
    }
    return total/(double)k_folds;
}

int mi_select_arx_order(const double *y, const double *u, size_t N,
                        int max_na, int max_nb, int nk,
                        int *best_na, int *best_nb) {
    if (!y||!u||!best_na||!best_nb||N<10) return -1;
    double best=1e15;
    int na,nb;
    for (na=1;na<=max_na;na++) {
        for (nb=1;nb<=max_nb;nb++) {
            double *a=(double*)calloc((size_t)na,sizeof(double));
            double *b=(double*)calloc((size_t)nb,sizeof(double));
            if (!a||!b) { free(a);free(b);continue; }
            double rv;
            if (mi_identify_arx_ls(y,u,N,na,nb,nk,a,b,&rv)==0) {
                double rss=rv*(double)(N-na-nb);
                double aicc=mi_aicc(N-(size_t)(na+nb),rss,na+nb);
                if (aicc<best) { best=aicc; *best_na=na; *best_nb=nb; }
            }
            free(a);free(b);
        }
    }
    return (best<1e14)?0:-1;
}
