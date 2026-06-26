/**
 * @file integrating_process.c
 * IPDT/DIPDT/unstable FOPDT identification from step tests.
 * L1-L7 coverage for integrating and runaway process dynamics.
 */
#include <stdlib.h>
#include <math.h>
#include "integrating_process.h"

int mi_detect_integrating(const double *y, size_t n, double Ts, double threshold) {
    if (!y||n<10||Ts<=0) return -1;
    size_t ne=n/5; if(ne<5)ne=5;
    double slope=0,es=0;
    size_t i;
    for(i=n-ne;i<n-1;i++) slope+=(y[i+1]-y[i])/Ts;
    slope/=(double)(ne-1);
    size_t nm=n/5;
    for(i=nm;i<2*nm&&i+1<n;i++) es+=(y[i+1]-y[i])/Ts;
    es/=(double)(ne-1);
    if(fabs(es)<1e-10) return (fabs(slope)>threshold)?1:0;
    return (fabs(slope/(es+1e-10))>threshold)?1:0;
}

int mi_estimate_ramp_slope(const double *y, size_t n, double Ts,
                           double frac, double *slope) {
    if (!y||!slope||n<5||frac<=0||frac>1) return -1;
    size_t nu=(size_t)((double)n*frac); if(nu<3)nu=3;
    size_t st=n-nu;
    double sum_t=0,sum_y=0,sum_ty=0,sum_tt=0;
    size_t i;
    for(i=st;i<n;i++) { double t=(double)i*Ts; sum_t+=t;sum_y+=y[i];sum_ty+=t*y[i];sum_tt+=t*t; }
    double d=(double)nu*sum_tt-sum_t*sum_t;
    if(fabs(d)<1e-15) return -1;
    *slope=((double)nu*sum_ty-sum_t*sum_y)/d;
    return 0;
}

int mi_identify_ipdt_full(const double *y, size_t n, double Ts,
                          double du, double y0, MIIPDT *ipdt, double *fit_r2) {
    if (!y||!ipdt||n<5||fabs(du)<1e-15) return -1;
    double st=0,sy=0,sty=0,stt=0;
    size_t i;
    for(i=0;i<n;i++) { double t=(double)i*Ts; st+=t;sy+=y[i];sty+=t*y[i];stt+=t*t; }
    double d=(double)n*stt-st*st;
    if(fabs(d)<1e-15) return -1;
    double slope=((double)n*sty-st*sy)/d;
    double intercept=(sy*stt-st*sty)/d;
    ipdt->Ki=slope/du;
    ipdt->theta=(y0-intercept)/slope;
    if(ipdt->theta<0) ipdt->theta=0;
    if(fit_r2) {
        double ym=sy/(double)n,ssr=0,sst=0;
        for(i=0;i<n;i++) { double yh=intercept+slope*(double)i*Ts; ssr+=(y[i]-yh)*(y[i]-yh); sst+=(y[i]-ym)*(y[i]-ym); }
        *fit_r2=(sst>1e-15)?(1.0-ssr/sst):0.0;
    }
    return 0;
}

int mi_identify_ipdt_robust(const double *y, size_t n, double Ts,
                            double du, double y0, MIIPDT *ipdt,
                            double delta, double *fit_r2) {
    if (!y||!ipdt||n<5||fabs(du)<1e-15||delta<=0) return -1;
    double slope=0,intercept=y0;
    int iter;
    for(iter=0;iter<20;iter++) {
        double *w=(double*)malloc(n*sizeof(double));
        if(!w) return -1;
        size_t i;
        for(i=0;i<n;i++) { double e=y[i]-(intercept+slope*(double)i*Ts); double ae=fabs(e); w[i]=(ae<=delta)?1.0:(delta/ae); }
        double sw=0,st=0,sy2=0,stt=0,sty=0;
        for(i=0;i<n;i++) { double t=(double)i*Ts; sw+=w[i];st+=w[i]*t;sy2+=w[i]*y[i];stt+=w[i]*t*t;sty+=w[i]*t*y[i]; }
        double dn=sw*stt-st*st;
        if(fabs(dn)<1e-15) { free(w); return -1; }
        double sn=(sw*sty-st*sy2)/dn, in=(sy2*stt-st*sty)/dn;
        if(fabs(sn-slope)+fabs(in-intercept)<1e-8) { slope=sn;intercept=in;free(w);break; }
        slope=sn;intercept=in;free(w);
    }
    ipdt->Ki=slope/du; ipdt->theta=(y0-intercept)/slope;
    if(ipdt->theta<0) ipdt->theta=0;
    if(fit_r2) {
        double ym=0; size_t i;
        for(i=0;i<n;i++) { ym+=y[i]; }
        ym/=(double)n;
        double ssr=0,sst=0;
        for(i=0;i<n;i++) { double yh=intercept+slope*(double)i*Ts; ssr+=(y[i]-yh)*(y[i]-yh); sst+=(y[i]-ym)*(y[i]-ym); }
        *fit_r2=(sst>1e-15)?(1.0-ssr/sst):0.0;
    }
    return 0;
}

int mi_identify_dipdt_full(const double *y, size_t n, double Ts,
                           double du, double y0, MIDIPDT *dipdt, double *fit_r2) {
    if (!y||!dipdt||n<5||fabs(du)<1e-15) return -1;
    double s0=(double)n,st=0,st2=0,st3=0,st4=0,sy2=0,sty=0,st2y=0;
    size_t i;
    for(i=0;i<n;i++) {
        double t=(double)i*Ts,t2=t*t;
        st+=t;st2+=t2;st3+=t*t2;st4+=t2*t2;sy2+=y[i];sty+=t*y[i];st2y+=t2*y[i];
    }
    /* Solve 3x3 normal equations */
    double M[3][3]={{s0,st,st2},{st,st2,st3},{st2,st3,st4}};
    double r[3]={sy2,sty,st2y};
    int j,k,imax; double max,v;
    for(j=0;j<2;j++) {
        imax=j;max=fabs(M[j][j]);
        for(k=j+1;k<3;k++) if(fabs(M[k][j])>max){max=fabs(M[k][j]);imax=k;}
        if(max<1e-15) return -1;
        if(imax!=j) { int m; double t2;
            for(m=0;m<3;m++){t2=M[j][m];M[j][m]=M[imax][m];M[imax][m]=t2;}
            t2=r[j];r[j]=r[imax];r[imax]=t2; }
        for(k=j+1;k<3;k++) {
            v=M[k][j]/M[j][j];
            int m; for(m=j+1;m<3;m++) M[k][m]-=v*M[j][m];
            r[k]-=v*r[j];
        }
    }
    double a=(r[2]-M[2][1]*r[1]/(M[1][1]+1e-15))/(M[2][2]+1e-15);
    double b=(r[1]-M[1][2]*a)/(M[1][1]+1e-15);
    double c=(r[0]-M[0][1]*b-M[0][2]*a)/(M[0][0]+1e-15);
    dipdt->Kii=2.0*a/du;
    double disc=b*b-4.0*a*(c-y0);
    if(disc>=0&&fabs(a)>1e-15) {
        double t1=(-b+sqrt(disc))/(2.0*a),t2=(-b-sqrt(disc))/(2.0*a);
        dipdt->theta=(t1>0)?t1:((t2>0)?t2:0.0);
    } else dipdt->theta=0.0;
    if(fit_r2) {
        double ym=sy2/s0,ssr=0,sst=0;
        for(i=0;i<n;i++) { double t=(double)i*Ts,yh=a*t*t+b*t+c; ssr+=(y[i]-yh)*(y[i]-yh); sst+=(y[i]-ym)*(y[i]-ym); }
        *fit_r2=(sst>1e-15)?(1.0-ssr/sst):0.0;
    }
    return 0;
}

int mi_identify_unstable_fopdt(const double *y, size_t n, double Ts,
                               double du, MIUnstableFOPDT *model, double *fit_r2) {
    if (!y||!model||n<5||fabs(du)<1e-15) return -1;
    size_t i; double y0=y[0];
    double y_d=2.0*fabs(du), td=-1;
    for(i=0;i<n;i++) { if(fabs(y[i]-y0)>=y_d) { td=(double)i*Ts; break; } }
    if(td<0) return -1;
    double tau=td/log(2.0);
    double K=(y[n-1]-y0)/du;
    model->K=K; model->tau=tau; model->theta=0;
    for(i=0;i<n;i++) { if(fabs(y[i]-y0)>0.05*fabs(du)) { model->theta=(double)i*Ts; break; } }
    if(fit_r2) *fit_r2=0.5;
    return 0;
}

double mi_level_integrator_gain(double A) { return (A>1e-15)?(1.0/A):0.0; }
double mi_min_identifiable_deadtime(double Ts) { return 2.0*Ts; }
