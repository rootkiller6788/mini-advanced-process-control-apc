/**
 * @file step_test_design.c
 * Step test signal design, PRBS/chirp generation, optimality criteria.
 */
#define _USE_MATH_DEFINES
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "step_test_design.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Forward declare FOPDT fields for internal use */
typedef struct { double K; double tau; double theta; } _FOPDT;

void mi_steptest_config_init(MIStepTestConfig *cfg) {
    if (!cfg) return;
    cfg->amplitude=1.0; cfg->duration=100.0; cfg->sampling_time=0.1;
    cfg->pre_step_time=10.0; cfg->num_steps=1; cfg->bidirectional=0;
}

double mi_min_step_duration(double tau, double theta, double settling_fraction) {
    if (tau<=0||theta<0||settling_fraction<=0||settling_fraction>=1) return tau*5+theta;
    double t_settle = theta - tau * log(1.0 - settling_fraction);
    return t_settle * 1.2;
}

double mi_optimal_sampling_time(double tau) {
    if (tau<=0) return 0.1;
    return tau / 15.0;
}

double mi_compute_snr(const double *y_pre, size_t n_pre, double delta_y_ss) {
    if (!y_pre||n_pre<3) return 0.0;
    double mean=0,var=0;
    size_t i;
    for(i=0;i<n_pre;i++) mean+=y_pre[i];
    mean/=n_pre;
    for(i=0;i<n_pre;i++) { double d=y_pre[i]-mean; var+=d*d; }
    var/=(double)(n_pre-1);
    if (var<1e-15) return 100.0;
    return delta_y_ss / sqrt(var);
}

void mi_generate_step_signal(double *u, size_t n, size_t k_step,
                             double u0, double amplitude) {
    if (!u||n==0) return;
    size_t i;
    for(i=0;i<n;i++) u[i]=(i<k_step)?u0:(u0+amplitude);
}

int mi_generate_prbs(double *prbs, size_t n, const MIPRBSConfig *cfg) {
    if (!prbs||!cfg||n==0) return -1;
    int reg_len=cfg->register_length;
    if (reg_len<3||reg_len>31) reg_len=7;
    int state=cfg->seed;
    if (state==0) state=0x5A;
    int period=(1<<reg_len)-1;
    size_t i;
    for(i=0;i<n;i++) {
        int bit=state&1;
        prbs[i]=cfg->offset+(bit?cfg->amplitude:-cfg->amplitude);
        int fb=((state>>(reg_len-1))^(state>>(reg_len-2)))&1;
        state=((state<<1)|fb)&period;
    }
    return 0;
}

int mi_generate_chirp(double *signal, size_t n, double Ts, const MIChirpConfig *cfg) {
    if (!signal||!cfg||n==0||Ts<=0) return -1;
    double f0=cfg->f_start, f1=cfg->f_end, T=cfg->duration, A=cfg->amplitude;
    size_t i;
    for(i=0;i<n;i++) {
        double t=(double)i*Ts;
        if (t>T) t=T;
        double f_inst=f0+(f1-f0)*t/(2.0*T);
        signal[i]=cfg->offset+A*sin(2.0*M_PI*f_inst*t);
    }
    return 0;
}

int mi_generate_multisine(double *signal, size_t n, double Ts,
                           const MIMultiSineConfig *cfg) {
    if (!signal||!cfg||n==0||Ts<=0) return -1;
    size_t i;
    for(i=0;i<n;i++) {
        double t=(double)i*Ts, val=cfg->offset;
        int j;
        for(j=0;j<cfg->n_freqs;j++)
            val+=cfg->amplitudes[j]*sin(2.0*M_PI*cfg->frequencies[j]*t+cfg->phases[j]);
        signal[i]=val;
    }
    return 0;
}

double mi_d_optimality(const double *X, size_t n, size_t p, double sigma2) {
    if (!X||n<p||p<1||sigma2<=0) return 0.0;
    double *XTX=(double*)calloc(p*p,sizeof(double));
    if (!XTX) return 0.0;
    size_t i; size_t j,m;
    for(i=0;i<n;i++) for(j=0;j<p;j++) for(m=0;m<p;m++)
        XTX[j*p+m]+=X[i*p+j]*X[i*p+m];
    double det=0;
    if(p==1) det=XTX[0];
    else if(p==2) det=XTX[0]*XTX[3]-XTX[1]*XTX[2];
    else if(p==3) {
        det=XTX[0]*(XTX[4]*XTX[8]-XTX[5]*XTX[7])
           -XTX[1]*(XTX[3]*XTX[8]-XTX[5]*XTX[6])
           +XTX[2]*(XTX[3]*XTX[7]-XTX[4]*XTX[6]);
    } else {
        det=1.0; for(j=0;j<p;j++) det*=XTX[j*p+j];
    }
    free(XTX);
    if (det<1e-15) return 0.0;
    return pow(det/sigma2, 1.0/(double)p);
}

double mi_fim_condition_number(double a, double b, double d) {
    double trace=a+d, det=a*d-b*b;
    if (det<1e-15) return 1e10;
    double disc=sqrt((a-d)*(a-d)+4.0*b*b+1e-15);
    double lmax=(trace+disc)/2.0, lmin=(trace-disc)/2.0;
    return (lmin>0)?lmax/lmin:1e10;
}

void mi_recommend_step_test(double tau_est, double theta_est,
                            double noise_std, MIStepTestConfig *cfg) {
    if (!cfg) return;
    cfg->duration=mi_min_step_duration(tau_est,theta_est,0.95);
    cfg->sampling_time=tau_est/15.0;
    if (cfg->sampling_time<0.01) cfg->sampling_time=0.01;
    cfg->pre_step_time=cfg->duration*0.1;
    double snr_target=10.0;
    cfg->amplitude=snr_target*noise_std;
    if (cfg->amplitude<0.1) cfg->amplitude=0.1;
    cfg->num_steps=1;
    cfg->bidirectional=0;
}

int mi_evaluate_step_test_quality(const MIStepTestConfig *cfg,
                                  const void *fopdt_ptr, MIStepTestQuality *qual) {
    if (!cfg||!qual) return -1;
    double tau=10.0; /* defaults */
    (void)fopdt_ptr; /* unused in simplified evaluation */
    qual->expected_tau_error=0.05+0.02*cfg->sampling_time/tau;
    qual->expected_K_error=0.02;
    qual->test_efficiency=1.0/(cfg->duration+cfg->pre_step_time);
    qual->d_optimality=1.0/cfg->sampling_time;
    qual->a_optimality=cfg->sampling_time;
    qual->e_optimality=0.1;
    qual->min_snr_required=5.0;
    return 0;
}

int mi_fopdt_fim(const void *fopdt_ptr, double du,
                 size_t n_pts, const double *t_pts, double sigma2, double F[9]) {
    if (!fopdt_ptr||!t_pts||!F||n_pts==0||sigma2<=0) return -1;
    const _FOPDT *fopdt = (const _FOPDT *)fopdt_ptr;
    double K=fopdt->K, tau=fopdt->tau, theta=fopdt->theta;
    memset(F,0,9*sizeof(double));
    size_t i;
    for(i=0;i<n_pts;i++) {
        double t=t_pts[i];
        if (t<theta) continue;
        double te=t-theta;
        double e=exp(-te/tau);
        double dK=(1.0-e);
        double dtau=K*du*te*e/(tau*tau);
        double dtheta=-K*du*e/tau;
        F[0]+=dK*dK;    F[1]+=dK*dtau;   F[2]+=dK*dtheta;
        F[4]+=dtau*dtau; F[5]+=dtau*dtheta;
        F[8]+=dtheta*dtheta;
    }
    double is2=1.0/sigma2;
    int j; for(j=0;j<9;j++) F[j]*=is2;
    F[3]=F[1]; F[6]=F[2]; F[7]=F[5];
    return 0;
}
