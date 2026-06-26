/**
 * ex02_sopdt_under.c - Underdamped SOPDT identification.
 * Demonstrates peak analysis for oscillatory step response.
 * L6: Canonical problem - underdamped second-order process.
 */
#define _USE_MATH_DEFINES
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/model_identification.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
    printf("=== Underdamped SOPDT Identification ===\n\n");

    /* Manually create underdamped step response */
    size_t n = 500;
    double Ts = 0.02;
    double du = 1.0;
    (void)Ts; /* used for clarity */
    double K = 1.8, wn = 2.0, zeta = 0.3, theta = 0.3;
    double noise_std = 0.03;

    printf("True model: K=%.3f, wn=%.3f, zeta=%.3f, theta=%.3f\n",
           K, wn, zeta, theta);
    printf("Natural period: T=%.3f s\n", 2.0*M_PI/wn);

    MIDataBuffer *buf = mi_buffer_alloc(n, Ts);
    buf->u0 = 0.0;
    buf->y0 = 0.0;
    buf->step_time = 10.0 * Ts;
    buf->step_amp = du;

    size_t i;
    size_t n_pre = (size_t)(buf->step_time / Ts);
    for (i = 0; i < n_pre && i < n; i++) {
        buf->u_data[i] = 0.0;
        buf->y_data[i] = noise_std * ((double)rand()/RAND_MAX - 0.5)*2.0;
    }
    for (i = n_pre; i < n; i++) {
        double t = (double)(i - n_pre) * Ts;
        buf->u_data[i] = du;
        if (t < theta) {
            buf->y_data[i] = 0.0;
        } else {
            double te = t - theta;
            double wd = wn * sqrt(1.0 - zeta*zeta);
            double phi = acos(zeta);
            double y_model = K * du * (1.0 -
                (1.0/sqrt(1.0-zeta*zeta)) * exp(-zeta*wn*te) * sin(wd*te + phi));
            buf->y_data[i] = y_model + noise_std*((double)rand()/RAND_MAX-0.5)*2.0;
        }
    }
    buf->length = n;

    /* Identify */
    MIModelResult result;
    if (mi_identify_sopdt_underdamped(buf, &result) == 0) {
        printf("\n--- Identification Result ---\n");
        mi_result_print(&result, stdout);
        printf("\nParameter errors:\n");
        printf("  K error:     %.2f%%\n",
               100.0*fabs(result.model.sopdt_under.K - K)/K);
        printf("  wn error:    %.2f%%\n",
               100.0*fabs(result.model.sopdt_under.wn - wn)/wn);
        printf("  zeta error:  %.2f%%\n",
               100.0*fabs(result.model.sopdt_under.zeta - zeta)/(zeta+0.01));
    } else {
        printf("Identification failed (possibly not underdamped).\n");
    }

    mi_buffer_free(buf);
    printf("\nDone.\n");
    return 0;
}
