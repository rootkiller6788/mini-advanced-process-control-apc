/**
 * ex03_ipdt_level.c - IPDT identification for level control.
 * Demonstrates integrating process step test analysis.
 * L6: Canonical problem - liquid level tank identification.
 *
 * Physics: A tank with cross-sectional area A = 2 m^2.
 * Inlet flow MV, level CV. The integrating gain Ki = 1/A = 0.5.
 * With pump discharge at constant rate.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../include/model_identification.h"
#include "../include/integrating_process.h"

int main(void) {
    printf("=== IPDT Identification: Level Control ===\n\n");

    /* Tank parameters */
    double A = 2.0;            /* Cross-sectional area (m^2) */
    double Ki_true = 1.0/A;    /* Integrating gain = 0.5 m/(m^3/h * h) */
    double theta_true = 0.5;   /* Transport delay in outlet pipe (h) */
    double du = 1.0;           /* Step change in inlet flow (m^3/h) */
    double Ts = 0.05;          /* Sampling period (h) */
    size_t n = 300;

    printf("Tank area A = %.2f m^2\n", A);
    printf("True Ki = %.4f m/(m^3/h * h)\n", Ki_true);
    printf("True theta = %.2f h\n", theta_true);
    printf("Geometric Ki = %.4f\n\n", mi_level_integrator_gain(A));

    /* Generate simulated step response */
    double *y = (double*)malloc(n * sizeof(double));
    double noise_std = 0.02;

    size_t i;
    for (i = 0; i < n; i++) {
        double t = (double)i * Ts;
        if (t < theta_true) {
            y[i] = noise_std * ((double)rand()/RAND_MAX - 0.5) * 2.0;
        } else {
            double level = Ki_true * du * (t - theta_true);
            y[i] = level + noise_std*((double)rand()/RAND_MAX-0.5)*2.0;
        }
    }

    /* Detect if process is integrating */
    int is_integ = mi_detect_integrating(y, n, Ts, 3.0);
    printf("Integration detection: %s\n\n",
           is_integ == 1 ? "INTEGRATING" :
           is_integ == 0 ? "SELF-REGULATING" : "UNKNOWN");

    /* Identify IPDT model */
    MIIPDT ipdt;
    double fit_r2;
    double y0 = 0.0;
    int rc = mi_identify_ipdt_full(y, n, Ts, du, y0, &ipdt, &fit_r2);
    if (rc == 0) {
        printf("--- IPDT Identification Result ---\n");
        printf("  Ki    = %.6f (true: %.4f)\n", ipdt.Ki, Ki_true);
        printf("  theta = %.6f (true: %.4f)\n", ipdt.theta, theta_true);
        printf("  R^2   = %.4f\n", fit_r2);
        printf("  Ki relative error: %.2f%%\n",
               100.0*fabs(ipdt.Ki - Ki_true)/(Ki_true+1e-10));
    } else {
        printf("IPDT identification failed.\n");
    }

    /* Also try robust identification */
    MIIPDT ipdt_robust;
    double fit_r2r;
    rc = mi_identify_ipdt_robust(y, n, Ts, du, y0, &ipdt_robust, 0.1, &fit_r2r);
    if (rc == 0) {
        printf("\n--- Robust IPDT Result ---\n");
        printf("  Ki    = %.6f\n", ipdt_robust.Ki);
        printf("  theta = %.6f\n", ipdt_robust.theta);
        printf("  R^2   = %.4f\n", fit_r2r);
    }

    free(y);
    printf("\nDone.\n");
    return 0;
}
