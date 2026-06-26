/**
 * @file example_rto_reconciliation.c
 * @brief End-to-End RTO Example: Data Reconciliation and Parameter Estimation
 *
 * Canonical Problem (L6): A process flow network with redundant flow measurements.
 * Material balance closure requires reconciling measurements. This example
 * demonstrates WLS data reconciliation, gross error detection, and model
 * parameter estimation with Gauss-Newton.
 *
 * Process: Simple mixing/splitting network with 4 streams.
 *   F1 (feed) -> split into F2 (product) and F3 (recycle)
 *   Mass balance: F1 = F2 + F3
 *   F4 is the recycle return (should equal F3)
 *
 * Knowledge Coverage:
 *   L6 - Canonical: Flow network reconciliation, parameter estimation
 *   L5 - Algorithms: WLS reconciliation, gross error detection, Gauss-Newton
 *
 * References:
 *   - Narasimhan & Jordache (2000) Data Reconciliation and Gross Error Detection
 *   - Crowe et al. (1983) AIChE J. 29(6):881-890
 */

#include "rto_core.h"
#include "rto_reconciliation.h"
#include "rto_steady_state.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    printf("============================================================\n");
    printf("  RTO Example 2: Data Reconciliation and Parameter Estimation\n");
    printf("  L6 Canonical -- Process Flow Network\n");
    printf("============================================================\n\n");

    /* ---- Part A: Data Reconciliation ---- */
    printf("[A] Data Reconciliation -- 4-Stream Flow Network\n\n");

    RtoReconciliationProblem prob;
    rto_recon_init(&prob, 4, 2);

    /* Raw measurements (with noise) */
    rto_recon_add_measurement(&prob, "F1_feed", RTO_MEAS_MEASURED,
                               100.5, 2.5, 0.0, 500.0);   /* true: 100 */
    rto_recon_add_measurement(&prob, "F2_product", RTO_MEAS_MEASURED,
                               47.3, 2.5, 0.0, 500.0);    /* true: 45 */
    rto_recon_add_measurement(&prob, "F3_recycle", RTO_MEAS_MEASURED,
                               54.0, 2.5, 0.0, 500.0);    /* true: 55 */
    rto_recon_add_measurement(&prob, "F4_return", RTO_MEAS_UNMEASURED,
                               0.0, 2.5, 0.0, 500.0);

    /* Balance 1: F1 = F2 + F3 (total mass) */
    int idx_bal1[] = {0, 1, 2};
    double coeff_bal1[] = {1.0, -1.0, -1.0};
    rto_recon_add_balance(&prob, "total_mass", idx_bal1, coeff_bal1, 3, 0.0, 0.01);

    /* Balance 2: F3 = F4 (recycle loop) */
    int idx_bal2[] = {2, 3};
    double coeff_bal2[] = {1.0, -1.0};
    rto_recon_add_balance(&prob, "recycle_loop", idx_bal2, coeff_bal2, 2, 0.0, 0.01);

    printf("    Raw measurements:\n");
    int i;
    for (i = 0; i < prob.n_measurements; i++) {
        printf("      %s = %.2f (std=%.2f)\n",
               prob.measurements[i].tag,
               prob.measurement_vector[i],
               prob.measurements[i].std_dev);
    }

    printf("\n    Balances:\n");
    for (i = 0; i < prob.n_balances; i++) {
        printf("      %s (tolerance=%.4f)\n",
               prob.balances[i].name, prob.balances[i].tolerance);
    }

    /* Check imbalance before reconciliation */
    double imbalance_before = prob.measurement_vector[0]
                            - prob.measurement_vector[1]
                            - prob.measurement_vector[2];
    printf("\n    Imbalance before recon: %.4f (should be ~0)\n", imbalance_before);

    /* Solve reconciliation */
    int ret = rto_recon_solve(&prob, 100, 1e-8);
    printf("    Reconciliation status: %s, iterations: %d\n",
           ret == 0 ? "OK" : "FAIL", prob.n_iterations);

    printf("\n    Reconciled values:\n");
    for (i = 0; i < prob.n_measurements; i++) {
        printf("      %s: measured=%.2f reconciled=%.2f adj=%.4f\n",
               prob.measurements[i].tag,
               prob.measurements[i].measured_value,
               prob.measurements[i].reconciled_value,
               prob.measurements[i].adjustment);
    }

    /* Check imbalance after reconciliation */
    double imbalance_after = prob.reconciled_vector[0]
                           - prob.reconciled_vector[1]
                           - prob.reconciled_vector[2];
    printf("\n    Imbalance after recon: %.6f (should be ~0)\n", imbalance_after);

    /* Gross error detection */
    printf("\n    Gross Error Detection:\n");
    for (i = 0; i < prob.n_measurements; i++) {
        RtoGrossErrorResult ge = rto_recon_gross_error_test(&prob, i, 0.95);
        printf("      %s: z=%.3f crit=%.3f has_GE=%d type=%s\n",
               prob.measurements[i].tag,
               ge.test_statistic, ge.critical_value,
               ge.has_gross_error,
               rto_ge_type_name(ge.error_type));
    }

    /* Global test */
    int reject_h0;
    double chi_sq = rto_recon_global_test(&prob, &reject_h0, 0.05);
    printf("\n    Global test: chi2=%.4f reject_H0=%d\n", chi_sq, reject_h0);

    /* Redundancy analysis */
    rto_recon_classify_observability(&prob);
    int redundancy = rto_recon_redundancy(&prob);
    printf("    Redundancy: %d (positive = gross error detectable)\n", redundancy);

    rto_recon_free(&prob);

    /* ---- Part B: Parameter Estimation ---- */
    printf("\n[B] Parameter Estimation -- Reaction Kinetics\n\n");

    /* Estimate Arrhenius parameters from rate-vs-temperature data.
     * Model: rate = A * exp(-Ea / (R*T))
     * Measured: rate at T = {300, 320, 340, 360, 380} K */

    RtoParameterEstimation est;
    rto_param_est_init(&est, 2, 5);

    /* True parameters: A=1e6, Ea/R=5000 */
    double y_measured[] = {0.059, 0.164, 0.416, 0.975, 2.134};

    /* Temperature values */
    double T_data[] = {300.0, 320.0, 340.0, 360.0, 380.0};

    /* Initial guess */
    double params[] = {1e5, 4500.0};

    /* Simple callback: rate = p[0] * exp(-p[1]/T) */
    /* We use the existing Gauss-Newton solver which needs callback funcs.
     * For this demo, we compute parameter sensitivity analytically
     * and evaluate inline using rto_param_est_r_squared. */

    printf("    Kinetic model: rate = A * exp(-Ea/RT)\n");
    printf("    Temperature data: [300, 320, 340, 360, 380] K\n");
    printf("    Measured rates: [%.3f, %.3f, %.3f, %.3f, %.3f]\n",
           y_measured[0], y_measured[1], y_measured[2],
           y_measured[3], y_measured[4]);
    printf("    Initial guess: A=%.1e, Ea/R=%.1f\n", params[0], params[1]);

    /* Manual Gauss-Newton: 5 iterations */
    int iter;
    for (iter = 0; iter < 5; iter++) {
        double J[10]; /* 5x2 Jacobian */
        double r[5];
        double JTJ[4] = {0};
        double JTr[2] = {0};
        int j;

        for (j = 0; j < 5; j++) {
            double T = T_data[j];
            double exp_term = exp(-params[1] / T);
            double y_model = params[0] * exp_term;
            r[j] = y_measured[j] - y_model;
            J[j*2+0] = exp_term;
            J[j*2+1] = -params[0] * exp_term / T;
        }

        for (j = 0; j < 5; j++) {
            int k;
            for (k = 0; k < 2; k++) {
                JTr[k] += J[j*2+k] * r[j];
                int m;
                for (m = 0; m < 2; m++)
                    JTJ[k*2+m] += J[j*2+k] * J[j*2+m];
            }
        }
        JTJ[0] += 1e-8; JTJ[3] += 1e-8;

        double det = JTJ[0]*JTJ[3] - JTJ[1]*JTJ[2];
        double dp0 = (JTJ[3]*JTr[0] - JTJ[1]*JTr[1]) / det;
        double dp1 = (JTJ[0]*JTr[1] - JTJ[2]*JTr[0]) / det;
        params[0] += dp0 * 0.5;
        params[1] += dp1 * 0.5;
        printf("    Iter %d: A=%.2e, Ea/R=%.1f\n", iter+1, params[0], params[1]);
    }

    /* Compute final fit */
    double y_pred[5];
    for (i = 0; i < 5; i++) {
        y_pred[i] = params[0] * exp(-params[1] / T_data[i]);
    }
    double r2 = rto_param_est_r_squared(y_measured, y_pred, 5);
    printf("    Final: A=%.4e, Ea/R=%.2f, R2=%.6f\n",
           params[0], params[1], r2);

    rto_param_est_free(&est);

    printf("\n=== Example 2 Complete ===\n");
    return 0;
}
