/**
 * @file rto_reconciliation.c
 * @brief Data Reconciliation and Parameter Estimation Implementation for RTO
 *
 * Implements weighted least-squares data reconciliation, gross error
 * detection (measurement test, global test), and model parameter
 * estimation via Gauss-Newton.
 *
 * Knowledge Coverage: L4 (maximum likelihood), L5 (reconciliation and estimation)
 */

#include "rto_reconciliation.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==========================================================================
 * Reconciliation Problem Management
 * ========================================================================== */

void rto_recon_init(RtoReconciliationProblem *prob,
                     int meas_capacity, int bal_capacity)
{
    if (!prob) return;
    memset(prob, 0, sizeof(*prob));
    prob->capacity = meas_capacity;
    prob->bal_capacity = bal_capacity;

    if (meas_capacity > 0) {
        prob->measurements = (RtoMeasurement *)calloc((size_t)meas_capacity,
                                                        sizeof(RtoMeasurement));
        prob->measurement_vector = (double *)calloc((size_t)meas_capacity,
                                                     sizeof(double));
        prob->reconciled_vector  = (double *)calloc((size_t)meas_capacity,
                                                     sizeof(double));
    }
    if (bal_capacity > 0) {
        prob->balances = (RtoBalanceEquation *)calloc((size_t)bal_capacity,
                                                       sizeof(RtoBalanceEquation));
    }
}

void rto_recon_free(RtoReconciliationProblem *prob)
{
    int i;
    if (!prob) return;

    /* Free balance equation internal arrays */
    for (i = 0; i < prob->n_balances; i++) {
        free(prob->balances[i].measurement_indices);
        free(prob->balances[i].coefficients);
    }

    free(prob->measurements);
    free(prob->measurement_vector);
    free(prob->reconciled_vector);
    free(prob->balances);

    prob->measurements = NULL;
    prob->measurement_vector = NULL;
    prob->reconciled_vector = NULL;
    prob->balances = NULL;
}

int rto_recon_add_measurement(RtoReconciliationProblem *prob,
                               const char *tag, RtoMeasurementType type,
                               double value, double std_dev,
                               double lo_limit, double hi_limit)
{
    RtoMeasurement *meas;
    if (!prob || !prob->measurements || prob->n_measurements >= prob->capacity) {
        return -1;
    }

    meas = &prob->measurements[prob->n_measurements];
    memset(meas, 0, sizeof(*meas));

    if (tag) {
        strncpy(meas->tag, tag, sizeof(meas->tag) - 1);
        meas->tag[sizeof(meas->tag) - 1] = '\0';
    }
    meas->type = type;
    meas->measured_value = value;
    meas->reconciled_value = value;
    meas->std_dev = std_dev;
    meas->weight = (std_dev > 1e-12) ? 1.0 / (std_dev * std_dev) : 1e12;
    meas->lower_limit = lo_limit;
    meas->upper_limit = hi_limit;
    meas->has_gross_error = 0;
    meas->ge_type = RTO_GE_NONE;
    meas->index = prob->n_measurements;

    prob->measurement_vector[prob->n_measurements] = value;
    prob->reconciled_vector[prob->n_measurements] = value;

    prob->n_measurements++;
    return meas->index;
}

int rto_recon_add_balance(RtoReconciliationProblem *prob,
                           const char *name,
                           const int *meas_indices,
                           const double *coefficients,
                           int n_terms, double rhs, double tolerance)
{
    RtoBalanceEquation *bal;
    if (!prob || !prob->balances || prob->n_balances >= prob->bal_capacity) {
        return -1;
    }

    bal = &prob->balances[prob->n_balances];

    if (name) {
        strncpy(bal->name, name, sizeof(bal->name) - 1);
        bal->name[sizeof(bal->name) - 1] = '\0';
    }

    bal->n_terms = n_terms;
    bal->rhs = rhs;
    bal->tolerance = tolerance;
    bal->index = prob->n_balances;

    if (n_terms > 0) {
        bal->measurement_indices = (int *)malloc((size_t)n_terms * sizeof(int));
        bal->coefficients = (double *)malloc((size_t)n_terms * sizeof(double));

        if (bal->measurement_indices && bal->coefficients && meas_indices && coefficients) {
            memcpy(bal->measurement_indices, meas_indices, (size_t)n_terms * sizeof(int));
            memcpy(bal->coefficients, coefficients, (size_t)n_terms * sizeof(double));
        }
    }

    prob->n_balances++;
    return bal->index;
}

void rto_recon_update_measurements(RtoReconciliationProblem *prob,
                                    const double *values)
{
    int i;
    if (!prob || !values) return;

    for (i = 0; i < prob->n_measurements; i++) {
        prob->measurements[i].measured_value = values[i];
        prob->measurement_vector[i] = values[i];
        prob->reconciled_vector[i] = values[i];
    }
}

/* ==========================================================================
 * L5: Weighted Least Squares Data Reconciliation
 *
 * min (y - ŷ)ᵀ W (y - ŷ)
 * s.t.  A·ŷ = b
 *
 * where W = diag(1/σ²_i) is the inverse covariance matrix.
 *
 * Solution via matrix projection (Crowe's method):
 * ŷ = y - W⁻¹ Aᵀ (A W⁻¹ Aᵀ)⁻¹ (A y - b)
 *
 * This is a simplified implementation focusing on the reconciliation
 * concept. Full commercial implementations use sparse QR factorization.
 * ========================================================================== */

int rto_recon_solve(RtoReconciliationProblem *prob, int max_iter, double tol)
{
    int iter, i, j, k;
    int n, m;
    double *A, *W_inv;
    int converged = 0;

    if (!prob || prob->n_measurements <= 0) return -1;

    n = prob->n_measurements;
    m = prob->n_balances;

    if (m <= 0) {
        /* No balance equations — just copy measurements */
        for (i = 0; i < n; i++) {
            prob->reconciled_vector[i] = prob->measurement_vector[i];
            prob->measurements[i].reconciled_value = prob->measurement_vector[i];
        }
        prob->converged = 1;
        return 0;
    }

    /* Build constraint matrix A (m × n) */
    A = (double *)calloc((size_t)(m * n), sizeof(double));
    if (!A) return -1;

    for (k = 0; k < m; k++) {
        RtoBalanceEquation *bal = &prob->balances[k];
        for (i = 0; i < bal->n_terms; i++) {
            int col = bal->measurement_indices[i];
            A[k * n + col] = bal->coefficients[i];
        }
    }

    /* W⁻¹ = diag(σ²_i) */
    W_inv = (double *)calloc((size_t)n, sizeof(double));
    for (i = 0; i < n; i++) {
        double sigma = prob->measurements[i].std_dev;
        W_inv[i] = sigma * sigma; /* W⁻¹ = Σ = diag(σ²) */
    }

    /* Iterative solution: simple gradient descent on Lagrangian */
    /* L(ŷ, λ) = (y-ŷ)ᵀW(y-ŷ) + λᵀ(Aŷ - b) */
    /* ∂L/∂ŷ = -2W(y-ŷ) + Aᵀλ = 0 → ŷ = y - 0.5·W⁻¹Aᵀλ */
    /* ∂L/∂λ = Aŷ - b = 0 */

    /* Lagrange multiplier approach */
    double *lambda = (double *)calloc((size_t)m, sizeof(double));

    for (iter = 0; iter < max_iter; iter++) {
        /* Current imbalance: A·ŷ - b */
        double *imbalance = (double *)calloc((size_t)m, sizeof(double));
        for (k = 0; k < m; k++) {
            imbalance[k] = -prob->balances[k].rhs;
            RtoBalanceEquation *bal = &prob->balances[k];
            for (i = 0; i < bal->n_terms; i++) {
                int col = bal->measurement_indices[i];
                imbalance[k] += bal->coefficients[i] * prob->reconciled_vector[col];
            }
        }

        /* Compute A·W⁻¹·Aᵀ */
        double *AWA = (double *)calloc((size_t)(m * m), sizeof(double));
        for (k = 0; k < m; k++) {
            for (j = 0; j < m; j++) {
                double sum = 0.0;
                for (i = 0; i < n; i++) {
                    sum += A[k * n + i] * W_inv[i] * A[j * n + i];
                }
                AWA[k * m + j] = sum;
            }
        }

        /* Regularize for numerical stability */
        for (k = 0; k < m; k++) AWA[k * m + k] += 1e-10;

        /* Solve AWA · Δλ = -2·imbalance via simple Jacobi iteration */
        double *delta_lambda = (double *)calloc((size_t)m, sizeof(double));
        int inner;
        for (inner = 0; inner < 10; inner++) {
            for (k = 0; k < m; k++) {
                double sum = -2.0 * imbalance[k];
                for (j = 0; j < m; j++) {
                    if (j != k) sum -= AWA[k * m + j] * lambda[j];
                }
                if (fabs(AWA[k * m + k]) > 1e-12) {
                    delta_lambda[k] = (sum / AWA[k * m + k]) - lambda[k];
                }
                lambda[k] += 0.5 * delta_lambda[k];
            }
        }

        /* Update reconciled values: ŷ = y - 0.5·W⁻¹·Aᵀ·λ */
        for (i = 0; i < n; i++) {
            double sum = 0.0;
            for (k = 0; k < m; k++) {
                sum += A[k * n + i] * lambda[k];
            }
            prob->reconciled_vector[i] = prob->measurement_vector[i] -
                                         0.5 * W_inv[i] * sum;
        }

        /* Check convergence */
        double max_adj = 0.0;
        for (i = 0; i < n; i++) {
            double adj = fabs(prob->reconciled_vector[i] -
                              prob->measurements[i].reconciled_value);
            if (adj > max_adj) max_adj = adj;
            prob->measurements[i].reconciled_value = prob->reconciled_vector[i];
            prob->measurements[i].adjustment = prob->reconciled_vector[i] -
                                                prob->measurements[i].measured_value;
        }

        if (max_adj < tol) {
            converged = 1;
            free(imbalance);
            free(AWA);
            free(delta_lambda);
            break;
        }

        free(imbalance);
        free(AWA);
        free(delta_lambda);
    }

    /* Compute objective value */
    prob->objective_value = 0.0;
    for (i = 0; i < n; i++) {
        double diff = prob->measurement_vector[i] - prob->reconciled_vector[i];
        prob->objective_value += prob->measurements[i].weight * diff * diff;
    }

    prob->n_iterations = iter;
    prob->converged = converged;

    free(lambda);
    free(A);
    free(W_inv);
    return 0;
}

/* ==========================================================================
 * L5: Gross Error Detection — Measurement Test
 * ========================================================================== */

RtoGrossErrorResult rto_recon_gross_error_test(
    const RtoReconciliationProblem *prob,
    int measurement_index,
    double confidence_level)
{
    RtoGrossErrorResult result;
    const RtoMeasurement *meas;
    double z_stat, z_crit;

    memset(&result, 0, sizeof(result));

    if (!prob || measurement_index < 0 ||
        measurement_index >= prob->n_measurements) {
        return result;
    }

    meas = &prob->measurements[measurement_index];
    result.measurement_index = measurement_index;
    result.confidence_level = confidence_level;

    /* Measurement test statistic */
    if (meas->std_dev > 1e-12) {
        z_stat = fabs(meas->measured_value - meas->reconciled_value) /
                 meas->std_dev;
    } else {
        z_stat = 0.0;
    }

    result.test_statistic = z_stat;

    /* Critical value from normal distribution:
     * For 95%: z = 1.96, for 99%: z = 2.576 */
    if (confidence_level >= 0.99) {
        z_crit = 2.576;
    } else if (confidence_level >= 0.95) {
        z_crit = 1.96;
    } else if (confidence_level >= 0.90) {
        z_crit = 1.645;
    } else {
        z_crit = 1.0;
    }
    result.critical_value = z_crit;

    result.has_gross_error = (z_stat > z_crit) ? 1 : 0;

    if (result.has_gross_error) {
        /* Determine error type based on residual pattern */
        double residual = meas->measured_value - meas->reconciled_value;
        if (fabs(residual) > 5.0 * meas->std_dev) {
            result.error_type = RTO_GE_OUTLIER;
        } else if (fabs(residual) > 3.0 * meas->std_dev) {
            result.error_type = RTO_GE_BIAS;
        } else {
            result.error_type = RTO_GE_DRIFT;
        }
        result.estimated_bias = residual;
    }

    /* Approximate p-value: P(|Z| > z_stat) = 2·(1 - Φ(z_stat)) */
    /* Simple approximation */
    result.p_value = 2.0 * exp(-0.5 * z_stat * z_stat);
    if (result.p_value > 1.0) result.p_value = 1.0;

    return result;
}

/* ==========================================================================
 * L5: Global Test
 * ========================================================================== */

double rto_recon_global_test(const RtoReconciliationProblem *prob,
                              int *reject_h0, double alpha)
{
    double chi_sq;
    int i, df;

    if (!prob) {
        if (reject_h0) *reject_h0 = 0;
        return 0.0;
    }

    chi_sq = 0.0;
    for (i = 0; i < prob->n_measurements; i++) {
        double diff = prob->measurement_vector[i] - prob->reconciled_vector[i];
        double sigma = prob->measurements[i].std_dev;
        if (sigma > 1e-12) {
            double z = diff / sigma;
            chi_sq += z * z;
        }
    }

    df = prob->n_balances;
    if (df <= 0) df = 1;

    /* Critical χ² value approximation:
     * For large df: χ²_{α}(df) ≈ df + z_{1-α}·√(2·df) */
    double z_crit;
    if (alpha >= 0.99) z_crit = 2.326;
    else if (alpha >= 0.95) z_crit = 1.645;
    else z_crit = 1.0;

    double chi_crit = (double)df + z_crit * sqrt(2.0 * (double)df);

    if (reject_h0) *reject_h0 = (chi_sq > chi_crit) ? 1 : 0;

    return chi_sq;
}

/* ==========================================================================
 * L2: Observability and Redundancy
 * ========================================================================== */

void rto_recon_classify_observability(RtoReconciliationProblem *prob)
{
    int i, k;
    if (!prob) return;

    /* Simple heuristic: a measurement is observable if it appears
     * in at least one balance equation. */
    for (i = 0; i < prob->n_measurements; i++) {
        if (prob->measurements[i].type == RTO_MEAS_MEASURED) {
            int in_balance = 0;
            for (k = 0; k < prob->n_balances; k++) {
                int j;
                RtoBalanceEquation *bal = &prob->balances[k];
                for (j = 0; j < bal->n_terms; j++) {
                    if (bal->measurement_indices[j] == i) {
                        in_balance = 1;
                        break;
                    }
                }
                if (in_balance) break;
            }

            if (in_balance) {
                prob->measurements[i].type = RTO_MEAS_REDUNDANT;
            }
        } else if (prob->measurements[i].type == RTO_MEAS_UNMEASURED) {
            int in_balance = 0;
            for (k = 0; k < prob->n_balances; k++) {
                int j;
                RtoBalanceEquation *bal = &prob->balances[k];
                for (j = 0; j < bal->n_terms; j++) {
                    if (bal->measurement_indices[j] == i) {
                        in_balance = 1;
                        break;
                    }
                }
                if (in_balance) break;
            }

            if (in_balance) {
                prob->measurements[i].type = RTO_MEAS_OBSERVABLE;
            }
        }
    }
}

int rto_recon_redundancy(const RtoReconciliationProblem *prob)
{
    if (!prob) return 0;
    /* Redundancy = number of measured variables - number of independent balances */
    int n_measured = 0;
    int i;

    for (i = 0; i < prob->n_measurements; i++) {
        if (prob->measurements[i].type == RTO_MEAS_MEASURED ||
            prob->measurements[i].type == RTO_MEAS_REDUNDANT) {
            n_measured++;
        }
    }

    int redundancy = n_measured - prob->n_balances;
    return (redundancy > 0) ? redundancy : 0;
}

/* ==========================================================================
 * L5: Parameter Estimation via Gauss-Newton
 * ========================================================================== */

void rto_param_est_init(RtoParameterEstimation *est,
                         int n_params, int n_meas)
{
    if (!est) return;
    memset(est, 0, sizeof(*est));
    est->n_params = n_params;
    est->n_measurements = n_meas;

    if (n_params > 0) {
        est->params = (double *)calloc((size_t)n_params, sizeof(double));
        est->param_lb = (double *)calloc((size_t)n_params, sizeof(double));
        est->param_ub = (double *)calloc((size_t)(n_params), sizeof(double));
        est->param_std_err = (double *)calloc((size_t)n_params, sizeof(double));
        est->hessian_approx = (double *)calloc((size_t)(n_params * n_params),
                                                sizeof(double));
        /* Set default bounds */
        int i;
        for (i = 0; i < n_params; i++) {
            est->param_lb[i] = -1e6;
            est->param_ub[i] = 1e6;
        }
    }
    if (n_meas > 0 && n_params > 0) {
        est->sensitivity_matrix = (double *)calloc((size_t)(n_meas * n_params),
                                                    sizeof(double));
    }
}

void rto_param_est_free(RtoParameterEstimation *est)
{
    if (!est) return;
    free(est->params);
    free(est->param_lb);
    free(est->param_ub);
    free(est->param_std_err);
    free(est->sensitivity_matrix);
    free(est->hessian_approx);
    est->params = NULL;
    est->param_lb = NULL;
    est->param_ub = NULL;
    est->param_std_err = NULL;
    est->sensitivity_matrix = NULL;
    est->hessian_approx = NULL;
}

int rto_param_est_gauss_newton(RtoParameterEstimation *est,
                                double *params,
                                void (*model_func)(const double *params,
                                                    double *y_model,
                                                    void *user_data),
                                void (*sensitivity_func)(const double *params,
                                                          double *J,
                                                          void *user_data),
                                const double *y_measured,
                                void *user_data,
                                int max_iter, double tol)
{
    int iter, i, j, k;
    int np, nm;
    double *y_model, *residuals, *J, *JTJ, *JTr, *delta_p;

    if (!est || !params || !model_func || !y_measured) return -1;

    np = est->n_params;
    nm = est->n_measurements;

    y_model = (double *)calloc((size_t)nm, sizeof(double));
    residuals = (double *)calloc((size_t)nm, sizeof(double));
    J = (double *)calloc((size_t)(nm * np), sizeof(double));
    JTJ = (double *)calloc((size_t)(np * np), sizeof(double));
    JTr = (double *)calloc((size_t)np, sizeof(double));
    delta_p = (double *)calloc((size_t)np, sizeof(double));

    if (!y_model || !residuals || !J || !JTJ || !JTr || !delta_p) {
        free(y_model); free(residuals); free(J);
        free(JTJ); free(JTr); free(delta_p);
        return -1;
    }

    for (iter = 0; iter < max_iter; iter++) {
        /* Evaluate model and residuals */
        model_func(params, y_model, user_data);
        for (i = 0; i < nm; i++) {
            residuals[i] = y_measured[i] - y_model[i];
        }

        /* Compute sensitivity matrix (Jacobian of model w.r.t. params) */
        if (sensitivity_func) {
            sensitivity_func(params, J, user_data);
        } else {
            /* Finite difference approximation */
            double h = 1e-6;
            double *params_pert = (double *)malloc((size_t)np * sizeof(double));
            double *y_plus = (double *)malloc((size_t)nm * sizeof(double));
            double *y_minus = (double *)malloc((size_t)nm * sizeof(double));
            if (params_pert && y_plus && y_minus) {
                memcpy(params_pert, params, (size_t)np * sizeof(double));
                for (j = 0; j < np; j++) {
                    double orig = params[j];
                    params_pert[j] = orig + h;
                    model_func(params_pert, y_plus, user_data);
                    params_pert[j] = orig - h;
                    model_func(params_pert, y_minus, user_data);
                    for (i = 0; i < nm; i++) {
                        J[i * np + j] = (y_plus[i] - y_minus[i]) / (2.0 * h);
                    }
                    params_pert[j] = orig;
                }
            }
            free(params_pert);
            free(y_plus);
            free(y_minus);
        }

        /* Form normal equations: JᵀJ · δp = Jᵀr */
        memset(JTJ, 0, (size_t)(np * np) * sizeof(double));
        memset(JTr, 0, (size_t)np * sizeof(double));

        for (j = 0; j < np; j++) {
            for (k = 0; k < np; k++) {
                double sum = 0.0;
                for (i = 0; i < nm; i++) {
                    sum += J[i * np + j] * J[i * np + k];
                }
                JTJ[j * np + k] = sum;
            }
            /* Regularize */
            JTJ[j * np + j] += 1e-8;

            double sum_r = 0.0;
            for (i = 0; i < nm; i++) {
                sum_r += J[i * np + j] * residuals[i];
            }
            JTr[j] = sum_r;
        }

        /* Solve JTJ · delta_p = JTr (Gauss-Newton step) */
        /* Simple Gauss-Seidel for symmetric positive definite JTJ */
        for (j = 0; j < np; j++) delta_p[j] = 0.0;

        for (k = 0; k < 20; k++) { /* inner iterations */
            for (j = 0; j < np; j++) {
                double sum = JTr[j];
                for (i = 0; i < np; i++) {
                    if (i != j) sum -= JTJ[j * np + i] * delta_p[i];
                }
                if (fabs(JTJ[j * np + j]) > 1e-12) {
                    delta_p[j] = sum / JTJ[j * np + j];
                }
            }
        }

        /* Update parameters */
        double max_change = 0.0;
        for (j = 0; j < np; j++) {
            double step = delta_p[j];
            /* Clip to avoid overshoot */
            if (step > 1.0) step = 1.0;
            if (step < -1.0) step = -1.0;

            params[j] += step;

            /* Project onto bounds */
            if (params[j] < est->param_lb[j]) params[j] = est->param_lb[j];
            if (params[j] > est->param_ub[j]) params[j] = est->param_ub[j];

            if (fabs(step) > max_change) max_change = fabs(step);
        }

        /* Check convergence */
        if (max_change < tol) {
            est->converged = 1;
            est->n_iterations = iter + 1;
            break;
        }
    }

    /* Compute residual norm and R² */
    model_func(params, y_model, user_data);
    est->residual_norm = 0.0;
    for (i = 0; i < nm; i++) {
        double r = y_measured[i] - y_model[i];
        est->residual_norm += r * r;
    }
    est->r_squared = rto_param_est_r_squared(y_measured, y_model, nm);

    /* Store approximate Hessian (JTJ) and parameter standard errors */
    for (j = 0; j < np; j++) {
        for (k = 0; k < np; k++) {
            est->hessian_approx[j * np + k] = JTJ[j * np + k];
        }
        /* Standard error from diagonal of inverse */
        double diag = JTJ[j * np + j];
        est->param_std_err[j] = (diag > 1e-12) ? sqrt(1.0 / diag) : 1e6;
    }

    if (iter >= max_iter) est->n_iterations = max_iter;

    free(y_model);
    free(residuals);
    free(J);
    free(JTJ);
    free(JTr);
    free(delta_p);
    return 0;
}

/* ==========================================================================
 * L5: Model Quality Metrics
 * ========================================================================== */

double rto_param_est_r_squared(const double *y_measured,
                                const double *y_predicted, int n)
{
    double ss_res, ss_tot, y_mean;
    int i;

    if (!y_measured || !y_predicted || n <= 0) return 0.0;

    y_mean = 0.0;
    for (i = 0; i < n; i++) y_mean += y_measured[i];
    y_mean /= (double)n;

    ss_res = 0.0;
    ss_tot = 0.0;
    for (i = 0; i < n; i++) {
        double r = y_measured[i] - y_predicted[i];
        double t = y_measured[i] - y_mean;
        ss_res += r * r;
        ss_tot += t * t;
    }

    if (ss_tot < 1e-15) return 1.0;
    return 1.0 - ss_res / ss_tot;
}

double rto_param_est_aic(const double *y_measured,
                          const double *y_predicted,
                          int n, int n_params)
{
    double rss;
    int i;

    if (!y_measured || !y_predicted || n <= 0) return 0.0;

    rss = 0.0;
    for (i = 0; i < n; i++) {
        double r = y_measured[i] - y_predicted[i];
        rss += r * r;
    }

    /* AIC = n·ln(RSS/n) + 2·k */
    double sigma2 = rss / (double)n;
    if (sigma2 < 1e-15) sigma2 = 1e-15;

    return (double)n * log(sigma2) + 2.0 * (double)n_params;
}

/* ==========================================================================
 * Parameter Filtering
 * ========================================================================== */

void rto_param_filter(double *p_filtered, const double *p_new,
                       int n_params, double alpha)
{
    int i;
    if (!p_filtered || !p_new || n_params <= 0) return;

    for (i = 0; i < n_params; i++) {
        p_filtered[i] = alpha * p_new[i] + (1.0 - alpha) * p_filtered[i];
    }
}

/* ==========================================================================
 * Name Functions
 * ========================================================================== */

const char *rto_meas_type_name(RtoMeasurementType type)
{
    switch (type) {
    case RTO_MEAS_MEASURED:   return "MEASURED";
    case RTO_MEAS_UNMEASURED: return "UNMEASURED";
    case RTO_MEAS_VIRTUAL:    return "VIRTUAL";
    case RTO_MEAS_REDUNDANT:  return "REDUNDANT";
    case RTO_MEAS_OBSERVABLE: return "OBSERVABLE";
    default:                  return "UNKNOWN";
    }
}

const char *rto_ge_type_name(RtoGrossErrorType type)
{
    switch (type) {
    case RTO_GE_NONE:        return "NONE";
    case RTO_GE_BIAS:        return "BIAS";
    case RTO_GE_DRIFT:       return "DRIFT";
    case RTO_GE_OUTLIER:     return "OUTLIER";
    case RTO_GE_LOST_SIGNAL: return "LOST_SIGNAL";
    case RTO_GE_NOISE_SPIKE: return "NOISE_SPIKE";
    default:                 return "UNKNOWN";
    }
}
