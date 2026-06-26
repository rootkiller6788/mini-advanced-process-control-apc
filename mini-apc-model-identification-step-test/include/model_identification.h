/**
 * @file model_identification.h
 * @brief Process Model Identification via Step Test - Core API
 *
 * This header defines the fundamental data structures and functions for
 * process model identification from step test data, covering:
 *
 * L1 - Definitions:
 *   - First-Order Plus Dead Time (FOPDT): K, tau, theta
 *   - Second-Order Plus Dead Time (SOPDT): K, tau1, tau2, theta, zeta
 *   - Integrator Plus Dead Time (IPDT): Ki, theta
 *   - Double Integrator Plus Dead Time (DIPDT)
 *   - Process Reaction Curve (PRC)
 *
 * L2 - Core Concepts:
 *   - Open-loop step testing methodology
 *   - Process Reaction Curve analysis
 *   - Area method (Astrom-Hagglund)
 *   - Two-point method (Sundaresan-Krishnaswamy)
 *   - Time-constant estimation from transient data
 *   - Dead time estimation from initial delay
 *   - Gain estimation from steady-state
 *
 * References:
 *   - Astrom & Hagglund, PID Controllers: Theory, Design, and Tuning, 1995
 *   - Seborg, Edgar, Mellichamp, Process Dynamics and Control, 4th ed, 2016
 *   - Ljung, System Identification: Theory for the User, 2nd ed, 1999
 *
 * Course Alignment:
 *   - MIT 6.302: Feedback Systems
 *   - Stanford ENGR205: Process Control
 *   - Purdue ME 575: Industrial Control
 *   - RWTH Aachen: Industrial Control Systems
 */

#ifndef MODEL_IDENTIFICATION_H
#define MODEL_IDENTIFICATION_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

/* ============================================================================
 * L1 - Core Definitions: Process Model Structures
 * ============================================================================
 */

typedef struct {
    double K;     /**< Steady-state gain */
    double tau;   /**< Time constant, tau > 0 */
    double theta; /**< Dead time, theta >= 0 */
} MIFOPDT;
#define MIFOPDT_TYPE_DEFINED

typedef struct {
    double K;      /**< Steady-state gain */
    double tau1;   /**< First (dominant) time constant */
    double tau2;   /**< Second time constant */
    double theta;  /**< Dead time */
} MISOPDTOver;

typedef struct {
    double K;      /**< Steady-state gain */
    double wn;     /**< Natural frequency (rad/time) */
    double zeta;   /**< Damping ratio, 0 < zeta < 1 */
    double theta;  /**< Dead time */
} MISOPDTUnder;

typedef struct {
    double Ki;     /**< Integrating gain */
    double theta;  /**< Dead time */
} MIIPDT;
#define MIIPDT_TYPE_DEFINED

typedef struct {
    double Kii;    /**< Double integrating gain */
    double theta;  /**< Dead time */
} MIDIPDT;
#define MIDIPDT_TYPE_DEFINED

/** FOPDT with ITAE-optimal parameterization.
 *  Alternative for setpoint-tracking-optimized tuning. */
typedef struct {
    double K;
    double tau;
    double theta;
    double itae_tau;
    double itae_ratio;
} MIFOPDT_ITAE;

typedef enum {
    MI_MODEL_NONE = 0,
    MI_MODEL_FOPDT,
    MI_MODEL_SOPDT_OVER,
    MI_MODEL_SOPDT_UNDER,
    MI_MODEL_IPDT,
    MI_MODEL_DIPDT,
    MI_MODEL_FOPDT_ITAE,
    MI_MODEL_COUNT
} MIModelType;

typedef enum {
    MI_METHOD_NONE            = 0,
    MI_METHOD_AREA            = 1 << 0,
    MI_METHOD_TWO_POINT       = 1 << 1,
    MI_METHOD_LEAST_SQUARES   = 1 << 2,
    MI_METHOD_INSTRUMENTAL_VAR = 1 << 3,
    MI_METHOD_PREDICTION_ERROR = 1 << 4,
    MI_METHOD_SUBSPACE        = 1 << 5,
    MI_METHOD_RLS             = 1 << 6,
    MI_METHOD_ELS             = 1 << 7,
    MI_METHOD_IV4             = 1 << 8,
    MI_METHOD_ML              = 1 << 9,
    MI_METHOD_ALL             = 0xFFFF
} MIMethodFlags;

/* ===================================================================
 * Data Buffer for Step Test Measurements
 * =================================================================== */

typedef struct {
    double *u_data;
    double *y_data;
    double *t_data;
    size_t  capacity;
    size_t  length;
    double  Ts;
    double  u0;
    double  y0;
    double  step_time;
    double  step_amp;
} MIDataBuffer;

/* ===================================================================
 * Identification Result
 * =================================================================== */

typedef struct {
    MIModelType model_type;
    union {
        MIFOPDT      fopdt;
        MISOPDTOver  sopdt_over;
        MISOPDTUnder sopdt_under;
        MIIPDT       ipdt;
        MIDIPDT      dipdt;
        MIFOPDT_ITAE fopdt_itae;
    } model;
    double ss_residual;
    double rmse;
    double r_squared;
    double fit_percent;
    double aic;
    double bic;
    double ss_total;
    int    converged;
    int    iterations;
    int    n_params;
} MIModelResult;

/* ===================================================================
 * Buffer Management API
 * =================================================================== */

MIDataBuffer *mi_buffer_alloc(size_t capacity, double Ts);
void mi_buffer_free(MIDataBuffer *buf);
int mi_buffer_append(MIDataBuffer *buf, double u, double y);
int mi_buffer_append_timed(MIDataBuffer *buf, double t, double u, double y);
size_t mi_buffer_trim_to_step(MIDataBuffer *buf);
size_t mi_buffer_index_at_time(const MIDataBuffer *buf, double t_after);
int mi_buffer_detrend(MIDataBuffer *buf);
double mi_buffer_steady_state(const MIDataBuffer *buf, size_t n_tail);
double mi_buffer_snr(const MIDataBuffer *buf);
int mi_buffer_fill_fopdt_sim(MIDataBuffer *buf, const MIFOPDT *fopdt,
                             double du, double noise_std);

/* ===================================================================
 * Core Identification API
 * =================================================================== */

/** FOPDT via Area Method (Astrom & Hagglund, 1995).
 *  tau = sqrt(2*A1 - A0^2), theta = A0 - tau. */
int mi_identify_fopdt_area(const MIDataBuffer *data, MIModelResult *result);

/** FOPDT via Two-Point Method (Sundaresan & Krishnaswamy, 1978).
 *  tau = 1.5*(t63 - t28), theta = t63 - tau. */
int mi_identify_fopdt_twopoint(const MIDataBuffer *data, MIModelResult *result);

/** Overdamped SOPDT via Harriott method. Uses t73 and t46. */
int mi_identify_sopdt_harriott(const MIDataBuffer *data, MIModelResult *result);

/** Underdamped SOPDT from peak analysis. */
int mi_identify_sopdt_underdamped(const MIDataBuffer *data, MIModelResult *result);

/** IPDT via slope regression on ramp region. */
int mi_identify_ipdt(const MIDataBuffer *data, MIModelResult *result);

/** DIPDT via quadratic regression. */
int mi_identify_dipdt(const MIDataBuffer *data, MIModelResult *result);

/** Online recursive identification with forgetting factor lambda. */
int mi_identify_online(const MIDataBuffer *data, const MIModelResult *prev,
                       MIModelResult *result, double lambda);

/** FOPDT via least squares on ARX discretization. */
int mi_identify_fopdt_ls(const MIDataBuffer *data, MIModelResult *result);

/** FOPDT via 3-point Smith method. */
int mi_identify_fopdt_smith(const MIDataBuffer *data, MIModelResult *result);

/** FOPDT via Inflection Point method. */
int mi_identify_fopdt_inflection(const MIDataBuffer *data, MIModelResult *result);

/* ===================================================================
 * Model Simulation API
 * =================================================================== */

void mi_simulate_fopdt(const MIFOPDT *fopdt, double du,
                       double dt, size_t n_steps, double *y_out);
void mi_simulate_sopdt_over(const MISOPDTOver *sopdt, double du,
                            double dt, size_t n_steps, double *y_out);
void mi_simulate_sopdt_under(const MISOPDTUnder *sopdt, double du,
                             double dt, size_t n_steps, double *y_out);
void mi_simulate_ipdt(const MIIPDT *ipdt, double du,
                      double dt, size_t n_steps, double *y_out);
double mi_evaluate_step_response(MIModelType model_type, const void *model_ptr,
                                 double du, double t);
double mi_fopdt_normalized_response(const MIFOPDT *fopdt, double t);
double mi_fopdt_time_at_fraction(const MIFOPDT *fopdt, double fraction);
double mi_estimate_deadtime(const MIDataBuffer *data, double threshold);

/* ===================================================================
 * Model Comparison and Selection
 * =================================================================== */

int mi_model_compare(const MIModelResult *a, const MIModelResult *b);
double mi_compute_iae(const MIDataBuffer *data, const MIModelResult *result);
double mi_compute_ise(const MIDataBuffer *data, const MIModelResult *result);
double mi_compute_itae(const MIDataBuffer *data, const MIModelResult *result);
void mi_result_print(const MIModelResult *result, FILE *fp);
double mi_gain_confidence_interval(const MIDataBuffer *data,
                                   const MIModelResult *result);
int mi_cross_validate(const MIDataBuffer *data, MIModelResult *result);
int mi_residual_dof(const MIDataBuffer *data, const MIModelResult *result);
double mi_f_test(const MIModelResult *simple, const MIModelResult *complex,
                 int n_data);
int mi_residual_whiteness_test(const MIDataBuffer *data,
                               const MIModelResult *result,
                               int max_lag, double *lb_stat);

#endif /* MODEL_IDENTIFICATION_H */
