/**
 * @file gpc_adaptive.h
 * @brief Adaptive Generalized Predictive Control
 *
 * Reference: Clarke, D.W., Mohtadi, C. (1989)
 *   "Properties of Generalized Predictive Control"
 *   Automatica, 25(6), pp. 859-875.
 *
 * Reference: Astrom, K.J., Wittenmark, B. (2013)
 *   "Adaptive Control", Dover Publications, 2nd Edition.
 *
 * Knowledge Coverage:
 *   L5: Adaptive GPC with online parameter estimation
 *   L7: Self-tuning regulator for industrial processes
 *   L8: Time-varying systems, gain scheduling vs. adaptation
 *   L8: Stability of adaptive predictive control
 *
 * Course Mapping:
 *   MIT 2.171: Adaptive Control
 *   Stanford ENGR205: Self-tuning control
 *   Berkeley ME233: Adaptive predictive control
 */

#ifndef GPC_ADAPTIVE_H
#define GPC_ADAPTIVE_H

#include "gpc_core.h"
#include "gpc_model.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================*
 * L5: Adaptive GPC Controller                                               *
 *===========================================================================*/

/**
 * Adaptive GPC controller state.
 *
 * Combines online system identification (RLS) with GPC control.
 * At each sampling instant:
 *   1. Update CARIMA model parameters via RLS
 *   2. Recompute step response and G matrix
 *   3. Solve GPC optimization
 *   4. Apply first control move
 *
 * This is a self-tuning regulator (STR) where the model is continually
 * updated from process data.
 */
typedef struct {
    gpc_state_t        gpc_state;     /**< GPC controller state             */
    gpc_config_t       gpc_config;    /**< GPC tuning parameters            */
    gpc_rls_state_t    rls_state;     /**< Online parameter estimator       */
    gpc_carima_model_t current_model; /**< Current identified model         */
    gpc_carima_model_t initial_model; /**< Initial model (prior knowledge)  */

    uint32_t na;                      /**< A-polynomial order               */
    uint32_t nb;                      /**< B-polynomial order               */
    uint32_t delay;                   /**< Input delay                      */
    double   lambda_forgetting;       /**< RLS forgetting factor            */

    /** Covariance reset mechanism */
    bool     covariance_reset_enabled;
    uint32_t covariance_reset_interval; /**< Reset P every N steps          */
    double   covariance_condition_limit; /**< Max condition number before reset */

    /** Model validation */
    double   pred_error_sum;          /**< Accumulated prediction error     */
    double   pred_error_sq_sum;       /**< Accumulated squared error        */
    uint32_t pred_error_count;        /**< Number of error samples          */

    /** Excitation monitoring */
    bool     persist_excitation;      /**< Whether to inject excitation     */
    double   excitation_amplitude;    /**< Amplitude of probing signal      */
    double   excitation_frequency;    /**< Frequency of probing signal      */

    /** Performance monitoring */
    double   recent_rmse;             /**< Moving window RMSE               */
    double   parameter_drift_norm;    /**< ||theta(t) - theta(t-N)||        */
    uint32_t window_size;             /**< Monitoring window size           */

    /** State */
    bool     initialized;             /**< Whether controller is ready      */
    bool     identification_frozen;   /**< Whether ID is paused             */
    uint32_t step_counter;            /**< Steps since start/reset          */
} gpc_adaptive_t;

/**
 * Adaptive GPC configuration.
 */
typedef struct {
    gpc_config_t gpc_config;          /**< GPC tuning parameters            */
    uint32_t na;                      /**< A-polynomial order               */
    uint32_t nb;                      /**< B-polynomial order               */
    uint32_t delay;                   /**< Input delay                      */
    double   lambda_forgetting;       /**< Forgetting factor [0.9, 0.999]   */
    double   initial_covariance;      /**< P(0) = delta * I scaling         */
    bool     enable_covariance_reset; /**< Enable periodic P reset          */
    uint32_t covariance_reset_interval;
    double   cov_condition_limit;
    bool     enable_excitation;       /**< Enable probing signal injection  */
    double   excitation_amplitude;
    double   excitation_frequency;
    uint32_t window_size;             /**< Monitoring window                */
} gpc_adaptive_config_t;

/*===========================================================================*
 * L8: Gain-Scheduled GPC                                                    *
 *===========================================================================*/

/**
 * Gain-scheduled GPC controller.
 *
 * Instead of online identification, maintains a bank of pre-identified
 * models at different operating points. The active model is selected
 * (or interpolated) based on the current operating condition.
 *
 * Advantage: no identification delay, guaranteed model quality.
 * Disadvantage: requires prior identification at multiple operating points.
 */
typedef struct {
    gpc_carima_model_t* models;       /**< Array of models per OP           */
    double*             op_points;    /**< Scheduling variable values       */
    uint32_t            num_models;   /**< Number of models in bank         */

    gpc_state_t         gpc_state;    /**< GPC controller state             */
    gpc_config_t        gpc_config;   /**< GPC tuning parameters            */

    uint32_t            active_index; /**< Currently active model index     */
    double              current_op;   /**< Current operating point value    */

    /** Interpolation mode */
    bool                interpolate;  /**< Interpolate between models       */
    gpc_carima_model_t  interpolated; /**< Interpolated model (if enabled)  */
} gpc_gain_scheduled_t;

/*===========================================================================*
 * L8: Robust Adaptive GPC                                                   *
 *===========================================================================*/

/**
 * Robust adaptive GPC enhancements.
 *
 * Addresses practical issues in adaptive control:
 *   - Parameter drift during low excitation
 *   - Bursting phenomena
 *   - Robustness to unmodeled dynamics
 *
 * Techniques implemented:
 *   - Dead-zone on prediction error
 *   - Parameter projection
 *   - Conditional updating (only update when informative data)
 *   - Leakage in covariance update
 */
typedef struct {
    bool     deadzone_enabled;
    double   deadzone_threshold;      /**< |eps| < threshold -> no update   */

    bool     projection_enabled;
    double*  param_min;               /**< Minimum parameter values         */
    double*  param_max;               /**< Maximum parameter values         */

    bool     conditional_update_enabled;
    double   min_regressor_norm;      /**< Minimum ||phi|| to update        */

    bool     leakage_enabled;
    double   leakage_factor;          /**< Trace(P) leakage [0, 1]          */
} gpc_robust_adaptive_t;

/*===========================================================================*
 * Public API: Adaptive GPC                                                   *
 *===========================================================================*/

/**
 * Initialize adaptive GPC configuration with defaults.
 */
void
gpc_adaptive_config_init(gpc_adaptive_config_t* config);

/**
 * Initialize adaptive GPC controller.
 *
 * Allocates all internal structures:
 *   - GPC state for receding-horizon optimization
 *   - RLS estimator for online identification
 *   - Initial CARIMA model
 *
 * O(N2^2 + (na+nb)^3).
 */
gpc_status_t
gpc_adaptive_init(gpc_adaptive_t* agpc,
                  const gpc_adaptive_config_t* config,
                  const gpc_carima_model_t* initial_model);

/**
 * Execute one step of adaptive GPC control.
 *
 * Full cycle:
 *   1. Update RLS with new measurement (y_meas, last_u)
 *   2. Extract updated CARIMA model
 *   3. Rebuild step response and G matrix
 *   4. Recompute Hessian H
 *   5. Solve GPC optimization for Delta_u
 *   6. Apply first element: u = u_prev + Delta_u[0]
 *   7. Update performance monitors
 *
 * O(NU^3 + N2*NU + (na+nb)^2) per step.
 */
gpc_status_t
gpc_adaptive_step(gpc_adaptive_t* agpc,
                  double setpoint, double y_meas,
                  double* u_out);

/**
 * Freeze/unfreeze identification.
 *
 * When frozen, RLS updates are skipped and the last model is used.
 * Useful during known process upsets or sensor failures.
 */
void
gpc_adaptive_freeze_id(gpc_adaptive_t* agpc, bool freeze);

/**
 * Reset adaptive controller.
 *
 * Re-initializes RLS covariance to P(0) and clears error statistics.
 * Does NOT reset model parameters (retains current estimate).
 */
void
gpc_adaptive_reset(gpc_adaptive_t* agpc);

/**
 * Get current identified model.
 */
void
gpc_adaptive_get_model(const gpc_adaptive_t* agpc,
                       gpc_carima_model_t* model);

/**
 * Get current identification quality metrics.
 */
void
gpc_adaptive_get_id_quality(const gpc_adaptive_t* agpc,
                            double* rmse, double* param_drift);

/**
 * Free adaptive GPC controller memory.
 */
void
gpc_adaptive_free(gpc_adaptive_t* agpc);

/*===========================================================================*
 * Public API: Gain-Scheduled GPC                                            *
 *===========================================================================*/

/**
 * Initialize gain-scheduled GPC.
 *
 * @param gs          Gain-scheduled controller
 * @param models      Array of pre-identified models
 * @param op_points   Operating points (must be sorted ascending)
 * @param num_models  Number of models/operating points
 * @param config      GPC tuning parameters
 */
gpc_status_t
gpc_gs_init(gpc_gain_scheduled_t* gs,
            const gpc_carima_model_t* models,
            const double* op_points,
            uint32_t num_models,
            const gpc_config_t* config);

/**
 * Select or interpolate model based on current operating point.
 *
 * If interpolate flag is set, performs linear interpolation between
 * the two nearest models. Otherwise, selects the nearest model.
 */
gpc_status_t
gpc_gs_schedule(gpc_gain_scheduled_t* gs, double op_point);

/**
 * Execute one step of gain-scheduled GPC.
 * Calls gpc_gs_schedule then gpc_control_step.
 */
gpc_status_t
gpc_gs_step(gpc_gain_scheduled_t* gs,
            double setpoint, double y_meas, double op_point,
            double* u_out);

/**
 * Free gain-scheduled GPC controller.
 */
void
gpc_gs_free(gpc_gain_scheduled_t* gs);

/*===========================================================================*
 * Public API: Robust Adaptive                                               *
 *===========================================================================*/

/** Initialize robust adaptive configuration. */
void
gpc_robust_adaptive_init(gpc_robust_adaptive_t* ra);

/**
 * RLS update with robust modifications.
 *
 * Applies dead-zone, parameter projection, conditional update,
 * and covariance leakage as configured.
 *
 * Returns prediction error.
 */
double
gpc_robust_rls_update(gpc_rls_state_t* state,
                      const gpc_robust_adaptive_t* robust,
                      double y_new, double u_new);

#ifdef __cplusplus
}
#endif

#endif /* GPC_ADAPTIVE_H */
