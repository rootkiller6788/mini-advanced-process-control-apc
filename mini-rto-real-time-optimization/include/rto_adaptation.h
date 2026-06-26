/**
 * @file rto_adaptation.h
 * @brief Modifier Adaptation and Model-Plant Mismatch Compensation for RTO
 *
 * When the RTO model differs from the real plant (model-plant mismatch,
 * MPM), the RTO solution may be suboptimal or even infeasible when
 * applied to the plant. Modifier Adaptation (MA) corrects the model-based
 * optimization problem using plant measurements to ensure convergence
 * to the true plant optimum.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Modifier, bias term, gradient correction, MPM
 *   L2 Core Concepts: Two-step ISOPE, modifier adaptation framework
 *   L3 Engineering Structures: Modifier storage, exponential filtering
 *   L4 Fundamental Laws: KKT matching conditions, necessary conditions of optimality
 *   L5 Algorithms: Bias-only MA, bias+gradient MA, ISOPE, constraint MA
 *
 * @ref Marchetti, Chachuat, Bonvin (2009) - "Modifier-Adaptation Methodology
 *      for Real-Time Optimization" (I&EC Research)
 * @ref Gao & Engell (2005) - "Iterative set-point optimization of batch
 *      chromatography" (Comp. Chem. Eng.)
 * @ref Roberts (1979) - "An algorithm for steady-state system optimization
 *      and parameter estimation" (Int. J. Systems Sci.)
 * @ref Tatjewski (2008) - "Advanced control and on-line process optimization
 *      in multilayer structures" (Annual Reviews in Control)
 *
 * Nine-School Alignment:
 * - MIT 6.302: Adaptive optimization, model correction
 * - Stanford ENGR205: Iterative optimization under uncertainty
 * - Berkeley ME233: Adaptive control principles
 * - CMU 24-677: Advanced optimization with model adaptation
 * - Georgia Tech ECE 6550: Adaptive systems
 * - Purdue ME 575: Industrial modifier adaptation
 * - RWTH Aachen: Modelladaption für Prozessoptimierung
 * - Tsinghua: 修正自适应实时优化
 * - ISA-106: Continuous improvement in procedure automation
 */

#ifndef RTO_ADAPTATION_H
#define RTO_ADAPTATION_H

#include <stddef.h>
#include "rto_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Modifier Adaptation Definitions
 * ========================================================================== */

/** Modifier adaptation strategy type. */
typedef enum {
    RTO_MA_NONE              = 0,
    RTO_MA_BIAS_ONLY         = 1,
    RTO_MA_GRADIENT_ONLY     = 2,
    RTO_MA_BIAS_GRADIENT     = 3,
    RTO_MA_ISOPE             = 4,
    RTO_MA_CONSTRAINT_BIAS   = 5,
    RTO_MA_FULL_ADAPTATION   = 6
} RtoMAStrategy;

/** Convergence status of modifier adaptation. */
typedef enum {
    RTO_MA_CONVERGING      = 0,
    RTO_MA_CONVERGED       = 1,
    RTO_MA_DIVERGING       = 2,
    RTO_MA_OSCILLATING     = 3,
    RTO_MA_NOT_STARTED     = 4,
    RTO_MA_INSUFFICIENT_DATA = 5
} RtoMAConvergenceStatus;

/** Modifier type for a single term in the adapted problem. */
typedef struct {
    int      index;               /**< variable/constraint index */
    double   bias_term;           /**< ε: additive correction to objective */
    double   gradient_term;       /**< λ: gradient correction (∇_plant - ∇_model) */
    double   filtered_bias;       /**< exponentially filtered bias */
    double   filtered_gradient;   /**< exponentially filtered gradient */
    double   confidence;          /**< confidence in modifier [0,1] */
    int      is_active;           /**< apply this modifier */
    int      update_count;        /**< number of updates applied */
    double   last_plant_value;    /**< last plant measurement for this term */
    double   last_model_value;    /**< last model prediction for this term */
} RtoModifier;

/** Complete modifier adaptation state. */
typedef struct {
    RtoMAStrategy          strategy;
    RtoMAConvergenceStatus convergence;
    RtoModifier           *obj_modifiers;       /**< objective function modifiers */
    int                    n_obj_modifiers;
    RtoModifier           *constraint_modifiers; /**< per-constraint modifiers */
    int                    n_con_modifiers;
    double                 filter_gain;          /**< exponential filter gain [0,1] */
    int                    max_modifier_age;     /**< reset modifiers after N cycles */
    int                    cycle_count;
    double                 convergence_tolerance;
    double                 previous_plant_obj;
    double                 current_plant_obj;
    double                 objective_improvement;
    double                 gradient_norm;
    double                 modifier_norm;        /**< ||modifiers|| for convergence */
    double                *workspace_grad_plant;
    double                *workspace_grad_model;
    int                    n_vars;
} RtoModifierAdaptation;

/** ISOPE (Integrated System Optimization and Parameter Estimation) state.
 *  ISOPE iterates between: (1) parameter estimation to match plant,
 *  (2) optimization with updated parameters.
 */
typedef struct {
    int      n_params;
    double  *params;
    double  *param_lb;
    double  *param_ub;
    double  *sensitivity_gains;  /**< K_p: parameter update gains */
    int      max_isope_iterations;
    double   isope_tolerance;
    int      iteration;
    int      converged;
    double   plant_obj_at_params;
    double   model_obj_at_params;
} RtoISOPEState;

/* ==========================================================================
 * L5: Modifier Adaptation Algorithms
 * ========================================================================== */

/**
 * Initialize modifier adaptation structure.
 */
void rto_ma_init(RtoModifierAdaptation *ma, RtoMAStrategy strategy,
                  int n_vars, int n_constraints);

/** Free modifier adaptation allocations. */
void rto_ma_free(RtoModifierAdaptation *ma);

/**
 * Compute bias modifier for objective function.
 *
 * ε_obj = J_plant(x*) - J_model(x*)
 *
 * where J_plant is measured plant performance at the applied setpoint,
 * and J_model is the model-predicted performance.
 *
 * Reference: Marchetti et al. (2009) I&ECR 48(13):6022-6033
 * Complexity: O(1)
 */
double rto_ma_compute_bias(double plant_objective, double model_objective);

/**
 * Compute gradient modifier.
 *
 * λ_k = ∇J_plant(x*) - ∇J_model(x*)
 *
 * Gradient is estimated from plant perturbation data or historical
 * operating point transitions.
 *
 * Reference: Marchetti et al. (2009)
 * Complexity: O(n_vars)
 */
void rto_ma_compute_gradient(const double *grad_plant,
                              const double *grad_model,
                              int n_vars,
                              double *gradient_modifier);

/**
 * Apply exponential filter to modifier values.
 *
 * ε_k = (1 - α)·ε_{k-1} + α·ε_new
 *
 * Prevents aggressive modifier changes that could destabilize RTO.
 *
 * Complexity: O(n_modifiers)
 */
void rto_ma_filter_modifiers(RtoModifier *modifiers, int n_modifiers,
                              double filter_gain);

/**
 * Update all modifiers based on current plant measurements.
 * This is the main MA update step called after each RTO execution.
 *
 * 1. Compute bias between plant measurement and model prediction
 * 2. If gradient info available, compute gradient correction
 * 3. Apply exponential filter to all modifiers
 * 4. Update convergence assessment
 *
 * Complexity: O(n_vars + n_constraints)
 */
void rto_ma_update(RtoModifierAdaptation *ma,
                    double plant_objective,
                    double model_objective,
                    const double *plant_gradients,
                    const double *model_gradients,
                    const double *plant_constraint_values,
                    const double *model_constraint_values);

/**
 * Apply modifiers to the optimization problem.
 * Modifies objective and constraints for the next RTO solve.
 *
 * Modified objective: J_adapted(x) = J_model(x) + εᵀ·x + λᵀ·(x - x_prev)
 * Modified constraints: g_adapted(x) = g_model(x) + γ
 *
 * where γ is constraint bias modifier.
 *
 * Complexity: O(n_vars + n_constraints)
 */
void rto_ma_apply(RtoModifierAdaptation *ma,
                   double *objective_coeffs,
                   double *constraint_rhs);

/**
 * Assess convergence of modifier adaptation.
 * Convergence criteria:
 *   1. ||modifier change|| < tolerance
 *   2. |ΔJ_plant| < tolerance
 *   3. At least min_cycles completed
 *
 * Complexity: O(n_modifiers)
 */
RtoMAConvergenceStatus rto_ma_assess_convergence(
    const RtoModifierAdaptation *ma,
    double modifier_change_tol,
    double obj_change_tol,
    int min_cycles);

/**
 * Estimate plant gradient from finite differences using last two
 * operating points.
 *
 * ∇J_plant ≈ (J(x_k) - J(x_{k-1})) / (x_k - x_{k-1})
 *
 * Requires at least two operating points. Uses element-wise division.
 *
 * Complexity: O(n_vars)
 */
void rto_ma_estimate_gradient(const double *x_k, double J_k,
                               const double *x_prev, double J_prev,
                               int n_vars, double *grad_plant);

/* ==========================================================================
 * L5: ISOPE Algorithm
 * ========================================================================== */

/**
 * Initialize ISOPE state.
 */
void rto_isope_init(RtoISOPEState *isope, int n_params);

/** Free ISOPE state allocations. */
void rto_isope_free(RtoISOPEState *isope);

/**
 * ISOPE step: update model parameters to match plant measurements.
 *
 * p_{k+1} = p_k + K_p·(∇J_plant - ∇J_model(p_k))
 *
 * K_p is a gain matrix (typically diagonal) that controls parameter
 * update aggressiveness.
 *
 * Reference: Roberts (1979) Int. J. Systems Sci. 10(7):719-734
 * Complexity: O(n_params)
 */
int rto_isope_update_params(RtoISOPEState *isope,
                             const double *grad_plant,
                             const double *grad_model);

/**
 * Check ISOPE convergence:
 * ||∇J_plant - ∇J_model(p)|| < tolerance
 *
 * Complexity: O(n_params)
 */
int rto_isope_converged(const RtoISOPEState *isope,
                         const double *grad_plant,
                         const double *grad_model,
                         double tolerance);

/**
 * Constraint modifier adaptation: correct model constraint predictions
 * to match plant constraint values.
 *
 * γ_i = g_plant,i(x*) - g_model,i(x*)
 *
 * Complexity: O(n_constraints)
 */
void rto_ma_constraint_bias(const double *plant_constraints,
                             const double *model_constraints,
                             int n_constraints,
                             double *constraint_modifiers);

/**
 * Check if there is sufficient excitation for gradient estimation.
 * Requires: at least 2 operating points, minimum change in each MV.
 *
 * Complexity: O(n_vars)
 */
int rto_ma_sufficient_excitation(const double *x_k, const double *x_prev,
                                  int n_vars, double min_change);

/**
 * Get strategy name string.
 */
const char *rto_ma_strategy_name(RtoMAStrategy strategy);

/**
 * Get convergence status name string.
 */
const char *rto_ma_convergence_name(RtoMAConvergenceStatus status);

#ifdef __cplusplus
}
#endif

#endif /* RTO_ADAPTATION_H */
