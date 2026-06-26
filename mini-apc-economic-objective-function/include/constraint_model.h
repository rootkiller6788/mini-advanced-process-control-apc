/**
 * @file constraint_model.h
 * @brief Process Constraint Modeling for Economic APC/RTO
 *
 * Defines comprehensive constraint types found in industrial process
 * optimization: physical limits, quality specifications, safety bounds,
 * environmental regulations, and operational policies.
 *
 * Knowledge Coverage:
 *   L1 Definitions: Constraint types, feasibility, constraint qualification
 *   L2 Core Concepts: Active constraints, constraint back-off, soft vs hard
 *   L3 Engineering Structures: Penalty functions, barrier functions, merit functions
 *   L4 Fundamental Laws: LICQ, MFCQ constraint qualifications
 *   L5 Algorithms: Penalty method, augmented Lagrangian, logarithmic barrier
 *
 * @ref Nocedal & Wright (2006) - Numerical Optimization, Ch.15, 17
 * @ref Fiacco & McCormick (1968) - SUMT method (penalty/barrier)
 * @ref ISA-95: Production operations management constraints
 *
 * Nine-School Alignment:
 * - MIT 6.252: Constraint handling in nonlinear optimization
 * - Stanford MS&E 318: Large-scale numerical optimization
 * - CMU 21-693: Interior point methods
 * - Purdue ME 597: Process systems engineering constraints
 */

#ifndef CONSTRAINT_MODEL_H
#define CONSTRAINT_MODEL_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ==========================================================================
 * L1: Constraint Type Definitions
 * ========================================================================== */

/** Constraint type classification.
 *  Maps to ISA-95 Production Capability and Process Segment definitions. */
typedef enum {
    CONSTR_LINEAR_EQ      = 0,   /**< Linear equality: a^T x = b */
    CONSTR_LINEAR_INEQ    = 1,   /**< Linear inequality: a^T x <= b */
    CONSTR_BOUND_LOWER    = 2,   /**< Simple lower bound: x_i >= lb */
    CONSTR_BOUND_UPPER    = 3,   /**< Simple upper bound: x_i <= ub */
    CONSTR_QUALITY_MIN    = 4,   /**< Quality specification minimum */
    CONSTR_QUALITY_MAX    = 5,   /**< Quality specification maximum */
    CONSTR_SAFETY_LIMIT   = 6,   /**< Safety-related hard constraint */
    CONSTR_ENVIRONMENTAL  = 7,   /**< Environmental emission limit */
    CONSTR_OPERATIONAL    = 8,   /**< Operational policy constraint */
    CONSTR_ECONOMIC       = 9,   /**< Economic constraint (e.g., min margin) */
    CONSTR_RATE_OF_CHANGE = 10,  /**< Rate-of-change limit (dynamic) */
    CONSTR_RATIO          = 11   /**< Ratio constraint: x_i / x_j <= r */
} ConstraintType;

/** Constraint hardness classification.
 *  Determines how violations are handled in the optimizer. */
typedef enum {
    CONSTRAINT_HARD       = 0,   /**< Must be satisfied exactly */
    CONSTRAINT_SOFT_L1    = 1,   /**< L1 penalty on violation */
    CONSTRAINT_SOFT_L2    = 2,   /**< L2 (quadratic) penalty on violation */
    CONSTRAINT_SOFT_HINGE = 3    /**< Hinge loss: max(0, violation) */
} ConstraintHardness;

/** Constraint priority ranking (for constraint relaxation).
 *  In infeasible cases, lower-priority constraints are relaxed first. */
typedef enum {
    CONSTRAINT_PRIO_SAFETY     = 0,  /**< Never relax */
    CONSTRAINT_PRIO_ENVIRON    = 1,  /**< Regulatory — relax only in emergency */
    CONSTRAINT_PRIO_QUALITY    = 2,  /**< Product quality — relax with cost */
    CONSTRAINT_PRIO_OPERATIONS = 3,  /**< Operational policy — relaxable */
    CONSTRAINT_PRIO_ECONOMIC   = 4   /**< Economic target — soft by nature */
} ConstraintPriority;

/* ==========================================================================
 * L1: Core Constraint Structures
 * ========================================================================== */

/** Linear constraint: sum(coeff[i] * x[var_idx[i]]) <= rhs.
 *  Supports sparse representation for large-scale problems. */
typedef struct {
    char             name[32];
    ConstraintType   type;
    ConstraintHardness hardness;
    ConstraintPriority priority;
    int             *var_indices;   /**< Variable indices (length = n_coeffs) */
    double          *coefficients;  /**< Constraint coefficients */
    double           rhs;           /**< Right-hand side */
    int              n_coeffs;      /**< Number of non-zero coefficients */
    double           slack;         /**< Computed slack: rhs - a^T x */
    double           penalty_weight;/**< Weight for soft constraint violation */
    int              is_active;     /**< 1 if constraint is binding (slack ≈ 0) */
} LinearConstraint;

/** Bound constraint on a single variable. */
typedef struct {
    char             name[32];
    ConstraintType   type;          /**< CONSTR_BOUND_LOWER or CONSTR_BOUND_UPPER */
    ConstraintHardness hardness;
    ConstraintPriority priority;
    int              var_index;     /**< Which variable */
    double           limit;         /**< Bound value */
    double           slack;
    double           penalty_weight;
    int              is_active;
} BoundConstraint;

/** Quality specification constraint.
 *  Maps a quality variable y = f(x) to [min, max] range. */
typedef struct {
    char             name[32];
    ConstraintHardness hardness;
    ConstraintPriority priority;
    int              quality_var_idx; /**< Index of quality variable */
    double           min_value;       /**< Minimum acceptable quality */
    double           max_value;       /**< Maximum acceptable quality */
    double           target;          /**< Ideal target value */
    double           current_value;   /**< Current quality measurement */
    double           std_dev;         /**< Measurement standard deviation */
    double           cpk_target;      /**< Minimum process capability Cpk */
} QualityConstraint;

/** Rate-of-change constraint (dynamic).
 *  |x_i(t) - x_i(t-1)| <= max_rate * dt.
 *  Essential for economic MPC to prevent excessive moves. */
typedef struct {
    char             name[32];
    int              var_index;
    double           max_rate;       /**< Maximum rate of change per time unit */
    double           previous_value; /**< x_i(t-1) */
    double           current_value;  /**< x_i(t) */
    double           dt;             /**< Time step */
    double           violation;      /**< abs(rate) - max_rate */
} RateOfChangeConstraint;

/** Ratio constraint: x_numer / x_denom in [min_ratio, max_ratio].
 *  Common in blending: component ratio, reflux ratio, H2/oil ratio. */
typedef struct {
    char             name[32];
    int              numer_idx;     /**< Numerator variable index */
    int              denom_idx;     /**< Denominator variable index */
    double           min_ratio;     /**< Minimum allowed ratio */
    double           max_ratio;     /**< Maximum allowed ratio */
    double           actual_ratio;  /**< Computed ratio */
    double           violation;     /**< Distance to feasible interval */
} RatioConstraint;

/* ==========================================================================
 * L2: Constraint Collection & Feasibility
 * ========================================================================== */

/** Complete constraint set for an optimization problem.
 *  Organizes constraints by type for efficient evaluation. */
typedef struct {
    LinearConstraint    *linear_constr;
    int                  n_linear;
    int                  max_linear;

    BoundConstraint     *bound_constr;
    int                  n_bounds;
    int                  max_bounds;

    QualityConstraint   *quality_constr;
    int                  n_quality;
    int                  max_quality;

    RateOfChangeConstraint *roc_constr;
    int                  n_roc;
    int                  max_roc;

    RatioConstraint     *ratio_constr;
    int                  n_ratio;
    int                  max_ratio;

    double               feasibility_tol;  /**< Tolerance for constraint satisfaction */
    double               total_violation;  /**< Aggregated constraint violation */
} ConstraintSet;

/* ==========================================================================
 * L2: Penalty & Barrier Functions
 * ========================================================================== */

/** Penalty function configuration.
 *  Converts constrained problem to unconstrained:
 *    P(x, mu) = J(x) + mu * penalty(x)
 *  where penalty(x) > 0 only if constraints are violated. */
typedef struct {
    double   initial_mu;           /**< Initial penalty parameter */
    double   mu_increase;          /**< Factor to increase mu each outer iteration */
    double   max_mu;               /**< Maximum penalty parameter */
    int      max_outer_iter;       /**< Maximum outer iterations */
} PenaltyConfig;

/** Logarithmic barrier function configuration.
 *  Interior point transformation:
 *    B(x, mu) = J(x) - mu * sum(log(-g_i(x)))
 *  for inequality constraints g_i(x) <= 0. */
typedef struct {
    double   initial_mu;           /**< Initial barrier parameter */
    double   mu_decrease;          /**< Factor to decrease mu (0 < factor < 1) */
    double   min_mu;               /**< Minimum barrier parameter */
    int      max_outer_iter;       /**< Maximum outer iterations */
} BarrierConfig;

/** Augmented Lagrangian configuration.
 *  L_A(x, lambda, rho) = J(x) + lambda^T*c(x) + 0.5*rho*||c(x)||^2
 *  Combines Lagrange multipliers with quadratic penalty. */
typedef struct {
    double   initial_rho;          /**< Initial penalty parameter */
    double   rho_increase;         /**< Factor to increase rho */
    double   max_rho;              /**< Maximum rho */
    double   lambda_tol;           /**< Tolerance for multiplier update */
    int      max_outer_iter;       /**< Maximum outer iterations */
} AugmentedLagrangianConfig;

/* ==========================================================================
 * L3/L5: Constraint Evaluation & Management API
 * ========================================================================== */

/**
 * @brief Create a constraint set.
 *
 * @param max_linear  Maximum linear constraints.
 * @param max_bounds  Maximum bound constraints.
 * @param max_quality Maximum quality constraints.
 * @param max_roc     Maximum rate-of-change constraints.
 * @param max_ratio   Maximum ratio constraints.
 * @return ConstraintSet pointer.
 */
ConstraintSet* constraint_set_create(int max_linear, int max_bounds,
                                     int max_quality, int max_roc,
                                     int max_ratio);

/**
 * @brief Destroy constraint set.
 */
void constraint_set_destroy(ConstraintSet *cs);

/**
 * @brief Add a linear constraint to the set.
 *
 * @return Constraint index, -1 on error.
 */
int constraint_add_linear(ConstraintSet *cs,
                          const char *name,
                          ConstraintType type,
                          ConstraintHardness hardness,
                          ConstraintPriority priority,
                          const int *var_indices,
                          const double *coefficients,
                          int n_coeffs,
                          double rhs);

/**
 * @brief Add a bound constraint.
 *
 * @return Constraint index, -1 on error.
 */
int constraint_add_bound(ConstraintSet *cs,
                         const char *name,
                         ConstraintType type,
                         ConstraintHardness hardness,
                         int var_index,
                         double limit);

/**
 * @brief Add a quality constraint.
 *
 * @return Constraint index.
 */
int constraint_add_quality(ConstraintSet *cs,
                           const char *name,
                           ConstraintHardness hardness,
                           int quality_var_idx,
                           double min_val,
                           double max_val,
                           double target,
                           double std_dev);

/**
 * @brief Add a rate-of-change constraint.
 *
 * @return Constraint index.
 */
int constraint_add_rate_of_change(ConstraintSet *cs,
                                  const char *name,
                                  int var_index,
                                  double max_rate,
                                  double dt);

/**
 * @brief Add a ratio constraint.
 *
 * @return Constraint index.
 */
int constraint_add_ratio(ConstraintSet *cs,
                         const char *name,
                         int numer_idx,
                         int denom_idx,
                         double min_ratio,
                         double max_ratio);

/* ==========================================================================
 * L5: Constraint Evaluation Functions
 * ========================================================================== */

/**
 * @brief Evaluate all constraints at point x.
 *
 * Updates slack values and identifies active constraints.
 *
 * @param cs  Constraint set.
 * @param x   Decision variable vector.
 * @param n   Length of x.
 * @return Maximum constraint violation (0 if feasible).
 */
double constraint_evaluate_all(ConstraintSet *cs,
                               const double *x,
                               int n);

/**
 * @brief Check if point x is feasible (within tolerance).
 *
 * @return 1 if feasible, 0 if infeasible.
 */
int constraint_is_feasible(const ConstraintSet *cs,
                           const double *x,
                           int n);

/**
 * @brief Compute L1 penalty: sum(max(0, violation) * weight).
 *
 * @return Penalty value.
 */
double constraint_penalty_l1(const ConstraintSet *cs);

/**
 * @brief Compute L2 penalty: sum(max(0, violation)^2 * weight).
 *
 * @return Penalty value.
 */
double constraint_penalty_l2(const ConstraintSet *cs);

/**
 * @brief Compute log barrier value: -mu * sum(log(-g_i(x))).
 *
 * Only valid when strictly feasible (all g_i(x) < 0).
 *
 * @param mu  Barrier parameter.
 * @return Barrier value, or INFINITY if infeasible.
 */
double constraint_barrier_value(const ConstraintSet *cs, double mu);

/**
 * @brief Compute barrier gradient.
 *
 * grad_barrier[i] = -mu * sum_j (a_ji / g_j(x))
 *
 * @param mu    Barrier parameter.
 * @param grad  Output gradient (length = n_vars).
 */
int constraint_barrier_gradient(const ConstraintSet *cs,
                                double mu,
                                double *grad,
                                int n_vars);

/**
 * @brief Find all active constraints at current point.
 *
 * Active if |slack| <= tolerance.
 *
 * @param active_indices Output array of active constraint indices.
 * @param max_active     Maximum number to return.
 * @return Number of active constraints.
 */
int constraint_get_active(const ConstraintSet *cs,
                          int *active_indices,
                          int max_active);

/**
 * @brief Get constraint violation details for reporting.
 *
 * @param viol_names    Output: names of violated constraints.
 * @param viol_values   Output: violation magnitudes.
 * @param max_viol      Maximum violations to report.
 * @return Number of violated constraints.
 */
int constraint_get_violations(const ConstraintSet *cs,
                              char **viol_names,
                              double *viol_values,
                              int max_viol);

/* ==========================================================================
 * L5: Constraint Relaxation & Feasibility Restoration
 * ========================================================================== */

/**
 * @brief Relax constraints by priority to restore feasibility.
 *
 * Iteratively relaxes constraints from lowest priority upward
 * until a feasible point is found or all constraints exhausted.
 *
 * This implements industrial APC "constraint handling hierarchy."
 *
 * @return 0 if feasibility restored, 1 if permanently infeasible.
 */
int constraint_relax_by_priority(ConstraintSet *cs,
                                 const double *x,
                                 int n,
                                 int max_relax);

/**
 * @brief Compute minimum constraint relaxation needed for feasibility.
 *
 * Uses LP (Phase I simplex) to find minimum required relaxation.
 *
 * @param relax_amount Output: relaxation needed per constraint.
 * @return 0 on success.
 */
int constraint_min_relaxation(const ConstraintSet *cs,
                              const double *x,
                              int n,
                              double *relax_amount);

/**
 * @brief Identify conflicting constraints causing infeasibility.
 *
 * Uses IIS (Irreducible Infeasible Set) detection via deletion filtering.
 *
 * @param iis_indices Output: indices of constraints in IIS.
 * @param max_iis     Maximum IIS size.
 * @return Number of constraints in IIS.
 */
int constraint_find_conflict(const ConstraintSet *cs,
                             const double *x,
                             int n,
                             int *iis_indices,
                             int max_iis);

/* ==========================================================================
 * L2: Economic Constraint Valuation
 * ========================================================================== */

/**
 * @brief Estimate economic value of relaxing a constraint.
 *
 * Uses shadow price information from LP/QP solution to estimate
 * the profit increase per unit relaxation of a constraint.
 *
 * @param cs              Constraint set.
 * @param shadow_prices   Shadow prices from LP/QP solution.
 * @param constraint_idx  Index of constraint to value.
 * @return Economic value [$/unit].
 */
double constraint_economic_value(const ConstraintSet *cs,
                                 const double *shadow_prices,
                                 int constraint_idx);

/**
 * @brief Compute optimal back-off from constraints under uncertainty.
 *
 * Given measurement/process uncertainty sigma, compute how far
 * to back off from each active constraint to maintain feasibility
 * with specified confidence level.
 *
 * @param sigma       Standard deviation of constraint uncertainty.
 * @param confidence  Confidence level (e.g., 1.96 for 95%).
 * @param backoff     Output: back-off distances.
 * @return 0 on success.
 */
int constraint_backoff_compute(const ConstraintSet *cs,
                               const double *sigma,
                               double confidence,
                               double *backoff);

/**
 * @brief Identify the most economically limiting constraints.
 *
 * Ranks constraints by: shadow_price * current_slack.
 * Large shadow price with small slack = expensive bottleneck.
 *
 * @param ranking  Output: constraint indices sorted by economic impact.
 * @param scores   Output: economic impact scores.
 * @param max_rank Number to rank.
 * @return Number ranked.
 */
int constraint_rank_by_economic_impact(const ConstraintSet *cs,
                                       const double *shadow_prices,
                                       int *ranking,
                                       double *scores,
                                       int max_rank);

/**
 * @brief Print constraint set summary.
 */
void constraint_set_print(const ConstraintSet *cs);

/**
 * @brief Print detailed constraint report.
 */
void constraint_set_report(const ConstraintSet *cs,
                           const double *shadow_prices);

#ifdef __cplusplus
}
#endif

#endif /* CONSTRAINT_MODEL_H */