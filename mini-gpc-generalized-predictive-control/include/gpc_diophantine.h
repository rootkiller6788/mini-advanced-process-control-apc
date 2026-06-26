/**
 * @file gpc_diophantine.h
 * @brief Diophantine equation solver for GPC prediction
 *
 * The Diophantine equation is central to GPC prediction:
 *   1 = E_j(z^-1) * A_tilde(z^-1) + z^{-j} * F_j(z^-1)
 *
 * Reference: Clarke, D.W. et al. (1987) "Generalized Predictive Control?I"
 *   Automatica, 23(2), pp. 137-148 (Appendix: Recursive solution).
 *
 * Reference: Bitmead, R.R., Gevers, M., Wertz, V. (1990)
 *   "Adaptive Optimal Control: The Thinking Man's GPC"
 *   Prentice Hall (Ch. 3: Diophantine equation algorithms).
 *
 * Knowledge Coverage:
 *   L1: Diophantine equation definition
 *   L2: Role in output prediction decomposition
 *   L3: Recursive computation algorithm
 *   L4: Polynomial identity proof (Euclidean algorithm basis)
 *   L5: Efficient O(n^2) recursion using coefficient shift
 *
 * Course Mapping:
 *   MIT 6.302: Polynomial methods in control
 *   Stanford ENGR205: Predictive control mathematics
 *   CMU 24-677: Diophantine equation in MPC
 */

#ifndef GPC_DIOPHANTINE_H
#define GPC_DIOPHANTINE_H

#include "gpc_core.h"

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================*
 * L1: Diophantine Equation Definition                                       *
 *===========================================================================*/

/**
 * The Diophantine equation for GPC:
 *
 * Given A_tilde(z^-1) = A(z^-1) * Delta = A(z^-1) * (1 - z^-1),
 * find polynomials E_j(z^-1) and F_j(z^-1) such that:
 *
 *   1 = E_j(z^-1) * A_tilde(z^-1) + z^{-j} * F_j(z^-1)
 *
 * where:
 *   E_j(z^-1) = e_0 + e_1*z^-1 + ... + e_{j-1}*z^{-(j-1)}  (order j-1)
 *   F_j(z^-1) = f_0 + f_1*z^-1 + ... + f_{na}*z^{-na}      (order na)
 *   A_tilde has order na+1 (since Delta increases order by 1)
 *
 * This is a polynomial Diophantine equation based on the extended
 * Euclidean algorithm. It has a unique solution for each j.
 */

/*===========================================================================*
 * L3: Diophantine Solution Storage                                          *
 *===========================================================================*/

/**
 * Diophantine solution for a single prediction step j.
 */
typedef struct {
    gpc_polynomial_t E;       /**< E_j polynomial (order j-1)              */
    gpc_polynomial_t F;       /**< F_j polynomial (order na)               */
    uint32_t         j;       /**< Prediction step j                       */
    bool             valid;   /**< Whether this solution is computed       */
} gpc_diophantine_solution_t;

/**
 * Batch of Diophantine solutions for j = 1..N2.
 */
typedef struct {
    gpc_diophantine_solution_t* solutions; /**< Array of solutions         */
    uint32_t                    N2;         /**< Maximum prediction horizon */
    uint32_t                    na;         /**< Order of A polynomial      */
    gpc_polynomial_t            A_tilde;    /**< A(z^-1) * Delta            */
} gpc_diophantine_batch_t;

/*===========================================================================*
 * L5: GPC Prediction Using Diophantine                                      *
 *===========================================================================*/

/**
 * GPC predictor state using Diophantine decomposition.
 *
 * The j-step ahead predictor:
 *   y_hat(t+j|t) = G_j(z^-1) * Delta_u(t+j-1|t) + f(t+j)
 *
 * where:
 *   G_j(z^-1) = E_j(z^-1) * B(z^-1)    (forced response polynomial)
 *   f(t+j)    = F_j(z^-1) * y(t) + G_j'(z^-1) * Delta_u^f(t-1)  (free resp)
 *
 * and G_j(z^-1) is split as:
 *   E_j * B = G_j + z^{-j} * G_j'  (with G_j order j-1)
 */
typedef struct {
    gpc_diophantine_batch_t dio;       /**< Diophantine solutions           */
    gpc_polynomial_t*       G_poly;    /**< G_j polynomials for j=1..N2     */
    gpc_polynomial_t*       Gp_poly;   /**< G_j' polynomials for free resp  */
    gpc_carima_model_t      model_ref; /**< Reference CARIMA model          */
    bool                    built;     /**< Whether predictions are ready   */
} gpc_predictor_t;

/*===========================================================================*
 * Public API: A_tilde Computation                                           *
 *===========================================================================*/

/**
 * Compute A_tilde(z^-1) = A(z^-1) * Delta = A(z^-1) * (1 - z^-1).
 *
 * Delta = 1 - z^-1 means:
 *   A_tilde(z^-1) = A(z^-1) - z^{-1} * A(z^-1)
 *   a_tilde[i] = a[i] - a[i-1]  (with a[-1] = 0)
 *
 * The result has order na+1.
 * O(na).
 */
void
gpc_compute_A_tilde(const gpc_polynomial_t* A, gpc_polynomial_t* A_tilde);

/*===========================================================================*
 * Public API: Recursive Diophantine Solver                                  *
 *===========================================================================*/

/**
 * Compute Diophantine solution for a single step j.
 *
 * Given A_tilde(z^-1) = a0 + a1*z^-1 + ... + a_{na+1}*z^{-(na+1)},
 * compute E_j and F_j for the equation:
 *   1 = E_j * A_tilde + z^{-j} * F_j
 *
 * Recursive algorithm (Clarke et al. 1987, Appendix):
 *   For j=1:
 *     E_1 = e_0 = 1/a_0   (a_0 = 1 since A is monic, Delta has 1)
 *     F_1 = [1 - E_1 * A_tilde] * z^{+1}  (i.e., shift to remove z^0)
 *     F_1 coefficients: f_i = -e_0 * a_{i+1} for i=0..na
 *
 *   For j>1: given E_j, F_j, compute E_{j+1}, F_{j+1}:
 *     e_{j}  = f_{j,0} / a_0   (coefficient of z^{-j} in E_{j+1})
 *     E_{j+1}= E_j + e_{j} * z^{-j}
 *     f_{j+1,i} = f_{j,i+1} - e_{j} * a_{i+1}  for i=0..na-1
 *     f_{j+1,na} = -e_{j} * a_{na+1}
 *
 * O(j * na) complexity.
 *
 * @param A_tilde  A(z^-1) * Delta polynomial (na+1 order)
 * @param j        Prediction step (>= 1)
 * @param E_prev   If j>1, provide E_{j-1}, otherwise ignored
 * @param F_prev   If j>1, provide F_{j-1}, otherwise ignored
 * @param E_j      [out] Computed E_j
 * @param F_j      [out] Computed F_j
 */
gpc_status_t
gpc_diophantine_single_step(const gpc_polynomial_t* A_tilde,
                            uint32_t j,
                            const gpc_polynomial_t* E_prev,
                            const gpc_polynomial_t* F_prev,
                            gpc_polynomial_t* E_j,
                            gpc_polynomial_t* F_j);

/**
 * Compute all Diophantine solutions for j = 1..N2 recursively.
 *
 * This is the main driver for GPC prediction. The recursive formulation
 * is much more efficient than solving each j independently.
 *
 * O(N2^2 * na) if each step done individually,
 * O(N2 * na) with the recurrence.
 *
 * @param A       Original A polynomial (order na)
 * @param N2      Maximum prediction horizon
 * @param batch   [out] Batch with solutions for j=1..N2
 */
gpc_status_t
gpc_diophantine_solve_all(const gpc_polynomial_t* A, uint32_t N2,
                          gpc_diophantine_batch_t* batch);

/*===========================================================================*
 * Public API: G Polynomial Computation                                      *
 *===========================================================================*/

/**
 * Compute G_j polynomial from Diophantine solution and B polynomial.
 *
 * G_j(z^-1) = E_j(z^-1) * B(z^-1)   (mod z^{-j})
 *
 * i.e., take only the first j coefficients of the product.
 * These form the forced response:
 *   y_forced(t+j|t) = g_0 * Delta_u(t+j-1) + g_1 * Delta_u(t+j-2) + ...
 *
 * Coefficients g_i correspond to the plant step response.
 * O(j * nb).
 */
void
gpc_compute_G_polynomial(const gpc_polynomial_t* E_j,
                         const gpc_polynomial_t* B,
                         uint32_t j,
                         gpc_polynomial_t* G_j);

/**
 * Compute G_j'(z^-1) = z^j * [E_j * B - G_j_z^{-j}]
 *
 * This is the "remainder" part used in free response computation.
 * G_j' has order nb-1 (max).
 * O(j * nb).
 */
void
gpc_compute_Gp_polynomial(const gpc_polynomial_t* E_j,
                          const gpc_polynomial_t* B,
                          const gpc_polynomial_t* G_j,
                          uint32_t j,
                          gpc_polynomial_t* Gp_j);

/*===========================================================================*
 * Public API: Predictor                                                      *
 *===========================================================================*/

/**
 * Initialize GPC predictor from CARIMA model.
 *
 * Pre-computes:
 *   - A_tilde = A * Delta
 *   - All Diophantine solutions for j=1..N2
 *   - All G_j and G_j' polynomials
 *
 * O(N2^2 * (na+nb)).
 */
gpc_status_t
gpc_predictor_init(gpc_predictor_t* pred,
                   const gpc_carima_model_t* model, uint32_t N2);

/**
 * Compute j-step ahead prediction using Diophantine decomposition.
 *
 * y_hat(t+j|t) = sum_{i=1}^{j} g_i * Delta_u(t+j-i|t)
 *               + F_j(z^-1) * y_f(t) + G_j'(z^-1) * Delta_u_f(t-1)
 *
 * where y_f and Delta_u_f are filtered by 1/C if C != 1.
 *
 * O(j * max(na, nb)).
 */
double
gpc_predict_jstep(const gpc_predictor_t* pred, uint32_t j,
                  const double* future_du,
                  const double* past_y, uint32_t past_y_len,
                  const double* past_du, uint32_t past_du_len);

/**
 * Free predictor memory.
 */
void
gpc_predictor_free(gpc_predictor_t* pred);

/*===========================================================================*
 * Public API: Batch Initialization / Cleanup                                *
 *===========================================================================*/

/** Initialize an empty Diophantine batch. */
void
gpc_diophantine_batch_init(gpc_diophantine_batch_t* batch);

/** Free Diophantine batch memory. */
void
gpc_diophantine_batch_free(gpc_diophantine_batch_t* batch);

/**
 * Verify Diophantine solution correctness.
 *
 * Checks that 1 = E_j * A_tilde + z^{-j} * F_j holds to within
 * numerical tolerance.
 *
 * @return Maximum absolute coefficient error.
 */
double
gpc_diophantine_verify(const gpc_polynomial_t* A_tilde,
                       const gpc_diophantine_solution_t* sol,
                       double tol);

#ifdef __cplusplus
}
#endif

#endif /* GPC_DIOPHANTINE_H */
