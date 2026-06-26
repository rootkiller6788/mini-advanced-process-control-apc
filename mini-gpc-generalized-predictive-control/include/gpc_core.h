/**
 * @file gpc_core.h
 * @brief Core definitions for Generalized Predictive Control (GPC)
 *
 * Reference: Clarke, D.W., Mohtadi, C., Tuffs, P.S. (1987)
 *   "Generalized Predictive Control?Part I. The Basic Algorithm"
 *   Automatica, 23(2), pp. 137-148.
 *
 * Reference: Clarke, D.W., Mohtadi, C., Tuffs, P.S. (1987)
 *   "Generalized Predictive Control?Part II. Extensions and Interpretations"
 *   Automatica, 23(2), pp. 149-160.
 *
 * Knowledge Coverage:
 *   L1: GPC core definitions (prediction horizon, control horizon, weighting)
 *   L2: Receding horizon principle, prediction model concept
 *   L3: CARIMA model polynomial structure
 *   L4: GPC cost function formulation (Clarke et al. 1987)
 *
 * Course Mapping:
 *   MIT 2.171: Digital Control
 *   Stanford ENGR205: Process Control
 *   Berkeley ME233: Advanced Control
 *   CMU 24-677: Advanced Control Systems
 */

#ifndef GPC_CORE_H
#define GPC_CORE_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================*
 * L1: Core GPC Definitions - Prediction & Control Horizons                  *
 *===========================================================================*/

/** Prediction horizon N2: how many steps ahead to predict.
 *  Must satisfy N1 <= N2. Typical range: 10-50. */
#define GPC_N2_MIN  1
#define GPC_N2_MAX  200
#define GPC_N2_DEFAULT  10

/** Minimum prediction horizon N1: accounts for dead-time d.
 *  N1 = d+1. For systems without dead-time, N1 = 1. */
#define GPC_N1_MIN  1
#define GPC_N1_DEFAULT  1

/** Control horizon NU: how many future control moves are optimized.
 *  NU=1 -> mean-level control. NU=N2 -> full optimization. */
#define GPC_NU_MIN  1
#define GPC_NU_MAX  100
#define GPC_NU_DEFAULT  3

/** Default control weighting lambda */
#define GPC_LAMBDA_DEFAULT  0.1

/** Maximum polynomial order for CARIMA polynomials */
#define GPC_POLY_ORDER_MAX  32

/*===========================================================================*
 * L1: Polynomial Type - CARIMA Model Building Block                         *
 *===========================================================================*/

/**
 * Discrete-time polynomial a(z^-1) = a0 + a1*z^-1 + ... + an*z^-n.
 * For CARIMA A polynomial: A(z^-1) = 1 + a1*z^-1 + ... (monic, a0=1).
 * Coefficient coeff[0] corresponds to z^0 term.
 */
typedef struct {
    double   coeff[GPC_POLY_ORDER_MAX + 1];
    uint32_t order;       /**< Effective polynomial order (na) */
} gpc_polynomial_t;

/**
 * CARIMA model (Controlled Auto-Regressive Integrated Moving-Average):
 *   A(z^-1) y(t) = B(z^-1) u(t-d-1) + C(z^-1) xi(t)/Delta
 *
 * where Delta = 1 - z^-1 is the differencing operator.
 *
 * The Delta in the noise term provides inherent integral action --
 * constant disturbances cause zero steady-state offset. This is the
 * key reason CARIMA is preferred over ARX for GPC: the integrated
 * noise model guarantees offset-free tracking.
 *
 * For basic GPC, C(z^-1) = 1 (white noise assumption).
 */
typedef struct {
    gpc_polynomial_t a;      /**< A(z^-1) = 1 + a1*z^-1 + ... + ana*z^-na */
    gpc_polynomial_t b;      /**< B(z^-1) = b0 + b1*z^-1 + ... + bnb*z^-nb */
    gpc_polynomial_t c;      /**< C(z^-1) = 1 (basic GPC), or noise model */
    uint32_t         delay;  /**< Dead-time d (in sampling intervals) */
    double           ts;     /**< Sampling time in seconds */
} gpc_carima_model_t;

/*===========================================================================*
 * L1: GPC Configuration & Status Types                                      *
 *===========================================================================*/

/**
 * GPC controller tuning parameters.
 *
 * Tuning guidelines (Clarke et al. 1987):
 * - N1 >= 1+d (d = dead-time)
 * - N2 ~ rise_time / T_s (cover the rise time)
 * - NU = 1 for simple processes, 2-5 for higher-order
 * - lambda: start at 0, increase if control action is too aggressive
 */
typedef struct {
    uint32_t n1;               /**< Minimum prediction horizon (>=1)       */
    uint32_t n2;               /**< Maximum prediction horizon (>=N1)      */
    uint32_t nu;               /**< Control horizon (1 <= NU <= N2)        */
    double   lambda;           /**< Control weighting lambda >= 0          */
    double   alpha;            /**< Reference smoothing factor (0 <= alpha < 1) */
    bool     soft_constraints; /**< Enable soft constraint handling        */
    double   soft_weight;      /**< Penalty weight for soft constraint viol. */
} gpc_config_t;

/** Reference trajectory type for GPC setpoint tracking */
typedef enum {
    GPC_REF_CONSTANT   = 0,   /**< w(t+j) = r(t) for all j                */
    GPC_REF_SMOOTHED   = 1,   /**< w(t+j) = alpha*w(t+j-1) + (1-alpha)*r  */
    GPC_REF_PRESCRIBED = 2    /**< Externally specified reference trajectory */
} gpc_reference_type_t;

/** GPC solver status codes */
typedef enum {
    GPC_SUCCESS           =  0,  /**< Solution found successfully          */
    GPC_ERR_INFEASIBLE    = -1,  /**< No feasible solution exists          */
    GPC_ERR_MAX_ITER      = -2,  /**< Maximum iterations exceeded          */
    GPC_ERR_SINGULAR      = -3,  /**< Matrix is singular/ill-conditioned   */
    GPC_ERR_NULL_POINTER  = -4,  /**< NULL pointer argument detected       */
    GPC_ERR_DIM_MISMATCH  = -5,  /**< Dimension inconsistency in arguments */
    GPC_ERR_POLY_ORDER    = -6,  /**< Polynomial order exceeds maximum     */
    GPC_ERR_NUMERICAL     = -7,  /**< Numerical instability detected       */
    GPC_ERR_NOT_IMPL      = -8   /**< Feature not yet implemented          */
} gpc_status_t;

/*===========================================================================*
 * L2: GPC Runtime State - Receding Horizon Buffers                          *
 *===========================================================================*/

/**
 * GPC controller runtime state.
 *
 * Maintains the receding-horizon decomposition:
 *   y_pred = G * Delta_u_future + f  (forced + free response)
 *
 * where:
 *   G    = forced-response (Toeplitz) matrix from step response
 *   f    = free response assuming zero future control increments
 *   Delta_u = future control increments to be optimized
 */
typedef struct {
    /** Past outputs: y(t), y(t-1), ..., y(t-max_order) for free response */
    double*  past_y;
    uint32_t past_y_len;
    uint32_t past_y_cap;

    /** Past control increments: Delta_u(t-1), Delta_u(t-2), ... */
    double*  past_u;
    uint32_t past_u_len;
    uint32_t past_u_cap;

    /** Optimal future control increments: Delta_u(t|t)...Delta_u(t+NU-1|t) */
    double*  future_du;
    uint32_t future_du_len;

    /** Free response buffer: f(N1)...f(N2) */
    double*  free_response;
    uint32_t free_response_len;

    /** Forced-response Toeplitz matrix G: size (N2-N1+1) x NU */
    double*  G_matrix;
    uint32_t G_rows;
    uint32_t G_cols;

    /** Hessian matrix H = G^T G + lambda*I (NU x NU, symmetric) */
    double*  hessian;
    uint32_t hessian_size;

    /** Gradient vector for QP: g = -2 * G^T * (w - f) */
    double*  gradient;
    uint32_t gradient_len;

    double   current_y;        /**< Most recent measured output   */
    double   current_setpoint; /**< Current setpoint target       */
    double   last_u;           /**< Last applied control u(t-1)   */
    uint32_t iteration;        /**< Control iteration counter     */
    gpc_status_t solver_status; /**< Status of last solve          */
} gpc_state_t;

/*===========================================================================*
 * L1: Auxiliary Data Types                                                  *
 *===========================================================================*/

/** Double-precision vector with length and capacity tracking */
typedef struct {
    double*  data;       /**< Array of values                     */
    uint32_t length;     /**< Number of elements currently stored */
    uint32_t capacity;   /**< Allocated capacity                  */
} gpc_vector_t;

/** Double-precision matrix (row-major storage, C convention) */
typedef struct {
    double*  data;       /**< Row-major array of size rows*cols   */
    uint32_t rows;       /**< Number of rows                      */
    uint32_t cols;       /**< Number of columns                   */
} gpc_matrix_t;

/*===========================================================================*
 * Public API Prototypes                                                     *
 *===========================================================================*/

/* --- Configuration & State Management --- */

/** Initialize GPC configuration with safe defaults. O(1). */
void
gpc_config_init(gpc_config_t* config);

/** Allocate internal buffers per configuration dimensions. O(N2^2). */
gpc_status_t
gpc_state_init(gpc_state_t* state, const gpc_config_t* config);

/** Free all dynamically allocated memory in state. */
void
gpc_state_free(gpc_state_t* state);

/** Clear all buffers to zero without freeing memory. O(N2+NU). */
void
gpc_state_reset(gpc_state_t* state);

/** Validate configuration: checks N1,N2,NU ordering and lambda >= 0. */
bool
gpc_config_validate(const gpc_config_t* config);

/** Return human-readable string for a status code. */
const char*
gpc_status_string(gpc_status_t status);

/* --- Polynomial Operations --- */

/** Initialize polynomial to all zeros with order 0. */
void
gpc_poly_init(gpc_polynomial_t* poly);

/** Set coefficient at index, auto-updating order. O(1). */
gpc_status_t
gpc_poly_set_coeff(gpc_polynomial_t* poly, uint32_t index, double value);

/** Evaluate polynomial at z_inv: sum a_i * (z_inv)^i. O(order). */
double
gpc_poly_eval(const gpc_polynomial_t* poly, double z_inv);

/** Polynomial addition: c = a + b. O(max(na,nb)). */
void
gpc_poly_add(const gpc_polynomial_t* a, const gpc_polynomial_t* b,
             gpc_polynomial_t* c);

/** Polynomial multiplication: c = a * b via convolution. O(na*nb). */
void
gpc_poly_mul(const gpc_polynomial_t* a, const gpc_polynomial_t* b,
             gpc_polynomial_t* c);

/** Build monic polynomial from given roots: p(z) = prod(z - r_i). O(n^2). */
void
gpc_poly_from_roots(const double* roots, uint32_t n, gpc_polynomial_t* p);

/**
 * Extract polynomial coefficients as array of given length.
 * Fills dest[0..len-1] with coefficients; pads with zeros if len > order+1.
 * O(len).
 */
void
gpc_poly_to_array(const gpc_polynomial_t* poly, double* dest, uint32_t len);

/**
 * Copy polynomial: dst = src. O(order).
 */
void
gpc_poly_copy(gpc_polynomial_t* dst, const gpc_polynomial_t* src);

/* --- CARIMA Model Operations --- */

/** Initialize CARIMA model: A=1, B=0, C=1, delay=0, ts=1.0. */
void
gpc_carima_init(gpc_carima_model_t* model);

/** Set A and B polynomials from coefficient arrays. C is set to 1. */
gpc_status_t
gpc_carima_set_model(gpc_carima_model_t* model,
                     const double* a_coeff, uint32_t na,
                     const double* b_coeff, uint32_t nb,
                     uint32_t delay, double ts);

/**
 * Compute step response coefficients {g_k} for k=0..horizon-1.
 * g_k is the output at sample k when a unit step is applied at sample 0.
 * Computed by simulating the difference equation with u=1 for t>=0.
 * O(horizon * max(na,nb)).
 */
gpc_status_t
gpc_step_response(const gpc_carima_model_t* model, uint32_t horizon,
                  double* g);

/**
 * Compute impulse response coefficients {h_k} for k=0..horizon-1.
 * h_k = g_k - g_{k-1} (with g_{-1}=0), or directly simulated.
 * O(horizon * max(na,nb)).
 */
gpc_status_t
gpc_impulse_response(const gpc_carima_model_t* model, uint32_t horizon,
                     double* h);

/**
 * Convert CARIMA model to discrete state-space (controller canonical form):
 *   x(t+1) = Phi * x(t) + Gamma * u(t)
 *   y(t)   = H * x(t)
 * where n = max(na, nb+1). Phi(nxn), Gamma(nx1), H(1xn).
 * O(n^2).
 */
gpc_status_t
gpc_carima_to_state_space(const gpc_carima_model_t* model,
                          double* Phi, double* Gamma, double* H,
                          uint32_t* n);

/**
 * Compute DC gain of CARIMA model: K = B(1) / A(1).
 * For integrating processes A(1)=0, returns infinity (DBL_MAX).
 */
double
gpc_carima_dc_gain(const gpc_carima_model_t* model);

/**
 * Check if CARIMA model is stable (all roots of A inside unit circle).
 * Uses Schur-Cohn stability criterion via bilinear transform + Routh-Hurwitz.
 * Returns true if stable.
 */
bool
gpc_carima_is_stable(const gpc_carima_model_t* model);

/* --- Free Response & Prediction --- */

/**
 * Compute free response f(t+j) for j = N1..N2.
 *
 * The free response is the predicted output assuming future control
 * increments are zero. Computed using the Diophantine equation recursion:
 *
 *   1 = E_j(z^-1) * A(z^-1) * Delta + z^{-j} * F_j(z^-1)
 *
 * where E_j has order j-1, F_j has order na.
 * Then f(t+j) = F_j(z^-1) * y(t) + G_j'(z^-1) * Delta_u^f(t-1).
 *
 * O((N2-N1+1) * max_order).
 */
gpc_status_t
gpc_free_response(const gpc_carima_model_t* model,
                  const gpc_state_t* state,
                  uint32_t N1, uint32_t N2, double* f);

/**
 * Build the forced-response matrix G from step response coefficients.
 *
 * G is a Toeplitz matrix of size (N2-N1+1) x NU where:
 *   G(i,j) = g_{i + d + j}  with i in [0, N2-N1], j in [0, NU-1]
 *
 * This matrix maps future Delta_u to predicted output:
 *   y_forced = G * Delta_u_future
 *
 * O(N2 * NU).
 */
gpc_status_t
gpc_build_G_matrix(const gpc_carima_model_t* model,
                   const gpc_config_t* config, double* G);

/**
 * Compute the Diophantine equation solution for a single step j.
 *
 * Given A(z^-1) * Delta = A_tilde(z^-1), solve:
 *   1 = E_j(z^-1) * A_tilde(z^-1) + z^{-j} * F_j(z^-1)
 *
 * where E_j has order j-1, F_j has order na (since A_tilde has order na+1).
 *
 * Uses the recursive algorithm:
 *   E_{j+1} = E_j + f_{j,0} * z^{-j}
 *   f_{j+1,i} = f_{j,i+1} - f_{j,0} * a_tilde_{i+1}
 *
 * O(j * na) per call.
 */
gpc_status_t
gpc_diophantine_step(const gpc_polynomial_t* A_tilde,
                     uint32_t j,
                     gpc_polynomial_t* E_j,
                     gpc_polynomial_t* F_j);

/**
 * Recursively compute Diophantine solutions for j = 1..N2.
 * Fills E[1..N2] and F[1..N2] arrays.
 * O(N2^2 * na).
 */
gpc_status_t
gpc_diophantine_recursion(const gpc_polynomial_t* A_tilde,
                          uint32_t N2,
                          gpc_polynomial_t* E,
                          gpc_polynomial_t* F);

/* --- GPC Control Execution --- */

/**
 * Execute one iteration of the GPC receding-horizon controller.
 *
 * Algorithm:
 *   1. Record y_meas into state's past_y buffer
 *   2. Compute free response f for j=N1..N2
 *   3. Build reference trajectory w for j=N1..N2
 *   4. Form Hessian H = G^T G + lambda*I and gradient g = -G^T(w-f)
 *   5. Solve H * du = -g via Cholesky decomposition
 *   6. Apply u(t) = u(t-1) + du[0]  (receding horizon)
 *   7. Shift buffers for next iteration
 *
 * O(NU^3 + N2*NU) per call.
 *
 * @param state    GPC runtime state (updated in-place)
 * @param model    CARIMA plant model
 * @param config   GPC controller tuning parameters
 * @param setpoint Current reference r(t)
 * @param y_meas   Current measured plant output y(t)
 * @param u_out    [output] Computed control signal u(t)
 * @return GPC_SUCCESS on success, or error code
 */
gpc_status_t
gpc_control_step(gpc_state_t* state,
                 const gpc_carima_model_t* model,
                 const gpc_config_t* config,
                 double setpoint, double y_meas,
                 double* u_out);

/* --- Linear Algebra Utilities --- */

/** Matrix transpose: B = A^T. B must be pre-allocated cols x rows. */
void gpc_matrix_transpose(const double* A, uint32_t rows, uint32_t cols,
                           double* B);

/** Matrix multiplication: C = A * B, A(mxk), B(kxn), C(mxn). */
void gpc_matrix_mul(const double* A, const double* B,
                     uint32_t m, uint32_t k, uint32_t n, double* C);

/**
 * Cholesky decomposition: A = L * L^T.
 * On input, A is symmetric positive-definite (n x n, row-major).
 * On output, lower triangle of A contains L (diagonal and below).
 * Upper triangle is NOT modified (caller should zero or ignore it).
 * O(n^3/6). Returns GPC_ERR_SINGULAR if not positive-definite.
 */
gpc_status_t gpc_cholesky_decomp(double* A, uint32_t n);

/** Solve L * L^T * x = b given L from Cholesky. O(n^2). */
void gpc_cholesky_solve(const double* L, const double* b,
                         double* x, uint32_t n);

/**
 * QR decomposition using Householder reflections.
 * A is m x n with m >= n (row-major).
 * Q is orthogonal m x m, R is upper-triangular m x n.
 * O(m * n^2).
 */
gpc_status_t gpc_qr_decomp(const double* A, uint32_t m, uint32_t n,
                            double* Q, double* R);

/** Solve least squares min||Ax-b||_2 using precomputed QR. O(m*n). */
void gpc_qr_solve(const double* Q, const double* R, const double* b,
                   uint32_t m, uint32_t n, double* x);

/** Compute Euclidean (L2) norm of vector. O(n). */
double gpc_vector_norm2(const double* v, uint32_t n);

/** Compute dot product a^T * b. O(n). */
double gpc_vector_dot(const double* a, const double* b, uint32_t n);

/** Solve symmetric positive-definite system H * x = -g via Cholesky. */
gpc_status_t gpc_solve_spd(const double* H, const double* g,
                            double* x, uint32_t n);

/**
 * Compute matrix-vector product y = alpha * A * x + beta * y (BLAS DGEMV).
 * A is m x n row-major. O(m*n).
 */
void gpc_matrix_vec_mul(double alpha, const double* A, uint32_t m, uint32_t n,
                         const double* x, double beta, double* y);

/**
 * Solve linear system A * x = b by Gaussian elimination with partial
 * pivoting. A is n x n, row-major, overwritten during solve.
 * O(n^3). Used as fallback when Cholesky cannot be applied.
 */
gpc_status_t gpc_gaussian_solve(double* A, const double* b,
                                 double* x, uint32_t n);

#ifdef __cplusplus
}
#endif

#endif /* GPC_CORE_H */
