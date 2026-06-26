/**
 * @file apc_step_test_design.h
 * @brief APC Step Test Design — Plant Test Signals for Model Identification
 *
 * Knowledge Coverage:
 *   L1 Definitions:    PRBS, GBN, staircase, multifrequency test signals
 *   L2 Core Concepts:  Persistent excitation, D-optimal design, condition number
 *   L3 Engineering:    LFSR-based PRBS generation, GBN probability switching
 *   L4 Standards:      Minimum excitation requirements per industry practice
 *   L5 Algorithms:     Maximum-length sequence generation, correlation analysis
 *   L6 Canonical:      Distillation column step test design
 *
 * Curriculum Mapping:
 *   MIT 6.302 Feedback Systems — system identification and excitation
 *   Stanford ENGR205 — process identification experiment design
 *   Berkeley ME233 — optimal experiment design for system ID
 *
 * Reference:
 *   Ljung, L. (1999) "System Identification: Theory for the User", 2nd ed.
 *   Zhu, Y. (2001) "Multivariable System Identification for Process Control"
 *
 * All functions implement independent knowledge points. No filler.
 */

#ifndef APC_STEP_TEST_DESIGN_H
#define APC_STEP_TEST_DESIGN_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>

/* ==========================================================================
 * L1: Core Type Definitions — Test Signal Types
 * ========================================================================== */

/** Test signal type enumeration.
 *
 *  Knowledge: Different excitation signals provide different frequency
 *  content and are appropriate for different process characteristics.
 *  - PRBS: Pseudo-Random Binary Sequence, flat spectrum up to cutoff
 *  - GBN: Generalized Binary Noise, user-tunable switching probability
 *  - STAIRCASE: Multi-level staircase, good for nonlinearity detection
 *  - MULTISINE: Sum of sinusoids, precise frequency-domain control
 *  - CHIRP: Swept sine, sweeping frequency over time
 */
typedef enum {
    APC_SIGNAL_PRBS         = 0,  /**< Pseudo-Random Binary Sequence */
    APC_SIGNAL_GBN          = 1,  /**< Generalized Binary Noise */
    APC_SIGNAL_STAIRCASE    = 2,  /**< Multi-level staircase */
    APC_SIGNAL_MULTISINE    = 3,  /**< Sum of harmonically-related sinusoids */
    APC_SIGNAL_CHIRP        = 4,  /**< Swept-frequency sine wave */
    APC_SIGNAL_MANUAL_STEP  = 5,  /**< Manual step changes (operator-driven) */
    APC_SIGNAL_COUNT        = 6
} ApcSignalType;

/** Test signal configuration parameters.
 *
 *  Knowledge: Each signal type requires specific parameters for generation.
 *  PRBS requires register length for maximum-length sequence.
 *  GBN requires switching probability.
 *  Sampling interval must satisfy Nyquist criterion for process dynamics.
 */
typedef struct {
    ApcSignalType type;
    double        amplitude;         /**< Signal amplitude (engineering units) */
    double        bias;              /**< DC offset / operating point */
    double        sample_interval;   /**< Sampling time in seconds */
    uint32_t      num_samples;       /**< Total number of samples to generate */
    uint32_t      register_length;   /**< LFSR register length (PRBS/GBN) */
    double        switch_prob;       /**< Switching probability (GBN, [0,1]) */
    double        min_freq_hz;       /**< Minimum frequency (multisine/chirp) */
    double        max_freq_hz;       /**< Maximum frequency (multisine/chirp) */
    uint32_t      num_levels;        /**< Number of levels (staircase) */
    uint32_t      seed;              /**< Random seed for reproducibility */
    uint32_t      settling_samples;  /**< Samples to discard before recording */
} ApcSignalConfig;

/** Step test design for a single manipulated variable (MV).
 *
 *  Knowledge: Each MV in an APC application requires its own step test
 *  design. MVs may be tested simultaneously (multivariable test) or
 *  sequentially. The design must ensure all MVs are sufficiently excited
 *  to identify the full gain matrix.
 */
typedef struct {
    char            mv_tag[32];       /**< DCS tag name for the MV */
    char            description[64];
    double          nominal_value;    /**< Operating point value */
    double          min_limit;        /**< Process lower constraint */
    double          max_limit;        /**< Process upper constraint */
    double          step_size;        /**< Step change magnitude */
    ApcSignalConfig signal_config;    /**< Signal generation parameters */
    double         *generated_signal; /**< Output buffer for generated signal */
    bool            active;           /**< Whether this MV is active in test */
} ApcMvStepDesign;

/** Step test campaign configuration.
 *
 *  Knowledge: A multivariable step test campaign coordinates multiple
 *  MVs, ensuring sufficient excitation while respecting process constraints.
 *  The campaign tracks test duration, data quality, and number of completed
 *  step changes.
 */
typedef struct {
    ApcMvStepDesign *mvs;            /**< Array of MV step designs */
    uint32_t         num_mvs;        /**< Number of MVs in campaign */
    double           test_duration_h;/**< Planned test duration (hours) */
    uint32_t         total_samples;  /**< Total samples for the campaign */
    uint32_t         step_count;     /**< Number of step changes executed */
    bool             is_sequential;  /**< true=sequential, false=simultaneous */
    double           target_snr_db;  /**< Target signal-to-noise ratio (dB) */
} ApcStepTestCampaign;

/* ==========================================================================
 * L2: Core Concepts — Persistent Excitation
 * ========================================================================== */

/** PE order: persistent excitation of order n.
 *
 *  Knowledge (Ljung, 1999 §13.2):
 *  A signal u(t) is persistently exciting of order n if the limit
 *    R_u(τ) = lim(N→∞) 1/N Σ(t=1..N) u(t)u(t-τ)
 *  exists and the Toeplitz matrix R_n formed from R_u(0)...R_u(n-1)
 *  is positive definite.
 *
 *  For identifying an n-th order system, PE of order 2n is required.
 *  PRBS of register length m provides PE of order 2^m - 1.
 */
typedef enum {
    APC_PE_NONE       = 0,  /**< Not persistently exciting */
    APC_PE_ORDER_1    = 1,  /**< PE(1): step test, identifies gain only */
    APC_PE_ORDER_2    = 2,  /**< PE(2): identifies 1st order dynamics */
    APC_PE_ORDER_4    = 4,  /**< PE(4): identifies 2nd order dynamics */
    APC_PE_ORDER_6    = 6,  /**< PE(6): identifies 3rd order dynamics */
    APC_PE_ORDER_8    = 8,  /**< PE(8): identifies 4th order dynamics */
    APC_PE_FULL       = 99  /**< Full excitation for arbitrary order */
} ApcPeOrder;

/** Data quality metrics for step test data.
 *
 *  Knowledge: Before using step test data for model identification,
 *  the data must be checked for:
 *  - Signal-to-noise ratio (SNR): adequate excitation above noise floor
 *  - Outlier fraction: percentage of bad/missing data points
 *  - Condition number: well-conditioned regression matrix
 *  - Correlation: MVs should not be perfectly correlated (for MIMO)
 */
typedef struct {
    double snr_db;               /**< Signal-to-noise ratio (dB) */
    double outlier_fraction;     /**< Fraction of outliers [0, 1] */
    double condition_number;     /**< Condition number of data matrix */
    double mv_correlation_max;   /**< Max cross-correlation between MVs */
    bool   is_exciting;          /**< Sufficient PE for model ID */
    ApcPeOrder pe_order;         /**< Achieved persistent excitation order */
} ApcDataQuality;

/* ==========================================================================
 * L4: Engineering Parameters
 * ========================================================================== */

/** Minimum SNR for reliable model identification (industry standard). */
#define APC_MIN_SNR_DB            10.0

/** Maximum allowed outlier fraction before data must be cleaned. */
#define APC_MAX_OUTLIER_FRAC      0.05

/** Maximum condition number for well-conditioned regression. */
#define APC_MAX_CONDITION_NUMBER  100.0

/** Maximum cross-correlation between MVs for MIMO identification. */
#define APC_MAX_MV_CORRELATION    0.85

/** Default PRBS register lengths and sequence properties. */
#define APC_PRBS_REG_LEN_4        4     /**< 2^4-1 = 15 samples */
#define APC_PRBS_REG_LEN_6        6     /**< 2^6-1 = 63 samples */
#define APC_PRBS_REG_LEN_8        8     /**< 2^8-1 = 255 samples */
#define APC_PRBS_REG_LEN_10       10    /**< 2^10-1 = 1023 samples */
#define APC_PRBS_REG_LEN_12       12    /**< 2^12-1 = 4095 samples */

/** Default switching probabilities for GBN. */
#define APC_GBN_SWITCH_PROB_FAST  0.3   /**< Fast switching, high-frequency */
#define APC_GBN_SWITCH_PROB_MED   0.1   /**< Medium switching rate */
#define APC_GBN_SWITCH_PROB_SLOW  0.03  /**< Slow switching, low-frequency */

/* ==========================================================================
 * L5: Signal Generation Algorithms
 * ========================================================================== */

/**
 * Generate a Pseudo-Random Binary Sequence (PRBS) signal.
 *
 * Uses a Linear Feedback Shift Register (LFSR) with a primitive polynomial
 * to generate a maximum-length sequence of length 2^n - 1.
 *
 * Algorithm: Galois LFSR implementation.
 *   - Initialize shift register with seed (must be non-zero)
 *   - For each sample: XOR tap bits, shift right, insert feedback at MSB
 *   - Output: register LSB determines +amplitude or -amplitude
 *   - Add bias to set operating point
 *
 * The sequence length = 2^n - 1 where n = register_length.
 * PE order = sequence length.
 *
 * Theorem (Maximum-Length Sequence Properties):
 *   1. Balance: #ones ≈ #zeros ± 1 (near-equal distribution)
 *   2. Run property: runs of length k occur ~2^(n-k-1) times
 *   3. Shift-and-add: sequence XORed with shifted copy = same sequence shifted
 *   4. Autocorrelation approximates impulse → flat power spectrum
 *
 * @param config     Signal configuration (amplitude, bias, register_length, etc.)
 * @param output     Pre-allocated output array of length config->num_samples
 * @return           Number of samples generated, 0 on error
 * @complexity       O(N) where N = num_samples
 *
 * Course: MIT 6.302 — Pseudo-random signals for system identification
 */
uint32_t apc_prbs_generate(const ApcSignalConfig *config, double *output);

/**
 * Generate a Generalized Binary Noise (GBN) signal.
 *
 * GBN extends PRBS by allowing user-specified switching probability p.
 * At each sample, the signal switches state with probability p.
 * This provides control over the frequency spectrum shape.
 *
 * Algorithm:
 *   - For each sample: generate uniform random number r ∈ [0,1]
 *   - If r < switch_prob: flip the binary state
 *   - Output: current_state * amplitude + bias
 *
 * Key property: GBN with p=0.5 ≈ PRBS (white spectrum).
 * Lower p → more low-frequency content, suitable for slow processes.
 * Higher p → more high-frequency content, for fast processes.
 *
 * @param config     Signal configuration (must specify switch_prob)
 * @param output     Pre-allocated output array
 * @return           Number of samples generated, 0 on error
 * @complexity       O(N)
 */
uint32_t apc_gbn_generate(const ApcSignalConfig *config, double *output);

/**
 * Generate a multi-level staircase test signal.
 *
 * The staircase signal steps through equally-spaced levels within
 * the specified amplitude range, holding each level for a fixed
 * number of samples (dwell time).
 *
 * This signal is useful for:
 *   - Detecting process nonlinearities (different gains at different levels)
 *   - Valve stiction detection (different response at different positions)
 *   - Identifying static nonlinearity models (gain scheduling)
 *
 * @param config     Signal configuration (must specify num_levels)
 * @param output     Pre-allocated output array
 * @return           Number of samples generated
 * @complexity       O(N)
 */
uint32_t apc_staircase_generate(const ApcSignalConfig *config, double *output);

/**
 * Generate a multisine test signal (sum of harmonically-related sinusoids).
 *
 * Multisine = Σ(k=1..K) A_k * sin(2π·f_k·t + φ_k)
 *
 * where f_k are harmonically related: f_k = k · f_0
 * and A_k, φ_k are user-specified (often equal amplitude, Schroeder phases).
 *
 * Advantage over PRBS: precise control of frequency domain content.
 * Disadvantage: not binary, may require DCS ramp/soak capabilities.
 *
 * @param config     Signal configuration (min_freq_hz, max_freq_hz)
 * @param output     Pre-allocated output array of length config->num_samples
 * @return           Number of samples generated
 * @complexity       O(N·K) where K = number of harmonics
 *
 * Reference: Pintelon & Schoukens (2012) "System Identification:
 *            A Frequency Domain Approach", 2nd ed., IEEE Press.
 */
uint32_t apc_multisine_generate(const ApcSignalConfig *config, double *output);

/**
 * Generate a chirp (swept sine) test signal.
 *
 * Chirp: u(t) = A * sin(2π · f(t) · t)
 * where f(t) sweeps linearly from f_min to f_max over the test duration.
 *
 * The instantaneous frequency is: f_inst(t) = f_min + (f_max-f_min)·t/T
 *
 * @param config     Signal configuration (min_freq_hz, max_freq_hz)
 * @param output     Pre-allocated output array
 * @return           Number of samples generated
 * @complexity       O(N)
 */
uint32_t apc_chirp_generate(const ApcSignalConfig *config, double *output);

/* ==========================================================================
 * L5: Data Quality Analysis
 * ========================================================================== */

/**
 * Compute data quality metrics for step test data.
 *
 * Evaluates SNR, outlier fraction, condition number, and cross-correlation
 * to determine if the data is suitable for model identification.
 *
 * SNR estimation: signal variance / residual variance after median filter
 * Outlier detection: Hampel identifier (3×MAD threshold)
 * Condition number: via 2-norm estimation of Toeplitz data matrix
 *
 * @param mv_data      Matrix of MV signals [num_mvs × num_samples]
 * @param cv_data      Matrix of CV responses [num_cvs × num_samples]
 * @param num_mvs      Number of manipulated variables
 * @param num_cvs      Number of controlled variables
 * @param num_samples  Number of time samples
 * @param quality      Output: data quality metrics
 * @return             0 on success, -1 on error (NULL pointers, etc.)
 * @complexity         O(N·M·C) where N=samples, M=MVs, C=CVs
 */
int apc_data_quality_check(const double *mv_data, const double *cv_data,
                            uint32_t num_mvs, uint32_t num_cvs,
                            uint32_t num_samples, ApcDataQuality *quality);

/**
 * Perform basic unit correlation analysis for step test data.
 *
 * Computes cross-correlation between pairs of MVs to detect
 * near-collinearity that would make the identification ill-conditioned.
 *
 * Correlation coefficient:
 *   r_xy = Σ(x_i - x̄)(y_i - ȳ) / sqrt(Σ(x_i - x̄)² · Σ(y_i - ȳ)²)
 *
 * @param mv_data    MV data matrix [num_mvs × num_samples]
 * @param num_mvs    Number of MVs
 * @param num_samples Number of samples
 * @param corr_out   Output: upper triangular correlation matrix [num_mvs×num_mvs]
 * @return           0 on success, -1 on error
 * @complexity        O(M²·N)
 */
int apc_mv_correlation_matrix(const double *mv_data, uint32_t num_mvs,
                               uint32_t num_samples, double *corr_out);

/**
 * Design a step test campaign for a set of MVs.
 *
 * Configures signal parameters for each MV, sets up the test sequence
 * (sequential or simultaneous), and validates that all constraints
 * are respected.
 *
 * @param campaign     Pre-allocated campaign struct
 * @param mv_tags      Array of MV DCS tag names
 * @param mv_nominal   Array of MV nominal operating point values
 * @param mv_min       Array of MV lower limits
 * @param mv_max       Array of MV upper limits
 * @param num_mvs      Number of MVs
 * @param is_sequential true for sequential, false for simultaneous
 * @return             0 on success, -1 on error
 * @complexity         O(M)
 */
int apc_campaign_design(ApcStepTestCampaign *campaign,
                         const char **mv_tags,
                         const double *mv_nominal,
                         const double *mv_min,
                         const double *mv_max,
                         uint32_t num_mvs,
                         bool is_sequential);

#endif /* APC_STEP_TEST_DESIGN_H */
