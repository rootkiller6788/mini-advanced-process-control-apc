/**
 * @file integrating_process.h
 * @brief Identification of Integrating and Unstable Processes
 *
 * L1: IPDT, DIPDT, unstable FOPDT, runaway processes
 * L2: Non-self-regulating dynamics, closed-loop identification necessity
 * L3: Ramp response analysis, slope estimation, integration detection
 * L4: Astrom's integrating process tuning rules
 * L5: IPDT slope method, DIPDT quadratic fit, unstable FOPDT LS
 * L6: Level control identification, exothermic batch reactor
 * L7: Level loop identification in DCS (Honeywell, Emerson DeltaV)
 * L8: Identification of open-loop unstable systems via relay feedback
 * L9: AI-based instability detection during step tests
 *
 * Refs:
 *   Astrom & Hagglund, PID Controllers, 1995, Ch. 7
 *   Seborg et al., Process Dynamics and Control, 2016, Ch. 12
 *   Luyben, Chemical Reactor Design and Control, 2007
 */

#ifndef INTEGRATING_PROCESS_H
#define INTEGRATING_PROCESS_H

#include <stddef.h>

/* ---- Integration Detection ---- */

/** Detect if a process is integrating (non-self-regulating).
 *
 *  Criteria:
 *    1. Output continues to ramp (no steady-state) after step
 *    2. Final slope > threshold (not decaying to constant)
 *    3. Ratio of final value change to initial response > 5
 *
 *  @param y      Output data (after step)
 *  @param n      Number of samples
 *  @param Ts     Sampling period
 *  @param threshold Slope threshold for integration detection
 *  @return       1 if integrating, 0 if self-regulating, -1 on error
 *
 *  Complexity: O(n)
 */
int mi_detect_integrating(const double *y, size_t n, double Ts,
                          double threshold);

/** Estimate ramp slope from last portion of data.
 *
 *  Uses linear regression on y[k] vs k for the last frac*n samples.
 *  Slope = cov(k, y) / var(k).
 *
 *  @param y     Output data
 *  @param n     Total samples
 *  @param Ts    Sampling period
 *  @param frac  Fraction of data to use (e.g., 0.3 = last 30%)
 *  @param slope Output: estimated slope (units/time)
 *  @return      0 on success
 */
int mi_estimate_ramp_slope(const double *y, size_t n, double Ts,
                           double frac, double *slope);

/* ---- IPDT Identification ---- */

/** IPDT model parameters */
#ifndef MIIPDT_TYPE_DEFINED
typedef struct { double Ki; double theta; } MIIPDT;
#define MIIPDT_TYPE_DEFINED
#endif

/** Identify IPDT model from step test data using slope-intercept method.
 *
 *  Method:
 *    y(t) = Ki * du * max(0, t - theta)  (ideal IPDT step response)
 *
 *  1. Estimate slope s from linear regression on late data
 *  2. Ki = s / du
 *  3. Extrapolate trend line backward to y = y0:
 *     theta = (y0 - intercept) / s
 *
 *  @param y       Output data (after step)
 *  @param n       Number of samples
 *  @param Ts      Sampling period
 *  @param du      Step amplitude
 *  @param y0      Initial output before step
 *  @param ipdt    Output: IPDT model
 *  @param fit_r2  Output: R^2 of linear fit
 *  @return 0 on success
 */
int mi_identify_ipdt_full(const double *y, size_t n, double Ts,
                          double du, double y0, MIIPDT *ipdt,
                          double *fit_r2);

/** Identify IPDT with noise rejection via Huber loss.
 *
 *  Uses iterative reweighted least squares on the ramp region
 *  to reject outlier measurements (sensor spikes, stuck values).
 */
int mi_identify_ipdt_robust(const double *y, size_t n, double Ts,
                            double du, double y0, MIIPDT *ipdt,
                            double delta, double *fit_r2);

/* ---- DIPDT Identification ---- */

#ifndef MIDIPDT_TYPE_DEFINED
typedef struct { double Kii; double theta; } MIDIPDT;
#define MIDIPDT_TYPE_DEFINED
#endif

/** Identify DIPDT (double integrator) from step test.
 *
 *  Step response: y(t) = 0.5 * Kii * du * (t - theta)^2
 *
 *  Fits quadratic: y = a*t^2 + b*t + c to the data,
 *  then recovers: Kii = 2*a/du, theta from a*t^2 + b*t + c = y0.
 *
 *  @param y      Output data
 *  @param n      Number of samples
 *  @param Ts     Sampling period
 *  @param du     Step amplitude
 *  @param y0     Initial output
 *  @param dipdt  Output: DIPDT model
 *  @param fit_r2 Output: R^2 of quadratic fit
 *  @return 0 on success
 */
int mi_identify_dipdt_full(const double *y, size_t n, double Ts,
                           double du, double y0, MIDIPDT *dipdt,
                           double *fit_r2);

/* ---- Unstable FOPDT (Runaway Process) ---- */

/** Unstable FOPDT: G(s) = K * exp(-theta*s) / (tau*s - 1)
 *
 *  Note the minus sign: pole in RHP => open-loop unstable.
 *  Step response grows exponentially: y(t) = K*du*(exp((t-theta)/tau) - 1)
 */
typedef struct {
    double K;
    double tau;     /**< Time constant of instability */
    double theta;
} MIUnstableFOPDT;

/** Identify unstable FOPDT from step response.
 *
 *  Fits exponential: y(t) = A * exp(B*t) - A
 *  where B = 1/tau, A = K*du.
 *
 *  Uses log-linear regression: ln(y(t)/A + 1) = B * (t - theta).
 *  Requires closed-loop step test or short open-loop pulse.
 *
 *  WARNING: Only use with safety limits! Unstable process will
 *  diverge. This routine assumes data is from a bounded experiment.
 */
int mi_identify_unstable_fopdt(const double *y, size_t n, double Ts,
                               double du, MIUnstableFOPDT *model,
                               double *fit_r2);

/* ---- Level Process Characteristics ---- */

/** Compute integrator gain from vessel geometry.
 *
 *  For a tank with cross-sectional area A and outlet flow Fo:
 *  Ki = 1/A  (for inlet flow as MV and level as CV)
 *
 *  For a tank with pump discharge:
 *  Ki = 1/A  (independent of outlet flow)
 *
 *  @param A   Cross-sectional area (m^2 or ft^2)
 *  @return    Integrating gain Ki
 */
double mi_level_integrator_gain(double A);

/** Compute minimum identifiable dead time from sampling.
 *
 *  The smallest dead time that can be reliably identified
 *  is approximately 2*Ts (by Nyquist-like argument for time delay).
 *
 *  @param Ts  Sampling period
 *  @return    Minimum identifiable dead time
 */
double mi_min_identifiable_deadtime(double Ts);

#endif /* INTEGRATING_PROCESS_H */
