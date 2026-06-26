# Knowledge Graph — GPC (Generalized Predictive Control)

## L1: Definitions (Complete)

- CARIMA model: A(z^-1)y(t) = B(z^-1)u(t-d-1) + C(z^-1)?(t)/Delta
- Prediction horizon N1 (minimum), N2 (maximum)
- Control horizon NU
- Control weighting lambda
- Reference smoothing factor alpha
- Polynomial type (discrete-time in z^-1)
- GPC solver status codes
- FOPDT model: K, tau, theta
- SOPDT model: K, tau1, tau2, theta
- ARX, ARMAX, OE, BJ model structures

## L2: Core Concepts (Complete)

- Receding horizon principle
- Free response (assuming no future control moves)
- Forced response (via Toeplitz G matrix)
- Reference trajectory generation
- Integral action through CARIMA Delta operator
- Constraint types (input, rate, output)
- Soft vs. hard constraints
- Prediction decomposition: y_pred = G*Delta_u + f
- Diophantine-based predictor
- Step response decomposition

## L3: Engineering Structures (Complete)

- CARIMA model discrete polynomial structure (A, B, C)
- ARX/ARMAX/OE/BJ model structures (Ljung 1999)
- Diophantine batch storage (solutions for j=1..N2)
- G_j and G_j' polynomial arrays for predictor
- Constraint matrix compilation (A_con, b_con form)
- Active-set QP solver state
- Hildreth QP solver state
- RLS covariance matrix structure
- ELS prediction error buffer
- Step-test data storage

## L4: Engineering Laws / Theorems (Complete)

- GPC cost function: J = sum(y_hat-w)^2 + lambda*sum(Delta_u)^2 (Clarke 1987)
- Cholesky decomposition: A = L*L^T, O(n^3/6)
- QR decomposition via Householder reflections: A = Q*R
- Gaussian elimination with partial pivoting: A*x = b
- RLS with exponential forgetting (Ljung 1999, Ch.11)
- AIC = N*ln(RSS/N) + 2k (Akaike 1974)
- BIC = N*ln(RSS/N) + k*ln(N) (Schwarz 1978)
- FPE = RSS*(N+k)/(N-k) (Akaike 1969)
- FOPDT two-point method: tau=1.5*(t63-t28)
- ZOH discretization of continuous transfer functions

## L5: Algorithms (Complete)

- GPC receding-horizon control step
- Recursive Least Squares with exponential forgetting
- Extended Least Squares for ARMAX
- Diophantine equation recursive solver (single-step)
- Diophantine batch solver (all j=1..N2)
- G_j polynomial computation (truncated E_j*B)
- G_j' polynomial computation (tail of E_j*B)
- Automatic model order selection (AIC/BIC grid search)
- FOPDT two-point fitting
- Levenberg-Marquardt nonlinear least squares
- Nelder-Mead simplex search (derivative-free)
- QR-based batch least squares identification
- Goldfarb-Idnani active-set QP
- Hildreth's QP method
- Signal detrending (linear)
- Butterworth low-pass filter (2nd order, bilinear transform)
- Cross-correlation dead-time estimation
- Step detection from input signal
- Data quality: NaN/Inf check, SNR computation

## L6: Canonical Problems (Complete)

- Regulate a first-order process to setpoint (ex1)
- Identify FOPDT from step-test data then control (ex2)
- Adaptive control of time-varying plant (ex3)
- FOPDT fitting from process reaction curve
- SOPDT fitting from overshoot response
- Model order selection from input-output data
- Dead-time estimation from noisy step-test data

## L7: Industrial Applications (Partial+)

- Adaptive self-tuning regulator (STR) for process control
- Gain-scheduled GPC for nonlinear processes
- (Documented) Siemens TIA Portal GPC integration
- (Documented) Honeywell Experion APC layer

## L8: Advanced Topics (Partial)

- Robust adaptive control (deadzone, parameter projection, leakage)
- Covariance reset mechanisms for time-varying systems
- (Documented) Lyapunov stability of adaptive predictive control
- (Documented) Stochastic GPC with Kalman filter

## L9: Industry Frontiers (Partial)

- (Documented) IT/OT fusion for cloud-based APC
- (Documented) Industrial AI for auto-tuning GPC weights
- (Documented) Digital twin integration with GPC