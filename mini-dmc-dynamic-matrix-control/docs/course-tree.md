# Course Tree ? DMC (Dynamic Matrix Control)

## Prerequisite Dependency Graph

```
Linear Algebra (MIT 18.06)
??? Matrix Operations ? dmc_matrix.c
?   ??? Cholesky Decomposition
?   ??? QR Decomposition
?   ??? SVD / Eigenvalues
?
Differential Equations (MIT 18.03)
??? Transfer Functions ? dmc_model.c
?   ??? FOPDT Model
?   ??? Second-Order Model
?   ??? Laplace Inversion
?
Control Theory (MIT 6.302)
??? Feedback Control ? dmc_controller.c
?   ??? Receding Horizon
?   ??? Move Suppression
?   ??? Disturbance Rejection
?
Optimization (Stanford CME 334)
??? Quadratic Programming ? dmc_qp_solver.c
?   ??? Active-Set Method
?   ??? KKT Conditions
?   ??? Interior-Point Method
?
System Identification (Ljung)
??? Step Testing ? dmc_identification.c
?   ??? Least Squares
?   ??? PRBS Design
?   ??? Model Order Selection
?
Stability Theory (Lyapunov)
??? Robustness Analysis ? dmc_stability.c
    ??? Eigenvalue Analysis
    ??? Lyapunov Functions
    ??? Monte Carlo Methods

DMC depends on:
  1. PID Control (mini-pid-control-engineering) ? baseline comparison
  2. Linear Algebra ? Cholesky, QR, SVD
  3. Optimization Theory ? QP methods
  4. System Identification ? step response modeling
  5. Process Dynamics ? first/second-order models

Downstream modules that depend on DMC:
  1. mini-industrial-mpc-implementation ? full MPC framework
  2. mini-multi-variable-process-id ? MIMO identification
  3. mini-apc-economic-objective-function ? economic MPC
