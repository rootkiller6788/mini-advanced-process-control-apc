# Knowledge Graph ? DMC (Dynamic Matrix Control)

## L1: Definitions ? Complete ?

| # | Concept | C Implementation | Lean Formalization |
|---|---------|-----------------|-------------------|
| 1 | DMC Configuration (P, M, lambda) | `DMCConfig` struct | `DMCConfig` structure |
| 2 | Step Response Model (coefficients s_k) | `StepResponseModel` struct | `StepResponseModel` structure |
| 3 | Dynamic Matrix (Toeplitz) | `DynamicMatrix` struct | `dynamic_matrix` function |
| 4 | DMC State (free response, disturbance) | `DMCState` struct | `RecedingHorizonState` structure |
| 5 | DMC Solution (du, J_opt) | `DMCSolution` struct | ? |
| 6 | DMC Constraints | `DMCConstraints` struct | `DMCConstraints` structure |
| 7 | DMC Performance Metrics | `DMCPerformance` struct | ? |
| 8 | Algorithm Variants | `DMCAlgorithm` enum | ? |
| 9 | Solver Status Codes | `DMCStatus` enum | ? |
| 10 | MIMO Step Model | `MIMOStepModel` struct | ? |

## L2: Core Concepts ? Complete ?

| # | Concept | Implemented In |
|---|---------|---------------|
| 1 | Receding Horizon Principle | `dmc_online_step()` |
| 2 | Free Response vs Forced Response | `dmc_predict_free_response()`, `dmc_predict_forced_response()` |
| 3 | Disturbance Estimation (integral action) | `dmc_estimate_disturbance()` |
| 4 | Reference Trajectory | `dmc_setpoint_trajectory_generate()` |
| 5 | Move Suppression Trade-off | `dmc_move_suppression_sweep()` |
| 6 | Superposition Principle | `dmc_predict_total_response()` |
| 7 | Open-loop Prediction | `step_model_predict()` |
| 8 | Closed-loop Correction (feedback) | `dmc_state_update()` |

## L3: Engineering Structures ? Complete ?

| # | Structure | Implemented In |
|---|-----------|---------------|
| 1 | Toeplitz Dynamic Matrix | `dmc_build_dynamic_matrix()` |
| 2 | Convolution Representation | `step_model_predict()` |
| 3 | Matrix-Vector Multiply | `dmc_matrix_vector_mul()` |
| 4 | MIMO Block Dynamic Matrix | `dmc_build_mimo_dynamic_matrix()` |
| 5 | Cholesky Decomposition | `dmc_cholesky_decompose()` |
| 6 | QR Decomposition (MGS) | `dmc_qr_decompose()` |
| 7 | Singular Value Decomposition | `dmc_compute_singular_values()` |
| 8 | Householder Reflector | `dmc_householder_reflector()` |
| 9 | Circular Input Buffer | `DMCState.past_u`, buffer_idx |
| 10 | Prediction Vector | `y_free[]` in DMCState |

## L4: Engineering Laws/Theorems ? Complete ?

| # | Theorem/Law | Code Verification |
|---|------------|------------------|
| 1 | Tikhonov Regularization Equivalence | `dmc_unconstrained_solve()` with lambda |
| 2 | Normal Equations Derivation | `dmc_gain_matrix_compute()` |
| 3 | KKT Optimality Conditions | `dmc_kkt_verify()` |
| 4 | Monotonicity of du in lambda | `dmc_move_suppression_sweep()` |
| 5 | Truncation Error Bound | `step_model_truncate()` |
| 6 | Nominal Stability (P >= N + M) | `dmc_stability_eigenvalues()` |
| 7 | Small Gain Theorem (robustness) | `dmc_robustness_margins()` |
| 8 | Persistence of Excitation | PRBS in `dmc_identification.c` |
| 9 | AIC Model Selection | `step_model_aic()`, `dmc_model_order_selection()` |
| 10 | Gauss-Markov Theorem (LS optimality) | `step_model_identify_ls()` |

## L5: Algorithms/Methods ? Complete ?

| # | Algorithm | Implemented In |
|---|-----------|---------------|
| 1 | Unconstrained DMC (analytic) | `dmc_unconstrained_solve()` |
| 2 | DMC Gain Matrix Pre-computation | `dmc_gain_matrix_compute()` |
| 3 | Active-Set QP for Constrained DMC | `dmc_qp_active_set_solve()` |
| 4 | Interior-Point Barrier Method | `dmc_qp_interior_point()` |
| 5 | QR-based Least Squares | `dmc_qr_solve()` |
| 6 | Cholesky-based Normal Equations | `dmc_cholesky_solve()` |
| 7 | FIR Identification (LS) | `dmc_fir_identify_ls()` |
| 8 | ARX Identification | `dmc_arx_identify_ls()` |
| 9 | Instrumental Variable Method | `dmc_instrumental_variable()` |
| 10 | Prediction Error Method (PEM) | `dmc_pem_identify()` |
| 11 | PRBS Signal Generation | `dmc_prbs_generate()` |
| 12 | Step Test Design | `dmc_step_test_design()` |
| 13 | Move Blocking | `dmc_move_blocking_reduce()` |
| 14 | Warm Start for QP | `dmc_qp_warm_start()` |
| 15 | Jacobi Eigenvalue Algorithm | `dmc_compute_singular_values()` |
| 16 | Transfer Function to Step Response | `step_model_from_transfer_function()` |

## L6: Canonical Problems ? Complete ?

| # | Problem | Example/Demo |
|---|---------|-------------|
| 1 | FOPDT Setpoint Tracking | `example_siso_first_order.c` |
| 2 | Deadtime-Dominant Process | `example_deadtime_process.c` |
| 3 | Constrained Control (Input Saturation) | `example_constrained_dmc.c` |
| 4 | Disturbance Rejection | `dmc_simulate_disturbance_rejection()` |
| 5 | MIMO Gain Matrix | `mimo_step_get_gain_matrix()` |
| 6 | Model Order Selection | `dmc_model_order_selection()` |

## L7: Industrial Applications ? Partial ??

| # | Application | Evidence |
|---|------------|----------|
| 1 | Shell Oil Refinery DMC (Cutler & Ramaker) | Code references original 1979 paper |
| 2 | Chemical Process Step Testing | `dmc_step_test_design()` with practical guidelines |
| 3 | Constraint Handling for Actuator Limits | `dmc_constrained_solve()` |

## L8: Advanced Topics ? Partial ??

| # | Topic | Implemented In |
|---|-------|---------------|
| 1 | Lyapunov Stability Analysis | `dmc_lyapunov_construct()` |
| 2 | Monte Carlo Robustness | `dmc_monte_carlo_stability()` |
| 3 | Time-Varying Lambda Adaptation | `dmc_adaptive_lambda()` |
| 4 | Interior-Point QP Method | `dmc_qp_interior_point()` |

## L9: Research Frontiers ? Partial (documented)

| # | Topic | Status |
|---|-------|--------|
| 1 | Nonlinear DMC | Documented only |
| 2 | Stochastic DMC | Documented only |
| 3 | Autonomous DMC Tuning | Documented only |
