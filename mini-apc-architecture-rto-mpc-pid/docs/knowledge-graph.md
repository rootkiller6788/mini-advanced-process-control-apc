# Knowledge Graph — APC Architecture: RTO-MPC-PID

## L1: Definitions (Complete ✅)

| ID | Knowledge Point | C Implementation | Lean Formalization |
|----|----------------|------------------|--------------------|
| L1.1 | CV (Controlled Variable) type | `apc_cv_t` struct in apc_common.h | `ApcVarType.CV` in .lean |
| L1.2 | MV (Manipulated Variable) type | `apc_mv_t` struct in apc_common.h | `ApcVarType.MV` in .lean |
| L1.3 | DV (Disturbance Variable) type | `apc_dv_fv_t` struct in apc_common.h | `ApcVarType.DV` in .lean |
| L1.4 | FV (Feedforward Variable) type | `apc_dv_fv_t` struct in apc_common.h | `ApcVarType.FV` in .lean |
| L1.5 | APC Layer hierarchy (PID/MPC/RTO) | `apc_layer_t` enum in apc_common.h | `ApcLayer` inductive type |
| L1.6 | Prediction horizon Hp | `apc_mpc_config_t.hp` | — |
| L1.7 | Control horizon Hu | `apc_mpc_config_t.hu` | — |
| L1.8 | Move suppression weight | `apc_mpc_config_t.r_weights` | — |
| L1.9 | Economic objective (LP/QP) | `apc_rto_objective_t` | `BoxLP` structure |
| L1.10 | APC operational modes | `apc_mode_t` enum | `ApcMode` inductive |
| L1.11 | Solver status codes | `apc_solver_status_t` enum | `SolverStatus` inductive |
| L1.12 | Constraint types | `apc_constraint_type_t` enum | `ConstraintType` inductive |
| L1.13 | PID forms (ISA/Parallel/Series) | `apc_pid_form_t` enum | — |
| L1.14 | Steady-state detection status | `apc_ss_status_t` enum | — |
| L1.15 | Model types (FIR/FOPDT/SOPDT/SS) | `apc_model_type_t` enum | — |
| L1.16 | RTO objective types | `apc_rto_obj_type_t` enum | — |
| L1.17 | Error codes | `apc_error_t` enum | — |
| L1.18 | Anti-windup strategies | `apc_pid_aw_t` enum | — |

## L2: Core Concepts (Complete ✅)

| ID | Knowledge Point | C Implementation | Lean Formalization |
|----|----------------|------------------|--------------------|
| L2.1 | Time-scale separation principle | `apc_validate_time_separation()` | `validSeparation`, theorems |
| L2.2 | Hierarchical decomposition | `apc_system_t` three-layer struct | — |
| L2.3 | Receding horizon control | `apc_mpc_execute_cycle()` | — |
| L2.4 | Degrees of Freedom (DoF) | `apc_dof_analysis_t`, `apc_rto_dof_analyze()` | `DoFAnalysis`, theorems |
| L2.5 | RGA (Relative Gain Array) | `apc_rga_compute()`, `apc_rga_t` | — |
| L2.6 | CV-MV pairing | `apc_rga_recommend_loops()` | — |
| L2.7 | Cascade control | `apc_cascade_pair_t`, `apc_cascade_execute()` | — |
| L2.8 | Ratio control | `apc_ratio_control_t`, `apc_ratio_compute_setpoint()` | — |
| L2.9 | Feedforward compensation | `apc_pid_compute_with_feedforward()` | — |
| L2.10 | Constraint propagation | `apc_constraint_cascade_t`, propagate functions | `tightening_guarantee_nat` |
| L2.11 | Steady-state detection criteria | `apc_ss_evaluate()` | `isSteadyState` |
| L2.12 | Economic optimization principle | `apc_rto_execute_cycle()` | `boxLP_optimal` |
| L2.13 | Bias update (model correction) | `apc_mpc_data_t.bias` | — |
| L2.14 | Soft vs hard constraints | `apc_cv_constraint_t`, `apc_mv_constraint_t` | — |

## L3: Engineering Structures (Complete ✅)

| ID | Knowledge Point | C Implementation |
|----|----------------|------------------|
| L3.1 | PID scan-cycle execution | `apc_pid_layer_execute()`, `apc_pid_scan_stats_t` |
| L3.2 | MPC cycle execution | `apc_mpc_execute_cycle()` |
| L3.3 | RTO cycle execution | `apc_rto_execute_cycle()` |
| L3.4 | Execution scheduler | `apc_scheduler_t`, `apc_scheduler_advance()` |
| L3.5 | Layer handshake protocol | `apc_handshake_t`, `apc_handshake_request/accept()` |
| L3.6 | Data reconciliation | `apc_data_reconciliation()` |
| L3.7 | Operator HMI interface | `apc_operator_hmi_t`, `apc_hmi_update()` |
| L3.8 | Fault detection and recovery | `apc_fault_detect/respond/recover()` |
| L3.9 | Circular buffer for real-time data | `apc_ss_state_t` history buffer |
| L3.10 | EWMA filter | `apc_ewma_filter()` |
| L3.11 | 12-bit DAC scaling | `apc_common.h` inline functions |
| L3.12 | Safe math operations | `apc_clamp()`, `apc_safe_divide()`, `apc_is_zero()` |

## L4: Engineering Laws (Complete ✅)

| ID | Knowledge Point | C Implementation | Lean Formalization |
|----|----------------|------------------|--------------------|
| L4.1 | ISA-95 functional hierarchy | `Isa95Level` mapping | `apcLayerToIsa95`, `apc_layers_ascending` |
| L4.2 | ISA-5.1 instrumentation naming | `apc_tag_t.name[32]` | — |
| L4.3 | IEC 61131-3 FB pattern | `apc_pid_loop_t` params/state separation | — |
| L4.4 | ISA-106 procedure automation | APC mode state machine | — |
| L4.5 | Purdue PERA alignment | `apc_system_t` alignment with PERA levels | — |
| L4.6 | Sampling theorem (Nyquist) | `apc_validate_time_separation()` | — |
| L4.7 | Constraint back-off for safety | `apc_constraint_propagate_rto_to_mpc()` | `tightening_guarantee_nat` |
| L4.8 | Bumpless transfer requirement | `apc_pid_bumpless_transfer()` | — |

## L5: Algorithms/Methods (Complete ✅)

| ID | Knowledge Point | C Implementation | Lean Formalization |
|----|----------------|------------------|--------------------|
| L5.1 | DMC (Dynamic Matrix Control) | `apc_dmc_model_t`, `apc_mpc_execute_cycle()` | — |
| L5.2 | FIR step response model | `apc_dmc_model_from_fopdt()` | — |
| L5.3 | Dynamic matrix construction | `apc_dynamic_matrix_build()` | — |
| L5.4 | Active Set QP solver | `apc_qp_solve_active_set()` (Cholesky) | — |
| L5.5 | Interior point QP solver | `apc_qp_solve_interior_point()` | — |
| L5.6 | Simplex LP solver | `apc_lp_solve_simplex()` | `boxLP_vertex_optimal` |
| L5.7 | Sequential LP (SLP) | `apc_slp_iteration()`, `apc_slp_config_t` | — |
| L5.8 | Kalman filter (state estimation) | `apc_kalman_update()` | — |
| L5.9 | RGA analysis (Bristol, 1966) | `apc_rga_compute()` with Gaussian elimination | — |
| L5.10 | Ziegler-Nichols tuning | `apc_pid_tune_ziegler_nichols_oscillation()` | — |
| L5.11 | IMC tuning (Rivera, Morari, Skogestad) | `apc_pid_tune_imc()` | — |
| L5.12 | Skogestad SIMC tuning | `apc_pid_tune_skogestad()` | — |
| L5.13 | Cohen-Coon tuning | `apc_pid_tune_cohen_coon()` | — |
| L5.14 | Steady-state detection (Cao & Rhinehart) | `apc_ss_evaluate()` | `isSteadyState` |
| L5.15 | Data reconciliation (WLS) | `apc_data_reconciliation()` | — |
| L5.16 | Gross error detection | `apc_gross_error_detection()` | — |
| L5.17 | Harris performance index | `apc_pid_performance_harris_index()` | — |
| L5.18 | Velocity form PID | `apc_pid_compute_isa_velocity()` | — |
| L5.19 | 2×2 decoupler design | `apc_decoupler_2x2_design()` | — |
| L5.20 | Active constraint identification | `apc_rto_find_active_constraints()` | — |

## L6: Canonical Problems (Complete ✅)

| ID | Problem | Implementation |
|----|---------|---------------|
| L6.1 | Distillation column temperature control | `apc_pid_distillation_configure()` |
| L6.2 | Reactor temperature cascade control | `apc_pid_reactor_configure()` |
| L6.3 | Averaging level control | `apc_pid_level_averaging_configure()` |
| L6.4 | FCCU economic optimization | `apc_rto_fccu_optimize()` |
| L6.5 | Ethylene cracker RTO | `apc_rto_ethylene_optimize()` |
| L6.6 | 2×2 distillation MPC | `example_mpc_optimization.c` |
| L6.7 | Full three-layer simulation | `example_three_layer_apc.c` |
| L6.8 | PID regulatory example | `example_pid_regulatory.c` |

## L7: Industrial Applications (Partial+ ✅)

| ID | Application | Reference |
|----|------------|-----------|
| L7.1 | Honeywell Profit Suite (Profit Controller/Optimizer) | RTO & MPC layer structures |
| L7.2 | AspenTech DMCplus/DMC3 | DMC algorithm implementation |
| L7.3 | Shell DMC with real-time optimization | Steady-state target optimization |
| L7.4 | FCCU APC (refinery) | Canonical FCCU problem with full economic model |
| L7.5 | Ethylene cracker APC (petrochemical) | Canonical cracker problem with coking model |

## L8: Advanced Topics (Partial+ ✅)

| ID | Topic | Implementation |
|----|-------|---------------|
| L8.1 | Robust MPC under model uncertainty | `apc_robust_model_t`, `apc_robust_mpc_targets()` |
| L8.2 | Economic MPC (combined RTO+MPC) | `apc_economic_mpc_t`, `apc_economic_mpc_optimize()` |
| L8.3 | Time-varying dynamics detection | `apc_time_varying_detect()` |
| L8.4 | Multi-scenario robust optimization | `apc_robust_solution_t` |
| L8.5 | Adaptive PID gain scheduling | PID layer parameter structures |

## L9: Industry Frontiers (Partial ✅)

| ID | Topic | Documentation |
|----|-------|--------------|
| L9.1 | IT/OT convergence | ISA-95 mapping in Lean formalization |
| L9.2 | Autonomous operations (Level 4) | APC mode state machine toward autonomous |
| L9.3 | Digital twin integration | Robust multi-scenario optimization |
| L9.4 | Industry 4.0 APC architectures | Three-layer integration design |

## Summary

- **L1 Definitions**: Complete (18 items with C structs and Lean types)
- **L2 Core Concepts**: Complete (14 items with implementations)
- **L3 Engineering Structures**: Complete (12 items)
- **L4 Engineering Laws**: Complete (8 items)
- **L5 Algorithms**: Complete (20 algorithms implemented)
- **L6 Canonical Problems**: Complete (8 problems with examples)
- **L7 Applications**: Partial+ (5 industrial applications referenced)
- **L8 Advanced Topics**: Partial+ (5 advanced topics)
- **L9 Frontiers**: Partial (4 items documented)
