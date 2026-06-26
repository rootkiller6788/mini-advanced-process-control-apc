# Knowledge Graph — APC Deployment & Commissioning

## L1: Definitions (Complete)
| # | Definition | C Header | Lean Formalization |
|---|-----------|----------|-------------------|
| 1 | APC project phase enumeration | `ApcPhase` in apc_project_lifecycle.h | `ApcProjectPhase` inductive type |
| 2 | Gate review decision types | `ApcGateDecision` in apc_project_lifecycle.h | `ApcGateDecision` inductive type |
| 3 | Commissioning states (OFF→OPTIMIZATION) | `ApcCommState` in apc_commissioning.h | `ApcCommState` inductive type |
| 4 | Cutover modes (immediate, bumpless, ramp) | `ApcCutoverMode` in apc_commissioning.h | — |
| 5 | Constraint types (hard/soft/rate) | `ApcConstraintType` in apc_commissioning.h | `ApcConstraintKind` inductive type |
| 6 | Test signal types (PRBS/GBN/staircase/multisine/chirp) | `ApcSignalType` in apc_step_test_design.h | — |
| 7 | Model quality metrics (R², RMSE, AIC, BIC) | `ApcModelMetric` in apc_model_validation.h | — |
| 8 | KPI types (utilization, service factor, variance reduction) | `ApcKpiType` in apc_monitoring.h | — |
| 9 | Benefit types (throughput, yield, energy, quality) | `ApcBenefitType` in apc_sustainment.h | — |
| 10 | Audit event types | `ApcAuditEventType` in apc_sustainment.h | — |
| 11 | Risk levels and categories | `ApcRiskLevel`, `ApcRiskCategory` in apc_project_lifecycle.h | — |
| 12 | Persistent excitation order | `ApcPeOrder` in apc_step_test_design.h | — |

## L2: Core Concepts (Complete)
| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Stage-gate project methodology | `apc_gate_review()`, `apc_project_advance()` |
| 2 | Persistent excitation for model ID | `apc_data_quality_check()` PE analysis |
| 3 | Bumpless transfer | `apc_bumpless_capture()`, `apc_mv_ramp()` |
| 4 | Controller warm-up and open-loop validation | `apc_commissioner_execute()` state machine |
| 5 | Model cross-validation | `apc_residual_analysis_full()` |
| 6 | Constraint management | `apc_constraint_check()`, `apc_active_constraints()` |
| 7 | KPI-based performance monitoring | `apc_kpi_update()`, `apc_health_score()` |
| 8 | Benefit sustainment | `apc_benefit_update()`, `apc_sustainment_report()` |
| 9 | Model freshness monitoring | `apc_model_freshness_assess()` |
| 10 | Audit trail for regulatory compliance | `apc_audit_log()`, `apc_audit_search()` |

## L3: Engineering Structures (Complete)
| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Project state machine (12 phases, 11 gates) | `ApcProject` struct, 12-phase lifecycle |
| 2 | Commissioning state machine (8 states) | `ApcCommissioner` struct with legal transition table |
| 3 | Risk register with weighted scoring | `ApcRiskEntry` array, `apc_risk_exposure()` |
| 4 | Resource cost estimation (EVM) | `apc_phase_labor_cost()`, `apc_evm_update()` |
| 5 | KPI dashboard with EWMA filtering | `ApcMonitor` struct with 8 KPI types |
| 6 | Audit trail with search | Dynamic `ApcAuditEntry` array, `apc_audit_search()` |
| 7 | Signal generation pipeline | PRBS, GBN, staircase, multisine, chirp generators |

## L4: Engineering Laws & Standards (Complete)
| # | Standard | Implementation |
|---|----------|---------------|
| 1 | ISA-106 Procedure Automation for Continuous Processes | `apc_isa106_map_phase()`, `apc_isa106_compliant()` |
| 2 | Stage-gate methodology (Cooper, 1990) | Gate review criteria, must-satisfy check |
| 3 | ISO 50001 Energy Management | Benefit tracking for energy reduction |
| 4 | Industry model acceptance criteria (R²>0.6, RMSE%<10%) | `apc_model_quality_assess()` thresholds |
| 5 | Durbin-Watson whiteness test (DW∈[1.5,2.5]) | `apc_durbin_watson()` |
| 6 | Ljung-Box test for residual whiteness (p>0.05) | `apc_ljung_box_test()` |
| 7 | Process capability indices (Cp/Cpk > 1.33) | `apc_process_capability()` |
| 8 | Formal state machine safety theorems | 6 theorems in apc_deployment.lean |

## L5: Algorithms & Methods (Complete)
| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | LFSR-based PRBS generation (Galois configuration) | `apc_prbs_generate()` |
| 2 | GBN with user-tunable switching probability | `apc_gbn_generate()` |
| 3 | Multisine with Schroeder phase design | `apc_multisine_generate()` |
| 4 | Linear chirp generation | `apc_chirp_generate()` |
| 5 | Staircase signal for nonlinearity detection | `apc_staircase_generate()` |
| 6 | Adjusted R² with parameter penalization | `apc_compute_r_squared()` |
| 7 | AIC/AICc/BIC information criteria | `apc_compute_information_criteria()` |
| 8 | Durbin-Watson autocorrelation test | `apc_durbin_watson()` |
| 9 | Ljung-Box Q-test for whiteness | `apc_ljung_box_test()` |
| 10 | Cross-correlation residual analysis | `apc_residual_cross_correlation()` |
| 11 | Harris performance index (minimum variance benchmark) | `apc_harris_index()` |
| 12 | CUSUM degradation detection | `apc_cusum_degradation()` |
| 13 | Welford online variance algorithm | `apc_kpi_update()` |
| 14 | Bayesian online change-point detection (Adams & MacKay, 2007) | `apc_bayesian_change_detect()` |
| 15 | F-test for variance reduction significance | `apc_variance_analysis()` |
| 16 | F-critical approximation (Paulson normal approx) | `f_critical_approx()` in apc_monitoring.c |
| 17 | Chi-squared survival approximation (Wilson-Hilferty) | `chi2_survival_approx()` in apc_model_validation.c |
| 18 | Linear regression slope for degradation trend | `linear_regression_slope()` in apc_sustainment.c |

## L6: Canonical Problems (Complete)
| # | Problem | Example/Demo |
|---|---------|-------------|
| 1 | Refinery FCCU APC project lifecycle | example_refinery_fccu.c |
| 2 | Distillation column APC cutover workflow | example_cutover_workflow.c |
| 3 | Ethylene cracker benefit analysis & sustainment | example_benefit_analysis.c |

## L7: Industrial Applications (Complete)
| # | Application | Evidence |
|---|------------|----------|
| 1 | Refinery APC deployment (FCCU, Crude Unit) | example_refinery_fccu.c with site context |
| 2 | Ethylene cracker APC benefit tracking | example_benefit_analysis.c with real benefit categories |
| 3 | Operator acceptance and commissioning workflow | example_cutover_workflow.c with operator_approved flag |

## L8: Advanced Topics (Complete)
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Bayesian online change-point detection | `apc_bayesian_change_detect()` — Adams & MacKay algorithm |
| 2 | Model degradation detection with statistical rigor | `apc_model_freshness_assess()` + CUSUM |
| 3 | LP feasibility pre-check for optimizer commissioning | `lpFeasibilityCheck` in apc_deployment.lean |

## L9: Research Frontiers (Partial)
| # | Topic | Documentation |
|---|-------|--------------|
| 1 | Autonomous APC commissioning | Documented in gap-report.md |
| 2 | AI-assisted step test design | Documented in gap-report.md |
| 3 | Digital twin for APC commissioning rehearsal | Documented in gap-report.md |