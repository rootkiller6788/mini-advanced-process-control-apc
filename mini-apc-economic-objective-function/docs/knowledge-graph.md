# Knowledge Graph — Economic Objective Functions for APC/RTO

## L1: Definitions

| Entry | Type | Location |
|-------|------|----------|
| EconomicObjectiveType | enum (10 values) | economic_objective.h |
| EconomicObjectiveForm | enum (5 values) | economic_objective.h |
| EconomicObjective | struct | economic_objective.h |
| OperatingPoint | struct | economic_objective.h |
| UtilityCostModel | struct | economic_objective.h |
| ProductSpec | struct | economic_objective.h |
| FeedstockSpec | struct | economic_objective.h |
| BreakEvenAnalysis | struct | economic_objective.h |
| MultiObjectiveWeights | struct | economic_objective.h |
| ParetoPoint | struct | economic_objective.h |
| SensitivityReport | struct | economic_objective.h |
| EconomicPerformance | struct | economic_objective.h |
| LPProblem | struct | lp_optimizer.h |
| LPVariable | struct | lp_optimizer.h |
| LPConstraint | struct | lp_optimizer.h |
| LPSolution | struct | lp_optimizer.h |
| QPProblem | struct | qp_optimizer.h |
| QPSolution | struct | qp_optimizer.h |
| ConstraintType | enum (12 values) | constraint_model.h |
| ConstraintHardness | enum (4 values) | constraint_model.h |
| ConstraintPriority | enum (5 values) | constraint_model.h |
| LinearConstraint | struct | constraint_model.h |
| QualityConstraint | struct | constraint_model.h |
| ProductionCost | struct | production_economics.h |
| ProductionMargin | struct | production_economics.h |
| ProductSlate | struct | production_economics.h |
| CrudeAssay | struct | production_economics.h |
| RefineryPrices | struct | production_economics.h |
| RefineryConfig | struct | production_economics.h |
| EthyleneCrackerEconomics | struct | production_economics.h |
| PriceForecast | struct | production_economics.h |

## L2: Core Concepts

| Concept | Implementation | File |
|---------|---------------|------|
| Profit = Revenue - Cost framework | economic_objective_eval() | economic_objective.c |
| Linear profit objective | analytic gradient | economic_objective.c |
| Quadratic risk-averse objective | QP Hessian + linear term | qp_optimizer.c |
| Constraint slack and violation | constraint_evaluate_all() | constraint_model.c |
| Active/binding constraints | is_active flag | constraint_model.c |
| Hard vs soft constraints | ConstraintHardness enum | constraint_model.h |
| Shadow price (dual value) | lp_shadow_price(), dual_solution | lp_optimizer.c |
| Reduced cost | lp_reduced_cost() | lp_optimizer.c |
| Bottleneck identification | constraint_rank_by_economic_impact() | constraint_model.c |
| Break-even point | break_even_analyze() | economic_objective.c |
| Contribution margin | product_margin_analysis() | economic_objective.c |
| Product slate value | product_slate_value() | production_economics.c |
| Utility cost modeling | UtilityCostModel struct | economic_objective.h |
| Multi-objective trade-off | ParetoPoint, weighted sum | economic_objective.c |

## L3: Engineering Structures

| Structure | Implementation | File |
|-----------|---------------|------|
| LP basis factorization | matrix_invert(), matrix_solve() | lp_optimizer.c |
| Sparse LP matrix storage | LPSparseEntry, lp_dense_matrix() | lp_optimizer.c |
| KKT system assembly | qp_solve_kkt() | qp_optimizer.c |
| Active set working set | W[], nW | qp_optimizer.c |
| Penalty function framework | constraint_penalty_l1/l2() | constraint_model.c |
| Barrier function framework | constraint_barrier_value() | constraint_model.c |
| Simplex tableau operations | pivot, ratio test, pricing | lp_optimizer.c |
| QP step length computation | alpha with blocking constraint | qp_optimizer.c |
| Gaussian elimination solver | qp_linear_solve() | qp_optimizer.c |
| Cholesky decomposition | qp_check_convexity() | qp_optimizer.c |

## L4: Fundamental Theorems

| Theorem | Statement | Verification |
|---------|-----------|-------------|
| Kuhn-Tucker FOC | c + A^T lambda = 0, lambda^T slacks = 0 | Lean: kkt_necessary_lp |
| LP Strong Duality | primal_opt = dual_opt | Lean: lp_strong_duality |
| Fundamental Theorem of LP | Opt at vertex | Lean: lp_optimal_at_vertex |
| Convex QP: local=global | Convex => unique global min | Lean: local_min_is_global_for_convex_qp |
| Bland anti-cycling | Finite termination | Lean: bland_rule_prevents_cycling |
| Active Set finite termination | <= 200 iterations non-degenerate | Lean: active_set_finite_termination |
| Marginal profit = reduced cost | dJ/dx_j = rc_j | Lean: marginal_profit_equals_reduced_cost |
| Break-even condition | Q_be = F/(p-v) | Lean: break_even_condition |
| Shadow price theorem | dJ*/db = lambda | Lean: shadow_price_marginal_value |
| Weighted-sum Pareto optimal | w in (0,1) => Pareto | Lean: weighted_sum_pareto_optimal |

## L5: Algorithms

| Algorithm | Implementation | File |
|-----------|---------------|------|
| Two-Phase Revised Simplex | simplex_phase1(), simplex_phase2() | lp_optimizer.c |
| Dantzig pricing | most negative reduced cost | lp_optimizer.c |
| Bland's anti-cycling rule | smallest-index entering/leaving | lp_optimizer.c |
| Primal Active Set QP | qp_solve() | qp_optimizer.c |
| KKT subproblem solver | qp_solve_kkt() | qp_optimizer.c |
| Armijo backtracking | economic_line_search() | economic_objective.c |
| Central finite difference gradient | economic_objective_gradient() | economic_objective.c |
| Central finite difference Hessian | economic_objective_hessian() | economic_objective.c |
| L1 exact penalty | constraint_penalty_l1() | constraint_model.c |
| L2 quadratic penalty | constraint_penalty_l2() | constraint_model.c |
| Log barrier method | constraint_barrier_value() | constraint_model.c |
| Merit order boiler dispatch | boiler_loading_optimization() | production_economics.c |
| NPV via discounted cash flow | apc_npv_calculation() | economic_objective.c |
| IRR via Newton-Raphson | apc_irr_calculation() | economic_objective.c |
| Weighted-sum Pareto trace | compute_pareto_frontier() | economic_objective.c |
| VaR historical simulation | production_var() | production_economics.c |
| CVaR expected shortfall | production_cvar() | production_economics.c |
| IIS deletion filtering | constraint_find_conflict() | constraint_model.c |
| Constraint relaxation hierarchy | constraint_relax_by_priority() | constraint_model.c |

## L6: Canonical Problems

| Problem | Example | Location |
|---------|---------|----------|
| Refinery crude selection LP | example_refinery_lp.c | examples/ |
| Utility system economic dispatch | example_utility_optimization.c | examples/ |
| Boiler loading optimization | test_boiler_loading() | tests/ |
| Ethylene cracker feed optimization | test_cracker_feed_selection() | tests/ |
| Break-even analysis | test_break_even() | tests/ |
| APC benefit estimation | test_control_value() | tests/ |
| APC project NPV/IRR | example_apc_justification.c | examples/ |

## L7: Industrial Applications

| Application | Keywords | Implementation |
|-------------|----------|---------------|
| Refinery planning LP | Aspen PIMS, ROMeo, GRM, NCM | refinery_crude_optimization() |
| Ethylene cracker economics | Steam cracker, olefin margin | ethylene_cracker_margin() |
| Utility system optimization | Steam/power dispatch, multi-boiler | utility_system_optimize() |
| Product slate optimization | Gasoline, diesel, jet pricing | product_margin_analysis() |

## L8: Advanced Topics

| Topic | Implementation | Status |
|-------|---------------|--------|
| Value at Risk (VaR) | production_var() | Complete |
| Conditional VaR (CVaR) | production_cvar() | Complete |
| Pareto multi-objective | compute_pareto_frontier() | Complete |
| Stochastic production planning | stochastic_production_plan() | Complete |
| Economic back-off | economic_backoff_compute() | Complete |
| Markowitz risk-averse QP | qp_from_economic_objective() | Complete |
| Robust constraint handling | constraint_backoff_compute() | Complete |

## L9: Research Frontiers

| Topic | Status | Artifact |
|-------|--------|----------|
| Autonomous economic operations | Documented | apc_economics.lean (AutonomyLevel) |
| Digital twin for economic optimization | Documented | docs/course-tree.md |
| AI-driven RTO | Documented | docs/course-tree.md |
| IT/OT convergence for real-time economics | Documented | docs/course-tree.md |