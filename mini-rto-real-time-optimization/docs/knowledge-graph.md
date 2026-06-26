# Knowledge Graph — mini-rto-real-time-optimization

## L1: Definitions (Complete)
- RTO lifecycle states (idle, ss_detection, data_recon, param_est, optimization, result_validation, deployment, monitoring, fault, hold)
- Trigger sources (timer, operator, disturbance, grade_change, ss_achieved, mpc_request)
- Deployment modes (direct, ramped, operator_approval, advisory)
- Variable roles (manipulated, controlled, disturbance, feedforward, state, auxiliary)
- Optimization problem types (LP, QP, NLP, MILP, MIQP, MINLP)
- Constraint types (linear_eq, linear_ineq, nonlinear_eq, nonlinear_ineq, bound, rate, soft)
- KKT multiplier and residual structures
- Solution status codes (optimal, feasible, infeasible, unbounded, max_iter, numerical_error, not_solved, local_optimal, global_optimal)
- RTO configuration parameters
- RTO-MPC interface definition
- Economic objective types (profit, cost, margin, energy, yield, quality_cost, emissions, multi_weighted, lexicographic, utility_cost)
- Economic data structure (product/feed/energy/utility/catalyst/waste/emissions prices, discount, tax rate)
- Constraint categories (safety, environmental, equipment, quality, economic, operability)
- Constraint hardness (hard, soft_backoff, soft_target, ramped)
- Constraint back-off parameters
- LP/QP/NLP problem structures
- Steady-state detection status and methods (F-test, t-test, R-test, variance_ratio, composite)
- Measurement types (measured, unmeasured, virtual, redundant, observable)
- Gross error types (none, bias, drift, outlier, lost_signal, noise_spike)
- Balance equation structure
- Modifier adaptation strategies (none, bias_only, gradient_only, bias_gradient, isope, constraint_bias, full_adaptation)
- Convergence status (converging, converged, diverging, oscillating, not_started, insufficient_data)
- ISOPE state definition

## L2: Core Concepts (Complete)
- RTO-MPC cascade: setpoint/lp-optimum interface communication protocol
- RTO lifecycle state machine with valid/invalid transition rules
- Configuration validation with error reporting
- Degrees of freedom calculation (DOF = n_mv - n_active_eq_constraints)
- Economic trade-off: profit maximization vs cost minimization
- Breakeven analysis: point where marginal profit = 0
- Constraint prioritization by category (safety > environmental > equipment > quality > economic > operability)
- Constraint aggregation and filtering for problem size reduction
- Solver type selection heuristic (LP/QP/NLP based on problem structure)
- Steady-state prerequisite for RTO execution
- Data reconciliation to close mass/energy balances before optimization
- Observability classification: which variables are determinable from balances
- Measurement redundancy: ability to detect gross errors via cross-validation
- Model-plant mismatch (MPM) and need for adaptation
- Sufficient excitation requirement for gradient estimation

## L3: Engineering Structures (Complete)
- RTO state machine: explicit transition table with validity checks
- KKT optimality condition computation: sparse gradient/Jacobian assembly
- Revised simplex tableau: basis inverse, entering/leaving variable selection
- QP active-set: KKT system matrix assembly [H A^T; A 0]
- NLP SQP framework: BFGS Hessian approximation, line search
- GRG method: basic/nonbasic variable partitioning, reduced gradient
- Sliding window statistics: Welford online mean/variance algorithm
- Balance coefficient matrix: sparse row-major storage for reconciliation
- Measurement covariance diagonal (W^-1 weighting matrix)
- Exponential filter chain for parameter/modifier smoothing
- Modifier storage: per-variable bias and gradient terms with confidence tracking
- ISOPE parameter update: gradient matching with gain matrix

## L4: Fundamental Laws (Complete)
- KKT first-order necessary conditions (Nocedal & Wright 2006, Theorem 12.1):
  - Stationarity: ∇f(x*) + Σλ_i∇g_i(x*) + Σμ_j∇h_j(x*) = 0
  - Primal feasibility: g_i(x*) ≤ 0, h_j(x*) = 0
  - Dual feasibility: λ_i ≥ 0 for inequality constraints
  - Complementary slackness: λ_i·g_i(x*) = 0
- Linear Independence Constraint Qualification (LICQ): Nocedal & Wright Def.12.4
- Gram-Schmidt orthonormalization for rank determination
- LP duality: primal-dual relationship via simplex multipliers (shadow prices)
- QP KKT conditions with Wolfe duality
- F-distribution for variance ratio testing (SS detection)
- Student's t-distribution for mean equality testing
- Paulson F-transform for critical value computation
- Cauchy-Rhinehart R-statistic: R = (2-λ)·σ²_f / σ²_d
- Conservation laws: mass/energy balance as equality constraints
- Maximum likelihood estimation → weighted least squares data reconciliation
- Crowe's matrix projection method for reconciliation
- Gauss-Newton: normal equations J^T·J·Δp = J^T·r
- Banach fixed-point theorem: modifier filter convergence
- Modifier adaptation KKT matching conditions (Marchetti et al. 2009)

## L5: Algorithms/Methods (Complete)
- **KKT Verification**: stationarity, complementarity, full residual computation
- **Two-Phase Revised Simplex**: Phase I (artificial basis) + Phase II (optimization), Bland's rule anti-cycling
- **LP Sensitivity Analysis**: reduced costs, shadow prices
- **Primal Active-Set QP**: solve KKT at each active set change, step-length computation
- **Sequential Quadratic Programming (SQP)**: BFGS Hessian + line search + QP subproblem
- **Generalized Reduced Gradient (GRG)**: reduced space Newton with projection
- **Armijo Line Search**: sufficient decrease with backtracking
- **BFGS Update**: rank-2 Hessian approximation maintaining PSD property
- **Finite Difference Gradient**: central difference O(n) function evaluations
- **Cholesky PSD Check**: attempted factorization for convexity verification
- **Gaussian Elimination**: partial pivoting for basis inverse and KKT solve
- **F-test**: variance ratio with Paulson F-critical approximation
- **t-test**: Welch t-test with Satterthwaite degrees of freedom
- **R-test**: Cao-Rhinehart exponential filter variance ratio
- **Composite SS Detection**: multi-method voting with trend rejection
- **WLS Data Reconciliation**: iterative gradient descent on Lagrangian
- **Gross Error Detection**: Measurement Test (MT) with z-score, Global Test (GT) with χ²
- **Gauss-Newton Parameter Estimation**: with finite-difference Jacobian option
- **Model Selection**: AIC criterion (n·ln(RSS/n) + 2k), R² goodness of fit
- **Bias Modifier**: ε = J_plant(x*) - J_model(x*)
- **Gradient Modifier**: λ = ∇J_plant - ∇J_model
- **Exponential Filter**: ε_k = (1-α)·ε_{k-1} + α·ε_new for both bias and gradient
- **ISOPE Update**: p_{k+1} = p_k + K_p·(∇J_plant - ∇J_model(p_k))
- **Constraint Modifier**: γ_i = g_plant,i(x*) - g_model,i(x*)
- **NPV Analysis**: NPV = -CAPEX + Σ CF_t/(1+r)^t
- **Payback Period**: with linear interpolation for fractional year

## L6: Canonical Problems (Complete)
- Refinery crude distillation blend optimization (LP) → ex01_lp_refinery.c
- CSTR reactor temperature optimization with Arrhenius kinetics (NLP) → ex02_nlp_reactor.c
- Benzene/Toluene distillation column full RTO cycle → ex03_rto_cycle.c
- Two-product distillation column LP → example_rto_distillation.c
- Exothermic CSTR QP reactor optimization → example_rto_reactor.c
- Flow network data reconciliation → example_rto_reconciliation.c

## L7: Industrial Applications (Complete)
- **Petrochemical refining** (Detroit fuel grade, sulfur/flash/cetane specs) → ex01
- **Chemical reactor safety** (Fukushima-grade temperature limits) → ex02
- **Petrochemical distillation** (BASF / Air Liquide style RTO) → ex03
- **Process data quality management** (ISO 9001 reconciliation) → example_rto_reconciliation.c
- **Column product purity economics** (benzene/toluene separation) → example_rto_distillation.c
- **Reactor safety-constrained optimization** → example_rto_reactor.c

## L8: Advanced Topics (Partial+)
- BFGS quasi-Newton Hessian approximation with curvature condition
- Sequential Quadratic Programming with penalty-based constraint handling
- Modifier adaptation convergence via contraction mapping (Banach fixed-point)
- ISOPE: Integrated System Optimization and Parameter Estimation (Roberts 1979)
- Gram-Schmidt-based LICQ verification
- Exponential filter confidence assessment for modifier age
- Paulson F-critical transform with numerical bisection
- Lean 4 formal verification: 11 theorems covering state machine safety, DOF invariant, redundancy, R-test monotonicity, filter contraction

## L9: Research Frontiers (Partial)
- Model-plant mismatch quantification via gradient correction
- Adaptive back-off with dynamic safety margin adjustment
- Convergence analysis of ISOPE under measurement noise (theoretical framework)
- Lean 4 formal verification of real-time optimization properties
- Foundation for autonomous RTO (L4 Autonomous Operations per ISA-106)