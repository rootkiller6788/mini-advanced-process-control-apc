# Course Tree — mini-rto-real-time-optimization

## Prerequisite Knowledge

`
Linear Algebra
  ├── Matrix operations, Gaussian elimination
  ├── Eigenvalues, positive definiteness (Cholesky)
  └── Vector spaces, linear independence (LICQ)

Calculus
  ├── Multivariate derivatives (gradient, Hessian)
  ├── Taylor series expansion (SQP linearization)
  └── Lagrange multiplier theory (KKT conditions)

Probability & Statistics
  ├── Normal distribution, CDF, quantile
  ├── F-distribution, t-distribution, chi-squared
  ├── Hypothesis testing (F-test, t-test, global test)
  └── Maximum likelihood estimation

Optimization Theory
  ├── Linear Programming (simplex, duality)
  ├── Quadratic Programming (active-set, KKT system)
  ├── Nonlinear Programming (SQP, GRG, line search)
  └── Constraint qualification (LICQ, MFCQ)

Process Engineering
  ├── Mass and energy balances
  ├── Chemical reaction kinetics (Arrhenius)
  ├── Distillation column modeling
  └── Refinery unit operations

Control Engineering
  ├── PID control, MPC
  ├── Cascade control (RTO-MPC-SISO)
  ├── Steady-state vs. dynamic operation
  └── Anti-windup, bumpless transfer (setpoint deployment)
`

## Internal Dependency Graph

`
rto_core (state machine, KKT, config)
  ├──> rto_steady_state (statistical SS detection)
  ├──> rto_reconciliation (data reconciliation + param est)
  ├──> rto_objective (economic functions)
  ├──> rto_constraint (back-off, feasibility, LICQ)
  ├──> rto_solver (LP, QP, NLP solvers)
  └──> rto_adaptation (modifier adaptation, ISOPE)

rto_formal.lean (formal verification)
  ├── Proves: state machine safety, DOF invariant
  ├── Proves: redundancy detectable theorem
  ├── Proves: R-test monotonicity
  └── Proves: filter contraction in Nat arithmetic
`

## Dependency on Other Modules

| This Module Depends On | For |
|------------------------|-----|
| mini-pid-control-engineering | Lower-level controller that receives RTO setpoints |
| mini-advanced-pid-tuning | Controller tuning for RTO setpoint tracking |
| mini-feedforward-cascade-ratio | RTO-MPC-PID cascade architecture |
| mini-dcs-architecture-application | DCS infrastructure hosting RTO |

## Modules That Depend On This

| Module | How It Uses RTO |
|--------|-----------------|
| mini-industrial-mpc-implementation | MPC receives RTO targets and LP costs |
| mini-soft-sensor-inferential | Provides inferred measurements for reconciliation |
| mini-industrial-ai-control-fusion | AI-enhanced modifier adaptation |