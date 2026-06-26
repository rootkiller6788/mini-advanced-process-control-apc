# Mini Advanced Process Control (APC)

A collection of **from-scratch, zero-dependency C implementations** of industrial Advanced Process Control (APC) algorithms. Each module maps to leading university control engineering courses, translating textbook theory—from system identification through model predictive control to real-time optimization—into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|--------|--------|-------------|
| [mini-apc-architecture-rto-mpc-pid](mini-apc-architecture-rto-mpc-pid/) | Three-layer APC architecture (RTO→MPC→PID), inter-layer communication, state machine orchestration | MIT 6.241J, MIT 10.450, CMU 24-766 |
| [mini-apc-deployment-commissioning](mini-apc-deployment-commissioning/) | Controller commissioning, bumpless transfer, model validation, performance monitoring, step-test design | MIT 2.830, McMaster CHENG 4C04 |
| [mini-apc-economic-objective-function](mini-apc-economic-objective-function/) | Economic objective formulation, constraint modeling, linear and bound constraint sets for APC/RTO | Stanford EE364A, Stanford CME 334 |
| [mini-apc-model-identification-step-test](mini-apc-model-identification-step-test/) | Step-test model identification, least squares estimation, recursive parameter estimation, model validation | MIT 2.171, Linköping TSRT 62 |
| [mini-dmc-dynamic-matrix-control](mini-dmc-dynamic-matrix-control/) | Dynamic Matrix Control (DMC), QP solver, move suppression, constrained/unconstrained solutions | UT Austin CHE 466, CMU 24-779 |
| [mini-gpc-generalized-predictive-control](mini-gpc-generalized-predictive-control/) | Generalized Predictive Control (GPC), adaptive control, constraint handling, Diophantine equations | UT Austin CHE 466, Oxford | 
| [mini-multi-variable-process-id](mini-multi-variable-process-id/) | MIMO system identification, ARX models, PCA/PLS, subspace identification, prediction error methods | MIT 2.171, Linköping TSRT 62 |
| [mini-rto-real-time-optimization](mini-rto-real-time-optimization/) | Real-Time Optimization (RTO), modifier adaptation, data reconciliation, constraint back-off | NTNU TKP 4170, CMU 24-766 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `tests/`, and `benches/`
- **Theory-to-code mapping** — every module maps directly to established control engineering curricula (MIT, Stanford, UT Austin, NTNU, etc.)
- **Industrial relevance** — algorithms reflect real-world APC practice: step testing, model ID, MPC, economic optimization, commissioning workflows

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-apc-architecture-rto-mpc-pid
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-advanced-process-control-apc/
├── mini-apc-architecture-rto-mpc-pid/    # Three-layer RTO→MPC→PID architecture
├── mini-apc-deployment-commissioning/    # Commissioning, bumpless transfer, model validation
├── mini-apc-economic-objective-function/ # Economic objectives and constraint modeling
├── mini-apc-model-identification-step-test/ # Step-test identification and estimation
├── mini-dmc-dynamic-matrix-control/      # Dynamic Matrix Control with QP solver
├── mini-gpc-generalized-predictive-control/ # Generalized Predictive Control
├── mini-multi-variable-process-id/       # MIMO system identification
└── mini-rto-real-time-optimization/      # Real-time optimization and modifier adaptation
```

## License

MIT
