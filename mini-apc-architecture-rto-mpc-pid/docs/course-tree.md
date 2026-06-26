# Course Tree — APC Architecture: RTO-MPC-PID

## Prerequisite Dependencies

```
┌─────────────────────────────────────────────────┐
│  APC Architecture: RTO → MPC → PID              │
│  This module                                     │
└───────────┬──────────┬──────────┬───────────────┘
            │          │          │
    ┌───────▼──┐ ┌─────▼────┐ ┌──▼──────────────┐
    │ mini-pid │ │mini-mpc  │ │mini-rto         │
    │ control  │ │impl      │ │optimization     │
    │ (mod 1)  │ │(mod 13)  │ │(this mod)       │
    └────┬─────┘ └────┬─────┘ └──┬──────────────┘
         │            │           │
    ┌────▼────────────▼───────────▼───────────────┐
    │  mini-advanced-process-control-apc          │
    │  (module 12 parent)                         │
    └────────────┬────────────────────────────────┘
                 │
    ┌────────────▼────────────────────────────────┐
    │  Core Prerequisites:                         │
    │  • mini-pid-control-engineering (module 1)   │
    │  • mini-feedforward-cascade-ratio (mod 3)    │
    │  • mini-plc-iec61131-fundamentals (mod 4)    │
    │  • mini-dcs-architecture-application (mod 7) │
    │  • mini-industrial-communication (mod 9)     │
    │  • mini-safety-instrumented-system (mod 10)  │
    │  • mini-industrial-real-time-database (mod 11)│
    └─────────────────────────────────────────────┘
```

## Learning Path

### Foundation (Required Before This Module)
1. **PID Control Engineering** → Understand single-loop control
2. **Feedforward/Cascade/Ratio** → Multi-loop structures
3. **PLC/IEC 61131** → Scan-cycle execution model
4. **DCS Architecture** → Distributed control concepts
5. **Industrial Communication** → OPC, data flow
6. **Safety Systems** → Constraint and interlock concepts
7. **Real-Time Database** → Historian, data quality

### This Module (APC Architecture)
1. **Three-Layer Hierarchy** → RTO→MPC→PID integration
2. **Time-Scale Separation** → Singular perturbation theory
3. **Constraint Propagation** → Tightening, back-off
4. **Layer Integration** → Handshake, fault recovery

### Advanced Path (After This Module)
1. **Industrial MPC Implementation** → Production-grade MPC
2. **Soft Sensors/Inferential** → Model-based estimation
3. **Batch Control (ISA-88)** → Batch APC
4. **Industrial AI/ML Control** → Data-driven APC

## Dependency on Sibling Submodules

| Submodule | Dependency Type | Used In |
|-----------|----------------|---------|
| mini-apc-model-identification-step-test | Model building | DMC model from step tests |
| mini-apc-economic-objective-function | RTO economics | RTO objective function |
| mini-rto-real-time-optimization | LP/QP algorithms | RTO solver |
| mini-dmc-dynamic-matrix-control | DMC algorithm | MPC solver |
| mini-gpc-generalized-predictive-control | GPC algorithm | Alternative MPC |
| mini-multi-variable-process-id | MIMO model ID | Gain matrix, RGA |
| mini-apc-deployment-commissioning | Deployment | System startup/shutdown |
