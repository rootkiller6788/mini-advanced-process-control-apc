# Course Dependency Tree — APC Deployment & Commissioning

## Prerequisites
```
mini-pid-control-engineering (1)
  └── mini-advanced-pid-tuning (2)
       └── mini-feedforward-cascade-ratio (3)
            └── mini-plc-iec61131-fundamentals (4)
                 └── mini-dcs-architecture-application (7)
                      └── mini-advanced-process-control-apc (12)
                           └── mini-apc-deployment-commissioning ◀ YOU ARE HERE
```

## Internal Dependencies
```
apc_project_lifecycle.h/c
  ├── apc_step_test_design.h/c
  │     └── apc_model_validation.h/c
  ├── apc_commissioning.h/c
  │     └── apc_monitoring.h/c
  └── apc_sustainment.h/c
        └── apc_deployment.lean (formal verification)
```

## Downstream Modules
```
mini-apc-deployment-commissioning
  └── L6 examples feed into:
       ├── mini-industrial-mpc-implementation (13)
       └── mini-industrial-ai-control-fusion (18)
```

## Knowledge Flow
```
L1 Definitions ──→ L2 Core Concepts ──→ L3 Engineering Structures
                                            │
                    L4 Standards/Laws ←──────┘
                         │
                    L5 Algorithms ──→ L6 Canonical Problems
                         │                   │
                    L8 Advanced ──→ L7 Industrial Applications
                         │
                    L9 Research Frontiers
```