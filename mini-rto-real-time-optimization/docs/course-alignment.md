# Course Alignment — mini-rto-real-time-optimization

## Nine-School Reference Curriculum Mapping

### MIT
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| 6.302 Feedback Systems | KKT conditions, optimization in feedback | rto_core KKT verification |
| 6.251 Mathematical Programming | LP, QP, NLP algorithms | rto_solver simplex/active-set/SQP |
| 2.171 Digital Control | State estimation, filtering | rto_reconciliation WLS, parameter est |

### Stanford
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| ENGR205 Process Control | Real-time economic optimization | rto_objective economic evaluation |
| MS&E 211 Optimization | Linear/nonlinear programming | rto_solver LP/QP implementation |
| EE392 Industrial AI | Modifier adaptation, learning | rto_adaptation bias/gradient/ISOPE |

### Berkeley
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| ME233 Advanced Control | Constrained optimal control | rto_constraint LICQ, back-off |
| IEOR 262 Math Programming | Objective formulation | rto_objective profit/margin models |
| EE C128 Mechatronics | Sensor data reconciliation | rto_reconciliation gross error detection |

### CMU
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| 24-677 Adv Ctrl Systems | Advanced process control optimization | rto_core RTO-MPC cascade |
| 21-690 Optimization | Numerical optimization algorithms | rto_solver SQP/GRG frameworks |

### Georgia Tech
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| AE 6530 Optimal Estimation | State/parameter estimation | rto_reconciliation Gauss-Newton |
| ECE 6550 Nonlinear Control | Constraint satisfaction | rto_constraint feasibility restoration |
| ISYE 6669 Deterministic Opt | LP/QP sensitivity analysis | rto_solver reduced costs |

### Purdue
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| ME 575 Industrial Control | RTO architecture, economic optimization | Full RTO lifecycle |
| ECE 602 Lumped Systems | Process modeling for optimization | Steady-state models |

### RWTH Aachen
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| Prozessoptimierung | Real-time optimization methods | Full module |
| Numerische Optimierung | Optimization algorithms | rto_solver implementations |
| Datenvalidierung | Data reconciliation | rto_reconciliation module |

### Tsinghua
| Course | Topic | RTO Module Mapping |
|--------|-------|--------------------|
| 实时优化理论与实践 | RTO theory and practice | Full module |
| 过程控制工程 | Process control optimization | rto_steady_state SS detection |

### ISA/IEC Standards
| Standard | Topic | RTO Module Mapping |
|----------|-------|--------------------|
| ISA-95 Level 4 | Business planning & logistics optimization | rto_objective NPV/payback |
| ISA-106 | Procedure automation continuous improvement | rto_adaptation convergence cycles |
| IEC 61511 | Safety instrumented systems | rto_constraint safety category |
| ISO 9001 | Quality management, data integrity | rto_reconciliation data quality |