# Course Alignment — APC Architecture: RTO-MPC-PID

## Nine-School Curriculum Mapping

| School | Course | Key Topics | Module Coverage |
|--------|--------|-----------|-----------------|
| **MIT** | 6.302 Feedback Systems | Cascade control, hierarchical design | Cascade PID, three-layer hierarchy |
| **MIT** | 2.171 Digital Control | Discrete-time MPC, state estimation | DMC, Kalman filter |
| **Stanford** | ENGR205 Process Control | MPC fundamentals, constraint handling | Full MPC with QP solver |
| **Stanford** | AA272 GNSS | Kalman filtering, estimation | Kalman filter in MPC layer |
| **Berkeley** | ME233 Advanced Control | Optimal control, LQR, MPC | QP formulation, DMC |
| **CMU** | 24-677 Adv Ctrl Systems | Multivariable control, RGA | RGA analysis, decoupling |
| **CMU** | 18-771 Linear Systems | State-space, controllability | SS model, Kalman filter |
| **Georgia Tech** | ECE 6550 Nonlinear Control | Lyapunov stability, nonlinear MPC | Robust MPC, time-varying detection |
| **Purdue** | ECE 602 Lumped Systems | Process modeling, FOPDT | FOPDT/SOPDT/Integrating models |
| **Purdue** | ME 575 Industrial Control | PID tuning, cascade, feedforward | PID tuning rules (4 methods) |
| **RWTH Aachen** | Industrial Control Systems | PLC/SCADA, IEC 61131-3 | PID layer with scan-cycle model |
| **RWTH Aachen** | PLC/SCADA Engineering | Industrial communication | Layer handshake, OPC concepts |
| **Tsinghua** | 过程控制工程 | Distillation, reactor control | FCCU, ethylene cracker problems |
| **Tsinghua** | 运动控制 | Servo control, positioning | PID servo analysis |
| **ISA/IEC** | ISA-88 Batch Control | Batch process models | — |
| **ISA/IEC** | ISA-95 Enterprise-Control | Functional hierarchy | ISA-95 level mapping |
| **ISA/IEC** | IEC 61131-3 PLC languages | Function blocks | PID FBs |
| **ISA/IEC** | IEC 61508/61511 SIS | Safety instrumented systems | Constraint back-off for safety |
| **ISA/IEC** | ISA-106 Procedure Automation | State machines | APC mode state machine |

## Key Textbook Alignment

| Textbook | Author(s) | Coverage |
|----------|-----------|----------|
| Model Predictive Control: Theory, Computation, and Design | Rawlings, Mayne, Diehl (2017) | MPC, QP, stability |
| Predictive Control with Constraints | Maciejowski (2002) | DMC, constraint handling |
| Process Dynamics and Control | Seborg, Edgar, Mellichamp (2016) | PID, FOPDT models, cascade |
| PID Controllers: Theory, Design, and Tuning | Astrom & Hagglund (1995) | PID tuning, anti-windup |
| Nonlinear Programming | Biegler (2010) | RTO, SLP, optimization |
| Numerical Optimization | Nocedal & Wright (2006) | QP, LP solvers |
| Data Reconciliation and Gross Error Detection | Narasimhan & Jordache (2000) | Data reconciliation |
