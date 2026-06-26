# Course Alignment: Nine-School Curriculum Mapping

## MIT
- **6.302 Feedback Systems**: State-space models, stability analysis
  → mvid_subspace.c (ss_is_stable, ss_poles, ss_dc_gain)
- **2.171 Digital Control**: System identification fundamentals
  → mvid_pred_error.c (PEM), mvid_mimo_arx.c (ARX)

## Stanford
- **ENGR205 Process Control**: MIMO identification, RGA analysis
  → mvid_validation.c (compute_rga, niederlinski_index)
- **EE392 Industrial AI**: PCA/PLS for process data
  → mvid_pca_pls.c (pca_compute, pls_nipals)

## Berkeley
- **ME233 Advanced Control**: Subspace identification methods
  → mvid_subspace.c (n4sid, moesp, cva)
- **EE C128 Mechatronics**: Least-squares identification
  → mvid_linalg.c (ls_solve, ridge_solve)

## CMU
- **24-677 Advanced Control Systems**: Multivariable control
  → mvid_validation.c (RGA, condition number, MRI)
- **18-771 Linear Systems**: Numerical linear algebra
  → mvid_linalg.c (LU, QR, SVD, Cholesky)

## Georgia Tech
- **ECE 6550 Nonlinear Control**: Optimization methods
  → mvid_pred_error.c (gauss_newton_step)
- **AE 6530 Optimal Estimation**: Kalman filter, RLS
  → mvid_mimo_arx.c (rls_update), mvid_subspace.c (estimate_kalman_gain)

## Purdue
- **ECE 602 Lumped Systems**: System realization theory
  → mvid_mimo_arx.c (arx_to_state_space, kung's algorithm)
- **ME 575 Industrial Control**: Process data analysis
  → mvid_pca_pls.c, examples/

## RWTH Aachen
- **Industrial Control Systems**: PLC/SCADA integration
  → Not directly implemented (software library focus)
- **PLC/SCADA Engineering**: Data acquisition for identification
  → mvid_defs.h (MVIDDataset, excitation types)

## Tsinghua
- **过程控制工程**: APC project workflow
  → examples/ (complete ID-validation-analysis pipeline)
- **运动控制/工业互联网**: Data-driven modeling
  → mvid_pca_pls.c (soft sensor), mvid_subspace.c

## ISA/IEC Standards
- **ISA-88 Batch Control**: Model structures for batch processes
  → mvid_defs.h (MVIDModelStructure, batch result)
- **IEC 61131-3**: Not directly applicable for identification
  → Library is a C library; deployment maps to any platform
- **IEC 61508/61511**: Functional safety
  → Error handling via MVIDStatus enum throughout