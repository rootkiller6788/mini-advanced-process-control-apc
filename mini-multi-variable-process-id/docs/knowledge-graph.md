# Knowledge Graph: Mini Multi-Variable Process Identification

## L1: Definitions
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | MVIDStatus enum (error codes) | include/mvid_defs.h | Complete |
| 2 | MVIDModelStructure enum (ARX/ARMAX/OE/BJ/SS/FIR/NARX) | include/mvid_defs.h | Complete |
| 3 | MVIDSubspaceAlgorithm enum (N4SID/MOESP/CVA/PO-MOESP) | include/mvid_defs.h | Complete |
| 4 | MVIDExcitationType enum (PRBS/GBN/Multi-sine/Chirp/RGS/Step) | include/mvid_defs.h | Complete |
| 5 | MVIDCriterionType enum (AIC/AICc/BIC/FPE/MDL/CrossVal) | include/mvid_defs.h | Complete |
| 6 | MVIDValidationType enum (whiteness/independence/xcorr/fit/VAF/step) | include/mvid_defs.h | Complete |
| 7 | MVIDCanonicalForm enum (free/observ/control/modal/balanced) | include/mvid_defs.h | Complete |
| 8 | MVIDDataset struct | include/mvid_defs.h | Complete |
| 9 | MVIDStateSpace struct | include/mvid_defs.h | Complete |
| 10 | MVIDARX/MVIDARMAX/MVIDOE/MVIDBJ structs | include/mvid_defs.h | Complete |
| 11 | MVIDPCA/MVIDPLS/MVIDCCA structs | include/mvid_defs.h | Complete |
| 12 | MVIDRGA struct | include/mvid_defs.h | Complete |
| 13 | MVIDValidation struct | include/mvid_defs.h | Complete |
| 14 | MVIDRLS struct | include/mvid_mimo_arx.h | Complete |

## L2: Core Concepts
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | MIMO System Identification | src/mvid_mimo_arx.c | Complete |
| 2 | Prediction Error Minimization (PEM) | src/mvid_pred_error.c | Complete |
| 3 | Subspace Identification | src/mvid_subspace.c | Complete |
| 4 | Model Validation & Residual Analysis | src/mvid_validation.c | Complete |
| 5 | Interaction Analysis (RGA) | src/mvid_validation.c | Complete |
| 6 | Instrumental Variable (IV) Methods | src/mvid_mimo_arx.c | Complete |
| 7 | Recursive Identification (RLS) | src/mvid_mimo_arx.c | Complete |
| 8 | Dimensionality Reduction (PCA) | src/mvid_pca_pls.c | Complete |
| 9 | Latent Variable Modeling (PLS) | src/mvid_pca_pls.c | Complete |
| 10 | Canonical Correlation Analysis (CCA) | src/mvid_pca_pls.c | Complete |

## L3: Engineering Structures
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | Column-major matrix storage (MVID_IDX) | include/mvid_linalg.h | Complete |
| 2 | Block Hankel matrices | src/mvid_subspace.c | Complete |
| 3 | Polynomial matrix filtering | src/mvid_pred_error.c | Complete |
| 4 | State-space canonical forms | src/mvid_subspace.c | Complete |
| 5 | Prediction error structures (ARX/ARMAX/OE/BJ) | src/mvid_pred_error.c | Complete |
| 6 | Covariance/cross-covariance matrices | src/mvid_pca_pls.c | Complete |
| 7 | Mean-centering and auto-scaling | src/mvid_pca_pls.c | Complete |
| 8 | Excitation signal structures | include/mvid_defs.h | Complete |

## L4: Engineering Laws / Standards
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | AIC (Akaike 1974) | src/mvid_validation.c | Complete |
| 2 | AICc (Hurvich & Tsai 1989) | src/mvid_validation.c | Complete |
| 3 | BIC / MDL (Schwarz 1978, Rissanen 1978) | src/mvid_validation.c | Complete |
| 4 | FPE (Akaike 1969) | src/mvid_validation.c | Complete |
| 5 | RGA (Bristol 1966) | src/mvid_validation.c | Complete |
| 6 | Niederlinski Index (1971) | src/mvid_validation.c | Complete |
| 7 | Morari Resiliency Index (1983) | src/mvid_validation.c | Complete |
| 8 | Condition Number for control | src/mvid_validation.c | Complete |
| 9 | Hotelling T2 statistic | src/mvid_pca_pls.c | Complete |
| 10 | SPE/Q statistic (Jackson-Mudholkar) | src/mvid_pca_pls.c | Complete |
| 11 | Ljung-Box whiteness test | src/mvid_validation.c | Complete |
| 12 | Hager-Higham condition estimator (1988) | src/mvid_linalg.c | Complete |
| 13 | Householder QR (Golub & Van Loan) | src/mvid_linalg.c | Complete |

## L5: Algorithms/Methods
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | LU Decomposition with partial pivoting | src/mvid_linalg.c | Complete |
| 2 | Cholesky decomposition | src/mvid_linalg.c | Complete |
| 3 | Householder QR decomposition | src/mvid_linalg.c | Complete |
| 4 | One-sided Jacobi SVD | src/mvid_linalg.c | Complete |
| 5 | Classical Jacobi symmetric EVD | src/mvid_linalg.c | Complete |
| 6 | Gauss-Newton with Levenberg-Marquardt | src/mvid_pred_error.c | Complete |
| 7 | N4SID (oblique projection) | src/mvid_subspace.c | Complete |
| 8 | MOESP (LQ factorization) | src/mvid_subspace.c | Complete |
| 9 | CVA (canonical variate analysis) | src/mvid_subspace.c | Complete |
| 10 | SVD gap order detection | src/mvid_subspace.c | Complete |
| 11 | PID | src/mvid_subspace.c | Complete |
| 12 | Kung's ARX-to-SS realization | src/mvid_mimo_arx.c | Complete |
| 13 | IV4 (four-stage IV) | src/mvid_mimo_arx.c | Complete |
| 14 | RLS with forgetting factor | src/mvid_mimo_arx.c | Complete |
| 15 | Ridge/Tikhonov regression | src/mvid_linalg.c | Complete |
| 16 | GCV for lambda selection | src/mvid_linalg.c | Complete |
| 17 | PCA via SVD | src/mvid_pca_pls.c | Complete |
| 18 | NIPALS PLS | src/mvid_pca_pls.c | Complete |
| 19 | SIMPLS PLS | src/mvid_pca_pls.c | Complete |
| 20 | CCA via SVD | src/mvid_pca_pls.c | Complete |
| 21 | Central difference gradient | src/mvid_pred_error.c | Complete |
| 22 | Greedy RGA IO pairing | src/mvid_validation.c | Complete |

## L6: Canonical Problems
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | 2x2 MIMO ARX identification | examples/example_arx_id.c | Complete |
| 2 | PCA process monitoring (T2/SPE) | examples/example_pca_pls.c | Complete |
| 3 | PLS soft sensor development | examples/example_pca_pls.c | Complete |
| 4 | Distillation column subspace ID | examples/example_subspace_id.c | Complete |
| 5 | RGA-based IO pairing | examples/example_subspace_id.c | Complete |
| 6 | Model order selection | tests/test_core.c | Complete |
| 7 | Recursive parameter estimation | tests/test_core.c | Complete |
| 8 | State-space stability analysis | tests/test_core.c | Complete |

## L7: Industrial Applications (Partial+)
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | Distillation column (Wood-Berry type) | examples/example_subspace_id.c | Partial |
| 2 | Soft sensor for quality estimation | examples/example_pca_pls.c | Partial |
| 3 | APC model identification workflow | examples/example_arx_id.c | Partial |

## L8: Advanced Topics (Partial+)
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | Regularized identification (Ridge) | src/mvid_linalg.c | Complete |
| 2 | GCV for hyperparameter selection | src/mvid_linalg.c | Complete |
| 3 | Instrumental Variable for colored noise | src/mvid_mimo_arx.c | Complete |
| 4 | Recursive identification (adaptive) | src/mvid_mimo_arx.c | Complete |
| 5 | Levenberg-Marquardt for nonlinear LS | src/mvid_pred_error.c | Complete |

## L9: Research Frontiers (Partial)
| # | Item | Location | Status |
|---|------|----------|--------|
| 1 | Subspace identification theory | docs/course-tree.md | Documented |
| 2 | Multivariate statistical process control | docs/course-tree.md | Documented |