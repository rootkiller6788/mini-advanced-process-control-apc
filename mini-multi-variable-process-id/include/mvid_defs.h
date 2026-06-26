#ifndef MVID_DEFS_H
#define MVID_DEFS_H

/**
 * mvid_defs.h — Multi-Variable Process Identification Core Definitions
 *
 * Multi-variable (MIMO) system identification: determining dynamic models
 * from input-output data for processes with multiple manipulated variables
 * (MV) and multiple controlled variables (CV).
 *
 * Knowledge coverage:
 *   L1: Struct/enum definitions for MIMO identification
 *   L2: Model structure types, excitation signal types
 *   L3: State-space canonical forms, data matrix structures
 *   L4: Information criteria (AIC, BIC, FPE), identifiability conditions
 *
 * References:
 *   - Ljung, L. "System Identification: Theory for the User", 2nd ed, 1999.
 *   - Van Overschee, P. & De Moor, B. "Subspace Identification for Linear
 *     Systems", 1996.
 *   - Qin, S.J. "An overview of subspace identification",
 *     Computers & Chemical Engineering, 30(10-12), 2006.
 *   - Zhu, Y. "Multivariable System Identification for Process Control", 2001.
 */

#include <stdlib.h>
#include <stdint.h>
#include <stddef.h>

#define MVID_MAX_INPUTS     20
#define MVID_MAX_OUTPUTS    20
#define MVID_MAX_ORDER      30
#define MVID_MAX_SAMPLES    50000
#define MVID_MAX_HANKEL_I   200
#define MVID_MAX_LAGS       50
#define MVID_DEFAULT_TS     1.0

typedef enum {
    MVID_OK = 0,
    MVID_ERR_NULL_POINTER        = -1,
    MVID_ERR_DIMENSION_MISMATCH  = -2,
    MVID_ERR_SINGULAR_MATRIX     = -3,
    MVID_ERR_NOT_POSITIVE_DEF    = -4,
    MVID_ERR_MAX_ITERATIONS      = -5,
    MVID_ERR_INVALID_CONFIG      = -6,
    MVID_ERR_INSUFFICIENT_DATA   = -7,
    MVID_ERR_RANK_DEFICIENT      = -8,
    MVID_ERR_NOT_CONVERGED       = -9,
    MVID_ERR_INVALID_MODEL_ORDER = -10,
    MVID_ERR_MEMORY_ALLOC        = -11,
    MVID_ERR_NUMERICAL_ISSUE     = -12
} MVIDStatus;

typedef enum {
    MVID_STRUCT_ARX = 0,
    MVID_STRUCT_ARMAX,
    MVID_STRUCT_OE,
    MVID_STRUCT_BJ,
    MVID_STRUCT_STATE_SPACE,
    MVID_STRUCT_FIR,
    MVID_STRUCT_NARX
} MVIDModelStructure;

typedef enum {
    MVID_SUBSPACE_N4SID = 0,
    MVID_SUBSPACE_MOESP,
    MVID_SUBSPACE_CVA,
    MVID_SUBSPACE_PO_MOESP
} MVIDSubspaceAlgorithm;

typedef enum {
    MVID_EXCIT_PRBS = 0,
    MVID_EXCIT_GBN,
    MVID_EXCIT_MULTI_SINE,
    MVID_EXCIT_CHIRP,
    MVID_EXCIT_RGS,
    MVID_EXCIT_STEP_SEQUENCE,
    MVID_EXCIT_USER_DEFINED
} MVIDExcitationType;

typedef enum {
    MVID_CRITERION_AIC = 0,
    MVID_CRITERION_AICc,
    MVID_CRITERION_BIC,
    MVID_CRITERION_FPE,
    MVID_CRITERION_MDL,
    MVID_CRITERION_CROSSVAL
} MVIDCriterionType;

typedef enum {
    MVID_VALID_WHITENESS = 0,
    MVID_VALID_INDEPENDENCE,
    MVID_VALID_CROSS_CORR,
    MVID_VALID_FIT_PERCENT,
    MVID_VALID_VAF,
    MVID_VALID_STEP_RESPONSE
} MVIDValidationType;

typedef enum {
    MVID_FORM_FREE = 0,
    MVID_FORM_OBSERVABILITY,
    MVID_FORM_CONTROLLABILITY,
    MVID_FORM_MODAL,
    MVID_FORM_BALANCED
} MVIDCanonicalForm;

typedef struct {
    double **y;
    double **u;
    double **r;
    int      N;
    int      ny;
    int      nu;
    double   Ts;
    char    *tag;
    int      is_closed_loop;
} MVIDDataset;

typedef struct {
    double *A;
    double *B;
    double *C;
    double *D;
    double *K;
    double *x0;
    int     n;
    int     ny;
    int     nu;
    double  Ts;
    MVIDCanonicalForm form;
} MVIDStateSpace;

typedef struct {
    double *A;
    double *B;
    int     na;
    int     nb;
    int     nk;
    int     ny;
    int     nu;
    double  Ts;
    double  fit;
} MVIDARX;

typedef struct {
    double *A;
    double *B;
    double *C;
    int     na, nb, nc;
    int     nk;
    int     ny, nu;
    double  Ts;
    double  fit;
} MVIDARMAX;

typedef struct {
    double *B;
    double *F;
    int     nb, nf, nk;
    int     ny, nu;
    double  Ts;
    double  fit;
} MVIDOE;

typedef struct {
    double *B, *F;
    double *C, *D;
    int     nb, nf, nc, nd, nk;
    int     ny, nu;
    double  Ts;
    double  fit;
} MVIDBJ;

typedef struct {
    MVIDSubspaceAlgorithm algorithm;
    int     i;
    int     n_max;
    int     use_W;
    int     use_k;
    double  sv_threshold;
    int     max_iter;
} MVIDSubspaceConfig;

typedef struct {
    MVIDModelStructure structure;
    int     na, nb, nc, nd, nf;
    int     nk;
    int     max_iter;
    double  tol;
    double  lambda_reg;
    int     robust;
} MVIDPEMConfig;

typedef struct {
    double *scores;
    double *loadings;
    double *eigenvalues;
    double *T2;
    double *Q;
    double  T2_limit;
    double  Q_limit;
    int     n_comp;
    int     n_var;
    int     N;
    double  var_explained;
} MVIDPCA;

typedef struct {
    double *T;
    double *P;
    double *W;
    double *U;
    double *Q;
    double *B;
    double *beta;
    double *y_residual;
    int     n_comp;
    int     n_x;
    int     n_y;
    int     N;
    double  r2y_cum;
    double  q2_cum;
} MVIDPLS;

typedef struct {
    double *A;
    double *B;
    double *canon_corr;
    double *X_scores;
    double *Y_scores;
    int     n_comp;
    int     nx, ny;
    int     N;
} MVIDCCA;

typedef struct {
    double *rga;
    double *K;
    double *K_inv;
    double  cond_number;
    int     ny, nu;
} MVIDRGA;

typedef struct {
    double  fit_nrmse;
    double  rmse;
    double  mae;
    double  r_squared;
    double  aic;
    double  bic;
    double  fpe;
    double  resid_white_pval;
    double  cross_corr_pval;
    double  vaf;
    int     n_params;
    int     N_est;
} MVIDValidation;

typedef struct {
    double *signal;
    int     length;
    double  amplitude;
    double  Ts;
    MVIDExcitationType type;
    int     reg_order;
    double  clock_period;
    double  freq_min;
    double  freq_max;
} MVIDExcitation;

typedef struct {
    MVIDStateSpace  *ss;
    MVIDARX         *arx;
    MVIDARMAX       *armax;
    MVIDOE          *oe;
    MVIDBJ          *bj;
    MVIDValidation   best_valid;
    MVIDModelStructure best_structure;
    int              best_order;
} MVIDBatchResult;

#endif /* MVID_DEFS_H */
