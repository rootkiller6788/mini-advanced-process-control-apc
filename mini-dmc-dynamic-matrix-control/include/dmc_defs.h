#ifndef DMC_DEFS_H
#define DMC_DEFS_H

#include <stdlib.h>
#include <stdint.h>

#define DMC_MAX_P  120
#define DMC_MAX_M  30
#define DMC_MAX_N  200
#define DMC_MAX_MV 10
#define DMC_MAX_CV 10
#define DMC_DEFAULT_LAMBDA  0.1
#define DMC_DEFAULT_TS      1.0

typedef enum {
    DMC_ALG_UNCONSTRAINED = 0,
    DMC_ALG_CONSTRAINED_QP,
    DMC_ALG_MOVE_BLOCKING,
    DMC_ALG_RECURSIVE
} DMCAlgorithm;

typedef enum {
    DMC_OK = 0,
    DMC_ERR_NULL_POINTER = -1,
    DMC_ERR_DIMENSION_MISMATCH = -2,
    DMC_ERR_SINGULAR_MATRIX = -3,
    DMC_ERR_QP_MAX_ITERATIONS = -4,
    DMC_ERR_QP_INFEASIBLE = -5,
    DMC_ERR_MODEL_NOT_INITIALIZED = -6,
    DMC_ERR_INVALID_CONFIG = -7
} DMCStatus;

typedef enum {
    STEPMODEL_FIRST_ORDER = 0,
    STEPMODEL_SECOND_ORDER,
    STEPMODEL_HIGHER_ORDER,
    STEPMODEL_INTEGRATING,
    STEPMODEL_MIMO
} StepModelType;

typedef enum {
    CONSTRAINT_NONE = 0,
    CONSTRAINT_INEQUALITY_LOWER,
    CONSTRAINT_INEQUALITY_UPPER,
    CONSTRAINT_EQUALITY
} ConstraintType;

typedef struct {
    int    P;
    int    M;
    double lambda;
    double Ts;
    double alpha;
    int    model_order;
    DMCAlgorithm algorithm;
} DMCConfig;

typedef struct {
    double *coeff;
    int     N;
    double  steady_gain;
    double  Ts;
    double  deadtime;
    StepModelType type;
    double  fit_rmse;
} StepResponseModel;

typedef struct {
    StepResponseModel **models;
    int     ny;
    int     nu;
    double *gains;
} MIMOStepModel;

typedef struct {
    double *data;
    int     P;
    int     M;
    double *sv;
    double  cond_number;
} DynamicMatrix;

typedef struct {
    double *y_free;
    double *past_u;
    double *past_du;
    int     u_buffer_idx;
    double  y_measured;
    double  y_predicted;
    double  disturbance;
    double *setpoint_traj;
    double *du_optimal;
} DMCState;

typedef struct {
    double *du;
    double  du_first;
    double  J_opt;
    int     iterations;
    DMCStatus status;
    double  solve_time_ms;
} DMCSolution;

typedef struct {
    double *lb_du;
    double *ub_du;
    double *lb_y;
    double *ub_y;
    double *lb_u;
    double *ub_u;
    int     num_du_bounds;
    int     num_y_bounds;
    int     num_u_bounds;
} DMCConstraints;

typedef struct {
    double ise;
    double iae;
    double itae;
    double tve;
    double lambda_actual;
    int    constraint_violations;
} DMCPerformance;

#endif
