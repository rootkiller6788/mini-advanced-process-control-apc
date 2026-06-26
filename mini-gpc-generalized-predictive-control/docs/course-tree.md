# Course Tree — GPC

## Prerequisites
- Linear algebra (matrix operations, Cholesky, QR)
- Discrete-time systems (z-transform, difference equations)
- Polynomial algebra (Diophantine equations)
- Numerical optimization (QP, LS, nonlinear LS)
- System identification (RLS, ELS, model structures)

## Dependency Order

1. **Polynomial type & CARIMA model** (L1)
   - Foundation for all GPC operations
   
2. **Step response / impulse response** (L2)
   - Depends on: CARIMA model
   - Required for: G matrix, predictor

3. **Diophantine equation** (L3)
   - Depends on: Polynomial operations
   - Required for: Predictor, free response

4. **RLS / ELS identification** (L4)
   - Depends on: Linear algebra, CARIMA model
   - Required for: Adaptive GPC

5. **GPC control step** (L5)
   - Depends on: Free response, G matrix, Cholesky/QR
   - Core algorithm

6. **QP solvers** (L5)
   - Depends on: Matrix operations
   - Required for: Constrained GPC

7. **FOPDT/SOPDT fitting** (L6)
   - Depends on: Step-test data, optimization
   - Required for: Industrial identification

8. **Adaptive GPC** (L7)
   - Depends on: RLS, GPC control step
   - Core application

## Module Reference Tree
```
gpc_core.h/.c        (base: polynomials, CARIMA, linear algebra)
  |
  +-- gpc_diophantine.h/.c (prediction decomposition)
  |
  +-- gpc_model.h/.c (system identification)
  |     |
  |     +-- gpc_adaptive.h/.c (adaptive control)
  |
  +-- gpc_constraints.h/.c (constrained optimization)
```