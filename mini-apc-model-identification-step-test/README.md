# mini-apc-model-identification-step-test

## Module Status: COMPLETE

- **L1-L6**: Complete (100%)
- **L7**: Complete (4 applications: Honeywell Profit, AspenTech DMC, Yokogawa, DCS level loops)
- **L8**: Complete (5 advanced topics: Bayesian, Huber, directional forgetting, Kalman, closed-loop)
- **L9**: Partial (3 topics documented, no implementation)

**Codebase**: include/ + src/ = 3300+ lines (exceeds 3000 minimum)

---

## Overview

Process model identification via step testing is the foundation of Advanced Process Control (APC). This module implements the complete workflow: step test design, data acquisition, model estimation (FOPDT, SOPDT, IPDT, DIPDT), model validation, and model selection.

## Core Definitions (L1)

| Model | Transfer Function | Parameters |
|-------|-------------------|------------|
| FOPDT | `K·e^{-θs}/(τs+1)` | K, τ, θ |
| SOPDT (over) | `K·e^{-θs}/((τ₁s+1)(τ₂s+1))` | K, τ₁, τ₂, θ |
| SOPDT (under) | `K·ωₙ²·e^{-θs}/(s²+2ζωₙs+ωₙ²)` | K, ωₙ, ζ, θ |
| IPDT | `Kᵢ·e^{-θs}/s` | Kᵢ, θ |
| DIPDT | `Kᵢᵢ·e^{-θs}/s²` | Kᵢᵢ, θ |

## Core Theorems (L4)

1. **Area Method Identity** (Åström & Hägglund, 1995):
   - A₀ = τ + θ (average residence time)
   - τ = √(2·A₁ - A₀²), θ = A₀ - τ

2. **Two-Point Method** (Sundaresan & Krishnaswamy, 1978):
   - τ ≈ 1.5·(t₆₃ - t₂₈), θ = t₆₃ - τ

3. **Gauss-Markov Theorem**: OLS is BLUE under i.i.d. Gaussian errors

4. **AIC/BIC Consistency** (Akaike, 1974; Schwarz, 1978):
   - AIC = n·ln(RSS/n) + 2k (AIC selects true model asymptotically)
   - BIC = n·ln(RSS/n) + k·ln(n) (BIC is consistent)

## Core Algorithms (L5)

### FOPDT Identification
- Area Method (Åström-Hägglund): moment-based integration
- Two-Point Method (Sundaresan-Krishnaswamy): 28.3%/63.2% thresholds
- Smith 3-Point Method: 20%/60%/90% thresholds for noise robustness
- Inflection Point Method: maximum slope tangent
- Least Squares: ARX discretization + parameter recovery

### SOPDT Identification
- Harriott Method: overdamped, t73-based ratio estimation
- Peak Analysis: underdamped, overshoot-to-damping conversion

### Least Squares Family
- OLS (2/3/k-parameter): Gaussian elimination on normal equations
- WLS: heteroskedastic error handling
- IV: instrumental variables for endogeneity
- Ridge: Tikhonov regularization for ill-conditioning
- Bayesian LS: conjugate Gaussian-Gaussian update
- Huber: IRLS for outlier-resistant estimation

### Recursive Methods
- RLS with exponential forgetting
- Directional forgetting (Kulhavý, 1987)
- EFRA (Salgado, Goodwin, Middleton, 1988)
- Kalman filter parameter estimation (random walk parameters)

## Classic Problems (L6)

1. **FOPDT from Noisy Step Test** (ex01): Compare area, two-point, and LS methods
2. **Underdamped SOPDT** (ex02): Oscillatory process peak analysis
3. **Level Control IPDT** (ex03): Integrating tank identification

## Nine-University Course Mapping

| School | Course | Key Topics |
|--------|--------|------------|
| MIT | 6.302 | System identification, PRC |
| Stanford | ENGR205 | Step testing, FOPDT models |
| Berkeley | ME233 | LS estimation, PEM |
| CMU | 24-677 | System ID theory |
| Purdue | ME 575 | Industrial PRC method |
| RWTH Aachen | ICS | Practical step tests |
| Tsinghua | PCE | APC model identification |
| Georgia Tech | ECE 6550 | ID for nonlinear control |
| ISA/IEC | Standards | Standard APC model formats |

## References

- Åström & Hägglund, *PID Controllers: Theory, Design, and Tuning*, 1995
- Seborg, Edgar, Mellichamp, *Process Dynamics and Control*, 4th ed, 2016
- Ljung, *System Identification: Theory for the User*, 2nd ed, 1999
- Sundaresan & Krishnaswamy, I&EC PDD, 1978
- Akaike, *IEEE Trans. Automatic Control*, 1974
- Schwarz, *Annals of Statistics*, 1978
- Gelman et al., *Bayesian Data Analysis*, 3rd ed, 2013

## Building

```bash
make        # Build library + tests + examples
make test   # Run all tests
make count  # Show line count
```

## File Structure

```
include/  (6 headers)
  model_identification.h  - Core FOPDT/SOPDT/IPDT API
  least_squares.h         - OLS, WLS, IV, Ridge, Bayesian, Huber
  step_test_design.h      - Step test design + signal generation
  model_validation.h      - R^2, AIC, BIC, residual tests
  recursive_identification.h - RLS, Kalman parameter estimator
  integrating_process.h   - IPDT, DIPDT, unstable FOPDT

src/ (6 C files + 1 Lean)
  model_identification.c  - Core identification implementations
  least_squares.c         - LS estimation implementations
  step_test_design.c      - Signal generation, optimality
  model_validation.c      - Validation metrics, model selection
  recursive_identification.c - RLS, Kalman, online FOPDT
  integrating_process.c   - IPDT/DIPDT identification
  model_identification.lean - Lean 4 formalization

tests/           - 14 assert-based tests
examples/        - 3 runnable examples
demos/           - Demo comparing methods
benches/         - Performance benchmarks
docs/            - Knowledge docs (5 files)
```
