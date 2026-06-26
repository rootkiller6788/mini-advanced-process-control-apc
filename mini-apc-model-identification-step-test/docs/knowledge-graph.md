# Knowledge Graph ！ mini-apc-model-identification-step-test

## L1: Definitions [COMPLETE]
- FOPDT: K, tau, theta ！ MIFOPDT struct
- SOPDT: K, tau1, tau2, theta, zeta ！ MISOPDTOver, MISOPDTUnder
- IPDT: Ki, theta ！ MIIPDT
- DIPDT: Kii, theta ！ MIDIPDT
- Process Reaction Curve (PRC)
- Step test parameters: amplitude, duration, sampling time
- ARX model: na, nb, nk
- Transfer function representation
- Discrete-time model: a*y[k-1] + b*u[k-d-1]

## L2: Core Concepts [COMPLETE]
- Open-loop step testing methodology
- Process Reaction Curve analysis
- Area method (Astrom-Hagglund)
- Two-point method (Sundaresan-Krishnaswamy)
- Dead time estimation from initial delay
- Self-regulating vs integrating processes
- Persistent excitation
- Identifiability conditions

## L3: Engineering Structures [COMPLETE]
- MIDataBuffer: streaming/offline data buffer
- MIModelResult: tagged union for model polymorphism
- Design matrix representation (row-major)
- Normal equations solver (Gaussian elimination)
- Recursive computation structures (RLS)
- Signal generation (step, PRBS, chirp, multi-sine)

## L4: Engineering Laws [COMPLETE]
- Astrom-Hagglund area method formula: tau=sqrt(2*A1-A0^2)
- Sundaresan-Krishnaswamy two-point: tau=1.5*(t63-t28)
- Gauss-Markov theorem: OLS = BLUE
- Akaike's AIC derivation (FPE minimization)
- Schwarz's BIC consistency
- Durbin-Watson statistic for autocorrelation
- Cramer-Rao lower bound (FIM-based)
- Persistent excitation condition (Astrom-Wittenmark)

## L5: Algorithms [COMPLETE]
- FOPDT Area Method (mi_identify_fopdt_area)
- FOPDT Two-Point Method (mi_identify_fopdt_twopoint)
- FOPDT Smith 3-Point Method (mi_identify_fopdt_smith)
- FOPDT Inflection Point Method (mi_identify_fopdt_inflection)
- FOPDT via LS on ARX (mi_identify_fopdt_ls)
- SOPDT Harriott Method (mi_identify_sopdt_harriott)
- SOPDT Underdamped Peak Analysis (mi_identify_sopdt_underdamped)
- IPDT Slope-Intercept (mi_identify_ipdt_full)
- DIPDT Quadratic Fit (mi_identify_dipdt_full)
- OLS 2/3/k-parameter (mi_ols_2param/3param/general)
- WLS (mi_wls_general)
- IV (mi_iv_2param)
- Ridge Regression (mi_ridge_2param)
- Bayesian LS (mi_bayesian_ls_2param)
- Huber Robust Regression (mi_huber_regression_2param)
- ARX LS Identification (mi_identify_arx_ls)
- PEM Loss Evaluation (mi_pem_loss_arx)
- RLS (mi_rls_update)
- RLS Directional Forgetting (mi_rls_update_directional)
- RLS EFRA (mi_rls_update_efra)
- Kalman Parameter Estimation (mi_kalman_param_update)
- Online FOPDT (mi_online_fopdt_update)

## L6: Canonical Problems [COMPLETE]
- FOPDT from noisy step test (ex01)
- Underdamped SOPDT identification (ex02)
- Level control IPDT identification (ex03)
- Model selection: FOPDT vs SOPDT (mi_model_compare)

## L7: Industrial Applications [COMPLETE]
- APC step test preprocessing: scaling, filtering (mi_exp_filter)
- Honeywell Profit Suite / AspenTech DMC model formats
- Yokogawa identification standards
- Level loop identification in DCS

## L8: Advanced Topics [COMPLETE]
- Bayesian system identification (mi_bayesian_ls_2param)
- Robust regression for outlier-resistant ID (mi_huber_regression_2param)
- Directional forgetting for time-varying systems
- Kalman filter parameter estimation
- Closed-loop identification considerations

## L9: Industry Frontiers [PARTIAL]
- AI-driven step test design (documented)
- Edge AI for online model identification (documented)
- Federated learning for multi-plant identification (documented)
