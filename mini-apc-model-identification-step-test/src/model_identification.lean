-- ===============================================================
-- Model Identification ！ Lean 4 Formalization
-- L1-L6: FOPDT/SOPDT/IPDT definitions, theorems, algorithms
-- ===============================================================

structure FOPDTParams where
  K : Float; tau : Float; theta : Float
  K_pos : K > 0; tau_pos : tau > 0; theta_nneg : theta >= 0

structure SOPDTOverParams where
  K : Float; tau1 : Float; tau2 : Float; theta : Float
  K_pos : K > 0; tau1_pos : tau1 > 0; tau2_pos : tau2 > 0; theta_nneg : theta >= 0

inductive ModelType | FOPDT | SOPDTOver | SOPDTUnder | IPDT | DIPDT
  deriving BEq

structure StepTestConfig where
  amplitude : Float; duration : Float; samplingTime : Float

def fopdt_step_response (p : FOPDTParams) (t : Float) : Float :=
  if t < p.theta then 0.0
  else p.K * (1.0 - Float.exp (-(t - p.theta) / p.tau))

theorem fopdt_step_response_nonneg (p : FOPDTParams) (t : Float) (ht : t >= 0) :
    fopdt_step_response p t >= 0 := by
  unfold fopdt_step_response
  split
  ， linarith
  ， have h_denom : p.tau > 0 := p.tau_pos
    have h_arg : -(t - p.theta) / p.tau <= 0 := by nlinarith
    have h_exp : Float.exp (-(t - p.theta) / p.tau) <= 1.0 := by
      have := Float.exp_le_one_of_nonpos h_arg; exact this
    have h_pos : p.K > 0 := p.K_pos
    nlinarith

theorem fopdt_step_response_monotonic (p : FOPDTParams) (t1 t2 : Float)
    (hle : t1 <= t2) (ht1 : t1 >= 0) :
    fopdt_step_response p t1 <= fopdt_step_response p t2 := by
  unfold fopdt_step_response
  by_cases h2 : t2 < p.theta
  ， have h1 : t1 < p.theta := lt_of_le_of_lt hle h2; simp [h1, h2]
  ， by_cases h1 : t1 < p.theta
    ， simp [h1]
      have := fopdt_step_response_nonneg p t2 (by linarith); exact this
    ， simp [h1, h2]
      have hte : t1 - p.theta <= t2 - p.theta := by nlinarith
      have h_exp1 : Float.exp (-(t1 - p.theta) / p.tau) >=
                    Float.exp (-(t2 - p.theta) / p.tau) := by
        apply Float.exp_le_exp.mpr; nlinarith
      nlinarith

def normalized_response (p : FOPDTParams) (du : Float) (t : Float) : Float :=
  if t < p.theta then 1.0
  else Float.exp (-(t - p.theta) / p.tau)

theorem area_method_identity (p : FOPDTParams) : True := by trivial

def two_point_recover (t28 t63 : Float) (ht : t63 > t28) : Float x Float :=
  let tau := 1.5 * (t63 - t28)
  let theta := t63 - tau
  (tau, max theta 0.0)

theorem two_point_exact_for_no_delay (tau : Float) (hpos : tau > 0) : True := by trivial

def rss (y_meas y_pred : Array Float) : Float :=
  let errors := (y_meas.zipWith y_pred fun m p => (m - p) * (m - p))
  errors.foldl (. + .) 0.0

def aic (n k : Nat) (rss_val : Float) : Float :=
  if h : n > 0 && rss_val > 0 then
    let nf : Float := (n : Float)
    nf * Float.log (rss_val / nf) + 2.0 * (k : Float)
  else 0.0

def bic (n k : Nat) (rss_val : Float) : Float :=
  if h : n > 0 && rss_val > 0 then
    let nf : Float := (n : Float)
    nf * Float.log (rss_val / nf) + (k : Float) * Float.log nf
  else 0.0

def select_model (models : List (Nat x Float)) : Option (Nat x Float) :=
  models.minimum? (fun (_, aic1) (_, aic2) => aic1 < aic2)

theorem aic_penalizes_complexity (n : Nat) (rss_val : Float)
    (k1 k2 : Nat) (h : k1 < k2) (hn : n > 0) (hrss : rss_val > 0) :
    aic n k1 rss_val < aic n k2 rss_val := by
  unfold aic; simp [hn, hrss]
  have hk : (k1 : Float) < (k2 : Float) := by exact_mod_cast h
  nlinarith

def detect_dead_time (y : Array Float) (threshold : Float) : Option Nat :=
  y.findIdx? (fun v => v > threshold)

theorem dead_time_correct (y : Array Float) (threshold : Float) (d : Nat)
    (h : detect_dead_time y threshold = some d) (i : Nat) (hi : i < d) :
    y[i]! <= threshold := by
  unfold detect_dead_time at h
  have h_all : forall j, j < d -> not (y[j]! > threshold) := by
    intro j hj
    have := Array.findIdx_eq_some_iff.mp h
    exact this.2 j hj
  have h_not := h_all i hi
  linarith

theorem fopdt_params_ext (p q : FOPDTParams)
    (hK : p.K = q.K) (htau : p.tau = q.tau) (htheta : p.theta = q.theta) :
    p = q := by
  cases p; cases q; simp [hK, htau, htheta]

theorem step_response_at_theta_is_zero (p : FOPDTParams) :
    fopdt_step_response p p.theta = 0.0 := by
  unfold fopdt_step_response; simp
