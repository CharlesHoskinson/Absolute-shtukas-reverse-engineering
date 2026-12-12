module

public import Mathlib.Algebra.BigOperators.Field
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Algebra.Order.BigOperators.Group.Finset
public import Mathlib.Basic.Real.Basic
public import Mathlib.Order.Interval.Finset.Nat
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.NormNum
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

/-!
# Summed Gain Bound with Explicit Error Terms and Rank Positivity

Formalizes the per-weight accounting, finite-sum boundary degree and index bounds,
summed recovery gain lower bounds, torsion/free recovery split, explicit rank-averaged
(normalized) bounds, and explicit `rank = 0` obstructions from `rounds/025/Result.md`,
`rounds/025/Family.md`, and `rounds/024/Growing.md`.

All upstream arithmetic, cohomological, sieve, and real-metric inputs remain named
hypotheses. Division by the depth cutoff `D` or the band rank `S.card` is never performed
silently: positivity hypotheses are explicit whenever a theorem divides by `D` or rank,
and the degenerate `rank = 0` case is handled by explicit theorems.
-/

@[expose] public section
namespace Shtuka.Recovery

open Finset

/-! ## 1. Even-weight band cardinality (`Family.md:47`, `Growing.md:54`) -/

/-- Even integer weights `k` satisfying `4 ≤ k < D`, parametrized as `2 * j` for
`2 ≤ j < D / 2`. For even `D ≥ 4`, its rank (cardinality) is `D / 2 - 2`. -/
def evenWeightBand (D : ℕ) : Finset ℕ :=
  (Finset.Ico 2 (D / 2)).image (2 * ·)

theorem mem_evenWeightBand {D k : ℕ} (hEvenD : Even D) :
    k ∈ evenWeightBand D ↔ 4 ≤ k ∧ k < D ∧ Even k := by
  obtain ⟨m, rfl⟩ := hEvenD
  simp only [evenWeightBand, Finset.mem_image, Finset.mem_Ico]
  have hdiv : (m + m) / 2 = m := by omega
  rw [hdiv]
  constructor
  · rintro ⟨j, ⟨hj2, hjm⟩, rfl⟩
    exact ⟨by omega, by omega, ⟨j, by omega⟩⟩
  · rintro ⟨hk4, hkm, ⟨j, rfl⟩⟩
    exact ⟨j, ⟨by omega, by omega⟩, by omega⟩

theorem card_evenWeightBand (D : ℕ) :
    (evenWeightBand D).card = D / 2 - 2 := by
  unfold evenWeightBand
  rw [Finset.card_image_of_injective _ (fun _ _ h ↦ by omega), Nat.card_Ico]

theorem evenWeightBand_card_pos_iff (D : ℕ) :
    0 < (evenWeightBand D).card ↔ 6 ≤ D := by
  rw [card_evenWeightBand]
  omega

theorem evenWeightBand_card_eq_zero_iff (D : ℕ) :
    (evenWeightBand D).card = 0 ↔ D < 6 := by
  rw [card_evenWeightBand]
  omega

theorem evenWeightBand_real_relation {D : ℕ} (hEvenD : Even D) (hD4 : 4 ≤ D) :
    2 * ((evenWeightBand D).card : ℝ) + 4 = (D : ℝ) := by
  obtain ⟨m, rfl⟩ := hEvenD
  rw [card_evenWeightBand]
  have hdiv : (m + m) / 2 = m := by omega
  rw [hdiv]
  have hm : 2 ≤ m := by omega
  have hcast : ((m - 2 : ℕ) : ℝ) = (m : ℝ) - 2 := Nat.cast_sub hm
  rw [hcast]
  push_cast
  ring

/-! ## 2. Per-weight accounting (`Family.md:55–65`, `Growing.md:35–48`) -/

theorem per_weight_index_lower (h D log_n log_P log_I err_P err_idx : ℝ)
    (hD : 0 < D) (h_eq : h = D * log_n)
    (hP : 2 * log_n - err_P ≤ log_P) (hI : log_P - err_idx ≤ log_I) :
    2 * h / D - (err_P + err_idx) ≤ log_I := by
  have hDne : D ≠ 0 := hD.ne'
  have hlog : h / D = log_n := by rw [h_eq]; field_simp [hDne]
  have h2 : 2 * h / D = 2 * log_n := by rw [mul_div_assoc, hlog]
  linarith

theorem per_weight_boundary_degree_raw
    (h D log_n log_P ell_term log_R log_I deg_bdy err_rad err_idx err_cmp : ℝ)
    (h_eq : h = D * log_n)
    (hrad : log_R ≤ log_P + (D - 1) * log_n - ell_term + err_rad)
    (hI : log_P - err_idx ≤ log_I)
    (hcb98 : deg_bdy ≤ log_R - h - log_I + err_cmp) :
    deg_bdy ≤ -log_n - ell_term + (err_rad + err_idx + err_cmp) := by
  linarith

theorem per_weight_boundary_degree_scaled
    (h D α log_n log_P ell_term log_R log_I deg_bdy err_rad err_idx err_cmp err_ell : ℝ)
    (hD : 0 < D) (h_eq : h = D * log_n)
    (hrad : log_R ≤ log_P + (D - 1) * log_n - ell_term + err_rad)
    (hI : log_P - err_idx ≤ log_I)
    (hcb98 : deg_bdy ≤ log_R - h - log_I + err_cmp)
    (hell : α * log_n - err_ell ≤ ell_term) :
    deg_bdy ≤ -((1 + α) * h) / D + (err_rad + err_idx + err_cmp + err_ell) := by
  have hraw := per_weight_boundary_degree_raw h D log_n log_P ell_term log_R log_I
    deg_bdy err_rad err_idx err_cmp h_eq hrad hI hcb98
  have hDne : D ≠ 0 := hD.ne'
  have hscaled : -((1 + α) * h) / D = -log_n - α * log_n := by
    calc
      -((1 + α) * h) / D = -((1 + α) * (D * log_n)) / D := by rw [h_eq]
      _ = -((1 + α) * log_n) := by
          rw [neg_div, mul_comm D log_n, ← mul_assoc, mul_div_cancel_right₀ _ hDne]
      _ = -log_n - α * log_n := by ring
  linarith

/-- Per-weight boundary degree upper bound in `Family.md:65` (`α = 2 / 3`, slope `5 / 3`). -/
theorem per_weight_boundary_degree_family
    (h D log_n log_P ell_term log_R log_I deg_bdy err_rad err_idx err_cmp err_ell : ℝ)
    (hD : 0 < D) (h_eq : h = D * log_n)
    (hrad : log_R ≤ log_P + (D - 1) * log_n - ell_term + err_rad)
    (hI : log_P - err_idx ≤ log_I)
    (hcb98 : deg_bdy ≤ log_R - h - log_I + err_cmp)
    (hell : (2 / 3 : ℝ) * log_n - err_ell ≤ ell_term) :
    deg_bdy ≤ -(5 * h) / (3 * D) + (err_rad + err_idx + err_cmp + err_ell) := by
  have hmain := per_weight_boundary_degree_scaled h D (2 / 3) log_n log_P ell_term log_R
    log_I deg_bdy err_rad err_idx err_cmp err_ell hD h_eq hrad hI hcb98 hell
  have hcoef : -((1 + (2 / 3 : ℝ)) * h) / D = -(5 * h) / (3 * D) := by ring
  linarith

/-- Per-weight boundary degree upper bound in `Growing.md:47` (`α = 1`, slope `2`). -/
theorem per_weight_boundary_degree_growing
    (h D log_n log_P ell_term log_R log_I deg_bdy err_rad err_idx err_cmp err_ell : ℝ)
    (hD : 0 < D) (h_eq : h = D * log_n)
    (hrad : log_R ≤ log_P + (D - 1) * log_n - ell_term + err_rad)
    (hI : log_P - err_idx ≤ log_I)
    (hcb98 : deg_bdy ≤ log_R - h - log_I + err_cmp)
    (hell : log_n - err_ell ≤ ell_term) :
    deg_bdy ≤ -(2 * h) / D + (err_rad + err_idx + err_cmp + err_ell) := by
  have hell' : (1 : ℝ) * log_n - err_ell ≤ ell_term := by linarith
  have hmain := per_weight_boundary_degree_scaled h D 1 log_n log_P ell_term log_R
    log_I deg_bdy err_rad err_idx err_cmp err_ell hD h_eq hrad hI hcb98 hell'
  have hcoef : -((1 + (1 : ℝ)) * h) / D = -(2 * h) / D := by ring
  linarith

/-! ## 3. Finite-sum helpers and band-summed index and degree bounds (`Family.md:69–72`) -/

theorem summed_lower_of_pointwise {ι : Type*} (S : Finset ι) (lb : ℝ) (f err : ι → ℝ)
    (hf : ∀ k ∈ S, lb - err k ≤ f k) :
    (S.card : ℝ) * lb - ∑ k ∈ S, err k ≤ ∑ k ∈ S, f k := by
  have hsum : ∑ k ∈ S, (lb - err k) ≤ ∑ k ∈ S, f k := Finset.sum_le_sum hf
  rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul] at hsum
  exact hsum

theorem summed_upper_of_pointwise {ι : Type*} (S : Finset ι) (ub : ℝ) (f err : ι → ℝ)
    (hf : ∀ k ∈ S, f k ≤ ub + err k) :
    ∑ k ∈ S, f k ≤ (S.card : ℝ) * ub + ∑ k ∈ S, err k := by
  have hsum : ∑ k ∈ S, f k ≤ ∑ k ∈ S, (ub + err k) := Finset.sum_le_sum hf
  rw [Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul] at hsum
  exact hsum

theorem summed_err_le_uniform {ι : Type*} (S : Finset ι) (err : ι → ℝ) (E : ℝ)
    (herr : ∀ k ∈ S, err k ≤ E) :
    ∑ k ∈ S, err k ≤ (S.card : ℝ) * E := by
  calc
    ∑ k ∈ S, err k ≤ ∑ _k ∈ S, E := Finset.sum_le_sum herr
    _ = (S.card : ℝ) * E := by rw [Finset.sum_const, nsmul_eq_mul]

/-- Band identity `2 * S.card + 4 = D` automatically forces `4 ≤ D`, hence `0 < D`. -/
theorem depth_pos_of_band {ι : Type*} (S : Finset ι) {D : ℝ}
    (hband : 2 * (S.card : ℝ) + 4 = D) : 0 < D := by
  have hcard : (0 : ℝ) ≤ (S.card : ℝ) := Nat.cast_nonneg S.card
  linarith

/-- Summed log-index lower bound (`Family.md:71`): `∑ log I_k ≥ h - 4h/D - ∑ err_I`. -/
theorem summed_index_lower_band {ι : Type*} (S : Finset ι) (h D : ℝ) (log_I err_I : ι → ℝ)
    (hband : 2 * (S.card : ℝ) + 4 = D)
    (hI : ∀ k ∈ S, 2 * h / D - err_I k ≤ log_I k) :
    h - 4 * h / D - ∑ k ∈ S, err_I k ≤ ∑ k ∈ S, log_I k := by
  have hD : 0 < D := depth_pos_of_band S hband
  have hDne : D ≠ 0 := hD.ne'
  have hsum := summed_lower_of_pointwise S (2 * h / D) log_I err_I hI
  have hcoeff : (S.card : ℝ) * (2 * h / D) = h - 4 * h / D := by
    have hr : (S.card : ℝ) = (D - 4) / 2 := by linarith
    rw [hr]
    field_simp [hDne]
  linarith

/-- Summed boundary degree upper bound with general per-weight slope `c` over a band
satisfying `2 * S.card + 4 = D`. -/
theorem summed_boundary_degree_upper_band {ι : Type*} (S : Finset ι) (h D c : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(c * h) / D + err k) :
    ∑ k ∈ S, deg_bdy k ≤ -(c * h) / 2 + (2 * c * h) / D + ∑ k ∈ S, err k := by
  have hD : 0 < D := depth_pos_of_band S hband
  have hDne : D ≠ 0 := hD.ne'
  have hsum := summed_upper_of_pointwise S (-(c * h) / D) deg_bdy err hbdy
  have hcoeff : (S.card : ℝ) * (-(c * h) / D) = -(c * h) / 2 + (2 * c * h) / D := by
    have hr : (S.card : ℝ) = (D - 4) / 2 := by linarith
    rw [hr]
    field_simp [hDne]
    ring
  linarith

/-- Summed boundary degree upper bound in `Family.md:72`:
`∑ deg D_k^bdy ≤ -5h/6 + (10/3)h/D + ∑ err`. -/
theorem summed_boundary_degree_family {ι : Type*} (S : Finset ι) (h D : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k) :
    ∑ k ∈ S, deg_bdy k ≤ -(5 * h) / 6 + (10 * h) / (3 * D) + ∑ k ∈ S, err k := by
  have hbdy' : ∀ k ∈ S, deg_bdy k ≤ -((5 / 3 : ℝ) * h) / D + err k := by
    intro k hk
    have h1 := hbdy k hk
    have heq : -((5 / 3 : ℝ) * h) / D = -(5 * h) / (3 * D) := by ring
    linarith
  have hmain := summed_boundary_degree_upper_band S h D (5 / 3) deg_bdy err hband hbdy'
  have hcoef1 : -((5 / 3 : ℝ) * h) / 2 = -(5 * h) / 6 := by ring
  have hcoef2 : (2 * (5 / 3 : ℝ) * h) / D = (10 * h) / (3 * D) := by ring
  linarith

/-- Summed boundary degree upper bound in `Growing.md:56`:
`∑ deg D_k^bdy ≤ -h + 4h/D + ∑ err`. -/
theorem summed_boundary_degree_growing {ι : Type*} (S : Finset ι) (h D : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(2 * h) / D + err k) :
    ∑ k ∈ S, deg_bdy k ≤ -h + (4 * h) / D + ∑ k ∈ S, err k := by
  have hmain := summed_boundary_degree_upper_band S h D 2 deg_bdy err hband hbdy
  have hcoef1 : -(2 * h) / 2 = -h := by ring
  have hcoef2 : (2 * 2 * h) / D = (4 * h) / D := by ring
  linarith

/-! ## 4. Total-determinant summed gain bounds (`Result.md:29–33`, `Family.md:72`) -/

/-- General total-determinant gain lower bound over an arbitrary finite weight set `S`.
No division by rank occurs. -/
theorem summed_gain_lower_general {ι : Type*} (S : Finset ι) (ub mid g δ : ℝ)
    (deg_bdy err : ι → ℝ)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ ub + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    -((S.card : ℝ) * ub) - ∑ k ∈ S, err k - δ ≤ g := by
  have hsum := summed_upper_of_pointwise S ub deg_bdy err hbdy
  linarith

/-- Summed gain lower bound for the squarefree band (`Result.md:31`, `Family.md:72`)
with explicit band-truncation error `(10 * h) / (3 * D)` and summed per-weight errors. -/
theorem summed_gain_lower_family {ι : Type*} (S : Finset ι) (h D mid g δ : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    5 * h / 6 - (10 * h) / (3 * D) - ∑ k ∈ S, err k - δ ≤ g := by
  have hsum := summed_boundary_degree_family S h D deg_bdy err hband hbdy
  linarith

/-- Summed gain lower bound with explicit uniform per-weight error `E`
(giving total per-weight error `(S.card : ℝ) * E`). -/
theorem summed_gain_lower_family_uniform {ι : Type*} (S : Finset ι) (h D E mid g δ : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k)
    (herr : ∀ k ∈ S, err k ≤ E)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    5 * h / 6 - (10 * h) / (3 * D) - (S.card : ℝ) * E - δ ≤ g := by
  have hgain := summed_gain_lower_family S h D mid g δ deg_bdy err hband hbdy hmid htarget
  have herr_sum := summed_err_le_uniform S err E herr
  linarith

/-- End-to-end summed gain bound directly from per-weight CB98/radical/index accounting
in `Family.md:55–72` and `Result.md:29–31`. Every error source stays explicit. -/
theorem summed_gain_lower_family_from_accounting {ι : Type*} (S : Finset ι)
    (h D log_n log_P ell_term log_R err_rad err_ell mid g δ : ℝ)
    (log_I deg_bdy err_idx err_cmp : ι → ℝ)
    (hband : 2 * (S.card : ℝ) + 4 = D)
    (h_eq : h = D * log_n)
    (hell : (2 / 3 : ℝ) * log_n - err_ell ≤ ell_term)
    (hrad : log_R ≤ log_P + (D - 1) * log_n - ell_term + err_rad)
    (hI : ∀ k ∈ S, log_P - err_idx k ≤ log_I k)
    (hcb98 : ∀ k ∈ S, deg_bdy k ≤ log_R - h - log_I k + err_cmp k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    5 * h / 6 - (10 * h) / (3 * D) - (S.card : ℝ) * (err_rad + err_ell) -
      ∑ k ∈ S, (err_idx k + err_cmp k) - δ ≤ g := by
  have hD : 0 < D := depth_pos_of_band S hband
  have hbdy : ∀ k ∈ S, deg_bdy k ≤
      -(5 * h) / (3 * D) + (err_rad + err_idx k + err_cmp k + err_ell) := by
    intro k hk
    exact per_weight_boundary_degree_family h D log_n log_P ell_term log_R (log_I k)
      (deg_bdy k) err_rad (err_idx k) (err_cmp k) err_ell hD h_eq hrad (hI k hk)
      (hcb98 k hk) hell
  have hgain := summed_gain_lower_family S h D mid g δ deg_bdy
    (fun k ↦ err_rad + err_idx k + err_cmp k + err_ell) hband hbdy hmid htarget
  have hsplit :
      ∑ k ∈ S, (err_rad + err_idx k + err_cmp k + err_ell) =
        (S.card : ℝ) * (err_rad + err_ell) + ∑ k ∈ S, (err_idx k + err_cmp k) := by
    have hpt : ∀ k ∈ S, err_rad + err_idx k + err_cmp k + err_ell =
        (err_rad + err_ell) + (err_idx k + err_cmp k) := fun k _ ↦ by ring
    rw [Finset.sum_congr rfl hpt, Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul]
  linarith

/-- Summed gain lower bound with explicit `h^(4/5)` error coefficient `10 / (3 * C₀)`
under the strict cutoff `C₀ * h₅ < D` (`Family.md:45`, `Result.md:31`), where `h = h₅ ^ 5`. -/
theorem summed_gain_lower_family_fifth_root {ι : Type*} (S : Finset ι)
    (C₀ h₅ h D mid g δ : ℝ) (deg_bdy err : ι → ℝ)
    (hC₀ : 0 < C₀) (hh₅ : 0 < h₅) (hh : h = h₅ ^ 5) (hcutoff : C₀ * h₅ < D)
    (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    5 * h / 6 - (10 / (3 * C₀)) * h₅ ^ 4 - ∑ k ∈ S, err k - δ ≤ g := by
  have hgain := summed_gain_lower_family S h D mid g δ deg_bdy err hband hbdy hmid htarget
  have hCh_pos : 0 < C₀ * h₅ := mul_pos hC₀ hh₅
  have hratio : h / D ≤ h₅ ^ 4 / C₀ := by
    rw [hh]
    have hstep1 : h₅ ^ 5 / D ≤ h₅ ^ 5 / (C₀ * h₅) :=
      div_le_div_of_nonneg_left (pow_nonneg hh₅.le 5) hCh_pos hcutoff.le
    have hstep2 : h₅ ^ 5 / (C₀ * h₅) = h₅ ^ 4 / C₀ := by
      have hCne : C₀ ≠ 0 := hC₀.ne'
      have hhne : h₅ ≠ 0 := hh₅.ne'
      field_simp [hCne, hhne]
    linarith
  have hscaled : (10 * h) / (3 * D) ≤ (10 / (3 * C₀)) * h₅ ^ 4 := by
    have h1 : (10 * h) / (3 * D) = (10 / 3 : ℝ) * (h / D) := by ring
    have h2 : (10 / (3 * C₀)) * h₅ ^ 4 = (10 / 3 : ℝ) * (h₅ ^ 4 / C₀) := by ring
    rw [h1, h2]
    nlinarith
  linarith

/-- Summed log-index lower bound with explicit `h^(4/5)` error coefficient `4 / C₀`
under the strict cutoff `C₀ * h₅ < D` (`Family.md:5,45,71`). -/
theorem summed_index_lower_family_fifth_root {ι : Type*} (S : Finset ι)
    (C₀ h₅ h D : ℝ) (log_I err_I : ι → ℝ)
    (hC₀ : 0 < C₀) (hh₅ : 0 < h₅) (hh : h = h₅ ^ 5) (hcutoff : C₀ * h₅ < D)
    (hband : 2 * (S.card : ℝ) + 4 = D)
    (hI : ∀ k ∈ S, 2 * h / D - err_I k ≤ log_I k) :
    h - (4 / C₀) * h₅ ^ 4 - ∑ k ∈ S, err_I k ≤ ∑ k ∈ S, log_I k := by
  have hidx := summed_index_lower_band S h D log_I err_I hband hI
  have hCh_pos : 0 < C₀ * h₅ := mul_pos hC₀ hh₅
  have hratio : h / D ≤ h₅ ^ 4 / C₀ := by
    rw [hh]
    have hstep1 : h₅ ^ 5 / D ≤ h₅ ^ 5 / (C₀ * h₅) :=
      div_le_div_of_nonneg_left (pow_nonneg hh₅.le 5) hCh_pos hcutoff.le
    have hstep2 : h₅ ^ 5 / (C₀ * h₅) = h₅ ^ 4 / C₀ := by
      have hCne : C₀ ≠ 0 := hC₀.ne'
      have hhne : h₅ ≠ 0 := hh₅.ne'
      field_simp [hCne, hhne]
    linarith
  have hscaled : 4 * h / D ≤ (4 / C₀) * h₅ ^ 4 := by
    have h1 : 4 * h / D = 4 * (h / D) := by ring
    have h2 : (4 / C₀) * h₅ ^ 4 = 4 * (h₅ ^ 4 / C₀) := by ring
    rw [h1, h2]
    nlinarith
  linarith

/-- Summed gain lower bound for the growing-band slope `2` (`Growing.md:56`). -/
theorem summed_gain_lower_growing {ι : Type*} (S : Finset ι) (h D mid g δ : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(2 * h) / D + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    h - (4 * h) / D - ∑ k ∈ S, err k - δ ≤ g := by
  have hsum := summed_boundary_degree_growing S h D deg_bdy err hband hbdy
  linarith

/-! ## 5. Torsion vs. free recovery split (`Result.md:27–33`) -/

/-- Monotonicity of the external-product log orders `J = ∑ j_i w_i` and `M = ∑ m_i w_i`
when `0 ≤ m_i ≤ j_i` and weights `w_i = log p_i ≥ 0`. -/
theorem fine_subgroup_split {κ : Type*} (T : Finset κ) (j m w : κ → ℝ)
    (hw : ∀ i ∈ T, 0 ≤ w i) (hm0 : ∀ i ∈ T, 0 ≤ m i) (hmj : ∀ i ∈ T, m i ≤ j i) :
    0 ≤ ∑ i ∈ T, m i * w i ∧
      ∑ i ∈ T, m i * w i ≤ ∑ i ∈ T, j i * w i ∧
      0 ≤ (∑ i ∈ T, j i * w i) - (∑ i ∈ T, m i * w i) := by
  have hM_nonneg : 0 ≤ ∑ i ∈ T, m i * w i :=
    Finset.sum_nonneg fun i hi ↦ mul_nonneg (hm0 i hi) (hw i hi)
  have hM_le_J : ∑ i ∈ T, m i * w i ≤ ∑ i ∈ T, j i * w i :=
    Finset.sum_le_sum fun i hi ↦ mul_le_mul_of_nonneg_right (hmj i hi) (hw i hi)
  exact ⟨hM_nonneg, hM_le_J, sub_nonneg.mpr hM_le_J⟩

/-- If the intermediate lattice's new evaluations come solely from torsion in `K'`,
then `g ≤ M` forces `M ≥ 5h/6 - (10/3)h/D - ∑ err - δ` (`Result.md:33`). -/
theorem torsion_recovery_lower_bound {ι : Type*} (S : Finset ι) (h D mid g M δ : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid)
    (htors : g ≤ M) :
    5 * h / 6 - (10 * h) / (3 * D) - ∑ k ∈ S, err k - δ ≤ M := by
  have hgain := summed_gain_lower_family S h D mid g δ deg_bdy err hband hbdy hmid htarget
  linarith

/-- In general, at least `max 0 (g - M)` in log order must survive after quotienting by
all torsion evaluations, giving an explicit lower bound on the non-torsion residual
(`Result.md:33`). -/
theorem residual_free_recovery_lower_bound {ι : Type*} (S : Finset ι) (h D mid g M δ : ℝ)
    (deg_bdy err : ι → ℝ) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    max 0 (5 * h / 6 - (10 * h) / (3 * D) - ∑ k ∈ S, err k - δ - M) ≤ max 0 (g - M) := by
  have hgain := summed_gain_lower_family S h D mid g δ deg_bdy err hband hbdy hmid htarget
  exact max_le_max_left 0 (by linarith)

/-- No lower bound on `M` follows from `J` alone (`Result.md:33`): for every `J ≥ 0`,
both `M = 0` and `M = J` satisfy `0 ≤ m_i ≤ j_i` with `∑ j_i w_i = J`. -/
theorem torsion_not_forced_by_fine_order {J : ℝ} (hJ : 0 ≤ J) :
    (∃ (T : Finset Unit) (j m w : Unit → ℝ),
      (∀ i ∈ T, 0 ≤ w i) ∧ (∀ i ∈ T, 0 ≤ m i) ∧ (∀ i ∈ T, m i ≤ j i) ∧
      (∑ i ∈ T, j i * w i) = J ∧ (∑ i ∈ T, m i * w i) = 0) ∧
    (∃ (T : Finset Unit) (j m w : Unit → ℝ),
      (∀ i ∈ T, 0 ≤ w i) ∧ (∀ i ∈ T, 0 ≤ m i) ∧ (∀ i ∈ T, m i ≤ j i) ∧
      (∑ i ∈ T, j i * w i) = J ∧ (∑ i ∈ T, m i * w i) = J) := by
  constructor
  · refine ⟨{()}, fun _ ↦ J, fun _ ↦ 0, fun _ ↦ 1, ?_, ?_, ?_, ?_, ?_⟩ <;> simp [hJ]
  · refine ⟨{()}, fun _ ↦ J, fun _ ↦ J, fun _ ↦ 1, ?_, ?_, ?_, ?_, ?_⟩ <;> simp [hJ]

/-! ## 6. Explicit rank positivity, normalized bounds, and `rank = 0` obstructions

Dividing total degrees or gains by the rank `S.card` requires an explicit positivity
hypothesis `0 < S.card`. Below we prove:
1. Normalized boundary and gain bounds under explicit `0 < S.card`, showing that dividing
   the total gain `5h/6 - (10/3)h/D` by rank `r = D/2 - 2` yields the sublinear per-weight
   gain `5h/(3D)` (and NOT `5h/6`), and showing how total-degree targets (`-δ ≤ mid`)
   differ from normalized-degree targets (`-δ_norm ≤ mid / r`).
2. Best-single-weight and convex-mean bounds (`Growing.md:9`), with `0 < S.card` explicit.
3. Explicit `rank = 0` theorems demonstrating why silent division by rank is unsound in
   Lean's total real division (`x / 0 = 0`). -/

theorem normalized_boundary_degree_upper {ι : Type*} (S : Finset ι) (ub : ℝ)
    (deg_bdy err : ι → ℝ) (hr : 0 < S.card)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ ub + err k) :
    (∑ k ∈ S, deg_bdy k) / (S.card : ℝ) ≤ ub + (∑ k ∈ S, err k) / (S.card : ℝ) := by
  have hr_pos : (0 : ℝ) < (S.card : ℝ) := Nat.cast_pos.mpr hr
  have hr_ne : (S.card : ℝ) ≠ 0 := hr_pos.ne'
  have hsum := summed_upper_of_pointwise S ub deg_bdy err hbdy
  have hdiv : (∑ k ∈ S, deg_bdy k) / (S.card : ℝ) ≤
      ((S.card : ℝ) * ub + ∑ k ∈ S, err k) / (S.card : ℝ) :=
    div_le_div_of_nonneg_right hsum hr_pos.le
  rw [add_div, mul_div_cancel_left₀ ub hr_ne] at hdiv
  exact hdiv

theorem normalized_boundary_degree_upper_uniform {ι : Type*} (S : Finset ι) (ub E : ℝ)
    (deg_bdy err : ι → ℝ) (hr : 0 < S.card)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ ub + err k) (herr : ∀ k ∈ S, err k ≤ E) :
    (∑ k ∈ S, deg_bdy k) / (S.card : ℝ) ≤ ub + E := by
  have hr_pos : (0 : ℝ) < (S.card : ℝ) := Nat.cast_pos.mpr hr
  have hr_ne : (S.card : ℝ) ≠ 0 := hr_pos.ne'
  have hnorm := normalized_boundary_degree_upper S ub deg_bdy err hr hbdy
  have herr_div : (∑ k ∈ S, err k) / (S.card : ℝ) ≤ E := by
    have h1 := div_le_div_of_nonneg_right (summed_err_le_uniform S err E herr) hr_pos.le
    rwa [mul_div_cancel_left₀ E hr_ne] at h1
  linarith

/-- Normalized (per-rank) gain lower bound under a total-degree target `-δ ≤ mid`,
requiring explicit rank positivity `0 < S.card`. -/
theorem normalized_gain_lower_of_total_target {ι : Type*} (S : Finset ι)
    (ub mid g δ : ℝ) (deg_bdy err : ι → ℝ) (hr : 0 < S.card)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ ub + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    -ub - (∑ k ∈ S, err k) / (S.card : ℝ) - δ / (S.card : ℝ) ≤ g / (S.card : ℝ) := by
  have hr_pos : (0 : ℝ) < (S.card : ℝ) := Nat.cast_pos.mpr hr
  have hr_ne : (S.card : ℝ) ≠ 0 := hr_pos.ne'
  have hgain := summed_gain_lower_general S ub mid g δ deg_bdy err hbdy hmid htarget
  have hdiv := div_le_div_of_nonneg_right hgain hr_pos.le
  have hsimp : (-((S.card : ℝ) * ub) - ∑ k ∈ S, err k - δ) / (S.card : ℝ) =
      -ub - (∑ k ∈ S, err k) / (S.card : ℝ) - δ / (S.card : ℝ) := by
    field_simp [hr_ne]
  linarith

/-- Dividing the squarefree family's total gain bound `5h/6 - (10/3)h/D - ∑ err - δ ≤ g`
by rank `r = S.card` (with explicit `0 < S.card` and `2 * S.card + 4 = D`) collapses the
leading term strictly to the per-weight quantity `(5 * h) / (3 * D)` (`rounds/024/Status.md:12`,
`rounds/025/Status.md:5`). -/
theorem normalized_gain_lower_family_of_total_target {ι : Type*} (S : Finset ι)
    (h D mid g δ : ℝ) (deg_bdy err : ι → ℝ)
    (hr : 0 < S.card) (hband : 2 * (S.card : ℝ) + 4 = D)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget : -δ ≤ mid) :
    (5 * h / 6 - (10 * h) / (3 * D) - ∑ k ∈ S, err k - δ) / (S.card : ℝ) =
      (5 * h) / (3 * D) - (∑ k ∈ S, err k) / (S.card : ℝ) - δ / (S.card : ℝ) ∧
    (5 * h) / (3 * D) - (∑ k ∈ S, err k) / (S.card : ℝ) - δ / (S.card : ℝ) ≤
      g / (S.card : ℝ) := by
  have hr_pos : (0 : ℝ) < (S.card : ℝ) := Nat.cast_pos.mpr hr
  have hr_ne : (S.card : ℝ) ≠ 0 := hr_pos.ne'
  have hD : 0 < D := depth_pos_of_band S hband
  have hD_ne : D ≠ 0 := hD.ne'
  have hident :
      (5 * h / 6 - (10 * h) / (3 * D) - ∑ k ∈ S, err k - δ) / (S.card : ℝ) =
        (5 * h) / (3 * D) - (∑ k ∈ S, err k) / (S.card : ℝ) - δ / (S.card : ℝ) := by
    have hD_eq : D = 2 * (S.card : ℝ) + 4 := hband.symm
    field_simp [hr_ne, hD_ne]
    rw [hD_eq]
    ring
  have htot := summed_gain_lower_family S h D mid g δ deg_bdy err hband hbdy hmid htarget
  have hdiv := div_le_div_of_nonneg_right htot hr_pos.le
  exact ⟨hident, by linarith⟩

/-- Equivalence between a normalized-degree target `-δ_norm ≤ mid / r` and the scaled
total-degree target `-(r * δ_norm) ≤ mid`. Valid strictly for `0 < r`. -/
theorem normalized_target_iff_total_target {r mid δ_norm : ℝ} (hr : 0 < r) :
    -δ_norm ≤ mid / r ↔ -(r * δ_norm) ≤ mid := by
  rw [le_div_iff₀ hr]
  constructor <;> intro h <;> linarith

/-- Under a normalized-degree target `-δ_norm ≤ mid / S.card` (with explicit `0 < S.card`),
the target loss scales by rank on the total gain (`-(S.card : ℝ) * δ_norm`) and remains
unscaled (`-δ_norm`) on the normalized gain (`Growing.md:58`). -/
theorem normalized_gain_lower_of_normalized_target {ι : Type*} (S : Finset ι)
    (ub mid g δ_norm : ℝ) (deg_bdy err : ι → ℝ) (hr : 0 < S.card)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ ub + err k)
    (hmid : mid = (∑ k ∈ S, deg_bdy k) + g)
    (htarget_norm : -δ_norm ≤ mid / (S.card : ℝ)) :
    (-ub - (∑ k ∈ S, err k) / (S.card : ℝ) - δ_norm ≤ g / (S.card : ℝ)) ∧
    (-((S.card : ℝ) * ub) - ∑ k ∈ S, err k - (S.card : ℝ) * δ_norm ≤ g) := by
  have hr_pos : (0 : ℝ) < (S.card : ℝ) := Nat.cast_pos.mpr hr
  have hr_ne : (S.card : ℝ) ≠ 0 := hr_pos.ne'
  have htarget_tot : -((S.card : ℝ) * δ_norm) ≤ mid :=
    (normalized_target_iff_total_target hr_pos).mp htarget_norm
  have htot := summed_gain_lower_general S ub mid g ((S.card : ℝ) * δ_norm) deg_bdy err
    hbdy hmid htarget_tot
  have hnorm_raw := normalized_gain_lower_of_total_target S ub mid g ((S.card : ℝ) * δ_norm)
    deg_bdy err hr hbdy hmid htarget_tot
  rw [mul_div_cancel_left₀ δ_norm hr_ne] at hnorm_raw
  exact ⟨hnorm_raw, htot⟩

/-- Averaging / pigeonhole: with explicit `0 < S.card`, if the total boundary degree is at
most `S.card * U`, some weight in `S` has degree at most `U` (`Growing.md:9`). -/
theorem exists_weight_le_average {ι : Type*} (S : Finset ι) (f : ι → ℝ) (U : ℝ)
    (hr : 0 < S.card) (hsum : ∑ k ∈ S, f k ≤ (S.card : ℝ) * U) :
    ∃ k ∈ S, f k ≤ U := by
  by_contra hcontra
  push Not at hcontra
  have hne : S.Nonempty := Finset.card_pos.mp hr
  have hlt : ∑ _k ∈ S, U < ∑ k ∈ S, f k := Finset.sum_lt_sum_of_nonempty hne hcontra
  rw [Finset.sum_const, nsmul_eq_mul] at hlt
  linarith

/-- Dual pigeonhole: with explicit `0 < S.card`, a direct-sum gain `∑ gain k ≥ S.card * L`
forces at least one weight in `S` to have gain at least `L`. -/
theorem exists_weight_ge_average {ι : Type*} (S : Finset ι) (gain : ι → ℝ) (L : ℝ)
    (hr : 0 < S.card) (hsum : (S.card : ℝ) * L ≤ ∑ k ∈ S, gain k) :
    ∃ k ∈ S, L ≤ gain k := by
  by_contra hcontra
  push Not at hcontra
  have hne : S.Nonempty := Finset.card_pos.mp hr
  have hlt : ∑ k ∈ S, gain k < ∑ _k ∈ S, L := Finset.sum_lt_sum_of_nonempty hne hcontra
  rw [Finset.sum_const, nsmul_eq_mul] at hlt
  linarith

/-- Convex weights summing to `1` automatically force positive rank `0 < S.card`. -/
theorem card_pos_of_convex_weights {ι : Type*} (S : Finset ι) (w : ι → ℝ)
    (hw_sum : ∑ k ∈ S, w k = 1) : 0 < S.card := by
  by_contra h
  have h0 : S.card = 0 := Nat.eq_zero_of_not_pos h
  rw [Finset.card_eq_zero.mp h0, Finset.sum_empty] at hw_sum
  norm_num at hw_sum

/-- Convex mean upper bound (`Growing.md:9`). -/
theorem convex_mean_boundary_degree_upper {ι : Type*} (S : Finset ι) (ub : ℝ)
    (w deg_bdy err : ι → ℝ)
    (hw_nonneg : ∀ k ∈ S, 0 ≤ w k) (hw_sum : ∑ k ∈ S, w k = 1)
    (hbdy : ∀ k ∈ S, deg_bdy k ≤ ub + err k) :
    ∑ k ∈ S, w k * deg_bdy k ≤ ub + ∑ k ∈ S, w k * err k := by
  have hpt : ∀ k ∈ S, w k * deg_bdy k ≤ w k * (ub + err k) :=
    fun k hk ↦ mul_le_mul_of_nonneg_left (hbdy k hk) (hw_nonneg k hk)
  calc
    ∑ k ∈ S, w k * deg_bdy k
        ≤ ∑ k ∈ S, w k * (ub + err k) := Finset.sum_le_sum hpt
    _ = ∑ k ∈ S, (w k * ub + w k * err k) :=
        Finset.sum_congr rfl fun k _ ↦ mul_add (w k) ub (err k)
    _ = (∑ k ∈ S, w k * ub) + ∑ k ∈ S, w k * err k := Finset.sum_add_distrib
    _ = (∑ k ∈ S, w k) * ub + ∑ k ∈ S, w k * err k := by rw [← Finset.sum_mul]
    _ = ub + ∑ k ∈ S, w k * err k := by rw [hw_sum, one_mul]

/-! ### Explicit `rank = 0` handling -/

/-- At `rank = 0` (`S.card = 0`), the empty boundary sum vanishes so `mid = g`:
zero gain already satisfies `-δ ≤ mid` for every `δ ≥ 0`, and no `5h/6` gain is forced. -/
theorem rank_zero_total_degree_eq_gain {ι : Type*} (S : Finset ι) (deg_bdy : ι → ℝ)
    (mid g : ℝ) (hr0 : S.card = 0) (hmid : mid = (∑ k ∈ S, deg_bdy k) + g) :
    mid = g := by
  rw [Finset.card_eq_zero.mp hr0, Finset.sum_empty, zero_add] at hmid
  exact hmid

theorem rank_zero_zero_gain_satisfies_nonneg_loss {ι : Type*} (S : Finset ι)
    (deg_bdy : ι → ℝ) (δ : ℝ) (hr0 : S.card = 0) (hδ : 0 ≤ δ) :
    -δ ≤ (∑ k ∈ S, deg_bdy k) + 0 := by
  rw [Finset.card_eq_zero.mp hr0, Finset.sum_empty, add_zero]
  linarith

/-- For the concrete band at `D = 4`, the rank is `0` and the leading family term
`5h/6 - (10/3)h/D` collapses identically to `0`. -/
theorem rank_zero_band_leading_term_vanishes (h : ℝ) :
    (evenWeightBand 4).card = 0 ∧
      2 * ((evenWeightBand 4).card : ℝ) + 4 = (4 : ℝ) ∧
      5 * h / 6 - (10 * h) / (3 * (4 : ℝ)) = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · rw [card_evenWeightBand]
  · rw [card_evenWeightBand]; norm_num
  · ring

/-- Dropping `0 < S.card` makes the normalized boundary degree upper bound FALSE
under Lean's total real division (`0 / 0 = 0`). -/
theorem normalized_bound_fails_at_rank_zero :
    ∃ (S : Finset ℕ) (h D : ℝ) (deg_bdy err : ℕ → ℝ),
      S.card = 0 ∧ 0 < D ∧
      (∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k) ∧
      ¬ ((∑ k ∈ S, deg_bdy k) / (S.card : ℝ) ≤
          -(5 * h) / (3 * D) + (∑ k ∈ S, err k) / (S.card : ℝ)) := by
  refine ⟨∅, 6, 6, fun _ ↦ 0, fun _ ↦ 0, rfl, by norm_num, by simp, ?_⟩
  simp
  norm_num

/-- Dropping `0 < S.card` makes the normalized gain lower bound FALSE
under Lean's total real division (`0 / 0 = 0`). -/
theorem normalized_gain_bound_fails_at_rank_zero :
    ∃ (S : Finset ℕ) (h D mid g δ : ℝ) (deg_bdy err : ℕ → ℝ),
      S.card = 0 ∧ 0 < D ∧
      (∀ k ∈ S, deg_bdy k ≤ -(5 * h) / (3 * D) + err k) ∧
      mid = (∑ k ∈ S, deg_bdy k) + g ∧
      -δ ≤ mid ∧
      ¬ ((5 * h) / (3 * D) - (∑ k ∈ S, err k) / (S.card : ℝ) - δ / (S.card : ℝ) ≤
          g / (S.card : ℝ)) := by
  refine ⟨∅, 6, 6, 0, 0, 0, fun _ ↦ 0, fun _ ↦ 0, rfl, by norm_num, by simp,
    by simp, by norm_num, ?_⟩
  simp

/-- Silent division by rank `r = 0` breaks the equivalence between normalized and total
degree targets: `-δ_norm ≤ mid / 0` holds trivially when `δ_norm ≥ 0`, even when `mid < 0`. -/
theorem silent_rank_division_unsound_at_zero :
    ∃ (mid δ_norm : ℝ), -δ_norm ≤ mid / (0 : ℝ) ∧ ¬ (-((0 : ℝ) * δ_norm) ≤ mid) := by
  refine ⟨-1, 0, ?_, ?_⟩ <;> norm_num

/-! ## 7. Concrete non-vacuous satisfiability witness -/

/-- Concrete multi-weight satisfiability witness (`D = 10`, `S = evenWeightBand 10 = {4, 6, 8}`,
rank `r = 3 > 0`, `C₀ = 3`, `h₅ = 3`, `h = 243`, `log_n = 243 / 10`, `δ = 1`, `g = 110`,
`M = 40`) instantiating every hypothesis of the accounting, summed index, summed gain,
fifth-root cutoff, normalized rank-averaged gain, and torsion/free residual bounds, with
strictly positive rank and strictly positive forced gains. -/
theorem satisfiability_witness :
    ∃ (D : ℕ) (C₀ h₅ h log_n log_P ell_term log_R err_rad err_ell err_P mid g M δ : ℝ)
      (log_I deg_bdy err_idx err_cmp : ℕ → ℝ),
      let S := evenWeightBand D
      Even D ∧ 6 ≤ D ∧ 0 < S.card ∧
      2 * (S.card : ℝ) + 4 = (D : ℝ) ∧
      0 < C₀ ∧ 0 < h₅ ∧ h = h₅ ^ 5 ∧ C₀ * h₅ < (D : ℝ) ∧
      h = (D : ℝ) * log_n ∧
      2 * log_n - err_P ≤ log_P ∧
      (2 / 3 : ℝ) * log_n - err_ell ≤ ell_term ∧
      log_R ≤ log_P + ((D : ℝ) - 1) * log_n - ell_term + err_rad ∧
      (∀ k ∈ S, log_P - err_idx k ≤ log_I k) ∧
      (∀ k ∈ S, deg_bdy k ≤ log_R - h - log_I k + err_cmp k) ∧
      mid = (∑ k ∈ S, deg_bdy k) + g ∧
      -δ ≤ mid ∧
      0 ≤ M ∧ M ≤ ∑ k ∈ S, log_I k ∧
      -- Non-trivial strictly positive forced lower bounds verified directly from the theorems
      0 < h - (4 / C₀) * h₅ ^ 4 - ∑ k ∈ S, (err_P + err_idx k) ∧
      0 < 5 * h / 6 - (10 * h) / (3 * (D : ℝ)) -
          (S.card : ℝ) * (err_rad + err_ell) - ∑ k ∈ S, (err_idx k + err_cmp k) - δ ∧
      0 < 5 * h / 6 - (10 / (3 * C₀)) * h₅ ^ 4 -
          ∑ k ∈ S, (err_rad + err_idx k + err_cmp k + err_ell) - δ ∧
      0 < (5 * h) / (3 * (D : ℝ)) -
          (∑ k ∈ S, (err_rad + err_idx k + err_cmp k + err_ell)) / (S.card : ℝ) -
          δ / (S.card : ℝ) ∧
      0 < max 0 (5 * h / 6 - (10 * h) / (3 * (D : ℝ)) -
          ∑ k ∈ S, (err_rad + err_idx k + err_cmp k + err_ell) - δ - M) ∧
      -- Consequences from our main theorems hold on this witness
      h - (4 / C₀) * h₅ ^ 4 - ∑ k ∈ S, (err_P + err_idx k) ≤ ∑ k ∈ S, log_I k ∧
      5 * h / 6 - (10 * h) / (3 * (D : ℝ)) -
          (S.card : ℝ) * (err_rad + err_ell) - ∑ k ∈ S, (err_idx k + err_cmp k) - δ ≤ g ∧
      5 * h / 6 - (10 / (3 * C₀)) * h₅ ^ 4 -
          ∑ k ∈ S, (err_rad + err_idx k + err_cmp k + err_ell) - δ ≤ g ∧
      (5 * h) / (3 * (D : ℝ)) -
          (∑ k ∈ S, (err_rad + err_idx k + err_cmp k + err_ell)) / (S.card : ℝ) -
          δ / (S.card : ℝ) ≤ g / (S.card : ℝ) ∧
      max 0 (5 * h / 6 - (10 * h) / (3 * (D : ℝ)) -
          ∑ k ∈ S, (err_rad + err_idx k + err_cmp k + err_ell) - δ - M) ≤ max 0 (g - M) := by
  refine ⟨10, 3, 3, 243, 243 / 10, 48, 16, 252, 2, 1, 1, 2, 110, 40, 1,
    fun _ ↦ 47, fun _ ↦ -36, fun _ ↦ 1, fun _ ↦ 2, ?_⟩
  dsimp only
  have hEven10 : Even (10 : ℕ) := ⟨5, by omega⟩
  have hcard : (evenWeightBand 10).card = 3 := by rw [card_evenWeightBand]
  have hr : 0 < (evenWeightBand 10).card := by rw [hcard]; omega
  have hband : 2 * ((evenWeightBand 10).card : ℝ) + 4 = ((10 : ℕ) : ℝ) :=
    evenWeightBand_real_relation hEven10 (by omega)
  have hD : (0 : ℝ) < ((10 : ℕ) : ℝ) := by norm_num
  have hC₀ : (0 : ℝ) < 3 := by norm_num
  have hh₅ : (0 : ℝ) < 3 := by norm_num
  have hh : (243 : ℝ) = (3 : ℝ) ^ 5 := by norm_num
  have hcutoff : (3 : ℝ) * 3 < ((10 : ℕ) : ℝ) := by norm_num
  have h_eq : (243 : ℝ) = ((10 : ℕ) : ℝ) * (243 / 10) := by norm_num
  have hP : 2 * (243 / 10 : ℝ) - 1 ≤ 48 := by norm_num
  have hell : (2 / 3 : ℝ) * (243 / 10) - 1 ≤ 16 := by norm_num
  have hrad : (252 : ℝ) ≤ 48 + (((10 : ℕ) : ℝ) - 1) * (243 / 10) - 16 + 2 := by norm_num
  have hI : ∀ k ∈ evenWeightBand 10, (48 : ℝ) - 1 ≤ 47 := fun _ _ ↦ by norm_num
  have hcb98 : ∀ k ∈ evenWeightBand 10, (-36 : ℝ) ≤ 252 - 243 - 47 + 2 := fun _ _ ↦ by norm_num
  have hsum_bdy : ∑ _k ∈ evenWeightBand 10, (-36 : ℝ) = -108 := by
    rw [Finset.sum_const, hcard]; norm_num
  have hsum_I : ∑ _k ∈ evenWeightBand 10, (47 : ℝ) = 141 := by
    rw [Finset.sum_const, hcard]; norm_num
  have hsum_err_P : ∑ _k ∈ evenWeightBand 10, ((1 : ℝ) + 1) = 6 := by
    rw [Finset.sum_const, hcard]; norm_num
  have hsum_err_ic : ∑ _k ∈ evenWeightBand 10, ((1 : ℝ) + 2) = 9 := by
    rw [Finset.sum_const, hcard]; norm_num
  have hsum_err_all : ∑ _k ∈ evenWeightBand 10, ((2 : ℝ) + 1 + 2 + 1) = 18 := by
    rw [Finset.sum_const, hcard]; norm_num
  have hmid : (2 : ℝ) = (∑ _k ∈ evenWeightBand 10, (-36 : ℝ)) + 110 := by
    rw [hsum_bdy]; norm_num
  have htarget : -(1 : ℝ) ≤ 2 := by norm_num
  have hI_pt : ∀ k ∈ evenWeightBand 10,
      2 * (243 : ℝ) / ((10 : ℕ) : ℝ) - (1 + 1) ≤ 47 := fun k hk ↦
    per_weight_index_lower 243 ((10 : ℕ) : ℝ) (243 / 10) 48 47 1 1 hD h_eq hP (hI k hk)
  have hbdy_pt : ∀ k ∈ evenWeightBand 10,
      (-36 : ℝ) ≤ -(5 * 243) / (3 * ((10 : ℕ) : ℝ)) + (2 + 1 + 2 + 1) := fun k hk ↦
    per_weight_boundary_degree_family 243 ((10 : ℕ) : ℝ) (243 / 10) 48 16 252 47 (-36)
      2 1 2 1 hD h_eq hrad (hI k hk) (hcb98 k hk) hell
  have hres_idx := summed_index_lower_family_fifth_root (evenWeightBand 10) 3 3 243
    ((10 : ℕ) : ℝ) (fun _ ↦ 47) (fun _ ↦ 1 + 1) hC₀ hh₅ hh hcutoff hband hI_pt
  have hres_acct := summed_gain_lower_family_from_accounting (evenWeightBand 10) 243
    ((10 : ℕ) : ℝ) (243 / 10) 48 16 252 2 1 2 110 1 (fun _ ↦ 47) (fun _ ↦ -36)
    (fun _ ↦ 1) (fun _ ↦ 2) hband h_eq hell hrad hI hcb98 hmid htarget
  have hres_fifth := summed_gain_lower_family_fifth_root (evenWeightBand 10) 3 3 243
    ((10 : ℕ) : ℝ) 2 110 1 (fun _ ↦ -36) (fun _ ↦ 2 + 1 + 2 + 1)
    hC₀ hh₅ hh hcutoff hband hbdy_pt hmid htarget
  have hres_norm := (normalized_gain_lower_family_of_total_target (evenWeightBand 10) 243
    ((10 : ℕ) : ℝ) 2 110 1 (fun _ ↦ -36) (fun _ ↦ 2 + 1 + 2 + 1)
    hr hband hbdy_pt hmid htarget).2
  have hres_free := residual_free_recovery_lower_bound (evenWeightBand 10) 243
    ((10 : ℕ) : ℝ) 2 110 40 1 (fun _ ↦ -36) (fun _ ↦ 2 + 1 + 2 + 1)
    hband hbdy_pt hmid htarget
  refine ⟨hEven10, by omega, hr, hband, hC₀, hh₅, hh, hcutoff, h_eq, hP, hell, hrad,
    hI, hcb98, hmid, htarget, by norm_num, ?_, ?_, ?_, ?_, ?_, ?_,
    hres_idx, hres_acct, hres_fifth, hres_norm, hres_free⟩
  · rw [hsum_I]; norm_num
  · rw [hsum_err_P]; norm_num
  · rw [hcard, hsum_err_ic]; norm_num
  · rw [hsum_err_all]; norm_num
  · rw [hcard, hsum_err_all]; norm_num
  · rw [hsum_err_all]
    have hpos : (0 : ℝ) < 5 * 243 / 6 - (10 * 243) / (3 * ((10 : ℕ) : ℝ)) - 18 - 1 - 40 := by
      norm_num
    exact lt_of_lt_of_le hpos (le_max_right 0 _)

end Shtuka.Recovery

#print axioms Shtuka.Recovery.mem_evenWeightBand
#print axioms Shtuka.Recovery.card_evenWeightBand
#print axioms Shtuka.Recovery.evenWeightBand_card_pos_iff
#print axioms Shtuka.Recovery.evenWeightBand_card_eq_zero_iff
#print axioms Shtuka.Recovery.evenWeightBand_real_relation
#print axioms Shtuka.Recovery.per_weight_index_lower
#print axioms Shtuka.Recovery.per_weight_boundary_degree_raw
#print axioms Shtuka.Recovery.per_weight_boundary_degree_scaled
#print axioms Shtuka.Recovery.per_weight_boundary_degree_family
#print axioms Shtuka.Recovery.per_weight_boundary_degree_growing
#print axioms Shtuka.Recovery.summed_lower_of_pointwise
#print axioms Shtuka.Recovery.summed_upper_of_pointwise
#print axioms Shtuka.Recovery.summed_err_le_uniform
#print axioms Shtuka.Recovery.depth_pos_of_band
#print axioms Shtuka.Recovery.summed_index_lower_band
#print axioms Shtuka.Recovery.summed_boundary_degree_upper_band
#print axioms Shtuka.Recovery.summed_boundary_degree_family
#print axioms Shtuka.Recovery.summed_boundary_degree_growing
#print axioms Shtuka.Recovery.summed_gain_lower_general
#print axioms Shtuka.Recovery.summed_gain_lower_family
#print axioms Shtuka.Recovery.summed_gain_lower_family_uniform
#print axioms Shtuka.Recovery.summed_gain_lower_family_from_accounting
#print axioms Shtuka.Recovery.summed_gain_lower_family_fifth_root
#print axioms Shtuka.Recovery.summed_index_lower_family_fifth_root
#print axioms Shtuka.Recovery.summed_gain_lower_growing
#print axioms Shtuka.Recovery.fine_subgroup_split
#print axioms Shtuka.Recovery.torsion_recovery_lower_bound
#print axioms Shtuka.Recovery.residual_free_recovery_lower_bound
#print axioms Shtuka.Recovery.torsion_not_forced_by_fine_order
#print axioms Shtuka.Recovery.normalized_boundary_degree_upper
#print axioms Shtuka.Recovery.normalized_boundary_degree_upper_uniform
#print axioms Shtuka.Recovery.normalized_gain_lower_of_total_target
#print axioms Shtuka.Recovery.normalized_gain_lower_family_of_total_target
#print axioms Shtuka.Recovery.normalized_target_iff_total_target
#print axioms Shtuka.Recovery.normalized_gain_lower_of_normalized_target
#print axioms Shtuka.Recovery.exists_weight_le_average
#print axioms Shtuka.Recovery.exists_weight_ge_average
#print axioms Shtuka.Recovery.card_pos_of_convex_weights
#print axioms Shtuka.Recovery.convex_mean_boundary_degree_upper
#print axioms Shtuka.Recovery.rank_zero_total_degree_eq_gain
#print axioms Shtuka.Recovery.rank_zero_zero_gain_satisfies_nonneg_loss
#print axioms Shtuka.Recovery.rank_zero_band_leading_term_vanishes
#print axioms Shtuka.Recovery.normalized_bound_fails_at_rank_zero
#print axioms Shtuka.Recovery.normalized_gain_bound_fails_at_rank_zero
#print axioms Shtuka.Recovery.silent_rank_division_unsound_at_zero
#print axioms Shtuka.Recovery.satisfiability_witness
