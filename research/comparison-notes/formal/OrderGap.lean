import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OrderGap

theorem price (x y : ℝ) (hx : 0 < x) (hy : x ≤ y)
    (base : 1 ≤ Real.log (30*x)) :
    x * Real.log (30*y) ≤ y * Real.log (30*x) := by
  have h := mul_le_mul_of_nonneg_left
    (Real.log_le_sub_one_of_pos (div_pos (hx.trans_le hy) hx)) hx.le
  rw [Real.log_div (hx.trans_le hy).ne' hx.ne', mul_sub x (y/x) 1,
    mul_div_cancel₀ _ hx.ne'] at h
  have m := mul_le_mul_of_nonneg_left base (sub_nonneg.mpr hy)
  rw [Real.log_mul (by norm_num : (30 : ℝ) ≠ 0) (hx.trans_le hy).ne']
  rw [Real.log_mul (by norm_num : (30 : ℝ) ≠ 0) hx.ne'] at m base ⊢
  linarith

theorem pair (x y : ℝ) (hx : 0 ≤ x) (hy : x ≤ y) :
    3*x*y ≤ 2*(x+y)*max x (y-x) := by
  rcases le_total (y-x) x with small | large
  · rw [max_eq_left small]
    nlinarith [mul_nonneg hx (sub_nonneg.mpr small)]
  · rw [max_eq_right large]
    nlinarith [mul_nonneg (sub_nonneg.mpr large)
      (show 0 ≤ 2*y+x by linarith)]

theorem single (a : ℕ) (ha : 1 ≤ a) :
    9*(a : ℝ)^2 ≤ 12 + 4*a*((a : ℝ)^2-1) := by
  by_cases h : a = 1
  · rw [h]
    norm_num
  have h2 : (2 : ℝ) ≤ a := by exact_mod_cast (show 2 ≤ a by omega)
  have aux : 0 ≤ 4*(a : ℝ)^2-a-6 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h2) aux]


theorem plusSingle (x t : ℝ) (hx : 0 ≤ x) (_ht : 0 ≤ t) :
    3*x*x+5*t*x ≤ 4*(t+x)*max t x ∧
    3*x*x+6*t*x ≤ 4*(t+x)*max t x+t*t := by
  rcases le_total t x with small | large
  · rw [max_eq_right small]
    constructor <;> nlinarith [mul_nonneg hx (sub_nonneg.mpr small), sq_nonneg (x-t)]
  · rw [max_eq_left large]
    constructor <;> nlinarith [mul_nonneg (sub_nonneg.mpr large) hx, sq_nonneg (t-x)]

theorem plusPair (x y t : ℝ) (hx : 0 ≤ x) (hy : x ≤ y) (ht : 0 ≤ t) :
    6*x*y + t*(x+y) ≤ 4*(t+x+y)*max x (y-x) := by
  have hp := pair x y hx hy
  have hb : x+y ≤ 4*max x (y-x) := by
    linarith [le_max_left x (y-x), le_max_right x (y-x)]
  nlinarith [mul_le_mul_of_nonneg_left hb ht]

end OrderGap
