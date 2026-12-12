import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace QuadraticCost

theorem norm {u t : ℝ} (ht : t^2 = u^2+1) :
    (u+t)^2 * (u-t)^2 = 1 ∧
    (1-(u+t)^2)*(1-(u-t)^2) = -4*u^2 := by
  constructor
  · calc
      _ = (u^2-t^2)^2 := by ring
      _ = _ := by rw [ht]; ring
  · calc
      _ = (1-u^2-t^2)^2-4*u^2*t^2 := by ring
      _ = _ := by rw [ht]; ring

theorem support {w₁ w₂ D A : ℝ} (h : 2 ≤ D) (hw : 0 ≤ w₁)
    (cost : D*w₁ + 2*w₂ ≤ D*A) : 2*(w₁+w₂) ≤ D*A := by
  nlinarith

theorem weight {h base L k e : ℝ} (pos : 0 < h)
    (gap : base ≤ h+e) (small : L < h-e)
    (cost : k*h-base ≤ L) (hk : 2 ≤ k) : False := by
  nlinarith

theorem floorGain (a b : ℕ) :
    a/2 ≤ (a+b)/2 ∧ (a+b)/2 ≤ a/2+b := by omega

#print axioms norm
#print axioms support
#print axioms weight
#print axioms floorGain
end QuadraticCost

namespace QuadraticCost
theorem traceGap (t : ℝ) (ht : 1 < t) (hu : t < 2) (z : ℤ)
    (hz : (z:ℝ)*t = t^2+1) : False := by
  have lo : (2:ℝ) < z := by
    by_contra! h
    nlinarith [mul_le_mul_of_nonneg_right h (show 0 ≤ t by linarith), sq_pos_of_pos (sub_pos.mpr ht)]
  have hi : (z:ℝ) < 3 := by
    by_contra! h
    nlinarith [mul_le_mul_of_nonneg_right h (show 0 ≤ t by linarith), mul_pos (sub_pos.mpr ht) (sub_pos.mpr hu)]
  have a : (2:ℤ) < z := by exact_mod_cast lo
  have b : z < (3:ℤ) := by exact_mod_cast hi
  omega

theorem countBound (Y errors : ℝ) (h : 256 ≤ Y)
    (he : 0 ≤ errors) (he2 : errors^2 ≤ 2*Y) :
    Y/16 < Y/2 - (1/9+1/6)*Y - errors - Y/64 := by
  have : errors < Y/8 := by
    by_contra! ha
    nlinarith [mul_nonneg (show 0 ≤ Y by linarith) (show 0 ≤ Y-256 by linarith)]
  linarith
#print axioms traceGap
#print axioms countBound
end QuadraticCost
