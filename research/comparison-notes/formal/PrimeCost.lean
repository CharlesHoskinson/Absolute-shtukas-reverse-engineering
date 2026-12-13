import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PrimeCost

theorem tangent (x D : ℝ) (hx : 0 < x) (hd : 0 < D) :
    Real.log (30*x) ≤ Real.log (30*D) + x/D - 1 := by
  have e : 30*x = (30*D)*(x/D) := by
    rw [← mul_div_assoc, mul_comm (30*D) x, ← mul_assoc, mul_div_cancel_right₀ _ hd.ne']
    ring
  rw [e, Real.log_mul (mul_pos (by norm_num) hd).ne' (div_pos hx hd).ne']
  linarith [Real.log_le_sub_one_of_pos (div_pos hx hd)]

theorem count (k L a S : ℝ) (hk : 0 < k) (hl : 0 < L)
    (hp : k*a + k*Real.log k - k ≤ S) :
    k*(a+Real.log L) ≤ S+L := by
  have h := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hl hk)) hk.le
  rw [Real.log_div hl.ne' hk.ne', mul_sub k (L/k) 1, mul_div_cancel₀ _ hk.ne'] at h
  linarith

theorem charge (D k L S z cost : ℝ) (hd : 0 < D) (hl : 0 ≤ L)
    (hz : 1 ≤ z) (hk : k*D ≤ S+L)
    (hc : cost ≤ k*(z-1)+S/D) :
    cost*D ≤ (S+L)*z := by
  have h := mul_le_mul_of_nonneg_right hc hd.le
  rw [add_mul, div_mul_cancel₀ _ hd.ne'] at h
  nlinarith [mul_le_mul_of_nonneg_right hk (sub_nonneg.mpr hz)]

end PrimeCost
