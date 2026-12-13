import Mathlib.Analysis.SpecialFunctions.Pow.Real
import OrderGap

namespace PrimeRemoval

theorem cappedPrice (L x : ℝ) (hL : 0 < L) (hx : 0 < x)
    (base : 1 ≤ Real.log (30*L)) :
    min L x * Real.log (30*x) ≤ x * Real.log (30*L) := by
  rcases le_total L x with h | h
  · rw [min_eq_left h]
    exact OrderGap.price L x hL h base
  · rw [min_eq_right h]
    exact mul_le_mul_of_nonneg_left
      (Real.log_le_log (by positivity) (by linarith)) hx.le

theorem twoPieces (m g : ℝ) (hm : 7/8 ≤ m) (hg : 0 ≤ g) (hg1 : g ≤ 1) :
    3/4 - 10*g ≤ m*m-g*g := by
  nlinarith

theorem gapLoss (b L g c : ℝ) (hg : 0 ≤ g) (large : L/8-c ≤ b) :
    (1-8*g)*b - 8*g*c ≤ b-g*L := by
  nlinarith [mul_le_mul_of_nonneg_left large hg]

theorem balance (d K w : ℝ) (hd : 0 < d) (hk : 0 < K)
    (hw : 0 ≤ w) (hw1 : w ≤ 1) :
    min d (K*K/d) ≤ d ^ w * K ^ (1-w) := by
  rcases le_total d K with h | h
  · apply (min_le_left _ _).trans
    calc
      d = d ^ w * d ^ (1-w) := by rw [← Real.rpow_add hd, show w+(1-w)=1 by ring, Real.rpow_one]
      _ ≤ _ := mul_le_mul_of_nonneg_left
        (Real.rpow_le_rpow hd.le h (sub_nonneg.mpr hw1)) (by positivity)
  · apply (min_le_right _ _).trans
    calc
      K*K/d ≤ K := (div_le_iff₀ hd).mpr (mul_le_mul_of_nonneg_left h hk.le)
      K = K ^ w * K ^ (1-w) := by rw [← Real.rpow_add hk, show w+(1-w)=1 by ring, Real.rpow_one]
      _ ≤ _ := mul_le_mul_of_nonneg_right (Real.rpow_le_rpow hk.le h hw) (by positivity)

end PrimeRemoval
