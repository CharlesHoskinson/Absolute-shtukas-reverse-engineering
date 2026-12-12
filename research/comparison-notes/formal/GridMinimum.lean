module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-!
# Lower bounds from a containing progression and uniqueness by spacing

The analytic enclosure, divisibility and spacing estimates are inputs.
-/

@[expose] public section
namespace Shtuka.GridMinimum

theorem gap (left step : ℝ) (pos : 0 ≤ step) (k : ℤ) :
    left + k * step ≤ left ∨ left + step ≤ left + k * step := by
  rcases le_or_gt k 0 with h | h
  · left
    have hk : (k : ℝ) ≤ 0 := by exact_mod_cast h
    linarith [mul_nonpos_of_nonpos_of_nonneg hk pos]
  · right
    have hi : (1 : ℤ) ≤ k := h
    have hk : (1 : ℝ) ≤ k := by exact_mod_cast hi
    linarith [mul_le_mul_of_nonneg_right hk pos]

theorem enclosure (lo hi x left step b : ℝ) (k : ℤ)
    (pos : 0 ≤ step) (hx : lo ≤ x) (hy : x ≤ hi)
    (hl : b ≤ lo-left) (hr : b ≤ left+step-hi) :
    b ≤ |x - (left + k * step)| := by
  rcases gap left step pos k with h | h
  · linarith [le_abs_self (x - (left + k * step))]
  · linarith [neg_le_abs (x - (left + k * step))]

theorem unique (x u v step : ℝ)
    (sep : step ≤ |u-v|) (small : 2*|x-u| < step) :
    |x-u| < |x-v| := by
  have h := abs_sub_le u x v
  rw [abs_sub_comm u x] at h
  linarith

theorem scale (d w W c : ℝ) (hw : 0 < w) (bound : w ≤ W)
    (hc : 0 ≤ c) (hd : c*W ≤ d) : c ≤ d/w := by
  exact (le_div_iff₀ hw).mpr ((mul_le_mul_of_nonneg_left bound hc).trans hd)

end Shtuka.GridMinimum
#print axioms Shtuka.GridMinimum.gap
#print axioms Shtuka.GridMinimum.enclosure
#print axioms Shtuka.GridMinimum.unique
#print axioms Shtuka.GridMinimum.scale
