import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

namespace TameBudget

theorem bound (g t h s r : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s) (hh : s ≤ h)
    (hg : g ≤ r) (ht : g+t ≤ 2*r) :
    h*g + s*t + h*(2*r) ≤ 4*h*r := by
  linarith [mul_le_mul_of_nonneg_left ht hs,
    mul_le_mul_of_nonneg_left hg (sub_nonneg.mpr hh),
    mul_le_mul_of_nonneg_right hh hr]

#print axioms bound
end TameBudget
