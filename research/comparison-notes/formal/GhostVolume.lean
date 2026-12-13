import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

namespace GhostVolume

theorem step (v d : ℝ) (i : ℕ) (hv : v ≤ 2^i*d) :
    v + min v 1 ≤ 2^(i+1)*d := by
  rw [pow_succ]
  linarith [min_le_left v (1:ℝ)]

theorem pair (l h m r : ℝ) (hm : m ≤ r)
    (cases : (l ≤ m ∧ h ≤ 7*r) ∨ (l ≤ 3*m ∧ h ≤ 4*r+m) ∨
      (l ≤ 4*m ∧ h ≤ 4*r)) : l+h ≤ 8*r := by
  rcases cases with ⟨hl, hh⟩ | ⟨hl, hh⟩ | ⟨hl, hh⟩ <;> linarith

theorem budget (m r j D X : ℝ) (hd : 0 ≤ D) (hj : m*j ≤ 2*r)
    (h : 4*X ≤ m*j*D) : 2*X ≤ r*D := by
  linarith [mul_le_mul_of_nonneg_right hj hd]

#print axioms step
#print axioms pair
#print axioms budget
end GhostVolume
