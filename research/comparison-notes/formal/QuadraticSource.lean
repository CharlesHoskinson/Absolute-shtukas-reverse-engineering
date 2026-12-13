import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace QuadraticSource

-- u is the upper bound and v the lower bound on normalized index.
theorem charge (u v : ℝ)
    (cases : (u ≤ 3/8 ∧ 1/4 ≤ v) ∨ (u ≤ 5/16 ∧ 21/128 ≤ v) ∨
      (u ≤ 19/48 ∧ 1/4 ≤ v) ∨ (u ≤ 3/16 ∧ 1/32 ≤ v) ∨
      (u ≤ 5/24 ∧ 1/16 ≤ v) ∨ (u ≤ 1/6 ∧ 0 ≤ v)) :
    u-v ≤ 1/6 := by
  rcases cases with ⟨h,k⟩|⟨h,k⟩|⟨h,k⟩|⟨h,k⟩|⟨h,k⟩|⟨h,k⟩ <;> linarith

theorem different (b d : ℝ) (h : 3 ≤ b) (hd : b-1 ≤ d) :
    4*b*(1/6) ≤ d := by linarith

theorem propagate (u v a c : ℝ) (hv : v ≤ c) (h : u ≤ a + v/4)
    (hc : a + c/4 ≤ c) : u ≤ c := by linarith

#print axioms charge
#print axioms different
#print axioms propagate
end QuadraticSource
