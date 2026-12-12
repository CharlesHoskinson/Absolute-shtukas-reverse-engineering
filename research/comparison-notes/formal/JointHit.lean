module
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset

/-! Projection and compact-height implications at the scalar level. -/
@[expose] public section
namespace Shtuka.JointHit
open Finset
abbrev K := ZMod 5
abbrev R := ZMod 25

theorem correction (c : R) : 5*c-35 = 0 ↔ c.val % 5 = 2 := by
  revert c
  decide

theorem secondDivision (d : R) : 5*(5-d)^2 = 5*d^2 := by
  revert d
  decide

theorem lastDivision (d : R) : 5*(5-d)^2-5 = d^2*5-5 := by
  rw [secondDivision,mul_comm (5:R)]

theorem coefficient (a : R) : 5*a = 0 ↔ a.val % 5 = 0 := by
  revert a
  decide

theorem projection {ι : Type} (s : Finset ι) (a c : ι → K) (b : K) :
    ∑ i ∈ s, c i * (a i * b) = (∑ i ∈ s, c i * a i) * b := by
  rw [sum_mul]
  simp only [mul_assoc]

theorem scalarImage (a : K) :
    (∀ y : K, ∃ b : K, a * b = y) ↔ a ≠ 0 := by
  revert a
  decide

theorem threshold (j : ℤ) (h : 51 ≤ j) : 175 < 100 + 2*j := by linarith
theorem compactTransfer (h k e d : ℚ) (hd : 0 < d) (hh : 0 ≤ h)
    (he : 2 ≤ d*e) (hk : d*k ≤ 2*h) : k ≤ e*h := by
  apply le_of_mul_le_mul_left _ hd
  rw [← mul_assoc]
  exact hk.trans (mul_le_mul_of_nonneg_right he hh)
theorem jacobian (g w k a h C D η : ℚ) (hη : 0 ≤ η)
    (hw : w ≤ k+g) (hk : k ≤ η*a+D) (ha : a ≤ C*h+D) :
    w ≤ g+η*C*h+(η+1)*D := by
  nlinarith [mul_le_mul_of_nonneg_left ha hη]
end Shtuka.JointHit
#print axioms Shtuka.JointHit.correction
#print axioms Shtuka.JointHit.secondDivision
#print axioms Shtuka.JointHit.lastDivision
#print axioms Shtuka.JointHit.coefficient
#print axioms Shtuka.JointHit.projection
#print axioms Shtuka.JointHit.scalarImage
#print axioms Shtuka.JointHit.threshold
#print axioms Shtuka.JointHit.compactTransfer
#print axioms Shtuka.JointHit.jacobian
