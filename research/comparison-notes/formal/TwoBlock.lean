module
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Data.ZMod.Basic

/-! Scalar steps in the two-block projection and finite translation bounds. -/
@[expose] public section
namespace Shtuka.TwoBlock
abbrev K := ZMod 5

theorem recover (u v : K) : -u^2+(u+v)*u = u*v := by ring
theorem cancel (u v : K) : (u+v)*u-u^2=(u+v)*v-v^2 := by ring
theorem correction (b : ZMod 25) : -30*b+5*b=0 := by
  revert b
  decide
theorem determinant (u v : K) : u*(u*v)-v*(u*v)=u*v*(u-v) := by ring

def vanishes (u v c e : K) : Prop :=
  (u = v ∧ (u = 0 ∨ c+e = 0)) ∨ (u ≠ v ∧ (u = 0 ∨ c = 0) ∧ (v = 0 ∨ e = 0))

theorem criterion (u v c e : K) :
    (c*u+e*v=0 ∧ (c+e)*u*v=0) ↔ vanishes u v c e := by
  unfold vanishes
  revert u v c e
  decide

theorem coeff (x : ZMod 25) : 5*x=0 ↔ x.val%5=0 := by
  revert x
  decide
theorem shiftLoss (s b : ℤ) (hs : 6 ≤ s) (hb : 0 ≤ b)
    (h : s ≤ 8 → 1 ≤ b) : 70 < 20+4*s+15+20*b := by
  by_cases h' : s ≤ 8
  · linarith [h h']
  · linarith
theorem maskCard (m n r : ℚ) (hp : 0 < m)
    (h : m*n*r ≤ m*m) : n*r ≤ m := by
  apply le_of_mul_le_mul_left _ hp
  rwa [← mul_assoc]
theorem maskShift (eps a t : ℚ) (h : 1-eps ≤ a/t) (ht : 0 < t) :
    (1-eps)*t ≤ a := (le_div_iff₀ ht).mp h
end Shtuka.TwoBlock
#print axioms Shtuka.TwoBlock.recover
#print axioms Shtuka.TwoBlock.cancel
#print axioms Shtuka.TwoBlock.correction
#print axioms Shtuka.TwoBlock.determinant
#print axioms Shtuka.TwoBlock.criterion
#print axioms Shtuka.TwoBlock.coeff
#print axioms Shtuka.TwoBlock.shiftLoss
#print axioms Shtuka.TwoBlock.maskCard
#print axioms Shtuka.TwoBlock.maskShift
