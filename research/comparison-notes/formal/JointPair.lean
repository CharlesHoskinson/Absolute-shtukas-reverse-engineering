module
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Linarith

/-! Scalar implications for the precision-25 derivative test. -/
@[expose] public section
namespace Shtuka.JointPair
abbrev K := ZMod 5

theorem digit (a : ZMod 25) : 5*a = 0 → a.val % 5 = 0 := by
  revert a
  decide

theorem missed : (5:ZMod 25) ≠ 0 ∧ (5:K) = 0 := by decide

theorem xFirst (a b : K) : -(1*a)-26*b = -a-b := by
  revert a b
  decide

theorem xSecond (a b c : K) : -(6*a)-31*b+26*c = -a-b+c := by
  revert a b c
  decide

theorem eliminate (c e u v s : K) (hc : c = 0) (he : -c-e = 0)
    (hv : -u-v = 0) (hs : s = -u-v+e) : s = 0 := by
  rw [hc,neg_zero,zero_sub,neg_eq_zero] at he
  rw [hs,hv,he,add_zero]

theorem opposite (a b x : ZMod 25) (h : 5*x = 0) (k : ∃ t, a-b = 5*t) :
    a*x + b*(-x) = 0 := by
  obtain ⟨t,ht⟩ := k
  rw [mul_neg,← sub_eq_add_neg,← sub_mul,ht,mul_comm 5,mul_assoc,h,mul_zero]

theorem tail (j : ℤ) (h : 63 ≤ j) : 175 < 50 + 2*j := by linarith
theorem unpaired (j : ℤ) (h : 13 ≤ j) : 35 < 10 + 2*j := by linarith

end Shtuka.JointPair
#print axioms Shtuka.JointPair.digit
#print axioms Shtuka.JointPair.missed
#print axioms Shtuka.JointPair.xFirst
#print axioms Shtuka.JointPair.xSecond
#print axioms Shtuka.JointPair.eliminate
#print axioms Shtuka.JointPair.opposite
#print axioms Shtuka.JointPair.tail
#print axioms Shtuka.JointPair.unpaired
