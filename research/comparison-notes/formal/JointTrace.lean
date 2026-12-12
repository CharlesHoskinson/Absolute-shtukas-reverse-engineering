module
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith

/-! Local coefficient constraints in the joint trace test at 25. -/
@[expose] public section
namespace Shtuka.JointTrace

abbrev K := ZMod 5

def pair (a b : K) : K := -a-b
def extra (a b c : K) : K := -a-b+c

theorem tShift (a b : K) :
    pair (31*a) (6*b) = pair a b := by
  revert a b
  decide

theorem xShift (a b c : K) :
    extra (26*a) (1*b) (1*c) = extra a b c := by
  revert a b c
  decide

theorem derivativeZero (a b c : K) : 30*a + 5*b + 25*c = 0 := by
  rw [show (30:K)=0 by decide, show (5:K)=0 by decide, show (25:K)=0 by decide]
  simp

theorem obstruction (a b c d e r s : K)
    (r25 : r = pair (pair a b) (extra c d e))
    (mixed : pair (pair (31*a) (6*b)) (extra (26*c) (1*d) (1*e)) = 0)
    (last : pair r s = 0) : r = 0 ∧ s = 0 := by
  rw [tShift,xShift] at mixed
  have hr := r25.trans mixed
  rw [hr] at last
  simp [pair] at last
  exact ⟨hr,last⟩

theorem combine {R : Type*} [CommRing R] (p d a b c y : R) (k : R)
    (h : d*b = 5*k*c+a) :
    d*y*(a+p*k*c) = d^2*y*b+d*y*(p-5)*k*c := by
  calc
    _ = d*y*(d*b+(p-5)*k*c) := by rw [h]; ring
    _ = _ := by ring

theorem smallPair (k : ℤ) (hk : 2 ≤ k) : 35 < 20*k := by linarith
theorem bigIndex (l : ℤ) (hl : 32 ≤ l) : 175 < 50+4*l := by linarith
theorem middleIndex (l : ℤ) (hl : 7 ≤ l) : 35 < 10+4*l := by linarith
theorem five (m : ℤ) (hm : 5 ≤ m) : 124 < 25*m := by linarith
theorem two (m : ℤ) (hm : 2 ≤ m) : 30 < 25*m := by linarith

theorem coefficientLoss (x : ZMod 25) : (25:ZMod 25)*x = 0 := by
  rw [show (25:ZMod 25)=0 by decide,zero_mul]

theorem finiteCost (b n : ℤ) (hb : 0 ≤ b) (hn : 1 ≤ n) :
    b ≤ n*b := by nlinarith

end Shtuka.JointTrace
#print axioms Shtuka.JointTrace.tShift
#print axioms Shtuka.JointTrace.xShift
#print axioms Shtuka.JointTrace.derivativeZero
#print axioms Shtuka.JointTrace.obstruction
#print axioms Shtuka.JointTrace.combine
#print axioms Shtuka.JointTrace.smallPair
#print axioms Shtuka.JointTrace.bigIndex
#print axioms Shtuka.JointTrace.middleIndex
#print axioms Shtuka.JointTrace.five
#print axioms Shtuka.JointTrace.two
#print axioms Shtuka.JointTrace.coefficientLoss
#print axioms Shtuka.JointTrace.finiteCost
