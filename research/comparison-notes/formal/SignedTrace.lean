module

public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum

/-! Finite scalar identities for the fourth moment. The Kummer, monic and period
hypotheses remain external. -/
@[expose] public section
namespace Shtuka.SignedTrace

theorem rowShift (M a t : ℤ) :
    (2*(a+2*M*t))^4 - (2*a)^4 =
    M*(64*t*(a+M*t)*((a+2*M*t)^2+a^2)) := by ring

theorem signProduct (x : ℤ) : (1-x)*(1+x)=1-x^2 := by ring

theorem markSum {R : Type*} [CommRing R] (p m z ev half cyc : R)
    (odd : 16*(p+m)=ev-half) (even : 16*(z+ev)=half)
    (constant : 16*cyc = 0) :
    16*(p+m+z+cyc) = -15*ev := by
  linear_combination odd + even + constant

theorem signed {R : Type*} [CommRing R] (p m z ev half c c' : R)
    (odd : 16*(p+m)=ev-half) (even : 16*(z+ev)=half)
    (constant : 16*c' = -15*c) :
    16*(2*(p+m+z)+c') = -15*(2*ev+c) := by
  linear_combination 2*odd + 2*even + constant

theorem residue (a b c x y z : ℤ) (sum : a+b=c) :
    b*(y-z)-a*(z-x) = a*x+b*y-c*z := by
  rw [← sum]; ring

theorem inverseDiag : (4 : ℚ)/5 - 124/5 = -24 := by norm_num
theorem beta : (4 : ℚ)/5 + 2*(124/5) = 252/5 := by norm_num

theorem rank {K : Type*} [Field K] (s t m n a b : K) (hs : s ≠ 0)
    (ht : t ≠ 0) (hm : m ≠ 0) (h : a*s+b*n=0) (g : b*t*m=0) :
    a = 0 ∧ b = 0 := by
  have hb := (mul_eq_zero.mp ((mul_eq_zero.mp g).resolve_right hm)).resolve_right ht
  rw [hb,zero_mul,add_zero] at h
  exact ⟨(mul_eq_zero.mp h).resolve_right hs,hb⟩

theorem clear25 : (252 : ZMod 25)*(-15)=5*(-3)*252 ∧
    (-120 : ZMod 25)=5*(-24) := by decide
theorem residueFive : (252 : ZMod 5)*(-3) ≠ 0 ∧
    (-24 : ZMod 5)*(96-119) ≠ 0 ∧
    ((13 : ZMod 5)^6 - 1) ≠ 0 := by decide

end Shtuka.SignedTrace
#print axioms Shtuka.SignedTrace.rowShift
#print axioms Shtuka.SignedTrace.signProduct
#print axioms Shtuka.SignedTrace.markSum
#print axioms Shtuka.SignedTrace.signed
#print axioms Shtuka.SignedTrace.residue
#print axioms Shtuka.SignedTrace.inverseDiag
#print axioms Shtuka.SignedTrace.beta
#print axioms Shtuka.SignedTrace.rank
#print axioms Shtuka.SignedTrace.clear25
#print axioms Shtuka.SignedTrace.residueFive
