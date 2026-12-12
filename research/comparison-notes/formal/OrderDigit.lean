module
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith

/-! Algebraic parts of the first surviving unit digit. -/
@[expose] public section
namespace Shtuka.OrderDigit

theorem removeRadical (s r : ℤ) :
    (1+s-r)^5 - (1-5*r) - ((1+s)^5-6) + (r^5-5) =
    -5*r*s*(4+6*s+4*s^2+s^3)+10*r^2*(1+s)^3-10*r^3*(1+s)^2+5*r^4*(1+s) := by
  ring

theorem removeRadicalRing {R : Type*} [CommRing R] (s r : R)
    (hr : r^5 = 5) (hs : (1+s)^5 = 6) :
    (1+s-r)^5 - (1-5*r) =
    5*r*(-s*(4+6*s+4*s^2+s^3)+2*r*(1+s)^3-2*r^2*(1+s)^2+r^3*(1+s)) := by
  calc
    _ = (1+s-r)^5 - (1-5*r) - ((1+s)^5-6) + (r^5-5) := by rw [hr, hs]; ring
    _ = _ := by ring

theorem oneDigit (x a : ℤ) :
    (a+x)^5 - a^5 - 5*a^4*x - x^5 = 5*x^2*(2*a^3+2*a^2*x+a*x^2) := by ring

theorem doubled (x : ZMod 5) : 3*(2*x)=x := by
  rw [← mul_assoc, show (3:ZMod 5)*2=1 by decide, one_mul]

theorem translation (a b : ZMod 5) (h : a+b=b) : a=0 := by
  exact add_right_cancel (h.trans (zero_add b).symm)

theorem separate (a b : ZMod 5) (h : a=3*a) (k : 2*b=3*b) : a=0 ∧ b=0 := by
  revert a b
  decide

theorem powerDepth (d h s : ℤ) (hd : 1 ≤ d) (hh : 2 ≤ h) (hs : 1 ≤ s) :
    d + 2 ≤ d*h+s := by
  nlinarith

theorem mixedDepth (d : ℤ) (hd : 1 ≤ d) : 4*(2*d+1)>4*(d+1)+1 := by
  linarith

end Shtuka.OrderDigit
#print axioms Shtuka.OrderDigit.removeRadical
#print axioms Shtuka.OrderDigit.removeRadicalRing
#print axioms Shtuka.OrderDigit.oneDigit
#print axioms Shtuka.OrderDigit.doubled
#print axioms Shtuka.OrderDigit.translation
#print axioms Shtuka.OrderDigit.separate
#print axioms Shtuka.OrderDigit.powerDepth
#print axioms Shtuka.OrderDigit.mixedDepth
