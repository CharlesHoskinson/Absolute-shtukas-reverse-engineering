module
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Data.ZMod.Basic

/-! Scalar steps for the plane height and signed trace calculations. -/
@[expose] public section
namespace Shtuka.PlaneSign

theorem cubic (k n : ℤ) (hk : k ≤ 9) (h : 10 ≤ k+n) : 1 ≤ n := by linarith
theorem positiveSquare (m : ℤ) (hm : 2 ≤ m) :
    0 < (4*m+1)^2-12*m^2 := by nlinarith
theorem loss (m p : ℤ) (hm : 2 ≤ m) (hp : 0 < p) : 3*p < 2*m*p := by nlinarith
theorem height (w g c e d : ℚ) (hw : w ≤ c+3*g+e) (hc : -d ≤ -c) :
    w ≤ 3*g+(e+d) := by linarith
theorem chain (b : ℚ) (hb : b < 1/2) :
    b < (b+2)/5 ∧ (b+2)/5 < 1/2 := by constructor <;> linarith
theorem tame (a : ZMod 5) (h : 2*a = 4*a) : a = 0 := by
  revert h a
  decide
theorem trace (d : ZMod 25) : 5*(5-d)^2 = 5*d^2 := by
  revert d
  decide
end Shtuka.PlaneSign
#print axioms Shtuka.PlaneSign.cubic
#print axioms Shtuka.PlaneSign.positiveSquare
#print axioms Shtuka.PlaneSign.loss
#print axioms Shtuka.PlaneSign.height
#print axioms Shtuka.PlaneSign.chain
#print axioms Shtuka.PlaneSign.tame
#print axioms Shtuka.PlaneSign.trace
