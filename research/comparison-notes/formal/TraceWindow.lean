module
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith

/-! Weight inequalities use tenths of ord(5). No syntomic comparison is assumed in this file. -/
@[expose] public section
namespace Shtuka.TraceWindow

theorem tail (m : ℤ) (h : 4 ≤ m) : m < 5*(m-3) := by linarith

theorem cut (w : ℤ) (h : 35 < w) :
    w < 5*(w-20) ∧ w < 10+5*(w-30) := by constructor <;> linarith

theorem rationalCut (w e : ℤ) (he : 0 < e) (h : 7*e < 2*w) :
    w < 5*(w-2*e) ∧ w < e+5*(w-3*e) := by constructor <;> linarith

theorem first (v : ℤ) (h : 3 ≤ v) : 35 < 10*v+10 := by linarith

theorem short (v l : ℤ) (hv : 2 ≤ v) (hl : 2 ≤ l) :
    35 < 10*v*l := by nlinarith

theorem sixth (v : ℤ) (h : 3 ≤ v) : 35 < 12*v+10 := by linarith

theorem long (v l : ℤ) (hv : 2 ≤ v) (hl : 7 ≤ l) :
    35 < 2*v*l+10 := by nlinarith

theorem multiple (v l : ℤ) (hv : 2 ≤ v) (hl : 10 ≤ l) :
    35 < 2*v*l := by nlinarith

theorem geom {R : Type*} [CommRing R] (x : R) :
    1+(1+x)+(1+x)^2+(1+x)^3+(1+x)^4 =
      5+10*x+10*x^2+5*x^3+x^4 := by ring

theorem linear {R : Type*} [CommRing R] (x y : R) :
    (x+y)^5-x^5-y^5=5*y*(x^4+2*x^3*y+2*x^2*y^2+x*y^3) := by ring

theorem factor {R : Type*} [CommRing R] (d b c u : R) (h : u^2=0) :
    (d+u*c)^2*b = d^2*b+2*u*c*d*b := by
  calc
    _ = d^2*b+2*u*c*d*b+u^2*c^2*b := by ring
    _ = _ := by rw [h]; ring

theorem coefficient (x : ZMod 25) (h : 5*x=0) : ∃ y : ZMod 25, x=5*y := by
  revert x
  decide

end Shtuka.TraceWindow
#print axioms Shtuka.TraceWindow.tail
#print axioms Shtuka.TraceWindow.cut
#print axioms Shtuka.TraceWindow.rationalCut
#print axioms Shtuka.TraceWindow.first
#print axioms Shtuka.TraceWindow.short
#print axioms Shtuka.TraceWindow.sixth
#print axioms Shtuka.TraceWindow.long
#print axioms Shtuka.TraceWindow.multiple
#print axioms Shtuka.TraceWindow.geom
#print axioms Shtuka.TraceWindow.linear
#print axioms Shtuka.TraceWindow.factor
#print axioms Shtuka.TraceWindow.coefficient
