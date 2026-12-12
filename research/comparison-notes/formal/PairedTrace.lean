module

public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith

/-! Scalar calculations for the finite filtration and paired reduction.
The prismatic presentations and monic transfer are external inputs. -/
@[expose] public section
namespace Shtuka.PairedTrace

theorem first (b : ℤ) : 5*(5*b-3)-5=25*b-20 := by ring

theorem second (b c e : ℤ) :
    -(5*b-3)+(25*c-10*e+5*b)=25*c-10*e+3 := by ring

theorem third (e : ℤ) : -(2:ℤ)+(5*e-1)=5*e-3 := by ring

theorem determinant (p : ℤ) : p*2*(3*p)=6*p^2 := by ring

theorem minor (b c e : ℤ) :
    (5*b-3)*(5*e-1)-2*(25*c-10*e+5*b)=
      3+5*(5*b*e-3*b+e-10*c) := by ring

theorem minorUnit (b c e : ZMod 5) :
    (5*b-3)*(5*e-1)-2*(25*c-10*e+5*b)=3 := by
  have h : (5 : ZMod 5) = 0 := by decide
  have h' : (25 : ZMod 5) = 0 := by decide
  have h'' : (10 : ZMod 5) = 0 := by decide
  rw [h,h',h'']
  simp only [zero_mul, add_zero, sub_zero]
  decide

theorem edge {R : Type*} [CommRing R] (a b c : R)
    (h : a = -c) (k : b = 0) (l : 0 = c) : a = 0 ∧ b = 0 := by
  rw [← l] at h
  exact ⟨h.trans neg_zero,k⟩

theorem increase (j : ℤ) (h : 3 ≤ j) : j < 5*(j-2) := by linarith

theorem double (x : ZMod 25) : 13*(2*x)=x := by
  have h : (13 : ZMod 25)*2=1 := by decide
  rw [← mul_assoc,h,one_mul]

theorem nil (x : ZMod 25) : 25*x=0 := by
  have h : (25 : ZMod 25)=0 := by decide
  rw [h,zero_mul]

theorem conductor (k j : ℤ) (a : 0 ≤ j) (b : j < k) :
    2*j+1 < 2*k+1 ∧ 2*j+1 ≤ 2*k-1 := by constructor <;> linarith

end Shtuka.PairedTrace
#print axioms Shtuka.PairedTrace.first
#print axioms Shtuka.PairedTrace.second
#print axioms Shtuka.PairedTrace.third
#print axioms Shtuka.PairedTrace.determinant
#print axioms Shtuka.PairedTrace.minor
#print axioms Shtuka.PairedTrace.minorUnit
#print axioms Shtuka.PairedTrace.edge
#print axioms Shtuka.PairedTrace.increase
#print axioms Shtuka.PairedTrace.double
#print axioms Shtuka.PairedTrace.nil
#print axioms Shtuka.PairedTrace.conductor
