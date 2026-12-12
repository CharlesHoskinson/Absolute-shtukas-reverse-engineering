module

public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum
public import Mathlib.Data.ZMod.Basic

/-! Arithmetic of the valuation thresholds and the scalar separator.
This file assumes no statement about the syntomic comparison. -/
@[expose] public section
namespace Shtuka.TraceSeparation

theorem fifthStep (u : ℚ) (h : u ≤ 1/4) : 5*u ≤ 1+u := by linarith

theorem contact (s m : ℚ) (hm : 1 ≤ m)
    (cases : s=0 ∧ m=1 ∨ s=1 ∧ m=5 ∨ 2 ≤ s) :
    9/4 ≤ s+1+5/(4*m) := by
  rcases cases with ⟨rfl,rfl⟩ | ⟨rfl,rfl⟩ | hh
  · norm_num
  · norm_num
  · have h : 0 < 5/(4*m) := by positivity
    linarith

theorem tame (a b : ℤ) :
    (a - 3*b + 2) - ((a - b) - 2*(b-1)) = 0 := by ring

theorem separator (x : ZMod 25) (h : (13^2-3*13+2)*x=0) : x=0 := by
  have hu : (18 : ZMod 25)*(13^2-3*13+2)=1 := by decide
  calc
    x = (18*(13^2-3*13+2))*x := by rw [hu, one_mul]
    _ = 0 := by rw [mul_assoc,h,mul_zero]

theorem inverse : (2 : ZMod 25)*13 = 1 := by decide

theorem higherContact (d k : ℤ) (hd : 2 ≤ d) (hk : 2 ≤ k) :
    d+1 ≤ d*k := by nlinarith

theorem logError (d k v : ℤ) (hd : 2 ≤ d) (hk : 2 ≤ k)
    (hv : 4*v ≤ k-1) : 5 < 4*(d*k-v-(d-1)) := by
  nlinarith

theorem digit (e gap : ℤ) (h : 4*gap ≤ e) :
    5*e-4*gap ≥ 4*e := by linarith

theorem branchStep (m : ℤ) (h : 25 ≤ m) :
    5*(5*(m-1)-4)-4*41 = 25*m-209 ∧ 25*m-209 > 66 := by
  constructor <;> linarith

theorem fields : (5*26-4*16 : ℤ)=66 ∧ (5*66-4*21 : ℤ)=246 ∧
    (5*121-4*16 : ℤ)=541 ∧ (5*541-4*416 : ℤ)=1041 ∧
    (5*3041-4*416 : ℤ)=13541 := by norm_num

end Shtuka.TraceSeparation
#print axioms Shtuka.TraceSeparation.fifthStep
#print axioms Shtuka.TraceSeparation.contact
#print axioms Shtuka.TraceSeparation.tame
#print axioms Shtuka.TraceSeparation.separator
#print axioms Shtuka.TraceSeparation.inverse
#print axioms Shtuka.TraceSeparation.higherContact
#print axioms Shtuka.TraceSeparation.logError
#print axioms Shtuka.TraceSeparation.digit
#print axioms Shtuka.TraceSeparation.branchStep
#print axioms Shtuka.TraceSeparation.fields
