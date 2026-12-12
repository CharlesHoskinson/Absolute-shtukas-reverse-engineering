module

public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum

/-! Scalar checks for the two Kummer depths and the contact-one norm.
The local-field and syntomic hypotheses are external. -/
@[expose] public section
namespace Shtuka.TraceDepth

theorem fifth (x : ℤ) :
    (1+x)^5-1-x^5 = 5*x*(1+2*x+2*x^2+x^3) := by ring

theorem shifted (x : ℤ) :
    (1+x)*(1-x-2*x^2-2*x^3-x^4)-1 = -x^2*(3+4*x+3*x^2+x^3) := by ring

theorem race (e m b : ℤ) :
    (5*m+4*b) - (5*e+m) = 4*b - (5*e-4*m) := by ring

theorem low (e m b c : ℤ) (h : 4*c = 5*e-4*m) (l : b < c) :
    5*m+4*b < 5*e+m ∧ 25*e-4*(5*m+4*b) = 4*(5*c-4*b) := by
  constructor <;> linarith

theorem high (e m b c : ℤ) (h : 4*c = 5*e-4*m) (l : c < b) :
    5*e+m < 5*m+4*b ∧ 25*e-4*(5*e+m) = 4*c := by
  constructor <;> linarith

theorem normStep (m a : ℤ) (h : 4*a = 5*m-1) :
    4*(5*m+a) = 5*(5*m)-1 := by linarith

theorem endpoint (m : ℤ) (h : 25 ≤ m) : 6 < 25 ∧ 6 < 5*m-4 := by
  constructor <;> linarith

theorem thresholds :
    (5*2-4 : ℤ) = 6 ∧ (5*6-4 : ℤ) = 26 ∧
    (5*26-4*16 : ℤ) = 66 ∧ (5*66-4*21 : ℤ) = 246 ∧
    (125 : ℤ) < 246 := by norm_num

end Shtuka.TraceDepth
#print axioms Shtuka.TraceDepth.fifth
#print axioms Shtuka.TraceDepth.shifted
#print axioms Shtuka.TraceDepth.race
#print axioms Shtuka.TraceDepth.low
#print axioms Shtuka.TraceDepth.high
#print axioms Shtuka.TraceDepth.normStep
#print axioms Shtuka.TraceDepth.endpoint
#print axioms Shtuka.TraceDepth.thresholds
