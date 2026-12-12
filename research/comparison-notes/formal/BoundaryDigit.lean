module

public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Conditional arithmetic identities for the finite test at five. -/
@[expose] public section
namespace Shtuka.BoundaryDigit

theorem depth (d : ℤ) :
    4*d + 5*(4-(d-1)) = 25-d := by ring

theorem shallow (d : ℤ) (lo : 2 ≤ d) (hi : d ≤ 4) :
    20 < 25-d ∧ 25-d < 25 := by constructor <;> linarith

variable {R : Type} [CommRing R]

theorem binomial_remainder (y : R) :
    (1+y)^5 - (1+5*y)*(1+y^5) = 5*y^2*(2+2*y+y^2-y^4) := by ring

theorem eliminate (d x s : R) :
    d*(s^2) - x = 0 ↔ x = d*s^2 := by
  rw [sub_eq_zero, eq_comm]

theorem isolate (a b c : R) :
    5*21*(12*(2*a-b-c)) - 10*252*(a+b+c) = -36*5*21*(b+c) := by ring

theorem index (a t : ℤ) (global : 0 ≤ a) (representative : a ≤ 0)
    (localLoss : 1 ≤ t) : a = 0 ∧ 1 ≤ a+t := by constructor <;> linarith

end Shtuka.BoundaryDigit
#print axioms Shtuka.BoundaryDigit.depth
#print axioms Shtuka.BoundaryDigit.shallow
#print axioms Shtuka.BoundaryDigit.binomial_remainder
#print axioms Shtuka.BoundaryDigit.eliminate
#print axioms Shtuka.BoundaryDigit.isolate
#print axioms Shtuka.BoundaryDigit.index
