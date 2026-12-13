import Mathlib.Tactic.Ring
import Mathlib.Tactic.Abel

namespace StrictContraction

/-- If m trivializes an order-two local character, twice m is invariant modulo 16. -/
theorem invariant (chi m k r : ℤ) (h : (chi-1)*m = 16*k + 32*r) :
    (chi-1)*(2*m) = 16*(2*k + 4*r) := by
  calc
    _ = 2*((chi-1)*m) := by ring
    _ = _ := by rw [h]; ring

/-- Local evaluation in units of 1/32, including the global cup term. -/
theorem localValue (x m k : ℤ) :
    (2*x)*(m+16*k) = 2*(x*m) + 32*(x*k) := by ring

/-- The tame 17 defect of a central extension using additive coordinates. -/
theorem tame {A : Type*} [AddCommGroup A] (f i fi i17 power left right : A)
    (leftLaw : left = f+i+fi) (rightLaw : right = (17:ℕ) • i+power+f+i17) :
    left - right = fi - i17 - power - (16:ℕ) • i := by
  rw [leftLaw, rightLaw]
  abel

end StrictContraction

#print axioms StrictContraction.invariant
#print axioms StrictContraction.localValue
#print axioms StrictContraction.tame
