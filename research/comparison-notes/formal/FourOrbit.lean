import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FourOrbit

-- A subspace of the relation kernel yields a subspace in the original frame.
theorem transfer (a h d t r n : ℤ) (ha : 0 ≤ a) (hh : 0 ≤ h)
    (hr : d-t ≤ r) (hn : n ≤ 4*(d-t)-d) :
    (4*h-a)*t-(3*h-a)*d ≤ a*r-h*n := by
  nlinarith [mul_le_mul_of_nonneg_left hr ha, mul_le_mul_of_nonneg_left hn hh]

theorem cost (a h m b : ℤ) :
    (4*h-a)*(m-b)-(3*h-a)*(2*m-b) = a*m-h*(2*m+b) := by
  ring

theorem termination (a h : ℤ) (lo : 2*h < a) (hi : a < 3*h) :
    0 < 3*h-a ∧ 3*h-a < h ∧ 2*(3*h-a) < 4*h-a := by
  omega

theorem label (i t : ℕ) :
    (i+2*t+3+3*(t%2))%4 ≠ (i+3*(t%2))%4 := by
  omega

end FourOrbit
#print axioms FourOrbit.transfer
#print axioms FourOrbit.cost
#print axioms FourOrbit.termination
#print axioms FourOrbit.label
