import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace GridWeights

/-- Larger weight on a prime in the first gap. -/
theorem first (a b e : ℤ) (hb : 0 ≤ b) (order : b ≤ a) (he : 1 ≤ e) :
    (a-b)*(e-1) + max (2*b-a) 0 * max (e-2) 0 ≤ max (a*e-(a+b)) 0 := by
  by_cases small : e ≤ 1
  · have : e = 1 := by omega
    subst e
    simp
  rw [max_eq_left (show 0 ≤ e-2 by omega)]
  apply le_trans _ (le_max_left _ _)
  rcases le_total 0 (2*b-a) with pos | neg
  · rw [max_eq_left pos]
    nlinarith [mul_nonneg (sub_nonneg.mpr order) (show 0 ≤ e-2 by omega)]
  · rw [max_eq_right neg]
    nlinarith [mul_nonneg hb (show 0 ≤ e-2 by omega)]

/-- Smaller weight on a prime in the second gap. -/
theorem second (a b e : ℤ) (order : b ≤ a) :
    max (2*b-a) 0 * max (e-2) 0 ≤ max (b*e-(a+b)) 0 := by
  by_cases small : e ≤ 2
  · rw [max_eq_right (show e-2 ≤ 0 by omega), mul_zero]
    exact le_max_right _ _
  by_cases neg : 2*b-a ≤ 0
  · rw [max_eq_right neg, zero_mul]
    exact le_max_right _ _
  rw [max_eq_left (show 0 ≤ 2*b-a by omega), max_eq_left (show 0 ≤ e-2 by omega)]
  apply le_trans _ (le_max_left _ _)
  nlinarith [mul_nonneg (sub_nonneg.mpr order) (show 0 ≤ e-3 by omega)]

theorem cost (a b : ℤ) : a+b ≤ 3*((a-b)+max (2*b-a) 0) := by
  omega

/-- Cross multiplication for the change of denominator along a grid. -/
theorem transfer (z t i j p q c d : ℤ)
    (base : q*(t*i) = p*z) (other : d*(t*j) = c*z)
    (nz : z ≠ 0) : c*(q*i) = d*(p*j) := by
  apply mul_right_cancel₀ nz
  linear_combination d*j*base - q*i*other
end GridWeights
