import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.NormNum
import Mathlib.Data.Int.ModEq
import Mathlib.Basic.Real.Basic

namespace PellIndex

/-- The coefficient of sqrt(2) in the fifth power gains exactly one factor
of five when the original coefficient is 5d and the real part is a unit. -/
theorem lift (a d : ℤ) (ha : ¬ 5 ∣ a) :
    ∃ c : ℤ, ¬ 5 ∣ c ∧
      5*a^4*(5*d) + 20*a^2*(5*d)^3 + 4*(5*d)^5 = 25*d*c := by
  refine ⟨a^4 + 5*(20*a^2*d^2+100*d^4), ?_, by ring⟩
  intro h
  obtain ⟨k,hk⟩ := h
  have hd : 5 ∣ a^4 := ⟨k-(20*a^2*d^2+100*d^4), by linarith⟩
  have hmod := Int.emod_nonneg a (by decide : (5:ℤ) ≠ 0)
  have hlt := Int.emod_lt_of_pos a (by decide : (0:ℤ)<5)
  have hm : (a%5)^4 % 5 = a^4 % 5 := Int.ModEq.pow 4 (show a%5 ≡ a [ZMOD 5] from Int.emod_emod _ _)
  rw [Int.dvd_iff_emod_eq_zero, ← hm] at hd
  rw [Int.dvd_iff_emod_eq_zero] at ha
  interval_cases a % 5 <;> simp_all

/-- Squaring preserves the norm equation and takes an even coefficient
of valuation one to one of valuation two for odd real part. -/
theorem double (h r : ℤ) :
    (h^2+2*r^2)^2 - 2*(2*h*r)^2 = (h^2-2*r^2)^2 := by ring

theorem parity (h r a b : ℤ) (hh : h = 2*a+1) (hr : r = 4*b+2) :
    2*h*r = 8*(2*a*b+a+b)+4 := by
  rw [hh, hr]
  ring

/-- Rounding two real coefficients to the prescribed parity coset. -/
theorem error (x y c d T : ℝ) (hc : c^2 ≤ 1) (hd : d^2 ≤ 1)
    (hx : x^2 ≤ 2*T) (hy : y^2 ≤ 10*T) :
    (x*c+y*d)^2 ≤ 24*T := by
  have t0 : 0 ≤ T := by linarith [sq_nonneg x]
  have h1 := mul_le_mul hx hc (sq_nonneg c) (show 0 ≤ 2*T by linarith)
  have h2 := mul_le_mul hy hd (sq_nonneg d) (show 0 ≤ 10*T by linarith)
  nlinarith [sq_nonneg (x*c-y*d)]

end PellIndex
