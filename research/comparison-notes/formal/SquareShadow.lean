import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace SquareShadow

/-- The effective modulus of the short gap divides the numerator deficit. -/
theorem deficit (h l u d a b i j x y : ℤ)
    (hl : l = d*i) (hu : u = d*j)
    (bez : x*(h*(h-l)) + y*d = 1)
    (eq : b*(h-u)^2 = a*(h*(h-l))) : d ∣ b-a := by
  refine ⟨x*b*(j*(2*h-u)-h*i)+y*(b-a), ?_⟩
  linear_combination -(b-a)*bez + x*eq + x*b*(2*h-u)*hu - x*b*h*hl

/-- A lower bound for every denominator, hence for the reduced one. -/
theorem budget (h l u d a b : ℤ)
    (hl : 0 < l) (lu : l < u) (uh : u < h) (hb : 0 < b)
    (dvd : d ∣ b-a) (eq : b*(h-u)^2 = a*(h*(h-l))) :
    d*(h-l) < 2*b*u := by
  have up := lt_trans hl lu
  have hp := lt_trans up uh
  have rp := sub_pos.mpr (lt_trans lu uh)
  have prod := mul_pos hp rp
  have step : (b-a)*(h*(h-l)) = b*(h*(u-l)+u*(h-u)) := by
    linear_combination eq
  have pos : 0 < b-a := by
    by_contra! bad
    have := mul_nonpos_of_nonpos_of_nonneg bad prod.le
    rw [step] at this
    exact (not_lt_of_ge this) (mul_pos hb (add_pos (mul_pos hp (sub_pos.mpr lu))
      (mul_pos up (sub_pos.mpr uh))))
  have le := mul_le_mul_of_nonneg_right (Int.le_of_dvd pos dvd) prod.le
  rw [step] at le
  apply lt_of_mul_lt_mul_left _ hp.le
  nlinarith only [le, mul_pos hb (add_pos (mul_pos hp hl) (mul_pos up up))]

end SquareShadow
