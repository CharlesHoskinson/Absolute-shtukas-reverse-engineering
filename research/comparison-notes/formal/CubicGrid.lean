import Mathlib.Algebra.Ring.Divisibility.Basic
import Mathlib.Tactic.Ring

namespace CubicGrid

theorem pullback (b c v : ℤ) :
    (3*b-c)*(4*b-c)*v - c*(3*b-c)^2 =
    (3*b-c)*(4*b-c)*(v-c-b) + 4*b^2*(3*b-c) := by ring

theorem congruence (b c v n : ℤ) (h : n ∣ 4*b^2) :
    n ∣ (3*b-c)*(4*b-c)*v - c*(3*b-c)^2 ↔
    n ∣ (3*b-c)*(4*b-c)*(v-c-b) := by
  rw [pullback]
  exact dvd_add_left (dvd_mul_of_dvd_left h _)

theorem cancel (n e w r t : ℤ) (h : r*e+t*n = 1) :
    n ∣ e*w ↔ n ∣ w := by
  constructor
  · intro hw
    have he : w = r*(e*w) + n*(t*w) := by
      calc
        w = (r*e+t*n)*w := by rw [h, one_mul]
        _ = _ := by ring
    rw [he]
    exact dvd_add (dvd_mul_of_dvd_right hw _) (dvd_mul_right _ _)
  · intro hw
    exact dvd_mul_of_dvd_right hw _

theorem depthGap (d x y i j : ℤ) (hd : 0 < d)
    (h : x-y = d*(2*i+1) - 2*d*(2*j+1)) :
    d ≤ x-y ∨ d ≤ y-x := by
  have e : x-y = d*(2*(i-2*j-1)+1) := by rw [h]; ring
  by_cases hpos : 0 ≤ i-2*j-1
  · left
    rw [e]
    simpa only [mul_one] using Int.mul_le_mul_of_nonneg_left (show 1 ≤ 2*(i-2*j-1)+1 by omega) hd.le
  · right
    rw [show y-x = -(x-y) by ring, e, ← mul_neg]
    simpa only [mul_one] using Int.mul_le_mul_of_nonneg_left (show 1 ≤ -(2*(i-2*j-1)+1) by omega) hd.le

end CubicGrid
