import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith

namespace EdgeBlock

theorem cross {R : Type*} [CommRing R] (q r x y u v a b : R)
    (h : x = r * y + q * a) (g : v = r * u + q * b) :
    q ∣ x * u - v * y := by
  refine ⟨a * u - b * y, ?_⟩
  linear_combination u * h - y * g

theorem spacing (q x y z w : ℤ) (h : q ∣ x*w - z*y)
    (hlt : z*y < x*w) : z*y + q ≤ x*w := by
  have hd := Int.le_of_dvd (show 0 < x*w - z*y by linarith) h
  linarith

end EdgeBlock

#print axioms EdgeBlock.cross
#print axioms EdgeBlock.spacing
