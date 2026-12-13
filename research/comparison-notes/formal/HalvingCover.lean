import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Abel

namespace HalvingCover

theorem image {K : Type*} [CommRing K] (a b v w : K)
    (h : w ^ 2 = v * (v ^ 3 - a) * (v ^ 3 - b)) :
    (v * w) ^ 2 = v ^ 3 * (v ^ 3 - a) * (v ^ 3 - b) := by
  linear_combination v ^ 2 * h

theorem lift {K : Type*} [Field K] (a b x y v : K) (hv : v ≠ 0)
    (hr : v ^ 3 = x) (h : y ^ 2 = x * (x - a) * (x - b)) :
    (y / v) ^ 2 = v * (v ^ 3 - a) * (v ^ 3 - b) := by
  rw [div_pow, div_eq_iff (pow_ne_zero 2 hv), h, ← hr]
  ring

theorem descent {G A : Type*} [AddCommGroup A] (act : G → A →+ A)
    (x y p q : A) (hp : x + x = p) (hq : y + y = q)
    (hc : ∀ g, act g x - x = act g y - y) :
    ∃ z, (∀ g, act g z = z) ∧ p - q = z + z := by
  refine ⟨x - y, ?_, ?_⟩
  · intro g
    rw [map_sub]
    rw [show act g x = (act g y - y) + x from sub_eq_iff_eq_add.mp (hc g)]
    abel
  · rw [← hp, ← hq]
    abel

end HalvingCover

#print axioms HalvingCover.image
#print axioms HalvingCover.lift
#print axioms HalvingCover.descent
