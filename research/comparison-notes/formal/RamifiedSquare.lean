import Mathlib.Tactic.Linarith

namespace RamifiedSquare

def second (r c capacity extra : ℤ) :=
  min (2*r) (min (r+c) capacity) + min (r-min r capacity) extra

theorem weighted (p r c capacity extra x y : ℤ)
    (hp : 2 ≤ p) (hr : 0 ≤ r) (hc : 0 ≤ c) (ht : 0 ≤ extra)
    (hx : x ≤ min r capacity) (hd : y ≤ 2*r) (hs : y ≤ r+c)
    (hk : y ≤ capacity + min (r-x) extra) :
    (p-1)*x+y ≤ (p-1)*min r capacity + second r c capacity extra := by
  have h := mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr hx)
  have h₁ := min_le_left (r-x) extra
  have h₂ := min_le_right (r-x) extra
  unfold second
  rcases le_total r capacity with hrc | hrc
  · rw [min_eq_left hrc, sub_self, min_eq_left ht]
    rw [min_def (2*r), min_def (r+c)]
    rw [min_eq_left hrc] at hx h
    split_ifs <;> linarith
  · rw [min_eq_right hrc, min_eq_right (show capacity ≤ r+c by linarith),
      min_eq_right (show capacity ≤ 2*r by linarith)]
    rw [min_eq_right hrc] at hx h
    rw [min_def (r-capacity)]
    split <;> linarith

end RamifiedSquare
#print axioms RamifiedSquare.weighted
