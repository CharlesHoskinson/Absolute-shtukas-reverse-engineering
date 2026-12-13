import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Algebra.Order.Ring.Basic

namespace CubicGap

theorem repeated {K : Type*} [CommRing K] (b x : K)
    (hz : x ^ 3 - (x - 1) ^ 2 * (x - b) = 0)
    (hd : 2 * (b + 2) * x - (2 * b + 1) = 0) :
    4 * b = 1 := by
  linear_combination 4 * (b + 2) * hz - (2 * (b + 2) * x - (2 * b + 1)) * hd

theorem necessary {K : Type*} [CommRing K] [LinearOrder K] [IsStrictOrderedRing K]
    (g h t p w y : K) (hg : 0 < g) (hgt : g < t) (hth : t < h) (hh : h < 1)
    (hp : p = g + w) (hw : h = p + w) (hy : y = w ^ 2) :
    0 < y ∧ y < p ^ 2 ∧ y < (1 - p) ^ 2 ∧ (p - t) ^ 2 < y := by
  have hpos : 0 < w := by linarith
  rw [hy]
  refine ⟨pow_pos hpos 2, ?_, ?_, ?_⟩
  · nlinarith [mul_pos (show 0 < p - w by linarith) (show 0 < p + w by linarith)]
  · nlinarith [mul_pos (show 0 < 1 - p - w by linarith) (show 0 < 1 - p + w by linarith)]
  · nlinarith [mul_pos (show 0 < w - (p - t) by linarith) (show 0 < w + (p - t) by linarith)]

end CubicGap

#print axioms CubicGap.repeated
#print axioms CubicGap.necessary
