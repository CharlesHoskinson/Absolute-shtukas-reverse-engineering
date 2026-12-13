import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace PhaseStrip

theorem containsInteger (m l u : ℤ) (hm : 0 < m) :
    (l - 1) / m < u / m ↔ ∃ k : ℤ, l ≤ k*m ∧ k*m ≤ u := by
  constructor
  · intro h
    refine ⟨u / m, ?_, (Int.le_ediv_iff_mul_le hm).mp le_rfl⟩
    have hl := (Int.ediv_lt_iff_lt_mul hm).mp h
    omega
  · rintro ⟨k, hl, hu⟩
    exact lt_of_lt_of_le ((Int.ediv_lt_iff_lt_mul hm).mpr (by omega : l - 1 < k*m))
      ((Int.le_ediv_iff_mul_le hm).mpr hu)

theorem cancelLine {R : Type*} [CommRing R] (a b x y z p q r : R) :
    (y-x)*((r-(a*z+b))-(p-(a*x+b))) -
    (z-x)*((q-(a*y+b))-(p-(a*x+b))) =
    (y-x)*(r-p)-(z-x)*(q-p) := by ring

end PhaseStrip

#print axioms PhaseStrip.containsInteger
#print axioms PhaseStrip.cancelLine
