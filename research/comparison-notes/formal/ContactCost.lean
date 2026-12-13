import Mathlib.Tactic.Linarith

namespace ContactCost

theorem necessary (s a b e : ℤ) (ha : e < a) (hs : s ≤ -a)
    (h : -e ≤ s + max 0 b) : a - e ≤ b := by
  rcases le_total 0 b with hb | hb
  · rw [max_eq_right hb] at h
    linarith
  · rw [max_eq_left hb] at h
    linarith

theorem sufficient (a b e : ℤ) (ha : e < a)
    (h : a - e ≤ b) : 0 < b ∧ -e ≤ -a + max 0 b := by
  have hb : 0 < b := by linarith
  rw [max_eq_right hb.le]
  exact ⟨hb, by linarith⟩

end ContactCost

#print axioms ContactCost.necessary
#print axioms ContactCost.sufficient
