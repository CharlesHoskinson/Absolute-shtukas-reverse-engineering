import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

namespace OrderMass

/-- The omitted orders cost at most their cardinality times the largest weight. -/
theorem surviving {I : Type} [DecidableEq I] (s bad : Finset I)
    (w mass : I → ℝ) (cap target : ℝ) (sub : bad ⊆ s)
    (thin : ∀ i ∈ bad, w i ≤ cap)
    (total : target ≤ ∑ i ∈ s, w i)
    (keep : ∀ i ∈ s \ bad, w i ≤ 2 * mass i) :
    target ≤ (bad.card : ℝ) * cap + 2 * ∑ i ∈ s \ bad, mass i := by
  have cut : ∑ i ∈ bad, w i ≤ (bad.card : ℝ) * cap := by
    simpa only [nsmul_eq_mul] using bad.sum_le_card_nsmul w cap thin
  have rest : ∑ i ∈ s \ bad, w i ≤ 2 * ∑ i ∈ s \ bad, mass i := by
    rw [Finset.mul_sum]
    exact Finset.sum_le_sum keep
  have eq := Finset.sum_sdiff sub (f := w)
  linarith

end OrderMass
