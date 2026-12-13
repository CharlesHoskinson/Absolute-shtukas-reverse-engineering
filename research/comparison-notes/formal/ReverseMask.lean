import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

namespace ReverseMask

theorem transfer {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (hits lost : ι → ℕ) (actual : ι → κ → ℕ) (cap : ℕ)
    (hm : ∀ i ∈ s, hits i ≤ (∑ j ∈ t, actual i j) + lost i)
    (hc : ∀ j ∈ t, (∑ i ∈ s, actual i j) ≤ cap) :
    (∑ i ∈ s, hits i) ≤ (∑ _j ∈ t, cap) + ∑ i ∈ s, lost i := by
  apply le_trans (Finset.sum_le_sum hm)
  rw [Finset.sum_add_distrib, Finset.sum_comm]
  exact Nat.add_le_add_right (Finset.sum_le_sum hc) _

theorem reset (p q : ℚ) (hp : 0 ≤ p) (hq : q ≤ 5/8)
    (h : p * (1-q) ≤ 3/16) : p ≤ 1/2 := by
  nlinarith

end ReverseMask
#print axioms ReverseMask.transfer
#print axioms ReverseMask.reset
