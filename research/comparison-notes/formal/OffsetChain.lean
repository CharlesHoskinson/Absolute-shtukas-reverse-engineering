import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Algebra.Order.BigOperators.Group.Finset

namespace OffsetChain

open Polynomial

theorem charge {ι : Type} (chains : Finset ι) (hits : ι → Finset ℚ)
    (P : ι → Polynomial ℚ) (s : ℕ)
    (hn : ∀ i ∈ chains, P i ≠ 0)
    (hd : ∀ i ∈ chains, (P i).natDegree ≤ s)
    (hz : ∀ i ∈ chains, ∀ x ∈ hits i, (P i).eval x = 0) :
    (∑ i ∈ chains, (hits i).card) ≤ chains.card * s := by
  calc
    _ ≤ ∑ _i ∈ chains, s := by
      apply Finset.sum_le_sum
      intro i hi
      have sub : hits i ⊆ (P i).roots.toFinset := by
        intro x hx
        exact Multiset.mem_toFinset.mpr ((mem_roots (hn i hi)).mpr (hz i hi x hx))
      exact (Finset.card_le_card sub).trans
        ((Multiset.toFinset_card_le _).trans ((card_roots' _).trans (hd i hi)))
    _ = _ := by simp

end OffsetChain
#print axioms OffsetChain.charge
