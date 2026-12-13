import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Range
import Mathlib.Tactic.Linarith

namespace OffsetSlice

theorem slice (c loss : ℕ → ℕ) (n : ℕ)
    (h : ∀ i < n, c i ≤ c (i+1) + loss i) :
    c 0 ≤ c n + ∑ i ∈ Finset.range n, loss i := by
  induction n with
  | zero => simp
  | succ n ih =>
    have ht := ih fun i hi => h i (by omega)
    have hn := h n (by omega)
    rw [Finset.sum_range_succ]
    omega

theorem escape {ι : Type} (s : Finset ι) (inside missed : ι → ℕ)
    (bad total : ℕ)
    (h : ∀ i ∈ s, inside i * bad ≤ missed i * total) :
    (∑ i ∈ s, inside i) * bad ≤ (∑ i ∈ s, missed i) * total := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    have ht := ih (fun j hj => h j (Finset.mem_insert_of_mem hj))
    have hu := h i (Finset.mem_insert_self i s)
    rw [Finset.sum_insert hi, Finset.sum_insert hi, Nat.add_mul, Nat.add_mul]
    exact Nat.add_le_add hu ht

end OffsetSlice
#print axioms OffsetSlice.slice
#print axioms OffsetSlice.escape
