import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Range

namespace OrderWindow

theorem slots (s : Finset ℕ) (d J : ℕ) (j : ℕ → ℕ)
    (h : ∀ p ∈ s, p = 1 + j p * d ∧ 0 < j p ∧ j p ≤ J) :
    s.card ≤ J := by
  have hi : Set.InjOn (fun p => j p - 1) (↑s : Set ℕ) := by
    intro p hp q hq he
    obtain ⟨a,b,_⟩ := h p hp
    obtain ⟨c,e,_⟩ := h q hq
    have eq : j p = j q := by dsimp at he; omega
    rw [a, c, eq]
  have hs : s.image (fun p => j p - 1) ⊆ Finset.range J := by
    intro i hi
    obtain ⟨p,hp,rfl⟩ := Finset.mem_image.mp hi
    obtain ⟨_,a,b⟩ := h p hp
    exact Finset.mem_range.mpr (by omega)
  simpa only [Finset.card_image_iff.mpr hi, Finset.card_range] using Finset.card_le_card hs

theorem discard (s : Finset ℕ) (weight cost : ℕ → ℕ) (T : ℕ) :
    (∑ d ∈ s.filter (fun d => T ≤ cost d), T * weight d) ≤
      ∑ d ∈ s, cost d * weight d := by
  apply le_trans (b := ∑ d ∈ s.filter (fun d => T ≤ cost d), cost d * weight d)
  · exact Finset.sum_le_sum fun d hd =>
      Nat.mul_le_mul_right _ (Finset.mem_filter.mp hd).2
  · exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.filter_subset _ _)
      (fun _ _ _ => Nat.zero_le _)

end OrderWindow
#print axioms OrderWindow.slots
#print axioms OrderWindow.discard
