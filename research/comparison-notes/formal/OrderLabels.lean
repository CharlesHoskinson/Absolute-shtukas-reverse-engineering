import Mathlib.Combinatorics.Pigeonhole
import Mathlib.Tactic.Linarith

namespace OrderLabels

def labels (N R p : ℕ) (f : Fin N × Fin R → Fin p) (y : Fin p) :=
  (Finset.univ.filter fun x => f x = y).image Prod.fst

theorem collision (N R p d : ℕ) (f : Fin N × Fin R → Fin p)
    (hinj : ∀ i, Function.Injective fun j => f (i,j))
    (h : p * (d-1) < N * R) :
    ∃ y, d ≤ (labels N R p f y).card := by
  obtain ⟨y,hy⟩ := Fintype.exists_lt_card_fiber_of_mul_lt_card f
    (n := d-1) (by simpa only [Fintype.card_fin, Fintype.card_prod] using h)
  refine ⟨y, ?_⟩
  unfold labels
  rw [Finset.card_image_iff.mpr]
  · omega
  · rintro ⟨i,j⟩ hx ⟨i',j'⟩ hx' hij
    change i = i' at hij
    subst i'
    have he := (Finset.mem_filter.mp hx).2.trans (Finset.mem_filter.mp hx').2.symm
    exact Prod.ext rfl (hinj i he)

theorem stride (n s i j N : ℕ) (hs : N*s ≤ n) (hij : i < j) (hj : j < N) :
    s ≤ j*s-i*s ∧ s ≤ n-(j*s-i*s) := by
  have h₁ := Nat.mul_le_mul_right s hij
  have h₂ := Nat.mul_le_mul_right s hj
  change (i+1)*s ≤ j*s at h₁
  change (j+1)*s ≤ N*s at h₂
  rw [Nat.add_mul, one_mul] at h₁ h₂
  omega

end OrderLabels
#print axioms OrderLabels.collision
#print axioms OrderLabels.stride
