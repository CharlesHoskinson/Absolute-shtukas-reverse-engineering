import OrderLabels
import Formula

namespace OrderLabels

Theorem read_collision. ⟬∀ N R p d : ℕ, ∀ f : Fin N × Fin R → Fin p,
    (∀ i, Function.Injective fun j => f (i,j)) →
    p * (d-1) < N * R → ∃ y, d ≤ (labels N R p f y).card⟭ is true.
Proof. By [exact @«collision»].

Theorem read_stride. ⟬∀ n s i j N : ℕ, N*s ≤ n → i < j → j < N →
    s ≤ j*s-i*s ∧ s ≤ n-(j*s-i*s)⟭ is true.
Proof. By [exact @«stride»].

end OrderLabels
