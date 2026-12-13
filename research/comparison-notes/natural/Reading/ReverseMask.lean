import ReverseMask
import Formula

namespace ReverseMask

Theorem read_transfer. ⟬∀ {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (hits lost : ι → ℕ) (actual : ι → κ → ℕ) (cap : ℕ),
    (∀ i ∈ s, hits i ≤ (∑ j ∈ t, actual i j) + lost i) →
    (∀ j ∈ t, (∑ i ∈ s, actual i j) ≤ cap) →
    (∑ i ∈ s, hits i) ≤ (∑ _j ∈ t, cap) + ∑ i ∈ s, lost i⟭ is true.
Proof. By [exact @«transfer»].

Theorem read_reset. ⟬∀ p q : ℚ, 0 ≤ p → q ≤ 5/8 →
    p * (1-q) ≤ 3/16 → p ≤ 1/2⟭ is true.
Proof. By [exact @«reset»].

end ReverseMask
