import OffsetChain
import Formula

namespace OffsetChain

Theorem read_charge. ⟬∀ {ι : Type} (chains : Finset ι) (hits : ι → Finset ℚ)
    (P : ι → Polynomial ℚ) (s : ℕ),
    (∀ i ∈ chains, P i ≠ 0) →
    (∀ i ∈ chains, (P i).natDegree ≤ s) →
    (∀ i ∈ chains, ∀ x ∈ hits i, (P i).eval x = 0) →
    (∑ i ∈ chains, (hits i).card) ≤ chains.card * s⟭ is true.
Proof. By [exact @«charge»].

end OffsetChain
