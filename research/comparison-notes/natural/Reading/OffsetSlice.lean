import OffsetSlice
import Formula

namespace OffsetSlice

Theorem read_slice. ⟬∀ (c loss : ℕ → ℕ) (n : ℕ),
    (∀ i < n, c i ≤ c (i+1) + loss i) →
    c 0 ≤ c n + ∑ i ∈ Finset.range n, loss i⟭ is true.
Proof. By [exact @«slice»].

Theorem read_escape. ⟬∀ {ι : Type} (s : Finset ι) (inside missed : ι → ℕ)
    (bad total : ℕ), (∀ i ∈ s, inside i * bad ≤ missed i * total) →
    (∑ i ∈ s, inside i) * bad ≤ (∑ i ∈ s, missed i) * total⟭ is true.
Proof. By [exact @«escape»].

end OffsetSlice
