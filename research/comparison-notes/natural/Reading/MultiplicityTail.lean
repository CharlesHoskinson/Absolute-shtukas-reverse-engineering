import MultiplicityTail
import Formula

namespace MultiplicityTail

Theorem read_split. ⟬∀ e k : ℕ, 0 < k → e ≤ k * (e / k) + (k - 1)⟭ is true.
Proof. By [exact @«split»].

Theorem read_tail. ⟬∀ e k : ℕ, 0 < k → k ≤ e → e ≤ (2 * k - 1) * (e / k)⟭ is true.
Proof. By [exact @«tail»].

Theorem read_weighted. ⟬∀ {ι : Type} (s : Finset ι) (e w : ι → ℕ) (k : ℕ),
    0 < k → (∀ i ∈ s, k ≤ e i) →
    ∑ i ∈ s, e i * w i ≤ ∑ i ∈ s, (2 * k - 1) * (e i / k) * w i⟭ is true.
Proof. By [exact @«weighted»].

end MultiplicityTail
