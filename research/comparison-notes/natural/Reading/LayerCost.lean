import LayerCost
import Formula

namespace LayerCost
open Finset

Theorem read_support. ⟬∀ x q : ℤ, 2*q*x - q*(q+1) ≤ x*(x-1)⟭ is true.
Proof. By [exact @«support»].

Theorem read_minimum. ⟬∀ {ι : Type} (s : Finset ι) (x : ι → ℤ) (q : ℤ),
    2*q*(∑ i ∈ s, x i) - (s.card : ℤ)*(q*(q+1)) ≤ ∑ i ∈ s, x i*(x i-1)⟭ is true.
Proof. By [exact @«minimum»].

Theorem read_weighted. ⟬∀ (g w : ℕ → ℤ) (n : ℕ), (∀ i, 0 ≤ g i) →
    (∀ i, w (i+1) ≤ w i) →
    w n * g n ≤ w 0 * g 0 + ∑ i ∈ range n, w (i+1) * (g (i+1) - g i)⟭ is true.
Proof. By [exact @«weighted»].

end LayerCost
