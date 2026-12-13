import FlagRotation
import Formula

namespace FlagRotation

Theorem read_before. ⟬∀ n m j : ℕ, j+m ≤ n →
    pivots n m m j = 0 ∧ pivots n m (m+j) j = j⟭ is true.
Proof. By [exact @«before»].

Theorem read_afterWrap. ⟬∀ n m j : ℕ, m ≤ n → j ≤ n → n ≤ j+m →
    pivots n m m j = j+m-n ∧ pivots n m (j+m-n) j = j+m-n⟭ is true.
Proof. By [exact @«afterWrap»].

Theorem read_swapStep. ⟬∀ n i k : ℕ, i+1 < k → k ≤ n →
    i < k-1 ∧ k-1 < k ∧ k-1 < n⟭ is true.
Proof. By [exact @«swapStep»].

end FlagRotation
