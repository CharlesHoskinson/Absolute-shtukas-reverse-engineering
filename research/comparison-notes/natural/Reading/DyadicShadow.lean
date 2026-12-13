import DyadicShadow
import Formula

namespace DyadicShadow

Theorem read_excluded. ⟬∀ (a b : ℤ) (k : ℕ), ¬ 2 ∣ a → ¬ 2 ∣ b →
    ¬ 2 ∣ (k : ℤ) →
    ¬ 8 ∣ a * (∑ i ∈ Finset.range k, a ^ i * (-b) ^ (k - 1 - i))⟭ is true.
Proof. By [exact @«excluded»].

end DyadicShadow
