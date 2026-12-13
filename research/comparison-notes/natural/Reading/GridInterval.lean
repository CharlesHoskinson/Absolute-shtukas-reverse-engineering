import GridInterval
import Formula

namespace GridInterval

Theorem read_width. ⟬∀ (A r s ε : ℝ) (n : ℕ) (_hA : 0 ≤ A) (_hr : 0 ≤ r) (_hrs : r ≤ s)
    (_hmin : 1 ≤ 4 * (A * r^(n+1))) (_hlo : 1 - ε ≤ A * r^(n+1))
    (_hhi : A * s^(n+1) ≤ 1 + ε),
    s - r ≤ 8 * ε * r⟭ is true.
Proof. By [exact @«width»].

Theorem read_count. ⟬∀ (p : ℕ → ℝ) (n : ℕ) (δ W : ℝ)
    (_step : ∀ i < n, p i + δ ≤ p (i+1)) (_span : p n - p 0 ≤ W),
    (n : ℝ) * δ ≤ W⟭ is true.
Proof. By [exact @«count»].

end GridInterval
