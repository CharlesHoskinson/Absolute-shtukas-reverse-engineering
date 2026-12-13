import OrderWindow
import Formula

namespace OrderWindow

Theorem read_slots. ⟬∀ (s : Finset ℕ) (d J : ℕ) (j : ℕ → ℕ),
    (∀ p ∈ s, p = 1 + j p * d ∧ 0 < j p ∧ j p ≤ J) → s.card ≤ J⟭ is true.
Proof. By [exact @«slots»].

Theorem read_discard. ⟬∀ (s : Finset ℕ) (weight cost : ℕ → ℕ) (T : ℕ),
    (∑ d ∈ s.filter (fun d => T ≤ cost d), T * weight d) ≤
      ∑ d ∈ s, cost d * weight d⟭ is true.
Proof. By [exact @«discard»].

end OrderWindow
