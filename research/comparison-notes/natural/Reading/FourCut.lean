import FourCut
import Formula

namespace FourCut

Theorem read_residual. ⟬∀ s b : ℤ,
    (2*s+b) ^ 2-5*s*((2*s+b)-s) = b ^ 2-b*s-s ^ 2⟭ is true.
Proof. By [exact @«residual»].

Theorem read_lengths. ⟬∀ a t c : ℕ, 0 < a → a < c →
    let b := a+t
    let d := b+c
    let n := 2*c+3*a+t
    b < d ∧ d < d+a ∧ d+a < n-a ∧ n-a < n ∧
    c+t < d+a ∧ 2*(c-1)+3*(a-1)+(t+1)=n-4⟭ is true.
Proof. By [exact @«lengths»].

Theorem read_transfer. ⟬∀ e d h a f : ℤ, e-1 ≤ d → a ≤ h →
    (f = 0 ∨ f = 1) → (f = 0 → a+1 ≤ h) → -f ≤ h-a+d-e⟭ is true.
Proof. By [exact @«transfer»].

Theorem read_rescale. ⟬∀ h a z : ℤ, (h+z)-(a+z) = h-a⟭ is true.
Proof. By [exact @«rescale»].

end FourCut
