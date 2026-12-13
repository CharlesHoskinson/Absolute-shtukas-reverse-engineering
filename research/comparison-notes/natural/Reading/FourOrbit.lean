import FourOrbit
import Formula

namespace FourOrbit

Theorem read_transfer. ⟬∀ a h d t r n : ℤ, 0 ≤ a → 0 ≤ h →
    d-t ≤ r → n ≤ 4*(d-t)-d → (4*h-a)*t-(3*h-a)*d ≤ a*r-h*n⟭ is true.
Proof. By [exact @«transfer»].

Theorem read_cost. ⟬∀ a h m b : ℤ,
    (4*h-a)*(m-b)-(3*h-a)*(2*m-b) = a*m-h*(2*m+b)⟭ is true.
Proof. By [exact @«cost»].

Theorem read_termination. ⟬∀ a h : ℤ, 2*h < a → a < 3*h →
    0 < 3*h-a ∧ 3*h-a < h ∧ 2*(3*h-a) < 4*h-a⟭ is true.
Proof. By [exact @«termination»].

Theorem read_label. ⟬∀ i t : ℕ,
    (i+2*t+3+3*(t%2))%4 ≠ (i+3*(t%2))%4⟭ is true.
Proof. By [exact @«label»].

end FourOrbit
