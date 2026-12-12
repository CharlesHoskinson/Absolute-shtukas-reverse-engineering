import NormalDerivative
import Formula

namespace Shtuka.NormalDerivative
variable {R : Type} [CommRing R]
Theorem read_deriv_image. ⟬∀ [Nontrivial R]
    (p : ℕ) [CharP R p]
    (_hp : p.Prime)
    (g : ℕ → R),
    (∃ f, coeffDeriv f = g) ↔ ∀ i, p ∣ i+1 → g i = 0⟭ is true.
Proof. By [exact «deriv_image»].

Theorem read_shift_kills. ⟬∀ (p t a : R) (v : ℕ) (_kill : p ^ (v+1)*t=0), p ^ v * (p*t) * a = 0⟭ is true.
Proof. By [exact «shift_kills»].

Theorem read_small_inverse. ⟬∀
    (N : R → R)
    (_lin : ∀ a b, N (a-b) = N a - N b)
    (_small : ∀ a, N (N a) = 0)
    (a : R),
    (a - N a) + N (a - N a) = a⟭ is true.
Proof. By [exact «small_inverse»].

end Shtuka.NormalDerivative
