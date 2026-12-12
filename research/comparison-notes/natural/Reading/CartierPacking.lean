import CartierPacking
import Formula

namespace Shtuka.CartierPacking
variable {R S T : Type} [CommRing R] [AddCommGroup S] [Module R S]
  [AddCommGroup T] [Module R T]
Theorem read_telescope. ⟬∀
    (A : S →ₗ[R] S)
    (B : T →ₗ[R] T)
    (Y : S →ₗ[R] T)
    (n : ℕ),
    ∃ X : S →ₗ[R] T, ∀ x, B (X x) - X (A x) = B^[n] (Y x) - Y (A^[n] x)⟭ is true.
Proof. By [exact «telescope»].

Theorem read_unit_minor. For all k, p, s : Int,
  if p ≤ k, then
  if 0 ≤ s,
  then ⟬k*(p-s)⟭ ≤ ⟬p*(k-s)⟭.
Proof. By [exact «unit_minor»].

Theorem read_delayed_loss. For all k, p : Int,
  if 1 < p, then
  if p < k,
  then ⟬k⟭ < ⟬p*(k-p+1)⟭.
Proof. By [exact «delayed_loss»].

Theorem read_cyclic_step. ⟬∀ (c : R) (u : R) (_inverse : c*u=1) (y : T), c • (u • y) = y⟭ is true.
Proof. By [exact «cyclic_step»].

end Shtuka.CartierPacking
