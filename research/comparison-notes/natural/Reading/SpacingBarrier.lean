import SpacingBarrier
import Formula

namespace Shtuka.Spacing
Theorem read_collision. ⟬∀ {α : Type} [Fintype α]
    (f : α → ℕ)
    (_hf : Function.Injective f)
    (m : ℕ)
    (_hm : 0 < m)
    (_h : m < Fintype.card α),
    ∃ a b, f a ≠ f b ∧ f a % m = f b % m⟭ is true.
Proof. By [exact @«collision»].

Theorem read_nearest. For all x, a, d : Real,
  if 0 < d,
  then ⟬∃ k : ℤ, 2*|x-(a+k*d)| ≤ d⟭ is true.
Proof. By [exact @«nearest»].

Theorem read_mesh. For all m, h, r, p, q : Real,
  if r ≤ h, then
  if 0 ≤ p, then
  if 0 < q, then
  if ⟬m*q⟭ ≤ ⟬8*p*r⟭,
  then ⟬m⟭ ≤ ⟬8*p*h/q⟭.
Proof. By [exact @«mesh»].

Theorem read_independent. For all a, b, c, d : Int,
  if ⟬a*d-b*c⟭ ≠ ⟬0⟭,
  then ⟬∀ (m : ℤ) (_div : m ∣ a*d-b*c), m ≤ |a*d-b*c|⟭ is true.
Proof. By [exact @«independent»].

end Shtuka.Spacing
