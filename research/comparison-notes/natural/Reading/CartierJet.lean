import CartierJet
import Formula

namespace Shtuka.CartierJet
variable {K A B : Type} [Field K] [AddCommGroup A] [Module K A]
  [AddCommGroup B] [Module K B]
Theorem read_iterate. ⟬∀
    (D : A →ₗ[K] A)
    (E : B →ₗ[K] B)
    (s : A →ₗ[K] B)
    (_comm : ∀ x, E (s x) = s (D x))
    (n : ℕ)
    (x : A),
    E^[n] (s x) = s (D^[n] x)⟭ is true.
Proof. By [exact «iterate»].

Theorem read_curvature. ⟬∀
    (D : A →ₗ[K] A)
    (E : B →ₗ[K] B)
    (s : A →ₗ[K] B)
    (_comm : ∀ x, E (s x) = s (D x))
    (p : ℕ)
    (c : K)
    (x : A),
    E^[p] (s x) - c • E (s x) = s (D^[p] x - c • D x)⟭ is true.
Proof. By [exact «curvature»].

Theorem read_no_section. ⟬∀
    (D : A →ₗ[K] A)
    (E : B →ₗ[K] B)
    (s : A →ₗ[K] B)
    (p : ℕ) (c a : K)
    (x : A)
    (_strict : D^[p] x - c • D x = a • x)
    (_thick : E^[p] (s x) - c • E (s x) ≠ a • s x),
    ¬ (∀ y, E (s y) = s (D y))⟭ is true.
Proof. By [exact «no_section»].

Theorem read_ladder. ⟬∀ (D V : A →ₗ[K] A)
    (k : K)
    (x : A)
    (_shift : ∀ y, D (V y) = V (D y) + V y)
    (_initial : D x = k • x + V x)
    (n : ℕ),
    D (V^[n] x) - (k+(n:K)) • (V^[n] x) = V^[n+1] x⟭ is true.
Proof. By [exact «ladder»].

Theorem read_threshold. For all t, h, v : Rat,
  if ⟬t⟭ = ⟬h + v⟭,
  then ⟬t < h ↔ v < 0⟭ is true.
Proof. By [exact «threshold»].

end Shtuka.CartierJet
