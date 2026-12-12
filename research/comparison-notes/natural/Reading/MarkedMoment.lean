import MarkedMoment
import Formula

namespace Shtuka.MarkedMoment
variable {G : Type} [CommGroup G]
Theorem read_fixed_ratio. ⟬∀ (σ τ : G →* G)
    (y : G)
    (_comm : τ (σ y) = σ (τ y))
    (_fix : σ (τ y / y) = τ y / y),
    τ (σ y / y) = σ y / y⟭ is true.
Proof. By [exact «fixed_ratio»].

Theorem read_first_obstruction. ⟬∀
    (σ : G →* G)
    (T : Set (G →* G)) (x d H : G) (p m : ℕ)
    (_shift : σ H / H = x ^ (m*p) / d)
    (_invariant : ∀ τ ∈ T, τ x = x ∧ τ H = H)
    (_comm : ∀ τ ∈ T, ∀ y, τ (σ y) = σ (τ y))
    (_roots : ∀ z : G, z ^ p=1 → σ z=z)
    (_noRoot : ∀ z : G, (∀ τ ∈ T, τ z=z) → z ^ p ≠ d),
    ¬∃ y : G, y ^ p=H⟭ is true.
Proof. By [exact «first_obstruction»].

variable {R V : Type} [CommRing R] [AddCommGroup V] [Module R V]
Theorem read_isolate. ⟬∀
    (D : V →ₗ[R] V) (u v : V)
    (a : R)
    (_zero : D u = 0)
    (_rel : u + a • v = 0)
    (_free : ∀ b : R, b • D v = 0 → b = 0),
    a = 0⟭ is true.
Proof. By [exact «isolate»].

end Shtuka.MarkedMoment
