import FrobeniusImage
import Formula

namespace FrobeniusImage
variable {U C M : Type*} [CommRing U] [CommRing C] [Algebra U C]
  [AddCommGroup M] [Module U M] [Module C M]
Theorem read_differential. ⟬∀
    (D : Derivation U C M)
    (x : C) (p h t : ℕ)
    (_ht : t ≤ h),
    D ((p ^ (h-t) : ℕ) • (x ^ (p ^ t))) = (p ^ h : ℕ) • ((x ^ (p ^ t-1)) • D x)⟭ is true.
Proof. By [exact «differential»].

Theorem read_factors. ⟬∀
    (D : Derivation U C M) (p h : ℕ),
    Submodule.span U (generators C p h) ≤ D.toLinearMap.ker ↔ ∀ x : C, (p ^ h : ℕ) • D x = 0⟭ is true.
Proof. By [exact «factors»].

end FrobeniusImage
