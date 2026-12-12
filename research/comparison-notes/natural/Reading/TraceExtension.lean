import TraceExtension
import Formula

namespace TraceExtension
open LinearMap Module
variable {K X Y R : Type*} [Field K] [AddCommGroup X] [Module K X]
  [AddCommGroup Y] [Module K Y] [CommRing R] [Algebra K R]
Theorem read_rank_bound. ⟬∀ {n : ℕ}
    (f : X →ₗ[K] Y) [FiniteDimensional K (range f)] {Z : Type*} [AddCommGroup Z] [Module K Z]
    (g : Z →ₗ[K] R)
    (ι : Y →ₗ[K] R)
    (b : Fin n → R)
    (_h : ∀ z, ∃ x : Fin n → X, g z = ∑ i, b i * ι (f (x i))),
    finrank K (range g) ≤ n * finrank K (range f)⟭ is true.
Proof. By [exact «rank_bound»].

Theorem read_clip. For all b, e, d : Nat,
  if ⟬2*d⟭ ≤ ⟬e⟭,
  then ⟬min d (min e b - d)⟭ = ⟬min d (b - d)⟭.
Proof. By [(intros; omega)].

Theorem read_active. For all b, e, d : Nat,
  if d ≤ e,
  then ⟬d - min e b⟭ = ⟬min d (d - b)⟭.
Proof. By [(intros; omega)].

end TraceExtension
