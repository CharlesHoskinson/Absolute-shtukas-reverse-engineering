import FreshIndex
import Formula

namespace FreshIndex

Theorem read_entry. ⟬∀ {U I K : Type*} [DecidableEq U] [DecidableEq I] [Semiring K]
    [Fintype U] [Fintype I] (A : Matrix U U K)
    (p : I → Equiv.Perm U) (T : U → Matrix I I K),
    (∀ i u, T (p i u) = T u) → ∀ (u x : U) (j i : I),
    (block T * before A p) (p i u,j) (x,i) = T u j i * A u x⟭ is true.
Proof. By [exact @«entry»].

Theorem read_products. ⟬∀ {U I K : Type*} [DecidableEq U] [DecidableEq I] [Semiring K]
    [Fintype U] [Fintype I] (A : Matrix U U K)
    (p : I → Equiv.Perm U) (T : U → Matrix I I K),
    (∀ i u, T (p i u) = T u) → ∀ (z : K),
    (∃ y x, (block T * before A p) y x = z) ↔
    (∃ u x j i, T u j i * A u x = z)⟭ is true.
Proof. By [exact @«products»].

end FreshIndex
