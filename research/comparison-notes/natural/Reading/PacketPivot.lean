import PacketPivot
import Formula

namespace PacketPivot

open LinearMap Module

Theorem read_pivot. ⟬∀ {K X Y Z : Type} [Field K]
    [AddCommGroup X] [Module K X] [FiniteDimensional K X]
    [AddCommGroup Y] [Module K Y] [FiniteDimensional K Y]
    [AddCommGroup Z] [Module K Z] [FiniteDimensional K Z]
    (err : X →ₗ[K] Y) (read : X →ₗ[K] Z),
    (∀ x, err x = 0 → read x = 0 → x = 0) →
    finrank K X ≤ finrank K (range err) + finrank K Z⟭ is true.
Proof. By [exact @«pivot»].

Theorem read_sparse. ⟬∀ {K X Y Z : Type} [Field K]
    [AddCommGroup X] [Module K X] [FiniteDimensional K X]
    [AddCommGroup Y] [Module K Y] [FiniteDimensional K Y]
    [AddCommGroup Z] [Module K Z] [FiniteDimensional K Z]
    (err : X →ₗ[K] Y) (bad : X →ₗ[K] Z),
    (∀ x, err x = 0 → bad x = 0) →
    finrank K (range bad) ≤ finrank K (range err)⟭ is true.
Proof. By [exact @«sparse»].

end PacketPivot
