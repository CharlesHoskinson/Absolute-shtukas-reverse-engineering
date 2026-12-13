import PrimePivot
import Formula

namespace PrimePivot
variable {I J : Type} [Fintype I]

Theorem read_reserve. ⟬∀ (diag x : I → ℤ) (rest : J → I → ℤ) (y : J → ℤ)
    (_nz : ∀ i, diag i ≠ 0)
    (_old : ∀ i, diag i * x i = 0)
    (_aux : ∀ j, (∑ i, rest j i * x i) + y j = 0),
    (∀ i, x i = 0) ∧ (∀ j, y j = 0)⟭ is true.
Proof. By [exact «reserve»].

end PrimePivot
