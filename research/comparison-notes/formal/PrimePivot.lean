import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Int.Basic
import Mathlib.Algebra.Ring.Int.Defs

namespace PrimePivot

/-- Columns of old valuations are diagonal on the reserved rows.
The auxiliary rows allow any entries in the old columns. -/
theorem reserve {I J : Type} [Fintype I]
    (diag x : I → ℤ) (rest : J → I → ℤ) (y : J → ℤ)
    (nz : ∀ i, diag i ≠ 0)
    (old : ∀ i, diag i * x i = 0)
    (aux : ∀ j, (∑ i, rest j i * x i) + y j = 0) :
    (∀ i, x i = 0) ∧ (∀ j, y j = 0) := by
  have h : ∀ i, x i = 0 := fun i => (mul_eq_zero.mp (old i)).resolve_left (nz i)
  exact ⟨h, fun j => by simpa [h] using aux j⟩

end PrimePivot
