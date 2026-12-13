import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.RankNullity

namespace PacketPivot

open LinearMap Module

theorem pivot {K X Y Z : Type} [Field K]
    [AddCommGroup X] [Module K X] [FiniteDimensional K X]
    [AddCommGroup Y] [Module K Y] [FiniteDimensional K Y]
    [AddCommGroup Z] [Module K Z] [FiniteDimensional K Z]
    (err : X →ₗ[K] Y) (read : X →ₗ[K] Z)
    (detect : ∀ x, err x = 0 → read x = 0 → x = 0) :
    finrank K X ≤ finrank K (range err) + finrank K Z := by
  have inj : Function.Injective (read.domRestrict (ker err)) := by
    apply (injective_iff_map_eq_zero _).mpr
    intro x hx
    exact Subtype.ext (detect x (mem_ker.mp x.property) hx)
  rw [← err.finrank_range_add_finrank_ker]
  exact Nat.add_le_add_left (finrank_le_finrank_of_injective inj) _

theorem sparse {K X Y Z : Type} [Field K]
    [AddCommGroup X] [Module K X] [FiniteDimensional K X]
    [AddCommGroup Y] [Module K Y] [FiniteDimensional K Y]
    [AddCommGroup Z] [Module K Z] [FiniteDimensional K Z]
    (err : X →ₗ[K] Y) (bad : X →ₗ[K] Z)
    (h : ∀ x, err x = 0 → bad x = 0) :
    finrank K (range bad) ≤ finrank K (range err) := by
  have sub : ker err ≤ ker bad := fun x hx => mem_ker.mpr (h x (mem_ker.mp hx))
  have h₁ := Submodule.finrank_mono sub
  have h₂ := err.finrank_range_add_finrank_ker
  have h₃ := bad.finrank_range_add_finrank_ker
  omega

end PacketPivot
#print axioms PacketPivot.pivot
#print axioms PacketPivot.sparse
