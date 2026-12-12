import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.RankNullity

namespace PacketOverlap
open LinearMap Module

variable {K X V : Type*} [Field K] [AddCommGroup X] [Module K X]
  [AddCommGroup V] [Module K V] [FiniteDimensional K V]

/-- Two sections of one projection inside enlarged packet spaces.
The error rank is bounded using only the overlap, even if the ambient space is huge. -/
theorem overlap (A B : X →ₗ[K] V) (π : V →ₗ[K] X)
    (hA : π.comp A = LinearMap.id) (hB : π.comp B = LinearMap.id)
    (U W : Submodule K V) (a : range A ≤ U) (b : range B ≤ W) :
    finrank K X + finrank K (range (A - B)) + finrank K ↥(U ⊓ W) ≤
      finrank K U + finrank K W := by
  let J := U ⊔ W
  have full : J.map π = ⊤ := by
    apply top_unique
    intro x _
    exact ⟨A x, (le_sup_left : U ≤ J) (a ⟨x, rfl⟩), LinearMap.congr_fun hA x⟩
  have small : range (A - B) ≤ J ⊓ ker π := by
    rintro _ ⟨x, rfl⟩
    have ha : π (A x) = x := LinearMap.congr_fun hA x
    have hb : π (B x) = x := LinearMap.congr_fun hB x
    rw [sub_apply]
    exact ⟨J.sub_mem ((le_sup_left : U ≤ J) (a ⟨x,rfl⟩))
      ((le_sup_right : W ≤ J) (b ⟨x,rfl⟩)), mem_ker.mpr (by rw [map_sub, ha, hb, sub_self])⟩
  have h := (π.domRestrict J).finrank_range_add_finrank_ker
  rw [range_domRestrict, full, ker_domRestrict, ← Submodule.finrank_map_subtype_eq,
    Submodule.map_comap_subtype, finrank_top] at h
  rw [← Submodule.finrank_sup_add_finrank_inf_eq]
  apply Nat.add_le_add_right
  exact (Nat.add_le_add_left (Submodule.finrank_mono small) _).trans_eq h
#print axioms overlap
end PacketOverlap
