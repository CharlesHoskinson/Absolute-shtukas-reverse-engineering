import Mathlib.Algebra.Module.Projective
import Mathlib.LinearAlgebra.Basis.VectorSpace

namespace Decoder
open LinearMap
variable {K X V W : Type*} [Field K] [AddCommGroup X] [Module K X]
  [AddCommGroup V] [Module K V] [AddCommGroup W] [Module K W]
  (S : X →ₗ[K] V) (T : X →ₗ[K] W)

theorem obstruction (D : V →ₗ[K] W) :
    range (T.comp (ker S).subtype) ≤ range (T - D.comp S) := by
  rintro _ ⟨⟨x,hx⟩, rfl⟩
  exact ⟨x, by simp [mem_ker.mp hx]⟩

theorem optimal : ∃ D : V →ₗ[K] W,
    range (T - D.comp S) = range (T.comp (ker S).subtype) := by
  obtain ⟨g,hg⟩ := S.rangeRestrict.exists_rightInverse_of_surjective S.range_rangeRestrict
  obtain ⟨D,hD⟩ := (T.comp g).exists_extend
  refine ⟨D, le_antisymm ?_ (obstruction S T D)⟩
  rintro _ ⟨x, rfl⟩
  have hs : S (g (S.rangeRestrict x)) = S x :=
    congrArg Subtype.val (LinearMap.congr_fun hg (S.rangeRestrict x))
  have hd : D (S x) = T (g (S.rangeRestrict x)) :=
    LinearMap.congr_fun hD (S.rangeRestrict x)
  refine ⟨⟨x - g (S.rangeRestrict x), mem_ker.mpr (by rw [map_sub, hs, sub_self])⟩, ?_⟩
  simp [hd]
#print axioms obstruction
#print axioms optimal
end Decoder
