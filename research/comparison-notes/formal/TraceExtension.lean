import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.LinearAlgebra.Dimension.Constructions

namespace TraceExtension
open LinearMap Module

variable {K X Y R : Type*} [Field K] [AddCommGroup X] [Module K X]
  [AddCommGroup Y] [Module K Y] [CommRing R] [Algebra K R]

/-- On a base-extended coefficient ideal the graph image is covered by
one copy of the old image for each basis element of the extension. -/
theorem rank_bound {n : ℕ} (f : X →ₗ[K] Y) [FiniteDimensional K (range f)]
    {Z : Type*} [AddCommGroup Z] [Module K Z] (g : Z →ₗ[K] R)
    (ι : Y →ₗ[K] R) (b : Fin n → R)
    (h : ∀ z, ∃ x : Fin n → X, g z = ∑ i, b i * ι (f (x i))) :
    finrank K (range g) ≤ n * finrank K (range f) := by
  let T : (Fin n → range f) →ₗ[K] R :=
    { toFun := fun y => ∑ i, b i * ι (y i)
      map_add' := by intros; simp [mul_add, Finset.sum_add_distrib]
      map_smul' := by intros; simp [Finset.smul_sum] }
  have sub : range g ≤ range T := by
    rintro _ ⟨z,rfl⟩
    obtain ⟨x,hx⟩ := h z
    exact ⟨fun i => f.rangeRestrict (x i), hx.symm⟩
  refine (Submodule.finrank_mono sub).trans (T.finrank_range_le.trans_eq ?_)
  simp [Module.finrank_pi_fintype]

/-- The next ideal has excess valuation after one divided power.
Clipping at the previous layer does not affect the next calculation. -/
theorem clip (b e d : ℕ) (h : 2*d ≤ e) :
    min d (min e b - d) = min d (b - d) := by omega

theorem active (b e d : ℕ) (h : d ≤ e) :
    d - min e b = min d (d - b) := by omega

end TraceExtension
#print axioms TraceExtension.rank_bound
#print axioms TraceExtension.clip
#print axioms TraceExtension.active
