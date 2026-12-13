import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

namespace HelperSpan

theorem local_factor {R ι : Type} [CommRing R] [Fintype ι] [DecidableEq ι]
    (M : Matrix ι ι R) (i : ι) (u v : ι → R) (a : R)
    (zero : (M.updateRow i u).det = 0) (row : M i = u + a • v) :
    a ∣ M.det := by
  refine ⟨(M.updateRow i v).det, ?_⟩
  calc
    M.det = (M.updateRow i (u + a • v)).det := by rw [← row, Matrix.updateRow_eq_self]
    _ = _ := by rw [Matrix.det_updateRow_add, zero, zero_add, Matrix.det_updateRow_smul]

theorem separate {K ι κ : Type} [Field K] (rows : Finset ι) (tests : Finset κ)
    (c : ι → K) (f : ι → κ → K) (t : κ → K)
    (kill : ∀ i ∈ rows, ∃ j ∈ tests, f i j = 0)
    (live : ∀ j ∈ tests, t j ≠ 0) :
    (∏ j ∈ tests, t j) ≠ ∑ i ∈ rows, c i * ∏ j ∈ tests, f i j := by
  have z (i : ι) (hi : i ∈ rows) : c i * ∏ j ∈ tests, f i j = 0 := by
    obtain ⟨j, hj, he⟩ := kill i hi
    rw [Finset.prod_eq_zero hj he, mul_zero]
  rw [Finset.sum_eq_zero z]
  exact Finset.prod_ne_zero_iff.mpr live

end HelperSpan
#print axioms HelperSpan.local_factor
#print axioms HelperSpan.separate
