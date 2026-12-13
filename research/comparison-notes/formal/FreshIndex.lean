import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Fintype.BigOperators

namespace FreshIndex

variable {U I K : Type*} [DecidableEq U] [DecidableEq I] [Semiring K]

def before (A : Matrix U U K) (p : I → Equiv.Perm U) :
    Matrix (U × I) (U × I) K :=
  Matrix.of fun v x => if v.2 = x.2 then A ((p x.2).symm v.1) x.1 else 0

def block (T : U → Matrix I I K) : Matrix (U × I) (U × I) K :=
  Matrix.of fun v w => if v.1 = w.1 then T v.1 v.2 w.2 else 0

theorem entry [Fintype U] [Fintype I] (A : Matrix U U K)
    (p : I → Equiv.Perm U) (T : U → Matrix I I K)
    (h : ∀ i u, T (p i u) = T u) (u x : U) (j i : I) :
    (block T * before A p) (p i u,j) (x,i) = T u j i * A u x := by
  simp [Matrix.mul_apply, Fintype.sum_prod_type, block, before, h]

theorem products [Fintype U] [Fintype I] (A : Matrix U U K)
    (p : I → Equiv.Perm U) (T : U → Matrix I I K)
    (h : ∀ i u, T (p i u) = T u) (z : K) :
    (∃ y x, (block T * before A p) y x = z) ↔
    (∃ u x j i, T u j i * A u x = z) := by
  constructor
  · rintro ⟨⟨v,j⟩,⟨x,i⟩,hz⟩
    refine ⟨(p i).symm v,x,j,i,?_⟩
    rw [← entry A p T h, Equiv.apply_symm_apply]
    exact hz
  · rintro ⟨u,x,j,i,hz⟩
    exact ⟨(p i u,j),(x,i),(entry A p T h u x j i).trans hz⟩

end FreshIndex
#print axioms FreshIndex.entry
#print axioms FreshIndex.products
