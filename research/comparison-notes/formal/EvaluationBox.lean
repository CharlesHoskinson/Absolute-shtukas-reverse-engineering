import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas

namespace EvaluationBox

theorem obstruction {K W V F : Type} [Field K]
    [AddCommGroup W] [Module K W] [FiniteDimensional K W]
    [AddCommGroup V] [Module K V] [FiniteDimensional K V]
    [AddCommGroup F] [Module K F] [FiniteDimensional K F]
    (ev : V →ₗ[K] F) (hs : Function.Surjective ev)
    (mul : W →ₗ[K] V) (hi : Function.Injective mul)
    (hz : ∀ x, ev (mul x) = 0) :
    Module.finrank K F + Module.finrank K W ≤ Module.finrank K V := by
  let g := mul.codRestrict (LinearMap.ker ev) (fun x => LinearMap.mem_ker.mpr (hz x))
  have inj : Function.Injective g := by
    intro x y h
    exact hi (congrArg Subtype.val h)
  have h := ev.finrank_range_add_finrank_ker
  rw [LinearMap.range_eq_top.mpr hs, finrank_top] at h
  exact (Nat.add_le_add_left (LinearMap.finrank_le_finrank_of_injective inj) _).trans h.le

end EvaluationBox
#print axioms EvaluationBox.obstruction
