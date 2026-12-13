import EvaluationBox
import Formula

namespace EvaluationBox

Theorem read_obstruction. ⟬∀ {K W V F : Type} [Field K]
    [AddCommGroup W] [Module K W] [FiniteDimensional K W]
    [AddCommGroup V] [Module K V] [FiniteDimensional K V]
    [AddCommGroup F] [Module K F] [FiniteDimensional K F]
    (ev : V →ₗ[K] F), Function.Surjective ev →
    ∀ mul : W →ₗ[K] V, Function.Injective mul → (∀ x, ev (mul x) = 0) →
    Module.finrank K F + Module.finrank K W ≤ Module.finrank K V⟭ is true.
Proof. By [exact @«obstruction»].

end EvaluationBox
