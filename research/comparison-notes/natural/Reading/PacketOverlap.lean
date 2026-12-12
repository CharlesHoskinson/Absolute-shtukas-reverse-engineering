import PacketOverlap
import Formula

namespace PacketOverlap
open LinearMap Module
variable {K X V : Type*} [Field K] [AddCommGroup X] [Module K X]
  [AddCommGroup V] [Module K V] [FiniteDimensional K V]
Theorem read_overlap. ⟬∀ (A B : X →ₗ[K] V)
    (π : V →ₗ[K] X)
    (_hA : π.comp A = LinearMap.id)
    (_hB : π.comp B = LinearMap.id) (U W : Submodule K V)
    (_a : range A ≤ U)
    (_b : range B ≤ W),
    finrank K X + finrank K (range (A - B)) + finrank K ↥(U ⊓ W) ≤ finrank K U + finrank K W⟭ is true.
Proof. By [exact «overlap»].

end PacketOverlap
