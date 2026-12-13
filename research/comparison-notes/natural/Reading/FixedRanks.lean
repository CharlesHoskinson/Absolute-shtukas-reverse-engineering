import FixedRanks
import Formula

namespace FixedRanks
open Module

Theorem read_layers. ⟬∀ {K V : Type} [Field K] [AddCommGroup V] [Module K V]
    [FiniteDimensional K V] (T : Module.End K V) (A U : Submodule K V),
    U ≤ A ⊔ U.map T → ∀ q : ℕ,
    finrank K U ≤ q * finrank K A + finrank K (U.map (T ^ q))⟭ is true.
Proof. By [exact @«layers»].

end FixedRanks
