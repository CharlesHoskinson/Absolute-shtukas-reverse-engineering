import SubfieldStep
import Formula

namespace SubfieldStep

Theorem read_factor. ⟬∀ {G : Type*} [Group G] [Finite G] (H N K : Subgroup G)
    [N.Normal] [K.Normal], K ≤ N →
    K.relIndex (N ⊓ H) * (H ⊔ K).relIndex (H ⊔ N) = K.relIndex N⟭ is true.
Proof. By [exact @«factor»].

Theorem read_step. ⟬∀ {G : Type*} [Group G] [Finite G] (H N K : Subgroup G)
    [N.Normal] [K.Normal], K ≤ N →
    (H ⊔ K).relIndex (H ⊔ N) ∣ K.relIndex N⟭ is true.
Proof. By [exact @«step»].

end SubfieldStep
