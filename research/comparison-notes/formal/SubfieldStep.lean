import Mathlib.GroupTheory.Index

namespace SubfieldStep
open Subgroup
variable {G : Type*} [Group G] [Finite G]

theorem factor (H N K : Subgroup G) [N.Normal] [K.Normal] (h : K ≤ N) :
    K.relIndex (N ⊓ H) * (H ⊔ K).relIndex (H ⊔ N) = K.relIndex N := by
  have a := relIndex_mul_relIndex K (H ⊔ K) (H ⊔ N) le_sup_right (sup_le_sup_left h H)
  have b := relIndex_mul_relIndex K N (H ⊔ N) h le_sup_right
  have c := relIndex_inf_mul_relIndex K N H
  rw [inf_of_le_left h] at c
  rw [relIndex_sup_right, ← c] at a
  rw [relIndex_sup_right] at b
  have pos : 0 < N.relIndex H := by
    unfold relIndex index
    exact Nat.card_pos
  apply Nat.eq_of_mul_eq_mul_right pos
  rw [mul_right_comm, a, b]

theorem step (H N K : Subgroup G) [N.Normal] [K.Normal] (h : K ≤ N) :
    (H ⊔ K).relIndex (H ⊔ N) ∣ K.relIndex N :=
  dvd_of_mul_left_eq _ (factor H N K h)

end SubfieldStep
#print axioms SubfieldStep.factor
#print axioms SubfieldStep.step
