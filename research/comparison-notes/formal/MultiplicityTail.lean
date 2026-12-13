import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Nat.Basic

namespace MultiplicityTail

theorem split (e k : ℕ) (hk : 0 < k) :
    e ≤ k * (e / k) + (k - 1) := by
  have h := Nat.mod_lt e hk
  have he := Nat.mod_add_div e k
  omega

theorem tail (e k : ℕ) (hk : 0 < k) (he : k ≤ e) :
    e ≤ (2 * k - 1) * (e / k) := by
  have hq : 1 ≤ e / k := (Nat.le_div_iff_mul_le hk).2 (by simpa)
  have h := Nat.mul_le_mul_left (k - 1) hq
  rw [show 2 * k - 1 = k + (k - 1) by omega, Nat.add_mul]
  have := split e k hk
  omega

theorem weighted {ι : Type} (s : Finset ι) (e w : ι → ℕ) (k : ℕ)
    (hk : 0 < k) (he : ∀ i ∈ s, k ≤ e i) :
    ∑ i ∈ s, e i * w i ≤ ∑ i ∈ s, (2 * k - 1) * (e i / k) * w i := by
  exact Finset.sum_le_sum fun i hi => Nat.mul_le_mul_right _ (tail _ _ hk (he i hi))

end MultiplicityTail

#print axioms MultiplicityTail.split
#print axioms MultiplicityTail.tail
#print axioms MultiplicityTail.weighted
