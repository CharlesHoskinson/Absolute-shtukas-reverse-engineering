import Mathlib.NumberTheory.Multiplicity

namespace ForcedOrders

variable {p : ℕ} [Fact p.Prime]

theorem initial {x y d k : ℕ} (odd : Odd p) (lt : y ^ d < x ^ d)
    (hit : p ∣ x ^ d - y ^ d) (unit : ¬ p ∣ x ^ d)
    (free : ¬ p ∣ k) :
    padicValNat p (x ^ (d*k) - y ^ (d*k)) = padicValNat p (x ^ d - y ^ d) := by
  have nz : k ≠ 0 := fun h => free (h.symm ▸ dvd_zero p)
  rw [pow_mul, pow_mul, padicValNat.pow_sub_pow odd lt hit unit nz,
    padicValNat.eq_zero_of_not_dvd free, Nat.add_zero]

theorem opposite {x y d k : ℕ} (odd : Odd p) (oddK : Odd k)
    (hit : p ∣ x ^ d + y ^ d) (unit : ¬ p ∣ x ^ d)
    (free : ¬ p ∣ k) :
    padicValNat p (x ^ (d*k) + y ^ (d*k)) = padicValNat p (x ^ d + y ^ d) := by
  rw [pow_mul, pow_mul, padicValNat.pow_add_pow odd hit unit oddK,
    padicValNat.eq_zero_of_not_dvd free, Nat.add_zero]

end ForcedOrders
