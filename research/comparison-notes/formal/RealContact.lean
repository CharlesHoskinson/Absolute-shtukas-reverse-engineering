import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Nat.Prime.Basic

namespace RealContact

theorem parity (a b : ℕ) (hodd : b % 2 = 1) (hs : 4 ∣ b + a)
    (hd : 4 ∣ b * (b - a)) (hlt : a < b) : False := by
  have hb : Nat.Coprime 4 b := by
    have h2 : Nat.Coprime 2 b := by
      rw [Nat.coprime_two_left]
      exact Nat.odd_iff.mpr hodd
    exact h2.pow_left 2
  have h := hb.dvd_of_dvd_mul_left hd
  omega

theorem residual {R : Type*} [Field R]
    (t p y u v b : R)
    (hy : 2 * t * (1 - t) * u = t * (1 - t) + (p - t) ^ 2 + y)
    (hv : 2 * (1 - 2*t) * u + 2 * t * (1 - t) * v =
      1 - 2*t + 2 * (p - t) * (u - 1) + b)
    (hb : t * (1 - t) * b = 2 * (p - t) * y) :
    t * (1 - t) * (2 * (1 - 2*t) * u + 2 * t * (1 - t) * v -
      (1 - 2*t) - 2 * (p - t) * (u - 1)) =
    2 * (p - t) * (2 * t * (1 - t) * u - t * (1 - t) - (p - t) ^ 2) := by
  linear_combination t * (1 - t) * hv + hb - 2 * (p - t) * hy

end RealContact

#print axioms RealContact.parity
#print axioms RealContact.residual
