import Mathlib.RingTheory.Radical.NatInt
import Mathlib.Tactic.Ring

open UniqueFactorizationMonoid

namespace CubicRadical

noncomputable def excess (n : ℕ) := n / radical n

theorem recover (n : ℕ) : radical n * excess n = n :=
  Nat.mul_div_cancel' radical_dvd_self

theorem monotone (a b : ℕ) (h : a ∣ b) : excess a ∣ excess b := by
  obtain ⟨k,rfl⟩ := h
  apply Nat.dvd_of_mul_dvd_mul_left (Nat.radical_pos (a*k))
  rw [recover]
  have hd : radical (a*k) ∣ radical a * k :=
    radical_mul_dvd.trans (Nat.mul_dvd_mul_left _ radical_dvd_self)
  apply (Nat.mul_dvd_mul_right hd (excess a)).trans
  rw [mul_right_comm, recover]

theorem split (a b : ℕ) (h : Nat.Coprime a b) :
    excess (a*b) = excess a * excess b := by
  apply Nat.eq_of_mul_eq_mul_left (Nat.radical_pos (a*b))
  rw [recover, radical_mul (Nat.coprime_iff_isRelPrime.mp h), mul_mul_mul_comm, recover, recover]

theorem cubic (x z : ℕ) (hx : 4 ∣ x) (hz : Nat.Coprime 4 z)
    (h3 : Nat.Coprime 3 z) (hc : Nat.Coprime x (3*z)) :
    excess (4*x) * excess (4*z) = 8 * excess (x*(3*z)) := by
  have h4 : excess (4*x) = 4 * excess x := by
    apply Nat.eq_of_mul_eq_mul_left (Nat.radical_pos (4*x))
    rw [recover, radical_mul_of_dvd hx, mul_left_comm, recover]
  have a : excess 4 = 2 := by
    unfold excess
    rw [Nat.radical_eq_prod_primeFactors, show (4:ℕ) = 2^2 by decide,
      Nat.primeFactors_prime_pow (by decide) Nat.prime_two, Finset.prod_singleton]
    decide
  have b : excess 3 = 1 := by
    unfold excess
    rw [Nat.radical_eq_prod_primeFactors, Nat.prime_three.primeFactors, Finset.prod_singleton]
  rw [h4, split _ _ hz, split _ _ hc, split _ _ h3, a, b]
  ring

end CubicRadical
#print axioms CubicRadical.recover
#print axioms CubicRadical.monotone
#print axioms CubicRadical.split
#print axioms CubicRadical.cubic
