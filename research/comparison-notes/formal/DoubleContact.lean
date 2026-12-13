import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Algebra.Polynomial.Div
import Mathlib.RingTheory.Coprime.Lemmas
import Mathlib.Tactic.Ring

namespace DoubleContact
open Polynomial

theorem bracket {R : Type*} [CommRing R] (p u v c d : R) :
    p * u * (d - c) - (1 - p) * v * c =
    p * (u - 1) * (d - c) - (1 - p) * (v - 1) * c + (p * d - c) := by
  ring

theorem bound {K : Type*} [Field K] [CharZero K] (g l m b : K[X]) (r d : ℕ)
    (hg : g ≠ 0) (hz : g.coeff 0 = 0) (hd : g.natDegree ≤ d)
    (hl : IsCoprime X l) (hm : X ^ (r - 1) ∣ m) (hb : X ^ r ∣ b)
    (he : l * derivative g = m * b) (hr : 0 < r) :
    2 * r ≤ d := by
  have h : X ^ (2*r - 1) ∣ derivative g := by
    apply (hl.pow_left (m := 2*r - 1)).dvd_of_dvd_mul_left
    rw [he, show 2*r - 1 = (r - 1) + r by omega, pow_add]
    exact mul_dvd_mul hm hb
  have hv : X ^ (2*r) ∣ g := by
    apply X_pow_dvd_iff.mpr
    rintro (_ | i) hi
    · exact hz
    have hc := X_pow_dvd_iff.mp h i (by omega)
    rw [coeff_derivative] at hc
    have hn : (i : K) + 1 ≠ 0 := by exact_mod_cast Nat.succ_ne_zero i
    exact (mul_eq_zero.mp hc).resolve_right hn
  simpa using (natDegree_le_of_dvd hv hg).trans hd

end DoubleContact

#print axioms DoubleContact.bracket
#print axioms DoubleContact.bound
