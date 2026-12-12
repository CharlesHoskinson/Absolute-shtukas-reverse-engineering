module

public import Mathlib.Algebra.Prime.Lemmas
public import Mathlib.Data.Nat.Choose.Basic
public import Mathlib.RingTheory.PowerSeries.Derivative
public import Mathlib.Algebra.CharP.Defs

/-!
# Contact at a pointed disk

Contact rigidity for bounded logarithmic derivatives over a discrete valuation ring.
The input is a cleared derivative equation. The Tate comparison is outside this file.
-/

@[expose] public section

open PowerSeries

namespace Shtuka

variable {K : Type*} [Field K] {p : ℕ} [CharP K p]

/-- The multiplicity of a zero of a solution of A' = A B is divisible by p. -/
theorem multiplicity_dvd (A B : PowerSeries K) (r : ℕ)
    (h : PowerSeries.derivative A = A * B)
    (lo : ∀ i < r, coeff i A = 0) (lead : coeff r A ≠ 0) :
    p ∣ r := by
  cases r with
  | zero => exact dvd_zero _
  | succ n =>
    have hz : coeff n (A * B) = 0 := by
      rw [coeff_mul]
      apply Finset.sum_eq_zero
      intro ij hij
      have hs : ij.1 + ij.2 = n := Finset.mem_antidiagonal.mp hij
      rw [lo ij.1 (by omega), zero_mul]
    rw [← h, coeff_derivative] at hz
    have hcast := (mul_eq_zero.mp hz).resolve_left lead
    apply (CharP.cast_eq_zero_iff K p (n + 1)).mp
    simpa only [Nat.cast_add, Nat.cast_one] using hcast

/-- If the special order is p and the generic order is k, then a bounded
logarithmic derivative after removing the generic zero forces k = p.
Here A is the reduced residual factor, of order p - k. -/
theorem contact_eq (A B : PowerSeries K) (k : ℕ) (hk : 0 < k) (hle : k ≤ p)
    (h : PowerSeries.derivative A = A * B)
    (lo : ∀ i < p - k, coeff i A = 0) (lead : coeff (p - k) A ≠ 0) :
    k = p := by
  have hd : p ∣ p - k := multiplicity_dvd A B (p - k) h lo lead
  by_contra hne
  have ht : p ≤ p - k := Nat.le_of_dvd (by omega) hd
  omega

end Shtuka

#print axioms Shtuka.multiplicity_dvd
#print axioms Shtuka.contact_eq

namespace Shtuka

variable {R : Type*} [CommRing R]

/-- The principal ideal of a solution is stable under all iterated derivatives. -/
theorem dvd_iterated (A B : PowerSeries R) (h : PowerSeries.derivative A = A * B)
    (n : ℕ) : A ∣ PowerSeries.derivative^[n] A := by
  induction n with
  | zero => exact dvd_refl _
  | succ n ih =>
    obtain ⟨D, hd⟩ := ih
    rw [Function.iterate_succ_apply', hd, Derivation.leibniz, h, smul_eq_mul, smul_eq_mul]
    exact dvd_add (dvd_mul_right _ _) (dvd_mul_of_dvd_right (dvd_mul_right _ _) _)

/-- A divided derivative is integral before saturating the principal ideal. -/
theorem factorial_dvd_iterated (A : PowerSeries R) (n : ℕ) :
    C (n.factorial : R) ∣ PowerSeries.derivative^[n] A := by
  refine ⟨PowerSeries.mk (fun k ↦ ((k + n).choose n : R) * coeff (k + n) A), ?_⟩
  apply PowerSeries.ext
  intro k
  rw [coeff_iterate_derivative, Nat.ascFactorial_eq_factorial_mul_choose,
    Nat.cast_mul, coeff_C_mul, coeff_mk, mul_assoc]

variable [IsDomain R] [CharZero R]

/-- If the uniformizer stays prime and the factorial is associated to its power,
a primitive solution cannot have nonzero reduction with vanishing constant term. -/
theorem constant_dvd_coeff (A B : PowerSeries R) (h : PowerSeries.derivative A = A * B)
    (π : R) (hp : Prime (C π)) (ha : ¬ C π ∣ A) (n e : ℕ)
    (hf : Associated (C (n.factorial : R)) (C π ^ e)) :
    constantCoeff A ∣ coeff n A := by
  obtain ⟨D, hd⟩ := dvd_iterated A B h n
  have hdiv := factorial_dvd_iterated A n
  rw [hd] at hdiv
  have hpow := hp.pow_dvd_of_dvd_mul_left e ha (hf.symm.dvd.trans hdiv)
  obtain ⟨E, he⟩ := hf.dvd.trans hpow
  have hc := congrArg constantCoeff hd
  rw [constantCoeff_iterate_derivative, he, map_mul, map_mul, constantCoeff_C,
    mul_left_comm (constantCoeff A)] at hc
  exact ⟨constantCoeff E, mul_left_cancel₀ (Nat.cast_ne_zero.mpr n.factorial_ne_zero) hc⟩

end Shtuka

#print axioms Shtuka.dvd_iterated
#print axioms Shtuka.factorial_dvd_iterated
#print axioms Shtuka.constant_dvd_coeff

namespace Shtuka

variable {R : Type*} [CommRing R] [IsDomain R] [CharZero R]

/-- Removing a generic zero of order k from a series of special order m leaves
a primitive residual factor of special order m-k. Its integral logarithmic
derivative forces the orders to agree, including when p divides m-k. -/
theorem arbitrary_contact_eq (A B : PowerSeries R) (h : PowerSeries.derivative A = A * B)
    (π : R) (hp : Prime (C π)) (m k e : ℕ) (hle : k ≤ m)
    (hf : Associated (C ((m - k).factorial : R)) (C π ^ e))
    (lo : ∀ i < m - k, π ∣ coeff i A) (lead : ¬ π ∣ coeff (m - k) A) :
    k = m := by
  have ha : ¬ C π ∣ A := by
    rintro ⟨D, rfl⟩
    rw [coeff_C_mul] at lead
    exact lead (dvd_mul_right _ _)
  by_contra hne
  have hzero := lo 0 (by omega)
  rw [coeff_zero_eq_constantCoeff_apply] at hzero
  exact lead (hzero.trans (constant_dvd_coeff A B h π hp ha (m - k) e hf))

end Shtuka

#print axioms Shtuka.arbitrary_contact_eq

namespace Shtuka

variable {R F : Type*} [CommRing R] [IsDomain R] [Field F]

omit [IsDomain R] in
/-- Reduction of series modulo a principal residue kernel. -/
theorem reduction_zero (ρ : R →+* F) (π : R) (ker : ∀ x, ρ x = 0 ↔ π ∣ x)
    (A : PowerSeries R) : PowerSeries.map ρ A = 0 ↔ C π ∣ A := by
  constructor
  · intro h
    have hc : ∀ i, π ∣ coeff i A := by
      intro i
      rw [← ker, ← coeff_map, h, map_zero]
    choose f hf using hc
    refine ⟨PowerSeries.mk f, ?_⟩
    apply PowerSeries.ext
    intro i
    rw [coeff_C_mul, coeff_mk, hf]
  · rintro ⟨D, rfl⟩
    apply PowerSeries.ext
    intro i
    rw [coeff_map, coeff_C_mul, map_zero]
    exact (ker _).mpr (dvd_mul_right _ _)

omit [IsDomain R] in
/-- A nonzero generator of the residue kernel remains prime in the series ring. -/
theorem prime_constant (ρ : R →+* F) (π : R) (hn : π ≠ 0)
    (ker : ∀ x, ρ x = 0 ↔ π ∣ x) : Prime (C π) := by
  refine ⟨fun h ↦ hn (C_injective (h.trans (map_zero C).symm)), ?_, ?_⟩
  · intro hu
    have hz := (reduction_zero ρ π ker 1).mpr hu.dvd
    rw [map_one] at hz
    exact one_ne_zero hz
  · intro a b hab
    rw [← reduction_zero ρ π ker, map_mul, mul_eq_zero] at hab
    rwa [← reduction_zero ρ π ker, ← reduction_zero ρ π ker]

/-- Clearing a bounded denominator in the logarithmic derivative equation
does not lose any layers when the residual factor is primitive. -/
theorem integral_log_equation (A D : PowerSeries R) (π : R) (hp : Prime (C π))
    (ha : ¬ C π ∣ A) (t : ℕ) (h : C π ^ t * PowerSeries.derivative A = A * D) :
    ∃ B, PowerSeries.derivative A = A * B := by
  obtain ⟨B, hb⟩ := hp.pow_dvd_of_dvd_mul_left t ha (show C π ^ t ∣ A * D by
    rw [← h]
    exact dvd_mul_right _ _)
  rw [hb, mul_left_comm A] at h
  exact ⟨B, mul_left_cancel₀ (pow_ne_zero t hp.ne_zero) h⟩

end Shtuka

#print axioms Shtuka.reduction_zero
#print axioms Shtuka.prime_constant
#print axioms Shtuka.integral_log_equation

namespace Shtuka

/-- Bounded logarithmic derivative precludes loss of contact in mixed characteristic.
The valuation hypothesis is the uniformizer factorization of nonzero scalars. -/
theorem bounded_contact {R F : Type*} [CommRing R] [IsDomain R] [CharZero R] [Field F]
    (ρ : R →+* F) (π : R) (hn : π ≠ 0) (ker : ∀ x, ρ x = 0 ↔ π ∣ x)
    (valuation : ∀ x : R, x ≠ 0 → ∃ e : ℕ, Associated x (π ^ e))
    (A D : PowerSeries R) (m k t : ℕ) (hle : k ≤ m)
    (lo : ∀ i < m - k, ρ (coeff i A) = 0) (lead : ρ (coeff (m - k) A) ≠ 0)
    (h : C π ^ t * PowerSeries.derivative A = A * D) : k = m := by
  have hp := prime_constant ρ π hn ker
  have ha : ¬ C π ∣ A := by
    intro hd
    apply lead
    rw [← coeff_map, (reduction_zero ρ π ker A).mpr hd, map_zero]
  obtain ⟨B, hb⟩ := integral_log_equation A D π hp ha t h
  obtain ⟨e, he⟩ := valuation ((m - k).factorial : R)
    (Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero _))
  have hf := he.map (C : R →+* PowerSeries R)
  rw [map_pow] at hf
  exact arbitrary_contact_eq A B hb π hp m k e hle hf
    (fun i hi ↦ (ker _).mp (lo i hi)) (fun hd ↦ lead ((ker _).mpr hd))

end Shtuka

#print axioms Shtuka.bounded_contact
