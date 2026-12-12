import Contact
import Formula

open PowerSeries
namespace Shtuka
variable {K : Type*} [Field K] {p : ℕ} [CharP K p]
Theorem read_multiplicity_dvd. ⟬∀ (A B : PowerSeries K)
    (r : ℕ)
    (_h : PowerSeries.derivative A = A * B)
    (_lo : ∀ i < r, coeff i A = 0)
    (_lead : coeff r A ≠ 0),
    p ∣ r⟭ is true.
Proof. By [exact «multiplicity_dvd»].

Theorem read_contact_eq. ⟬∀ (A B : PowerSeries K)
    (k : ℕ)
    (_hk : 0 < k)
    (_hle : k ≤ p)
    (_h : PowerSeries.derivative A = A * B)
    (_lo : ∀ i < p - k, coeff i A = 0)
    (_lead : coeff (p - k) A ≠ 0),
    k = p⟭ is true.
Proof. By [exact «contact_eq»].

end Shtuka
namespace Shtuka
variable {R : Type*} [CommRing R]
Theorem read_dvd_iterated. ⟬∀ (A B : PowerSeries R)
    (_h : PowerSeries.derivative A = A * B)
    (n : ℕ),
    A ∣ PowerSeries.derivative^[n] A⟭ is true.
Proof. By [exact «dvd_iterated»].

Theorem read_factorial_dvd_iterated. ⟬∀ (A : PowerSeries R) (n : ℕ), C (n.factorial : R) ∣ PowerSeries.derivative^[n] A⟭ is true.
Proof. By [exact «factorial_dvd_iterated»].

variable [IsDomain R] [CharZero R]
Theorem read_constant_dvd_coeff. ⟬∀ (A B : PowerSeries R)
    (_h : PowerSeries.derivative A = A * B)
    (π : R)
    (_hp : Prime (C π))
    (_ha : ¬ C π ∣ A) (n e : ℕ)
    (_hf : Associated (C (n.factorial : R)) (C π ^ e)),
    constantCoeff A ∣ coeff n A⟭ is true.
Proof. By [exact «constant_dvd_coeff»].

end Shtuka
namespace Shtuka
variable {R : Type*} [CommRing R] [IsDomain R] [CharZero R]
Theorem read_arbitrary_contact_eq. ⟬∀ (A B : PowerSeries R)
    (_h : PowerSeries.derivative A = A * B)
    (π : R)
    (_hp : Prime (C π)) (m k e : ℕ)
    (_hle : k ≤ m)
    (_hf : Associated (C ((m - k).factorial : R)) (C π ^ e))
    (_lo : ∀ i < m - k, π ∣ coeff i A)
    (_lead : ¬ π ∣ coeff (m - k) A),
    k = m⟭ is true.
Proof. By [exact «arbitrary_contact_eq»].

end Shtuka
namespace Shtuka
variable {R F : Type*} [CommRing R] [IsDomain R] [Field F]
omit [IsDomain R] in
Theorem read_reduction_zero. ⟬∀
    (ρ : R →+* F)
    (π : R)
    (_ker : ∀ x, ρ x = 0 ↔ π ∣ x)
    (A : PowerSeries R),
    PowerSeries.map ρ A = 0 ↔ C π ∣ A⟭ is true.
Proof. By [exact «reduction_zero»].

omit [IsDomain R] in
Theorem read_prime_constant. ⟬∀ (ρ : R →+* F) (π : R) (_hn : π ≠ 0) (_ker : ∀ x, ρ x = 0 ↔ π ∣ x), Prime (C π)⟭ is true.
Proof. By [exact «prime_constant»].

Theorem read_integral_log_equation. ⟬∀ (A D : PowerSeries R)
    (π : R)
    (_hp : Prime (C π))
    (_ha : ¬ C π ∣ A)
    (t : ℕ)
    (_h : C π ^ t * PowerSeries.derivative A = A * D),
    ∃ B, PowerSeries.derivative A = A * B⟭ is true.
Proof. By [exact «integral_log_equation»].

end Shtuka
namespace Shtuka
Theorem read_bounded_contact. ⟬∀ {R F : Type*} [CommRing R] [IsDomain R] [CharZero R] [Field F]
    (ρ : R →+* F)
    (π : R)
    (_hn : π ≠ 0)
    (_ker : ∀ x, ρ x = 0 ↔ π ∣ x)
    (_valuation : ∀ x : R, x ≠ 0 → ∃ e : ℕ, Associated x (π ^ e)) (A D : PowerSeries R) (m k t : ℕ)
    (_hle : k ≤ m)
    (_lo : ∀ i < m - k, ρ (coeff i A) = 0)
    (_lead : ρ (coeff (m - k) A) ≠ 0)
    (_h : C π ^ t * PowerSeries.derivative A = A * D),
    k = m⟭ is true.
Proof. By [exact @«bounded_contact»].

end Shtuka
