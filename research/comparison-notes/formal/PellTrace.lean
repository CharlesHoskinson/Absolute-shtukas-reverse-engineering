import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PellTrace

/-- A divisor of twice a power of three which exceeds two has a factor of three. -/
theorem factor (q m : ℕ) (h : q ∣ 2 * 3^m) (hq : 2 < q) : 3 ∣ q := by
  by_contra hn
  have hc := (Nat.prime_three.coprime_iff_not_dvd.mpr hn).symm.pow_right m
  have hd : q ∣ 2 := hc.dvd_of_dvd_mul_right h
  exact (not_le.mpr hq) (Nat.le_of_dvd (by decide) hd)

/-- The normalized odd traces of a unit of trace t. -/
def Traces (t : ℕ) (q : ℕ → ℕ) : Prop :=
  q 0 = 1 ∧ q 1 + 3 = t^2 ∧ ∀ i, q (i+2) + q i + 2*q (i+1) = t^2*q (i+1)

theorem growth (t : ℕ) (q : ℕ → ℕ) (ht : 3 ≤ t) (hq : Traces t q) (i : ℕ) :
    q i < q (i+1) ∧ 2 < q (i+1) := by
  obtain ⟨a,b,c⟩ := hq
  have h : 9 ≤ t^2 := by nlinarith
  induction i with
  | zero => change q 0 < q 1 ∧ 2 < q 1; omega
  | succ i ih =>
    have e := c i
    have g := Nat.mul_le_mul_right (q (i+1)) h
    change q (i+1) < q (i+2) ∧ 2 < q (i+2)
    omega

theorem residue (t : ℕ) (q : ℕ → ℕ) (ht : 3 ∣ t) (hq : Traces t q) (i : ℕ) :
    3 ∣ q i ↔ 3 ∣ 2*i+1 := by
  obtain ⟨a,b,c⟩ := hq
  have h : 3 ∣ t^2 := dvd_pow ht (by decide)
  have step (n : ℕ) : 3 ∣ q (n+2) + q n + 2*q (n+1) := by
    rw [c n]
    exact dvd_mul_of_dvd_left h _
  have aux (n : ℕ) : 3 ∣ q (n+3) + q n := by
    have u := step n
    have v := step (n+1)
    change 3 ∣ q (n+3) + q (n+1) + 2*q (n+2) at v
    omega
  induction i using Nat.strong_induction_on with
  | h n ih =>
    have z := step 0
    change 3 ∣ q 2 + q 0 + 2*q 1 at z
    match n with
    | 0 | 1 | 2 => omega
    | k+3 =>
      have hh := ih k (by omega)
      have hu := aux k
      omega

theorem square_mod (t : ℕ) (h : ¬3 ∣ t) : ∃ k, t^2 = 3*k + 1 := by
  obtain ⟨k, hk⟩ : (∃ k, t = 3*k+1 ∨ t = 3*k+2) := ⟨t/3, by omega⟩
  rcases hk with rfl | rfl
  · exact ⟨3*k^2+2*k, by ring⟩
  · exact ⟨3*k^2+4*k+1, by ring⟩

theorem even_excluded (t u : ℕ) (hu : u + 2 = t^2) : ¬3 ∣ u := by
  by_cases h : 3 ∣ t
  · have := dvd_pow h (by decide : 2 ≠ 0)
    omega
  · obtain ⟨k,hk⟩ := square_mod t h
    omega

theorem trace_factor (t : ℕ) (q : ℕ → ℕ) (hq : Traces t q) (i : ℕ)
    (h : 3 ∣ t*q i) : 3 ∣ t := by
  by_contra hn
  obtain ⟨k,hk⟩ := square_mod t hn
  obtain ⟨a,b,c⟩ := hq
  have aux (n : ℕ) : q n % 3 = 1 ∧ q (n+1) % 3 = 1 := by
    induction n with
    | zero => change q 0 % 3 = 1 ∧ q 1 % 3 = 1; omega
    | succ n ih =>
      change q (n+1) % 3 = 1 ∧ q (n+2) % 3 = 1
      have e := c n
      rw [hk, add_mul, one_mul, mul_assoc] at e
      omega
  have := (Nat.prime_three.dvd_mul.mp h).resolve_left hn
  have := (aux i).1
  omega

theorem exception (t m : ℕ) (q : ℕ → ℕ) (ht : 3 ≤ t)
    (hq : Traces t q) (i : ℕ) (hp : (2*i+1).Prime) (he : t*q i = 2*3^m) :
    2*i+1 = 3 ∧ t = 3 ∧ m = 2 := by
  have hi : 2 < q i := by
    cases i with
    | zero => have := hp.two_le; omega
    | succ i => exact (growth t q ht hq i).2
  have hd := trace_factor t q hq i (factor _ m (dvd_of_eq he) (by nlinarith))
  have h3 := (residue t q hd hq i).mp (factor _ m (he ▸ dvd_mul_left (q i) t) hi)
  have heq := (Nat.dvd_prime hp).mp h3
  have ii : i = 1 := by omega
  subst i
  obtain ⟨k,hk⟩ := hd
  have e := hq.2.1
  have hk' : q 1 + 3 = 9*k^2 := by rw [e,hk]; ring
  let u := q 1 / 3
  have hu : q 1 = 3*u := by unfold u; omega
  have hl : u ≤ 2 := by
    by_contra! hu'
    have dd : u ∣ 2*3^m := by rw [← he,hu]; exact dvd_mul_of_dvd_right (dvd_mul_left _ _) _
    have := factor u m dd hu'
    omega
  have tt : t = 3 := by nlinarith
  have mm : 3^m = (3:ℕ)^2 := by rw [tt] at e he; omega
  exact ⟨rfl,tt,Nat.pow_right_injective (by decide : 2 ≤ 3) mm⟩

end PellTrace
