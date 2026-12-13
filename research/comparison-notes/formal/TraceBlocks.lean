import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.NormNum

namespace TraceBlocks

theorem nine (a n : ℕ) (h : a ∣ 4 * 3^n) (ha : 12 < a) : 9 ∣ a := by
  have small (b : ℕ) (hb : b ∣ 4 * 3^n) (hn : ¬3 ∣ b) : b ≤ 4 := by
    have hc := (Nat.prime_three.coprime_iff_not_dvd.mpr hn).symm.pow_right n
    exact Nat.le_of_dvd (by decide) (hc.dvd_of_dvd_mul_right hb)
  have h3 : 3 ∣ a := by
    by_contra hn
    have := small a h hn
    omega
  obtain ⟨b, rfl⟩ := h3
  have hb : b ∣ 4 * 3^n := dvd_trans (dvd_mul_left _ _) h
  by_contra hn
  have := small b hb (by omega)
  omega

/-- A cube root of a norm-one unit leads to adjacent factors differing by three. -/
theorem cube (a f n : ℕ) (hn : 0 < n) (ha : 0 < a) (hf : 2 ≤ f)
    (hd : f = a+3 ∨ a = f+3) (he : a * f^2 = 4 * 3^n) :
    (a = 3 ∧ f = 6 ∧ n = 3) ∨ (a = 9 ∧ f = 6 ∧ n = 4) ∨
    (a = 12 ∧ f = 9 ∧ n = 5) := by
  have da : a ∣ 4 * 3^n := he ▸ dvd_mul_right _ _
  have df : f ∣ 4 * 3^n := by
    rw [← he, pow_two]
    exact dvd_mul_of_dvd_right (dvd_mul_right _ _) _
  have h : a ≤ 15 := by
    by_contra! hu
    have := nine a n da (by omega)
    have := nine f n df (by omega)
    omega
  have h3 : 3 ∣ a * f^2 := by
    rw [he]
    exact dvd_mul_of_dvd_right (dvd_pow (dvd_refl 3) hn.ne') _
  have ht : 3 ∣ a := by
    rcases Nat.prime_three.dvd_mul.mp h3 with h | h
    · exact h
    have := Nat.prime_three.dvd_of_dvd_pow h
    omega
  have hh : a = 3 ∨ a = 6 ∨ a = 9 ∨ a = 12 ∨ a = 15 := by omega
  have hl : n ≤ 6 := by
    by_contra! hu
    have hpow := Nat.pow_le_pow_right (by decide : 0 < 3) (show 7 ≤ n by omega)
    have hff := Nat.pow_le_pow_left (show f ≤ 18 by omega) 2
    have hh' := Nat.mul_le_mul h hff
    omega
  have ff : f = a+3 ∨ f = a-3 := by omega
  rcases hh with rfl | rfl | rfl | rfl | rfl <;>
    rcases ff with rfl | rfl <;> interval_cases n <;> norm_num at he <;> norm_num

end TraceBlocks
