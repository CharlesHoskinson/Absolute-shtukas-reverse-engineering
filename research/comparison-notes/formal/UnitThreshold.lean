module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith

/-!
# Sharp boundary of the real splitting interval

The two nonvanishing period ratios are external transcendence inputs.
The integer count uses lower and upper strict cutoffs supplied by enclosure.
-/

@[expose] public section

namespace Shtuka

/-- The signs of both period ratios determine the open interval. -/
theorem below_unit (g h x : ℝ) (hgh : g < h) :
    |((g + h) / 2 - x) / ((h - g) / 2)| < 1 ↔ g < x ∧ x < h := by
  have hw : 0 < (h - g) / 2 := by linarith
  rw [abs_lt, lt_div_iff₀ hw, div_lt_iff₀ hw]
  constructor <;> rintro ⟨a,b⟩ <;> constructor <;> linarith

/-- On a real model, dividing the periods by a real and an imaginary period
gives the two real ratios z - c and z + c. -/
theorem period_boundary (z c : ℝ) (hc : 0 < c) (ha : z - c ≠ 0) (hb : z + c ≠ 0) :
    |z / c| ≠ 1 := by
  intro h
  rw [abs_div, abs_of_pos hc, div_eq_iff hc.ne', one_mul] at h
  rcases le_total 0 z with hz | hz
  · rw [abs_of_nonneg hz] at h
    exact ha (by linarith)
  · rw [abs_of_nonpos hz] at h
    exact hb (by linarith)

/-- The strict thresholds are the last forbidden index on the left and
the negative of the first forbidden index on the right. -/
theorem progression_window (left right : ℝ) (a c k : ℤ)
    (ha : (a : ℝ) < left) (ha' : left < (a : ℝ) + 1)
    (hc : (c : ℝ) < -right) (hc' : -right < (c : ℝ) + 1) :
    left < (k : ℝ) ∧ (k : ℝ) < right ↔ a < k ∧ k < -c := by
  constructor
  · rintro ⟨hl,hr⟩
    have h1 : (a : ℝ) < k := lt_trans ha hl
    have h2 : (k : ℝ) < ↑(-c) := by rw [Int.cast_neg]; linarith
    exact ⟨Int.cast_lt.mp h1, Int.cast_lt.mp h2⟩
  · rintro ⟨hl,hr⟩
    have h1 : ((a + 1 : ℤ) : ℝ) ≤ k := Int.cast_le.mpr (by omega)
    have h2 : ((k + 1 : ℤ) : ℝ) ≤ ↑(-c) := Int.cast_le.mpr (by omega)
    rw [Int.cast_add, Int.cast_one] at h1
    rw [Int.cast_add, Int.cast_one, Int.cast_neg] at h2
    constructor <;> linarith

/-- A reduced coefficient at the end of the multiplicative chain must
supply one extra factor after removing the power isogeny degree. -/
theorem power_chain {R : Type*} [CommRing R] (p x : R) (n : ℕ) :
    (∃ y, p ∣ y ∧ x = p ^ n * y) ↔ p ^ (n + 1) ∣ x := by
  rw [pow_succ]
  constructor
  · rintro ⟨y, ⟨z, rfl⟩, rfl⟩
    exact ⟨z, (mul_assoc _ _ _).symm⟩
  · rintro ⟨z, rfl⟩
    exact ⟨p * z, dvd_mul_right _ _, mul_assoc _ _ _⟩

end Shtuka

#print axioms Shtuka.below_unit
#print axioms Shtuka.period_boundary
#print axioms Shtuka.progression_window
#print axioms Shtuka.power_chain
