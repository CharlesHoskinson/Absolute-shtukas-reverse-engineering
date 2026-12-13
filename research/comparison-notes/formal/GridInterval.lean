import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace GridInterval

/-- The larger powered ratio cannot grow more slowly than the ratio itself. -/
theorem width (A r s ε : ℝ) (n : ℕ) (hA : 0 ≤ A) (hr : 0 ≤ r) (hrs : r ≤ s)
    (hmin : 1 ≤ 4 * (A * r^(n+1))) (hlo : 1 - ε ≤ A * r^(n+1))
    (hhi : A * s^(n+1) ≤ 1 + ε) :
    s - r ≤ 8 * ε * r := by
  have hm : A * r^(n+1) * s ≤ A * s^(n+1) * r := by
    have h := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hr hrs n)
      (mul_nonneg (mul_nonneg hA hr) (hr.trans hrs))
    rw [pow_succ, pow_succ]
    linarith only [h]
  have hgap := mul_le_mul_of_nonneg_right hmin (sub_nonneg.mpr hrs)
  have hdiff := mul_le_mul_of_nonneg_right (sub_le_sub hhi hlo) hr
  linarith only [hm, hgap, hdiff]

/-- Summing uniform spacing along an ordered list counts the entire residue class. -/
theorem count (p : ℕ → ℝ) (n : ℕ) (δ W : ℝ)
    (step : ∀ i < n, p i + δ ≤ p (i+1)) (span : p n - p 0 ≤ W) :
    (n : ℝ) * δ ≤ W := by
  have aux : ∀ k ≤ n, p 0 + (k : ℝ) * δ ≤ p k := by
    intro k
    induction k with
    | zero => intro; simp
    | succ k ih =>
      intro hk
      have h := step k hk
      have h' := ih (Nat.le_of_succ_le hk)
      rw [Nat.cast_succ]
      linarith only [h, h']
  linarith only [aux n le_rfl, span]

end GridInterval

#print axioms GridInterval.width
#print axioms GridInterval.count
