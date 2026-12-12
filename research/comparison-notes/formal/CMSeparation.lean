module

public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Basic.Real.Basic

/-!
# Integer exclusions and the real distance estimate at the quadratic anchor

The input congruences and Bezout witnesses are explicit. Analytic derivative
bounds for the Hodge projection are proved separately in the accompanying note.
-/

@[expose] public section

namespace Shtuka.CM

def norm (l h : ℤ) := l^2 - 6*l*h + h^2

def gap (l h u : ℤ) := 4*u-h-l

/-- Factorization at the two outer marks. -/
theorem outer (l h u : ℤ) :
    gap l h u ^ 2 - norm l h = 8*(2*u^2-u*(h+l)+l*h) := by
  unfold gap norm
  ring

/-- Factorization at the middle mark. -/
theorem middle (l h u : ℤ) :
    gap l h u ^ 2 + norm l h = 2*((h-l)^2+4*u*(2*u-h-l)) := by
  unfold gap norm
  ring

/-- Cancellation modulo a divisor using a Bezout witness. -/
theorem cancel_sq (q x a b c : ℤ) (h : a*q + b*x = 1)
    (hd : q ∣ c*x^2) : q ∣ c := by
  obtain ⟨k,hk⟩ := hd
  refine ⟨c*a*(a*q + 2*b*x) + b^2*k, ?_⟩
  calc
    c = c*(a*q + b*x)^2 := by rw [h]; ring
    _ = q*(c*a*(a*q + 2*b*x)) + b^2*(c*x^2) := by ring
    _ = _ := by rw [hk]; ring

/-- The negative square exception fails at the H modulus. -/
theorem not_neg_square (l h u q a b : ℤ) (hq : 1 < q) (cop : a*q + b*(h-l) = 1)
    (du : q ∣ u) : gap l h u ^ 2 ≠ -norm l h := by
  intro he
  have hz : 1*(h-l)^2 = u*(4*h+4*l-8*u) := by
    unfold gap norm at he
    linarith only [he]
  have hd : q ∣ 1*(h-l)^2 := by rw [hz]; exact dvd_mul_of_dvd_left du _
  have hl := Int.le_of_dvd (by decide : (0:ℤ) < 1) (cancel_sq q (h-l) a b 1 cop hd)
  omega

/-- The positive square exception fails at the R modulus, including even R. -/
theorem not_square (l h u q a b : ℤ) (hq : 1 < q) (cop : a*q + b*h = 1)
    (du : q ∣ h-u) : gap l h u ^ 2 ≠ norm l h := by
  intro he
  have hz : 1*h^2 = (h-u)*(2*u+h-l) := by
    unfold gap norm at he
    linarith only [he]
  have hd : q ∣ 1*h^2 := by rw [hz]; exact dvd_mul_of_dvd_left du _
  have hl := Int.le_of_dvd (by decide : (0:ℤ) < 1) (cancel_sq q h a b 1 cop hd)
  omega

/-- The midpoint-radius lower bound applied to the whole CRT progression. -/
theorem band_bound (x k lo hi c B : ℝ) (cl : lo ≤ c) (ch : c ≤ hi)
    (h : B ≤ |x + (lo+hi)/2*k|) :
    B - (hi-lo)/2 * |k| ≤ |x + c*k| := by
  have hc : |(lo+hi)/2 - c| ≤ (hi-lo)/2 := by
    rw [abs_le]
    constructor <;> linarith
  have hx : x + (lo+hi)/2*k = x + c*k + ((lo+hi)/2 - c)*k := by ring
  rw [hx] at h
  have hu := abs_add_le (x+c*k) (((lo+hi)/2-c)*k)
  rw [abs_mul] at hu
  linarith only [h, hu, mul_le_mul_of_nonneg_right hc (abs_nonneg k)]

end Shtuka.CM

#print axioms Shtuka.CM.outer
#print axioms Shtuka.CM.middle
#print axioms Shtuka.CM.cancel_sq
#print axioms Shtuka.CM.not_neg_square
#print axioms Shtuka.CM.not_square
#print axioms Shtuka.CM.band_bound
