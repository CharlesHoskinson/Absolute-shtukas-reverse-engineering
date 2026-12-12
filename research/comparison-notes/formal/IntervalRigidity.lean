module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination

/-! Conditional inequalities in the recurrence argument, the unit circle
filter and the propagation of affine data to one more point. -/
@[expose] public section
namespace Shtuka.IntervalRigidity

theorem mix (a b c t y : ℝ) (ht : 0 ≤ t) (hu : t ≤ 2)
    (h₁ : b+t*y ≤ c) (h₂ : a+(t-2)*y ≤ c) :
    b+t/2*(a-b) ≤ c := by
  linarith only [mul_le_mul_of_nonneg_left h₁ (show 0 ≤ 1-t/2 by linarith), mul_le_mul_of_nonneg_left h₂ (show 0 ≤ t/2 by linarith)]

theorem threshold (v u : ℝ) (hu : 0 < u) (hv : u ≤ v) :
    2*v/3 ≤ 2*u/3 + (v^2-u^2)/u^2*(v-2*u/3) := by
  have hp : 0 < u^2 := by nlinarith
  have hd : 0 ≤ (v-u)^2*(3*v+4*u) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  rw [← sub_le_iff_le_add', div_mul_eq_mul_div, le_div_iff₀ hp]
  linarith only [hd]

theorem filterSmall (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 3/4) :
    64*a^2*(1-a)*(3-4*a) ≤ 9 := by
  have h : a*(1-a) ≤ 1/4 := by nlinarith [sq_nonneg (a-1/2)]
  have g : a*(3-4*a) ≤ 9/16 := by nlinarith [sq_nonneg (a-3/8)]
  have p : 0 ≤ a*(3-4*a) := mul_nonneg ha (by linarith)
  linarith only [mul_le_mul_of_nonneg_right h p,g]

theorem filterLarge (a : ℝ) (ha : 3/4 ≤ a) (hb : a ≤ 1) :
    64*a^2*(1-a)*(4*a-3) ≤ 9 := by
  have h : a^2*(1-a) ≤ 9/64 := by
    have p : 0 ≤ (4*a-3)*(16*a^2-4*a-3) :=
      mul_nonneg (by linarith) (by nlinarith)
    linarith
  have g : 0 ≤ a^2*(1-a) := mul_nonneg (sq_nonneg _) (by linarith)
  linarith only [mul_le_mul_of_nonneg_left (show 4*a-3 ≤ 1 by linarith) g,h]

theorem transfer (m f g a b x y : ℤ) (hx : m ∣ x-y)
    (hf : m ∣ f-g) (hg : g = a*y+b) : m ∣ f-(a*x+b) := by
  convert dvd_sub hf (dvd_mul_of_dvd_right hx a) using 1
  rw [hg]
  ring

end Shtuka.IntervalRigidity
#print axioms Shtuka.IntervalRigidity.mix
#print axioms Shtuka.IntervalRigidity.threshold
#print axioms Shtuka.IntervalRigidity.filterSmall
#print axioms Shtuka.IntervalRigidity.filterLarge
#print axioms Shtuka.IntervalRigidity.transfer
