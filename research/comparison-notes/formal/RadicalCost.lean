module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Algebra.Prime.Defs
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Arithmetic consequences of the valuation, support and potential estimates.
The field, determinant, and prime-distribution statements are external inputs. -/
@[expose] public section
namespace Shtuka.RadicalCost

theorem indexDvd (l e k v : ℤ) (hl : Prime l) (hk : ¬ l ∣ k)
    (hv : e*k = l*v) : l ∣ e :=
  (hl.dvd_or_dvd (show l ∣ e*k from ⟨v,hv⟩)).resolve_right hk

theorem differentWeight (l e f δ : ℝ) (hl : 0 ≤ l) (he : l ≤ e)
    (hf : 0 ≤ f) (hd : e-1 ≤ δ) : (l-1)*(e*f) ≤ l*(δ*f) := by
  have h := mul_le_mul_of_nonneg_left hd hl
  have t : (l-1)*e ≤ l*δ := by linarith
  simpa only [mul_assoc] using mul_le_mul_of_nonneg_right t hf

theorem newlySeen (l x u t j o : ℝ) (hl : 2 ≤ l) (hu : 0 ≤ u)
    (ht : (l-1)*x-l*u ≤ l*t) (ho : o ≤ u)
    (hs : t ≤ (l-1)*(j+o)) : x ≤ l*j+2*l*u := by
  have hp : 0 < l-1 := by linarith
  have hn : 0 ≤ l := by linarith
  have ha := mul_le_mul_of_nonneg_left hs hn
  have hb := mul_le_mul_of_nonneg_left ho (mul_nonneg hn hp.le)
  have hc := mul_nonneg (mul_nonneg hn (show 0 ≤ l-2 by linarith)) hu
  apply le_of_mul_le_mul_left _ hp
  linarith only [ha,hb,hc,ht]

theorem doubledPenalty (w b ε : ℝ) (h : b ≤ ε*w) :
    (w-b)+2*b ≤ (1+ε)*w := by linarith

theorem meanBound (l d x z loss : ℝ) (hl : 2 ≤ l)
    (h : (l-1)*x-loss ≤ l*(l-1)*d*z) :
    x ≤ l*d*z + loss/(l-1) := by
  have hp : 0 < l-1 := by linarith
  rw [← sub_le_iff_le_add', le_div_iff₀ hp]
  linarith only [h]

theorem quadraticDifference (u v : ℤ) :
    (u+v)^2-4*(u*v) = (u-v)^2 := by ring

end Shtuka.RadicalCost
#print axioms Shtuka.RadicalCost.indexDvd
#print axioms Shtuka.RadicalCost.differentWeight
#print axioms Shtuka.RadicalCost.newlySeen
#print axioms Shtuka.RadicalCost.doubledPenalty
#print axioms Shtuka.RadicalCost.meanBound
#print axioms Shtuka.RadicalCost.quadraticDifference
