module

public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Basic.Real.Basic

/-! Local valuation and determinant identities. The geometric hypotheses are external. -/
@[expose] public section
namespace Shtuka.TraceBlock

theorem lattice (d q x : ℤ) (s : ℚ) (hq : (q : ℚ) ≤ s)
    (hq' : s < (q : ℚ)+1) :
    (0 ≤ (x : ℚ) + d + s) ↔ -(d+q) ≤ x := by
  constructor
  · intro h
    by_contra! hn
    have h1 : x + d + q ≤ -1 := by omega
    have h2 : (x : ℚ) + d + q ≤ -1 := by exact_mod_cast h1
    linarith
  · intro h
    have h1 : 0 ≤ x + d + q := by omega
    have h2 : (0 : ℚ) ≤ x + d + q := by exact_mod_cast h1
    linarith

theorem dual (q d : ℤ) : -(-(d+q)) - d = q := by omega

theorem tameBound (e t n D r : ℚ) (ht : 0 < t) (he : 0 < e)
    (hr : 0 ≤ r) (h : t*D + r = e*(t-1) + e*t*n) :
    D < e*n + e := by
  apply lt_of_mul_lt_mul_left _ ht.le
  nlinarith

theorem primal (d e n : ℤ) (b : ℚ) (hb : b < 1) (hd : d < e*n+e) :
    (d : ℚ) + b < e*(n : ℚ)+e := by
  have h : d + 1 ≤ e*n+e := by omega
  have h' : (d : ℚ) + 1 ≤ e*(n : ℚ)+e := by exact_mod_cast h
  linarith

theorem determinant (d q s : ℚ) :
    2*(d+q)-d-2*s = d+2*(q-s) := by ring

theorem archCorrection (logN delta mass cost : ℚ)
    (h : delta ≤ logN + cost) :
    delta/2 + mass + logN - logN/2 ≤ mass + logN + cost/2 := by linarith

theorem reductionTwo {K : Type*} [Field K] (u x y : K) (hu : u^3=2) :
    (1+2*y)^2 - ((u^2*x)^3 + 1) = 4*(y^2+y-x^3) := by
  linear_combination -(u^3+2)*x^3 * hu

theorem reductionThree {K : Type*} [Field K] (u x y : K) (hu : u^4=3) :
    (u^3*y)^2 - ((u^2*x-1)^3 + 1) =
    u^6*(y^2 - (x^3-u^2*x^2+x)) := by
  linear_combination (u^2*x-u^4*x^2) * hu

end Shtuka.TraceBlock
#print axioms Shtuka.TraceBlock.lattice
#print axioms Shtuka.TraceBlock.dual
#print axioms Shtuka.TraceBlock.tameBound
#print axioms Shtuka.TraceBlock.primal
#print axioms Shtuka.TraceBlock.determinant
#print axioms Shtuka.TraceBlock.archCorrection
#print axioms Shtuka.TraceBlock.reductionTwo
#print axioms Shtuka.TraceBlock.reductionThree

namespace Shtuka.TraceBlock

theorem conductorCorrection (s a b D c : ℝ) (h : s ≤ -a)
    (hg : s ≤ b-D) (hb : 0 ≤ b) (ha : 0 ≤ a)
    (hc : 0 ≤ c) (hc' : c ≤ 1) :
    s + c * max 0 D ≤ -(1-c)*a + c*b := by
  have h' : s + max 0 D ≤ b := by
    rcases le_total 0 D with hd|hd
    · rw [max_eq_right hd]; linarith
    · rw [max_eq_left hd]; linarith
  nlinarith [mul_le_mul_of_nonneg_left h (sub_nonneg.mpr hc'),
    mul_le_mul_of_nonneg_left h' hc]

end Shtuka.TraceBlock
#print axioms Shtuka.TraceBlock.conductorCorrection
