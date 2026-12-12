module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-!
# Local and global estimates for the auxiliary polynomial

Inputs include the coefficient valuation equality for a primitive polynomial,
the summed local budget and the analytic upper bounds.
-/

@[expose] public section
namespace Shtuka.AlgebraicBudget

theorem riccati (x y z : ℚ)
    (h : x*(x-1)-2*x*(x-1)*z-(x-y)^2 = 0) :
    2*x*(1-x)*z = x-2*x*y+y^2 := by linarith

theorem sylvester (n d e : ℤ) (hd : d ≤ n) (he : e ≤ n+1) :
    e*n + d*(n+1)-d*e ≤ n*(n+1) := by
  linarith [mul_nonneg (sub_nonneg.mpr hd) (sub_nonneg.mpr he)]

theorem local_budget (w lead rest eval selected credit : ℚ)
    (gauss : lead + rest = 0) (other : w*rest ≤ eval)
    (h : credit ≤ selected) :
    credit ≤ w*lead + eval + selected := by
  have h0 : w*lead + w*rest = 0 := by rw [← mul_add, gauss, mul_zero]
  linarith

theorem good (v d r R : ℤ) (hd : 0 ≤ d) (hr : r ≤ R) (hv : v < 2*d) :
    2*r*d+v < (2*R+2)*d := by
  linarith [mul_le_mul_of_nonneg_right hr hd]

theorem global_budget (s n t : ℝ) (hn : 0 < n)
    (h : 4*n^2*s ≤ 40*n*t) :
    n*s ≤ 10*t := by
  apply le_of_mul_le_mul_left _ hn
  linarith

theorem rate (s n t l : ℝ) (hs : 0 ≤ s) (hl : 0 < l)
    (hn : s ≤ 2000*l*n) (ht : n*s ≤ 10*t) :
    s^2 ≤ 20000*l*t := by
  linarith [mul_le_mul_of_nonneg_right hn hs, mul_le_mul_of_nonneg_left ht hl.le]

end Shtuka.AlgebraicBudget
#print axioms Shtuka.AlgebraicBudget.riccati
#print axioms Shtuka.AlgebraicBudget.sylvester
#print axioms Shtuka.AlgebraicBudget.local_budget
#print axioms Shtuka.AlgebraicBudget.good
#print axioms Shtuka.AlgebraicBudget.global_budget
#print axioms Shtuka.AlgebraicBudget.rate
