module

public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Basic.Real.Basic

/-! Algebra and inequalities for the boundary index. The arithmetic
comparison inputs and the sieve are outside the formal statements. -/
@[expose] public section
namespace Shtuka.CriticalBoundary

theorem last_digit (d s b : ℤ) (cube : d-5 ≤ s)
    (contract : b+3 ≤ d-s) : b ≤ 2 := by linarith

theorem height_loss (a t m : ℤ) (global : a ≤ 0)
    (mixed : t ≤ max m 6) : a+t ≤ max m 6 := by linarith

theorem deep_exact (t m : ℤ) (lo : m ≤ t) (hi : t ≤ max m 2)
    (deep : 2 ≤ m) : t=m := by
  rw [max_eq_left deep] at hi
  exact le_antisymm hi lo

theorem saturated_order (m b : ℤ) : b+m-min b m = max m b := by
  rcases le_total b m with h | h
  · rw [min_eq_left h, max_eq_left h]
    ring
  · rw [min_eq_right h, max_eq_right h]
    ring

theorem critical_replacement {R : Type} [CommRing R] (x z u p r y : R)
    (bottom : z-u*x = p*y) :
    z-u*(x-p*r*z) = p*(y+u*r*z) := by
  calc
    _ = (z-u*x)+p*(u*r*z) := by ring
    _ = _ := by rw [bottom]; ring

theorem gap (n : ℤ) (hn : 2 ≤ n) : n^5-(n-2)^5 ≤ 10*n^4 := by
  have h : 0 ≤ (n-2)^2 := sq_nonneg _
  have h3 := mul_nonneg (sub_nonneg.mpr hn) h
  nlinarith [sq_nonneg (n-2)]

theorem witness (j : ℤ) :
    (5+242*j)^5-(3+242*j)^5 = 99 + 121 * (23 + 5440*j + 474320*j^2 +
      18740480*j^3 + 283449760*j^4) := by ring

theorem degree_bound (h l r i deg error c cost : ℝ)
    (height : h = 5*l) (radical : r ≤ c+4*l+cost)
    (idx : c ≤ i+cost) (comparison : deg ≤ r-h-i+error) :
    deg ≤ -h/5+error+2*cost := by linarith

theorem sieve_margin (x : ℝ) (large : 3 ≤ x) :
    6*(100*x)+8*10000+2 < 1000000*x/36 := by linarith

theorem stronger_degree (h l r i deg error c cost : ℝ)
    (height : h = 5*l) (radical : r ≤ c+4*l-2*l/3+cost)
    (idx : c ≤ i+cost) (comparison : deg ≤ r-h-i+error) :
    deg ≤ -h/3+error+2*cost := by linarith

end Shtuka.CriticalBoundary
#print axioms Shtuka.CriticalBoundary.last_digit
#print axioms Shtuka.CriticalBoundary.height_loss
#print axioms Shtuka.CriticalBoundary.deep_exact
#print axioms Shtuka.CriticalBoundary.saturated_order
#print axioms Shtuka.CriticalBoundary.critical_replacement
#print axioms Shtuka.CriticalBoundary.gap
#print axioms Shtuka.CriticalBoundary.witness
#print axioms Shtuka.CriticalBoundary.degree_bound
#print axioms Shtuka.CriticalBoundary.sieve_margin
#print axioms Shtuka.CriticalBoundary.stronger_degree
