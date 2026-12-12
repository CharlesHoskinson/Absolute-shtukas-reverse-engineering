module

public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Algebraic and order calculations after taking the endpoint logarithms. -/
@[expose] public section
namespace Shtuka.DepthBudget
variable {R : Type} [CommRing R]

theorem even_term (h t : R) :
    (264*h - 384*t) - 2*(-252*h) = 2*(384*h - 192*t) := by ring

theorem eliminate (x y z w a b : R) :
    (a*x+b*z)*w - (a*y+b*w)*z = a*(x*w-y*z) := by ring

theorem paired_order (d e u c : ℤ) (lt : d < e) :
    (2*d-1+u+c)+(e-1+u) < (2*e-1+u+c)+(d-1+u) ∧
    (2*d-1+u+c)+(e-1+u)-(d-1+u) = d+e-1+u+c ∧
    (2*d-1+u+c)+(e-1+u)-(d-1+u)-(e-1+u) = d+c := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem weighted_lower (d e c s t m : ℤ) (lt : d < e)
    (ht : 0 ≤ t) (ms : m ≤ s) (mt : m ≤ t) :
    d+c+s ≤ d+c+s+t-m ∧ d+c+t ≤ d+c+s+t-m ∧ d+c ≤ d+c+s+t-m ∧ d+c+s+t-m < e+c+s+t-m := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem joint_bound (d e c u b : ℤ)
    (test : b+(d-1+u) ≤ (2*d-1+u+c)+(e-1+u)) :
    b ≤ d+e-1+u+c := by linarith

theorem marked_change (i j a b c : R) :
    (i+2*j)*(b-c) - i*(3*(b+c)) + 2*i*(a+b+c) =
      2*(i*a+j*b+(-i-j)*c) := by ring

theorem mark_determinant (i j : R) :
    (i+2*j)*2 - (-2*i)*(-1) = 4*j := by ring

theorem index_zero (a t : ℤ) (global : a ≤ 0) (dual : t ≤ 0) (pairing : 0 ≤ a+t) :
    a = 0 ∧ t = 0 := by constructor <;> linarith

end Shtuka.DepthBudget
#print axioms Shtuka.DepthBudget.even_term
#print axioms Shtuka.DepthBudget.eliminate
#print axioms Shtuka.DepthBudget.paired_order
#print axioms Shtuka.DepthBudget.weighted_lower
#print axioms Shtuka.DepthBudget.joint_bound

#print axioms Shtuka.DepthBudget.marked_change
#print axioms Shtuka.DepthBudget.mark_determinant
#print axioms Shtuka.DepthBudget.index_zero
