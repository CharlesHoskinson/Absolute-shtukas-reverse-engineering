import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith

namespace ProgressionBudget

theorem block (s c m u : ℝ) (hc : c ≤ u) (hm : 2*m ≤ u+c)
    (h : s ≤ m + max (s-c) 0 / 2) : s ≤ u := by
  rcases le_total s c with hsc | hcs
  · exact hsc.trans hc
  · rw [max_eq_left (by linarith : 0 ≤ s-c)] at h
    linarith

theorem margin (q u p : ℝ) (hu : u = 1-2*q) (hq : 25/58 < q)
    (hp : 5*q-2 ≤ p) : 3*u < q ∧ u < p ∧ (2-3*q)/5 < p := by
  constructor
  · linarith
  constructor <;> linarith

theorem selection (q u t g x a b c : ℝ) (hq : 3*u < q)
    (ha : a+b ≤ u) (hb : c ≤ u) (h0 : 0 ≤ a)
    (h : t+q ≤ g+a+3*b+2*c)
    (hx : 4*x ≤ g) (ht : g ≤ t) :
    t < g+2*c ∧ t < g+3*b ∧ 4*x ≤ t := by
  constructor
  · linarith
  constructor <;> linarith

theorem bound (q u p x b c : ℝ) (hu : u = 1-2*q)
    (hp : 5*q-2 ≤ p) (hx : 4*x ≤ 2*u)
    (hb : p ≤ x+b) (hc : p ≤ x+c)
    (h : 4*x+3*b+2*c ≤ 2-3*q) : q ≤ 25/58 := by
  linarith

#print axioms block
#print axioms margin
#print axioms selection
#print axioms bound
end ProgressionBudget
