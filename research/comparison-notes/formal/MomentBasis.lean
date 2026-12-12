module

public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-! Arithmetic consequences for the transported moment basis and its
degree obstruction. Period, lattice and sieve inputs are hypotheses. -/
@[expose] public section
namespace Shtuka.MomentBasis

theorem leading_minor (d w M : ℤ) (depth : M ≤ d) :
    d+w-3 < d+w+2*d-(2*M-1) := by linarith

theorem precision (M : ℤ) : (2*M-3)-(2*M-1) > -3 := by linarith

theorem shift_gap (M i r : ℤ) :
    0 ≤ 1+min (M-1-i) r - min (M-i) r ∧
    1+min (M-1-i) r - min (M-i) r ≤ 1 := by
  rcases le_total (M-i) r with a | a
  · rw [min_eq_left a, min_eq_left (show M-1-i ≤ r by linarith)]
    constructor <;> linarith
  · rw [min_eq_right a]
    rcases le_total (M-1-i) r with h | h
    · rw [min_eq_left h]
      constructor <;> linarith
    · rw [min_eq_right h]
      constructor <;> linarith

theorem corrected_gap (M r l e f : ℤ) (he : 0 ≤ e) (hf : f ≤ 1) :
    1+min (M-2) (min r (l+1)+f) - min (M-1) (min r l+e) ≤ 3 := by
  have h : min r (l+1) ≤ min r l + 1 := by
    rcases le_total r l with u | u
    · rw [min_eq_left u]
      linarith [min_le_left r (l+1)]
    · rw [min_eq_right u]
      linarith [min_le_right r (l+1)]
  rcases le_total (M-1) (min r l+e) with a | a
  · rw [min_eq_left a]
    linarith [min_le_left (M-2) (min r (l+1)+f)]
  · rw [min_eq_right a]
    linarith [min_le_right (M-2) (min r (l+1)+f)]

theorem two_column_loss (d M w b s : ℤ) (sh : s=d-M)
    (minor : d+w-(2*M-1) ≤ s+b) : 1+w-M ≤ b := by linarith

theorem correction {R : Type} [CommRing R] (a b u v : R) :
    (a*(1+u)-v*b)+v*b=a*(1+u) := by ring

theorem degree_cancellation (logP logI logR logB logn h deg cost : ℝ)
    (index : logP-cost ≤ logI) (rad : logR ≤ logP+logB-logn+cost)
    (gap : logB ≤ h-logn+cost)
    (metric : deg ≤ logR-h-logI+cost) :
    deg ≤ -2*logn+4*cost := by linarith

theorem total_degree (r n h err deg : ℝ) (count : h ≤ 2*r*n+err)
    (sum : deg ≤ -2*r*n+err) : deg ≤ -h+2*err := by linarith

end Shtuka.MomentBasis
#print axioms Shtuka.MomentBasis.leading_minor
#print axioms Shtuka.MomentBasis.precision
#print axioms Shtuka.MomentBasis.shift_gap
#print axioms Shtuka.MomentBasis.corrected_gap
#print axioms Shtuka.MomentBasis.two_column_loss
#print axioms Shtuka.MomentBasis.correction
#print axioms Shtuka.MomentBasis.degree_cancellation
#print axioms Shtuka.MomentBasis.total_degree
