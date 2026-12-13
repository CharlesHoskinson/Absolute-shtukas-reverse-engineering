import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace LayerCost
open Finset

-- A supporting line to the integer-valued cost x(x-1).
theorem support (x q : ℤ) :
    2*q*x - q*(q+1) ≤ x*(x-1) := by
  rcases le_or_gt x q with h | h
  · nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ q+1-x by omega)]
  · nlinarith [mul_nonneg (show 0 ≤ x-q by omega) (show 0 ≤ x-q-1 by omega)]

theorem minimum {ι : Type} (s : Finset ι) (x : ι → ℤ) (q : ℤ) :
    2*q*(∑ i ∈ s, x i) - (s.card : ℤ)*(q*(q+1)) ≤ ∑ i ∈ s, x i*(x i-1) := by
  have h := Finset.sum_le_sum (s := s) (fun i _ => support (x i) q)
  rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul] at h
  rw [Finset.mul_sum]
  exact h

-- A nonnegative cumulative excess remains nonnegative after decreasing weights.
theorem weighted (g w : ℕ → ℤ) (n : ℕ) (h : ∀ i, 0 ≤ g i)
    (hd : ∀ i, w (i+1) ≤ w i) :
    w n * g n ≤ w 0 * g 0 + ∑ i ∈ range n, w (i+1) * (g (i+1) - g i) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    nlinarith [mul_le_mul_of_nonneg_right (hd n) (h n)]

end LayerCost
#print axioms LayerCost.support
#print axioms LayerCost.minimum
#print axioms LayerCost.weighted
