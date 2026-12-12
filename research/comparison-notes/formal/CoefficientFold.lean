import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith

namespace CoefficientFold
open Finset
variable {ι κ : Type*} [DecidableEq κ]

theorem fiberBound (s : Finset ι) (t : Finset κ) (f : ι → κ)
    (a : ι → ℝ) (b : κ → ℝ) (h : ∀ i ∈ s, f i ∈ t)
    (hb : ∀ j ∈ t, b j ≤ ∑ i ∈ s with f i = j, a i) :
    ∑ j ∈ t, b j ≤ ∑ i ∈ s, a i := by
  exact (sum_le_sum hb).trans_eq (sum_fiberwise_of_maps_to h a)

theorem supportBound (s : Finset ι) (a : ι → ℝ) (L : ℝ)
    (hL : 0 ≤ L) (lower : L ≤ ∑ i ∈ s, a i) :
    L^2 ≤ (s.card : ℝ) * ∑ i ∈ s, a i ^ 2 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) a
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at h
  exact (pow_le_pow_left₀ hL lower 2).trans h

#print axioms fiberBound
#print axioms supportBound
end CoefficientFold
