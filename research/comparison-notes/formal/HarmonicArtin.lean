import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace HarmonicArtin
open Finset

theorem schur {ι : Type} (s : Finset ι) (A : ι → ι → ℝ) (x w : ι → ℝ) (C : ℝ)
    (ha : ∀ i j, 0 ≤ A i j) (hs : ∀ i j, A i j = A j i)
    (hw : ∀ i, 0 ≤ w i)
    (h : ∀ i ∈ s, ∑ j ∈ s, A i j * w j ≤ C) :
    ∑ i ∈ s, ∑ j ∈ s, A i j * w i * w j * x i * x j ≤
      C * ∑ i ∈ s, w i * x i ^ 2 := by
  let f := fun i j => (w i * x i ^ 2) * (A i j * w j)
  have hr : ∑ i ∈ s, ∑ j ∈ s, f i j ≤ C * ∑ i ∈ s, w i * x i ^ 2 := by
    rw [mul_sum]
    apply sum_le_sum
    intro i hi
    dsimp [f]
    rw [← mul_sum, mul_comm C]
    exact mul_le_mul_of_nonneg_left (h i hi) (mul_nonneg (hw i) (sq_nonneg _))
  have ht : ∑ i ∈ s, ∑ j ∈ s, f j i ≤ C * ∑ i ∈ s, w i * x i ^ 2 := by
    rw [sum_comm]
    exact hr
  have hb : ∑ i ∈ s, ∑ j ∈ s, A i j * w i * w j * x i * x j ≤
      ∑ i ∈ s, ∑ j ∈ s, (f i j + f j i)/2 := by
    apply sum_le_sum
    intro i _
    apply sum_le_sum
    intro j _
    dsimp [f]
    rw [hs j i]
    have hn := mul_nonneg (mul_nonneg (mul_nonneg (ha i j) (hw i)) (hw j))
      (sq_nonneg (x i - x j))
    linarith
  simp only [div_eq_mul_inv, ← sum_mul, sum_add_distrib] at hb
  linarith

theorem corner (a b c t : ℝ) (ha : a ≤ t/2) (hb : b ≤ t/2) (hc : t ≤ c) :
    (a+b-2*c)/2 ≤ -t/2 := by linarith

#print axioms schur
#print axioms corner
end HarmonicArtin
