import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace DyadicWindow
open Finset

noncomputable def weight (i : ℕ) : ℝ := (1/2:ℝ)^(i+1) - ((1/2:ℝ)^(i+1))^2
noncomputable def cap (n : ℕ) : ℝ := 2/3 - (1/2:ℝ)^n + ((1/2:ℝ)^n)^2/3

theorem drop (i : ℕ) : 0 ≤ weight (i+1) ∧ weight (i+1) ≤ weight i := by
  have h : (1/2:ℝ)^i ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
  have p : 0 ≤ (1/2:ℝ)^i := by positivity
  unfold weight
  rw [pow_succ, pow_succ]
  constructor <;> nlinarith [mul_le_mul_of_nonneg_left h p]

theorem window (d : ℕ → ℝ) (R : ℝ) (j : ℕ)
    (h : ∀ n ≤ j, ∑ i ∈ range n, d i ≤ n*R) :
    ∑ i ∈ range j, weight i * d i ≤ R * cap j := by
  have H (n : ℕ) (hn : n ≤ j) :
      ∑ i ∈ range n, weight i * d i ≤
        R * cap n + weight n * ((∑ i ∈ range n, d i) - n*R) := by
    induction n with
    | zero => simp [cap]; ring_nf; exact le_rfl
    | succ n ih =>
      have prev := ih (Nat.le_of_succ_le hn)
      have step : cap (n+1) = cap n + weight n := by unfold cap weight; rw [pow_succ]; ring
      have cost := mul_le_mul_of_nonpos_right (drop n).2
        (sub_nonpos.mpr (h (n+1) hn))
      rw [sum_range_succ, sum_range_succ, step, Nat.cast_succ]
      rw [sum_range_succ, Nat.cast_succ] at cost
      linarith
  have p : 0 ≤ weight j := le_trans (drop j).1 (drop j).2
  exact (H j le_rfl).trans (add_le_of_nonpos_right
    (mul_nonpos_of_nonneg_of_nonpos p (sub_nonpos.mpr (h j le_rfl))))

#print axioms drop
#print axioms window
end DyadicWindow
