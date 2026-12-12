import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.Linarith

namespace ChargeMoment
open Finset

/-- Choose two distinct boundary components of small combined cost. -/
theorem pair {ι : Type*} [DecidableEq ι] (s : Finset ι) (w : ι → ℝ)
    (h : 2 ≤ s.card) :
    ∃ i ∈ s, ∃ j ∈ s, i ≠ j ∧ (s.card : ℝ) * (w i + w j) ≤ 2 * ∑ a ∈ s, w a := by
  obtain ⟨i,hi,hmin⟩ := s.exists_min_image w (card_pos.mp (by omega))
  have hc := card_erase_add_one hi
  obtain ⟨j,hj,hle⟩ := (s.erase i).exists_min_image w (card_pos.mp (by omega))
  obtain ⟨hji,hjs⟩ := mem_erase.mp hj
  refine ⟨i,hi,j,hjs,Ne.symm hji,?_⟩
  have hsum := sum_le_sum hle
  rw [sum_const, nsmul_eq_mul] at hsum
  have hcard : ((s.erase i).card : ℝ) + 1 = s.card := by exact_mod_cast hc
  have hb : 1 ≤ ((s.erase i).card : ℝ) := by
    exact_mod_cast (show 1 ≤ (s.erase i).card by omega)
  rw [← hcard, ← sum_erase_add _ w hi]
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr (hmin j hjs))]

/-- A tail bound from a finite weighted count. -/
theorem tail {α : Type*} (s : Finset α) (z : α → ℝ) (b : ℝ)
    (h : ∀ a ∈ s, z a ≤ b) :
    (s.card : ℝ) * Real.exp (-b) ≤ ∑ a ∈ s, Real.exp (-z a) := by
  simpa only [sum_const, nsmul_eq_mul] using
    (sum_le_sum (s := s) (f := fun _ => Real.exp (-b))
      (g := fun a => Real.exp (-z a)) (fun a ha => Real.exp_le_exp.mpr (neg_le_neg (h a ha))))

end ChargeMoment
#print axioms ChargeMoment.pair
#print axioms ChargeMoment.tail
