import Mathlib.Algebra.Polynomial.Div
import Mathlib.Algebra.Field.Subfield.Basic
import Mathlib.Tactic.LinearCombination

namespace MenuContact
open Polynomial

theorem slope {R : Type*} [Field R] (K : Subfield R) (t f w v : R)
    (ht : t ∈ K) (hf : f ∈ K) (hw : w ^ 2 ∉ K)
    (h : (1 + 1) * t * (1 - t) * v = t * (1 - t) + (f - t) ^ 2 + w ^ 2) :
    v ∉ K := by
  intro hv
  apply hw
  rw [show w ^ 2 = (1 + 1) * t * (1 - t) * v - (t * (1 - t) + (f - t) ^ 2) by
    linear_combination -h]
  have hu := K.sub_mem K.one_mem ht
  exact K.sub_mem (K.mul_mem (K.mul_mem (K.mul_mem (K.add_mem K.one_mem K.one_mem) ht) hu) hv)
    (K.add_mem (K.mul_mem ht hu) (K.pow_mem (K.sub_mem hf ht) 2))

theorem proportional {R : Type*} [Field R] (a : R) (d : ℕ) (p q : R[X])
    (hp : p ≠ 0) (dp : p.natDegree ≤ d) (dq : q.natDegree ≤ d)
    (vp : (X - C a) ^ d ∣ p) (vq : (X - C a) ^ d ∣ q) :
    ∃ c : R, q = C c * p := by
  have m := (monic_X_sub_C a).pow d
  have deg : ((X - C a) ^ d).natDegree = d := by simp
  have ep := eq_leadingCoeff_mul_of_monic_of_dvd_of_natDegree_le m vp (deg.symm ▸ dp : p.natDegree ≤ ((X - C a) ^ d).natDegree)
  have eq := eq_leadingCoeff_mul_of_monic_of_dvd_of_natDegree_le m vq (deg.symm ▸ dq : q.natDegree ≤ ((X - C a) ^ d).natDegree)
  refine ⟨q.leadingCoeff / p.leadingCoeff, ?_⟩
  conv_lhs => rw [eq]
  conv_rhs => arg 2; rw [ep]
  rw [← mul_assoc, ← map_mul, div_mul_cancel₀ _ (leadingCoeff_ne_zero.mpr hp)]

end MenuContact

#print axioms MenuContact.slope
#print axioms MenuContact.proportional
