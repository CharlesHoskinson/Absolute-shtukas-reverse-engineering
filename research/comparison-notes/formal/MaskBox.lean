import Mathlib.Algebra.Field.Basic
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Order.Ring.Int

namespace MaskBox

abbrev Box (vars degree alphabet : ℕ) :=
  (Fin vars → Fin (degree+1)) → Fin alphabet

/-- Every lossless encoding by k lists of w smaller boxes obeys this finite bound. -/
theorem capacity {u m w k a b : ℕ}
    (encode : Box u (w*m) b → Fin k → Fin w → Box u m a)
    (inj : Function.Injective encode) :
    b ^ ((w*m+1)^u) ≤ ((a ^ ((m+1)^u)) ^ w) ^ k := by
  simpa [Box, Fintype.card_fun] using Fintype.card_le_of_injective encode inj

/-- An arbitrary nonnegative lattice coordinate below base^w is a base digit
plus base times an admissible coordinate for the remaining steps. -/
theorem digit {x base w : ℕ} (h : x < base^(w+1)) :
    ∃ d y : ℕ, d < base ∧ y < base^w ∧ x = d + base*y := by
  have hb : 0 < base := by
    by_contra! hb
    simp [Nat.eq_zero_of_le_zero hb] at h
  refine ⟨x % base, x / base, Nat.mod_lt _ hb, ?_, (Nat.mod_add_div _ _).symm⟩
  exact (Nat.div_lt_iff_lt_mul hb).mpr (by simpa [pow_succ] using h)
#print axioms capacity
#print axioms digit
end MaskBox

namespace MaskBox
/-- Discrete affine contact. Two zeros force the whole line to vanish,
including every translated sample. -/
theorem contact {K : Type*} [Field K] (a b j k : K)
    (hne : j ≠ k) (hj : a+j*b=0) (hk : a+k*b=0) :
    ∀ t : K, a+t*b=0 := by
  have h : j*b=k*b := add_left_cancel (hj.trans hk.symm)
  have h0 : b=0 := (mul_eq_zero.mp (show (j-k)*b=0 by rw [sub_mul, h, sub_self])).resolve_left (sub_ne_zero.mpr hne)
  intro t
  simpa [h0] using hj

/-- A translated list can gain at most one exceptional zero in a nonconstant block. -/
theorem block {m x y : ℕ} (hy : y ≤ m) (hx : y ≠ 0 → m ≤ x+1) :
    (m-1)*y ≤ m*x := by
  by_cases h : y = 0
  · simp [h]
  exact (Nat.mul_le_mul_right y (show m-1 ≤ x by have := hx h; omega)).trans
    (by rw [Nat.mul_comm x]; exact Nat.mul_le_mul_right _ hy)

#print axioms contact
#print axioms block
end MaskBox

namespace MaskBox
/-- Over prime powers two nodes must differ by a unit. -/
theorem contactUnit {R : Type*} [CommRing R] (a b j k : R)
    (hu : IsUnit (j-k)) (hj : a+j*b=0) (hk : a+k*b=0) :
    ∀ t : R, a+t*b=0 := by
  have eq : j*b=k*b := add_left_cancel (hj.trans hk.symm)
  have h0 : b=0 := hu.mul_left_cancel (by rw [mul_zero, sub_mul, eq, sub_self])
  intro t
  simpa [h0] using hj
#print axioms contactUnit
end MaskBox
