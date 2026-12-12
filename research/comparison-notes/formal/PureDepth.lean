module

public import Mathlib.Algebra.Module.LinearMap.Basic
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith

/-! Extraction of a long cyclic direction in the pure two-column test.
All geometric and uniformity inputs are hypotheses. -/
@[expose] public section
namespace Shtuka.PureDepth

variable {R B : Type*} [CommRing R] [AddCommGroup B] [Module R B]

theorem remove_bottom (h w H Z : B) (a c q : R)
    (x : H = (a*c) • h) (y : Z = c • h + q • w) :
    H - a • Z = -((a*q) • w) := by
  rw [x, y, smul_add, mul_smul, mul_smul, sub_add_eq_sub_sub, sub_self, zero_sub]

theorem remove_mark (h w H Z : B) (a c q : R)
    (x : H = a • h) (y : Z = (c*a) • h + q • w) :
    Z - c • H = q • w := by
  rw [x, y, mul_smul, add_comm, add_sub_cancel_right]

theorem minimum_depth (s j v : ℤ) (h : min s v < j) :
    s+1 ≤ s+j-min s v := by linarith

theorem digit_split (j m b : ℤ)
    (hb : m = min b j) : b = m + max 0 (b-j) := by
  rcases le_total b j with h₁ | h₁
  · rw [hb, min_eq_left h₁, max_eq_left (by linarith)]
    exact (add_zero b).symm
  · rw [hb, min_eq_right h₁, max_eq_right (by linarith)]
    linarith

theorem uniform_cost (h d k x e cost : ℝ)
    (hx : h = d*x)
    (hl : (d-k)*(2*x-e) ≤ cost) (he : 0 ≤ k*e) :
    2*h - 2*k*x - d*e ≤ cost := by
  rw [hx]
  linarith

theorem mixed_lower (a b v j m : ℤ)
    (orders : max 0 (a-v) = max 0 (b-j)) (lower : b-a ≤ m) :
    min b j - v ≤ m := by
  rcases le_total b j with h | h
  · rw [min_eq_left h]
    rw [max_eq_left (show b-j ≤ 0 by linarith)] at orders
    have aux : a-v ≤ 0 := orders ▸ le_max_right 0 (a-v)
    linarith
  · rw [min_eq_right h]
    rw [max_eq_right (show 0 ≤ b-j by linarith)] at orders
    have aux : a-v ≤ b-j := orders ▸ le_max_right 0 (a-v)
    linarith

theorem full_congruence (v j m b L : ℤ) (hv : v < j)
    (hm : m = 0) (lower : min b j - v ≤ m) : L-v ≤ L-b := by
  rcases le_total b j with h | h
  · rw [min_eq_left h] at lower
    linarith
  · rw [min_eq_right h] at lower
    linarith

end Shtuka.PureDepth
#print axioms Shtuka.PureDepth.remove_bottom
#print axioms Shtuka.PureDepth.remove_mark
#print axioms Shtuka.PureDepth.minimum_depth
#print axioms Shtuka.PureDepth.digit_split
#print axioms Shtuka.PureDepth.uniform_cost
#print axioms Shtuka.PureDepth.mixed_lower
#print axioms Shtuka.PureDepth.full_congruence
