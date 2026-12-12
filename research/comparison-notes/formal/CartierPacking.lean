module

public import Mathlib.Algebra.Module.LinearMap.End
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-!
# Integral packing of coherent Cartier defects

The telescope constructs a correction for each power. The numerical
lemmas start from a diagonal entry of the reduced defect, or a unit
minor of the first failed coefficient. No geometric inputs are assumed
to be consequences of these algebraic identities.
-/

@[expose] public section
namespace Shtuka.CartierPacking

variable {R S T : Type} [CommRing R] [AddCommGroup S] [Module R S]
  [AddCommGroup T] [Module R T]

theorem telescope (A : S →ₗ[R] S) (B : T →ₗ[R] T) (Y : S →ₗ[R] T)
    (n : ℕ) : ∃ X : S →ₗ[R] T, ∀ x,
    B (X x) - X (A x) = B^[n] (Y x) - Y (A^[n] x) := by
  induction n with
  | zero => exact ⟨0, by intro x; simp⟩
  | succ n ih =>
    obtain ⟨X,h⟩ := ih
    let Z : S →ₗ[R] T := B.comp X + Y.comp (A^n)
    refine ⟨Z, ?_⟩
    intro x
    simp only [Z, LinearMap.add_apply, LinearMap.comp_apply, map_add,
      Module.End.pow_apply]
    have hh := congrArg B (h x)
    rw [map_sub, map_sub] at hh
    rw [Function.iterate_succ_apply' B, Function.iterate_succ_apply A]
    rw [add_sub_add_comm, hh, sub_add_sub_cancel]

theorem unit_minor (k p s : ℤ) (hk : p ≤ k) (hs : 0 ≤ s) :
    k*(p-s) ≤ p*(k-s) := by
  linarith [mul_nonneg (sub_nonneg.mpr hk) hs]

theorem delayed_loss (k p : ℤ) (hp : 1 < p) (hk : p < k) :
    k < p*(k-p+1) := by
  linarith [mul_pos (sub_pos.mpr hp) (sub_pos.mpr hk)]

theorem cyclic_step (c : R) (u : R) (inverse : c*u=1)
    (y : T) : c • (u • y) = y := by
  rw [← mul_smul, inverse, one_smul]

end Shtuka.CartierPacking
#print axioms Shtuka.CartierPacking.telescope
#print axioms Shtuka.CartierPacking.unit_minor
#print axioms Shtuka.CartierPacking.delayed_loss
#print axioms Shtuka.CartierPacking.cyclic_step
