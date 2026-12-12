module

public import Mathlib.Algebra.Module.LinearMap.Basic
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith

/-! Linear algebra for an evaluation line. The duality and arithmetic
comparison needed to apply these statements are separate inputs. -/
@[expose] public section
namespace Shtuka.StrictBoundary

variable {R G L : Type*} [CommRing R] [AddCommGroup G] [Module R G]
  [AddCommGroup L] [Module R L]

theorem boundary_image (f : G →ₗ[R] L) (z : G) (q : R) (w : L)
    (hw : f z = q • w) (u : L →ₗ[R] R) (hu : u w = 1) (b : R) :
    (∃ v : L →ₗ[R] R, v (f z) = b) ↔ q ∣ b := by
  constructor
  · rintro ⟨v, rfl⟩
    exact ⟨v w, by rw [hw, map_smul, smul_eq_mul]⟩
  · rintro ⟨a, rfl⟩
    exact ⟨a • u, by rw [hw, map_smul, LinearMap.smul_apply, hu, smul_eq_mul,
      smul_eq_mul, mul_one]⟩

theorem kernel_lift (f : G →ₗ[R] L) (z : G) (q : R) (w : L)
    (hw : f z = q • w) (cancel : ∀ a b : L, q • a = q • b → a = b)
    (r : R) :
    (∃ y, f y = r • w) ↔ (∃ y, f (r • z - q • y) = 0) := by
  constructor
  · rintro ⟨y, hy⟩
    exact ⟨y, by rw [map_sub, map_smul, map_smul, hw, hy, smul_comm r q, sub_self]⟩
  · rintro ⟨y, hy⟩
    rw [map_sub, map_smul, map_smul, hw, smul_comm r q, sub_eq_zero] at hy
    exact ⟨y, cancel _ _ hy.symm⟩

theorem recovery (h loss err bdy mid gain : ℝ)
    (upper : 6*bdy ≤ -5*h + err) (degree : mid = bdy + gain)
    (target : -loss ≤ mid) : 5*h - err - 6*loss ≤ 6*gain := by linarith

end Shtuka.StrictBoundary
#print axioms Shtuka.StrictBoundary.boundary_image
#print axioms Shtuka.StrictBoundary.kernel_lift
#print axioms Shtuka.StrictBoundary.recovery
