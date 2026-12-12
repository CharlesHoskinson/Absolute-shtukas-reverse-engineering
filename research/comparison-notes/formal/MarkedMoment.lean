module

public import Mathlib.Algebra.Group.Hom.Basic
public import Mathlib.Algebra.Module.LinearMap.End
public import Mathlib.Tactic.Ring

/-! Group-theoretic part of the first moment norm obstruction.
The field extension and geometric input are hypotheses. -/
@[expose] public section
namespace Shtuka.MarkedMoment

variable {G : Type} [CommGroup G]

theorem fixed_ratio (σ τ : G →* G) (y : G)
    (comm : τ (σ y) = σ (τ y))
    (fix : σ (τ y / y) = τ y / y) :
    τ (σ y / y) = σ y / y := by
  rw [map_div, comm]
  rw [map_div] at fix
  exact div_eq_div_iff_mul_eq_mul.mpr (by
    have ht := div_eq_div_iff_mul_eq_mul.mp fix
    simpa only [mul_comm] using ht)

theorem first_obstruction (σ : G →* G) (T : Set (G →* G))
    (x d H : G) (p m : ℕ)
    (shift : σ H / H = x^(m*p) / d)
    (invariant : ∀ τ ∈ T, τ x = x ∧ τ H = H)
    (comm : ∀ τ ∈ T, ∀ y, τ (σ y) = σ (τ y))
    (roots : ∀ z : G, z^p=1 → σ z=z)
    (noRoot : ∀ z : G, (∀ τ ∈ T, τ z=z) → z^p ≠ d) :
    ¬∃ y : G, y^p=H := by
  rintro ⟨y, hy⟩
  apply noRoot (x^m / (σ y / y))
  · intro τ ht
    have hfix : σ (τ y / y) = τ y / y := by
      apply roots
      rw [div_pow, ← map_pow, hy, (invariant τ ht).2, div_self']
    rw [map_div, map_pow, (invariant τ ht).1, fixed_ratio σ τ y (comm τ ht y) hfix]
  · rw [div_pow, ← pow_mul, div_pow, ← map_pow, hy, shift, div_div_cancel]

variable {R V : Type} [CommRing R] [AddCommGroup V] [Module R V]

theorem isolate (D : V →ₗ[R] V) (u v : V) (a : R)
    (zero : D u = 0) (rel : u + a • v = 0)
    (free : ∀ b : R, b • D v = 0 → b = 0) : a = 0 := by
  apply free
  simpa [zero] using congrArg D rel

end Shtuka.MarkedMoment
#print axioms Shtuka.MarkedMoment.fixed_ratio
#print axioms Shtuka.MarkedMoment.first_obstruction
#print axioms Shtuka.MarkedMoment.isolate
