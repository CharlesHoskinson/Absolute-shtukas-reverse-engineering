module

public import Mathlib.Algebra.Module.LinearMap.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-!
# Residue obstruction for a base-linear horizontal section
The characteristic-p operator identities and the presentation of the
square-zero kernel are hypotheses in the no-section implication.
-/

@[expose] public section
namespace Shtuka.CartierJet

variable {K A B : Type} [Field K] [AddCommGroup A] [Module K A]
  [AddCommGroup B] [Module K B]

theorem iterate (D : A →ₗ[K] A) (E : B →ₗ[K] B) (s : A →ₗ[K] B)
    (comm : ∀ x, E (s x) = s (D x)) (n : ℕ) (x : A) :
    E^[n] (s x) = s (D^[n] x) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ih, comm]

theorem curvature (D : A →ₗ[K] A) (E : B →ₗ[K] B) (s : A →ₗ[K] B)
    (comm : ∀ x, E (s x) = s (D x)) (p : ℕ) (c : K) (x : A) :
    E^[p] (s x) - c • E (s x) = s (D^[p] x - c • D x) := by
  rw [iterate D E s comm, comm, map_sub, map_smul]

theorem no_section (D : A →ₗ[K] A) (E : B →ₗ[K] B) (s : A →ₗ[K] B)
    (p : ℕ) (c a : K) (x : A)
    (strict : D^[p] x - c • D x = a • x)
    (thick : E^[p] (s x) - c • E (s x) ≠ a • s x) :
    ¬ (∀ y, E (s y) = s (D y)) := by
  intro comm
  apply thick
  rw [curvature D E s comm, strict, map_smul]

theorem ladder (D V : A →ₗ[K] A) (k : K) (x : A)
    (shift : ∀ y, D (V y) = V (D y) + V y)
    (initial : D x = k • x + V x) (n : ℕ) :
    D (V^[n] x) - (k+(n:K)) • (V^[n] x) = V^[n+1] x := by
  induction n with
  | zero => simp [initial]
  | succ n ih =>
    have h := sub_eq_iff_eq_add.mp ih
    rw [Function.iterate_succ_apply' V (n+1), Function.iterate_succ_apply' V n,
        shift, h, map_add, map_smul, Nat.cast_succ, ← add_assoc, add_smul (k+(n:K)) 1, one_smul]
    simp [add_assoc, Function.iterate_succ_apply']

theorem threshold (t h v : ℚ) (x : t = h + v) :
    t < h ↔ v < 0 := by constructor <;> intro <;> linarith

end Shtuka.CartierJet
#print axioms Shtuka.CartierJet.iterate
#print axioms Shtuka.CartierJet.curvature
#print axioms Shtuka.CartierJet.no_section
#print axioms Shtuka.CartierJet.ladder
#print axioms Shtuka.CartierJet.threshold
