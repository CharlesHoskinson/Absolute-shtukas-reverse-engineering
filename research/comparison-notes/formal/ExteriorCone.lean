module

public import Mathlib.Algebra.Module.LinearMap.End
public import Mathlib.LinearAlgebra.Prod
public import Mathlib.Tactic.Ring

/-! Mapping cone block identities and the division-free numerator for
the base reverse. All grading and geometric hypotheses remain external. -/
@[expose] public section
namespace Shtuka.ExteriorCone
variable {R X Y : Type} [CommRing R] [AddCommGroup X] [Module R X]
    [AddCommGroup Y] [Module R Y]

def coneD (d : X →ₗ[R] X) (e : Y →ₗ[R] Y) (f : X →ₗ[R] Y)
    (a : Y × X) : Y × X := (e a.1 + f a.2, -d a.2)

theorem reverse (d : X →ₗ[R] X) (e : Y →ₗ[R] Y) (f : X →ₗ[R] Y)
    (h : (Y × X) →ₗ[R] (Y × X)) (c : R)
    (contract : ∀ a, coneD d e f (h a) + h (coneD d e f a) = c • a) :
    ∃ g : Y →ₗ[R] X,
      (∀ y, d (g y) = g (e y)) ∧
      (∀ y, e (h (y,0)).1 + f (g y) + (h (e y,0)).1 = c • y) ∧
      (∀ x, -d (h (0,x)).2 + (g (f x) - (h (0,d x)).2) = c • x) := by
  let g := (LinearMap.snd R Y X).comp (h.comp (LinearMap.inl R Y X))
  refine ⟨g, ?_, ?_, ?_⟩
  · intro y
    have a := congrArg Prod.snd (contract (y,0))
    simp [coneD] at a
    change d (h (y,0)).2 = (h (e y,0)).2
    exact neg_add_eq_zero.mp a
  · intro y
    simpa [coneD,g] using congrArg Prod.fst (contract (y,0))
  · intro x
    have aux : (f x, -d x) = (f x, (0 : X)) - (0, d x) := by simp
    have a := congrArg Prod.snd (contract (0,x))
    simp [coneD] at a
    rw [aux, map_sub] at a
    exact a

theorem split_correction (x : X →ₗ[R] Y) (P : Y →ₗ[R] X)
    (split : ∀ z, P (x z) = z) (z : X) : x z - x (P (x z)) = 0 := by
  rw [split, sub_self]

theorem annihilator_intersection (u f a b t : R)
    (reg : ∀ z, u ∣ f*z → u ∣ z) (w : u ∣ u*a*t + f*b) :
    ∃ c, u*a*t + f*b = u*a*t + f*u*c := by
  obtain ⟨k,hk⟩ := w
  have hb : u ∣ f*b := ⟨k-a*t, by rw [mul_sub, ← hk]; ring⟩
  obtain ⟨c, hc⟩ := reg b hb
  exact ⟨c, by rw [hc]; ring⟩

end Shtuka.ExteriorCone
#print axioms Shtuka.ExteriorCone.reverse
#print axioms Shtuka.ExteriorCone.split_correction
#print axioms Shtuka.ExteriorCone.annihilator_intersection
