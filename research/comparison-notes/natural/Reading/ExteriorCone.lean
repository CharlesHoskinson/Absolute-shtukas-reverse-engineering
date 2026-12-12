import ExteriorCone
import Formula

namespace Shtuka.ExteriorCone
variable {R X Y : Type} [CommRing R] [AddCommGroup X] [Module R X]
    [AddCommGroup Y] [Module R Y]
Theorem read_reverse. ⟬∀
    (d : X →ₗ[R] X)
    (e : Y →ₗ[R] Y)
    (f : X →ₗ[R] Y)
    (h : (Y × X) →ₗ[R] (Y × X))
    (c : R)
    (_contract : ∀ a, coneD d e f (h a) + h (coneD d e f a) = c • a),
    ∃ g : Y →ₗ[R] X, (∀ y, d (g y) = g (e y)) ∧ (∀ y, e (h (y,0)).1 + f (g y) + (h (e y,0)).1 = c • y) ∧ (∀ x, -d (h (0,x)).2 + (g (f x) - (h (0,d x)).2) = c • x)⟭ is true.
Proof. By [exact «reverse»].

Theorem read_split_correction. ⟬∀
    (x : X →ₗ[R] Y)
    (P : Y →ₗ[R] X)
    (_split : ∀ z, P (x z) = z)
    (z : X),
    x z - x (P (x z)) = 0⟭ is true.
Proof. By [exact «split_correction»].

Theorem read_annihilator_intersection. ⟬∀ (u f a b t : R)
    (_reg : ∀ z, u ∣ f*z → u ∣ z)
    (_w : u ∣ u*a*t + f*b),
    ∃ c, u*a*t + f*b = u*a*t + f*u*c⟭ is true.
Proof. By [exact «annihilator_intersection»].

end Shtuka.ExteriorCone
