import FourValues
import Formula

namespace Shtuka.FourValues
variable {R : Type*} [CommRing R]
Theorem read_scale. ⟬∀ (z t w f u : R)
    (_cancel : ∀ x y : R, u*x = u*y → x=y),
    Member (u*z) (u*t) (u*w) (u*f) ↔ Member z t w f⟭ is true.
Proof. By [exact «scale»].

Theorem read_leading. ⟬∀ (z t w f : R)
    (_odd : ∀ x : R, ¬ (2:R) ∣ x → ∃ y : R, y*x=1)
    (_primitive : ¬ ((2:R) ∣ z ∧ (2:R) ∣ t ∧ (2:R) ∣ w ∧ (2:R) ∣ f)),
    Member z t w f ↔ (¬ (2:R) ∣ w) ∨ (¬ (2:R) ∣ f) ∨ (2:R) ∣ z-t⟭ is true.
Proof. By [exact «leading»].

Theorem read_discrepancy. For all x, v : Int,
  if ⟬x⟭ = ⟬8+16*v⟭,
  then ⟬x+8⟭ = ⟬16*(v+1)⟭.
Proof. By [(intros; linarith)].

Theorem read_shift. ⟬∀ (x y s : R) (_h : x-y = 2*s), ∀ a b : R, a*x+b*y = (a+b)*y + 2*a*s⟭ is true.
Proof. By [exact «shift»].

end Shtuka.FourValues
