import OddCompensation
import Formula

namespace Shtuka.OddCompensation
variable {R : Type*} [CommRing R]
Theorem read_interpolate. ⟬∀ (a b c d i x y : R)
    (_h : (a*d-b*c)*i=1),
    ((x*d-y*c)*i)*a + ((y*a-x*b)*i)*c = x ∧ ((x*d-y*c)*i)*b + ((y*a-x*b)*i)*d = y⟭ is true.
Proof. By [exact «interpolate»].

Theorem read_pivot. ⟬∀ (a c i x y : R) (_h : i*a=1), x*a + y*c = 0 ↔ x = -(y*c*i)⟭ is true.
Proof. By [exact «pivot»].

Theorem read_adjust. ⟬∀ (s t a b c d u v : R)
    (_h : c = s*a) (_h' : d = 4*t + s*b),
    (-4*u*s)*a + 4*u*c = 0 ∧ (-4*u*s)*b + 4*u*d = 16*u*t ∧ (-4*u*s)*v + 4*u*t = 4*u*(t-s*v)⟭ is true.
Proof. By [exact «adjust»].

Theorem read_through32. ⟬∀ (x y a b i j : R),
    16*(x+2*i) - ((1+2*a)*(16*x)+2*b*(16*y)) + 32*j = 32*(i-a*x-b*y+j)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_ideal_factor. ⟬∀ (q r z : R) (_h : q = z*r), 4*r ∣ 4*q⟭ is true.
Proof. By [exact «ideal_factor»].

end Shtuka.OddCompensation
