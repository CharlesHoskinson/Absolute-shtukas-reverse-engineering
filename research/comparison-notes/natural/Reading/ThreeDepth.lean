import ThreeDepth
import Formula

namespace Shtuka.ThreeDepth
variable {R G : Type} [CommRing R] [Group G]
Theorem read_commutator. ⟬∀
    (k : R) (u a b : G → R)
    (_cross : ∀ g h, b (g*h) = b g + b h + k * u g * a h) (s t h : G)
    (_mult : h*(t*s)=s*t)
    (_kernel : u h=0),
    b h = k * (u s * a t - u t * a s)⟭ is true.
Proof. By [exact «commutator»].

Theorem read_reference. ⟬∀ (k d logt rho y : R), k * (2*d*y - 2*logt*(rho*d)) = 2*k*d*(y-rho*logt)⟭ is true.
Proof. By [exact «reference»].

Theorem read_unique_minimum. For all x, y, z : Int,
  if x < y, then
  if y < z,
  then ⟬4*x+2*y+z < x+2*y+4*z ∧ 4*x+2*y+z < x+4*y+2*z ∧ 4*x+2*y+z < 2*x+y+4*z ∧ 4*x+2*y+z <
    2*x+4*y+z ∧ 4*x+2*y+z < 4*x+y+2*z⟭ is true.
Proof. By [exact «unique_minimum»].

Theorem read_residual. ⟬∀ (h v x a : R)
    (_vanish : v=0)
    (_labels : v=215*a + 96*x)
    (_mark : h=0),
    215*(a+h) = -96*x⟭ is true.
Proof. By [exact «residual»].

end Shtuka.ThreeDepth
