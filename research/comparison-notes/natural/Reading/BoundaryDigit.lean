import BoundaryDigit
import Formula

namespace Shtuka.BoundaryDigit
Theorem read_depth. For all d : Int,
  ⟬4*d + 5*(4-(d-1))⟭ = ⟬25-d⟭.
Proof. By [(intros; ring)].

Theorem read_shallow. For all d : Int,
  if 2 ≤ d, then
  if d ≤ 4,
  then ⟬20 < 25-d ∧ 25-d < 25⟭ is true.
Proof. By [exact @«shallow»].

variable {R : Type} [CommRing R]
Theorem read_binomial_remainder. ⟬∀ (y : R), (1+y) ^ 5 - (1+5*y)*(1+y ^ 5) = 5*y ^ 2*(2+2*y+y ^ 2-y ^ 4)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_eliminate. ⟬∀ (d x s : R), d*(s ^ 2) - x = 0 ↔ x = d*s ^ 2⟭ is true.
Proof. By [exact «eliminate»].

Theorem read_isolate. ⟬∀ (a b c : R), 5*21*(12*(2*a-b-c)) - 10*252*(a+b+c) = -36*5*21*(b+c)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_index. For all a, t : Int,
  if 0 ≤ a, then
  if a ≤ 0, then
  if 1 ≤ t,
  then ⟬a = 0 ∧ 1 ≤ a+t⟭ is true.
Proof. By [exact «index»].

end Shtuka.BoundaryDigit
