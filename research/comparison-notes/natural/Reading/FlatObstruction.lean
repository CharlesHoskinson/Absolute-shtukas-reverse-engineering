import FlatObstruction
import Formula

namespace Shtuka.Flat
Theorem read_symmetric. For all l, h, u : Int,
  ⟬cubic l h u⟭ = ⟬-18*(u+(u-l)+(u-h))*(u*(u-l)+u*(u-h)+(u-l)*(u-h)) +27*u*(u-l)*(u-h)⟭.
Proof. By [exact @«symmetric»].

Theorem read_reflect. For all l, h, u : Int,
  ⟬cubic (h-l) h (h-u)⟭ = ⟬-cubic l h u⟭.
Proof. By [exact @«reflect»].

Theorem read_swap. For all l, h, u : Int,
  ⟬cubic h l u⟭ = ⟬cubic l h u⟭.
Proof. By [exact @«swap»].

Theorem read_quartic. For all a, b : Rat,
  if ⟬(2*(a+b)-1)*(a*b)⟭ = ⟬-2*(a+b)*(a+b+1)⟭,
  then ⟬((2*(a+b)-1)*(a-b)) ^ 2⟭ = ⟬(a+b)*(2*(a+b)-1)*(2*(a+b) ^ 2+7*(a+b)+8)⟭.
Proof. By [exact @«quartic»].

Theorem read_transform. For all s, y : Rat,
  if ⟬y ^ 2⟭ = ⟬s*(2*s-1)*(2*s ^ 2+7*s+8)⟭,
  then ⟬64*y ^ 2⟭ = ⟬(16*s-8)*((16*s-8) ^ 2-39*(16*s-8)*s+384*s ^ 2)*s⟭.
Proof. By [exact @«transform»].

Theorem read_bezout. For all x : Int,
  ⟬(4*x ^ 2-104*x+20)*F x+(-x ^ 3-13*x ^ 2+640*x+9984)*G x⟭ = ⟬2949120⟭.
Proof. By [exact @«bezout»].

Theorem read_descent_map. For all x, z, v : Rat,
  if ⟬4*x*v⟭ = ⟬v ^ 2+78*v-15⟭, then
  if ⟬v*z⟭ = ⟬z ^ 2-39*z+384⟭,
  then ⟬4*x*z*(z ^ 2-39*z+384)⟭ = ⟬(z ^ 2-384) ^ 2⟭.
Proof. By [exact @«descent_map»].

Theorem read_contact. For all t : Int,
  ⟬5*(1-24*t) ^ 3 - 3*(1-24*t)*(1+240*t) - 2*(1-504*t)⟭ = ⟬t ^ 2*(25920-69120*t)⟭.
Proof. By [(intros; ring)].

Theorem read_size. For all b, p, c : Int,
  if ⟬b ^ 4⟭ ∣ ⟬p⟭, then
  if p ≠ 0, then
  if ⟬|p|⟭ ≤ ⟬c⟭,
  then ⟬b ^ 4⟭ ≤ ⟬c⟭.
Proof. By [exact @«size»].

end Shtuka.Flat
