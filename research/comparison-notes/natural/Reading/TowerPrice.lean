import TowerPrice
import Formula

namespace TowerPrice
Theorem read_degree. For all m, d, n, h : Nat,
  if 0 < n, then
  if 0 < d, then
  if d ≤ m, then
  if ⟬m * (n*h)⟭ = ⟬n*d⟭,
  then d = m.
Proof. By [exact @«degree»].

Theorem read_product. For all b, T, q : Int,
  ⟬(2*q+b) ^ 2+(4*T ^ 2-b ^ 2)⟭ = ⟬4*(T ^ 2+b*q+q ^ 2)⟭.
Proof. By [(intros; ring)].

Theorem read_avoid. For all L, v, b, T : Int,
  ⟬(L+v*b)*(L-v*b)-v ^ 2*(4*T ^ 2-b ^ 2)⟭ = ⟬L ^ 2-4*v ^ 2*T ^ 2⟭.
Proof. By [(intros; ring)].

Theorem read_scale. For all x, y : Real,
  if ⟬2*y ≤ x ∨ 2*x ≤ y⟭ is true,
  then ⟬x+y⟭ ≤ ⟬3*|x-y|⟭.
Proof. By [exact @«scale»].

Theorem read_total. For all s, c, a, e, r, t : Real,
  if ⟬c⟭ ≤ ⟬a+e⟭, then
  if ⟬s⟭ = ⟬c-a+r⟭, then
  if r ≤ t,
  then ⟬c+s⟭ ≤ ⟬a+2*e+t⟭.
Proof. By [(intros; linarith)].

end TowerPrice
