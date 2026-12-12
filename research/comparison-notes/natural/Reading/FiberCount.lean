import FiberCount
import Formula

namespace Shtuka.FiberCount
Theorem read_window. For all d : Real,
  if 2 ≤ d,
  then ⟬2 + 2*(d-1) - (7/8)*(3*d-1)⟭ ≤ ⟬-3/8⟭.
Proof. By [(intros; linarith)].

Theorem read_scale. For all k, d : Real,
  ⟬d*k - (d*(k+1)-1)⟭ = ⟬1-d⟭.
Proof. By [(intros; ring)].

Theorem read_smallDisk. For all d, r, x : Real,
  if 2 ≤ d, then
  if 0 ≤ r,
  then ⟬(1-d)*r + 2*(d-1)*x⟭ ≤ ⟬2*(d-1)*x⟭.
Proof. By [exact @«smallDisk»].

Theorem read_chord. For all a, b, c, m, x : Real,
  ⟬(x-m)*c + m*(a*x ^ 2+b*x+c) - x*(a*m ^ 2+b*m+c)⟭ = ⟬a*x*m*(x-m)⟭.
Proof. By [(intros; ring)].

Theorem read_radius. For all m, x, h : Real,
  if 0 < x, then
  if 0 ≤ m, then
  if m ≤ x,
  then ⟬∀ (a u v w : ℝ)
    (_ha : 1 ≤ 2*a)
    (_hu : u ≤ h)
    (_hv : v ≤ h)
    (_hw : -h ≤ w)
    (_he : (x-m)*u+m*v-x*w = a*x*m*(x-m)),
    m*(x-m) ≤ 4*h⟭ is true.
Proof. By [exact @«radius»].

Theorem read_reducedFactor. For all r, i : Nat,
  if 1 ≤ i, then
  if i ≤ r,
  then ⟬i+(2*(r-i))⟭ ≤ ⟬2*r-1⟭.
Proof. By [(intros; omega)].

end Shtuka.FiberCount
