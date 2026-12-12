import CriticalRoot
import Formula

namespace CriticalRoot
Theorem read_critical. For all k, y, p : Int,
  ⟬(k-1)*(y+p)+y⟭ = ⟬k*y+(k-1)*p⟭.
Proof. By [(intros; ring)].

Theorem read_vanish. For all k, p : Int,
  ⟬(k-1)*p + (0-(k-1)*p)⟭ = ⟬0⟭.
Proof. By [(intros; ring)].

Theorem read_scaledNorm. For all b, T, q, r : Int,
  ⟬(2*q+b*r) ^ 2+(4*T ^ 2-b ^ 2)*r ^ 2⟭ = ⟬4*(q ^ 2+b*q*r+T ^ 2*r ^ 2)⟭.
Proof. By [(intros; ring)].

Theorem read_cubic. For all p, x, a : Int,
  ⟬(x-2*p) ^ 2*(x+p)-27*a⟭ = ⟬x ^ 3-3*p*x ^ 2+4*p ^ 3-27*a⟭.
Proof. By [(intros; ring)].

Theorem read_cubicDisc. For all p, a : Int,
  ⟬4*p ^ 3*a-27*a ^ 2⟭ = ⟬a*(4*p ^ 3-27*a)⟭.
Proof. By [(intros; ring)].

Theorem read_interval. For all x, R, p, k : Real,
  if ⟬|x-k*R|⟭ ≤ ⟬2*k*p⟭,
  then ⟬k*(R-2*p) ≤ x ∧ x ≤ k*(R+2*p)⟭ is true.
Proof. By [exact @«interval»].

Theorem read_oddCorrection. For all k, d : Nat,
  if ⟬k%2⟭ = ⟬1⟭, then
  if ⟬d%2⟭ = ⟬1⟭, then
  if d < k,
  then ⟬(k-1-d)%2⟭ = ⟬1⟭.
Proof. By [(intros; omega)].

end CriticalRoot
