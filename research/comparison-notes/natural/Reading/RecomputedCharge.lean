import RecomputedCharge
import Formula

namespace RecomputedCharge
Theorem read_normIdentity. For all b, T, p : Int,
  ⟬(8*p ^ 2-b) ^ 2 + (4*T ^ 2-b ^ 2)⟭ = ⟬4*(T ^ 2-4*b*p ^ 2+16*p ^ 4)⟭.
Proof. By [(intros; ring)].

Theorem read_dyadic. For all a, b, t : Int,
  if ⟬a ^ 2⟭ = ⟬-b*a-t ^ 2⟭,
  then ⟬(a+1) ^ 2 - a⟭ = ⟬(1-b)*a + (1-t ^ 2)⟭.
Proof. By [(intros; linarith)].

Theorem read_loss. ⟬(3:ℝ)*(1/6+1/20+(1/4-(1/4) ^ 2/2+(1/4) ^ 3/3)/2) < 1⟭ is true.
Proof. By [exact @«loss»].

Theorem read_sieveError. ⟬(1:ℝ)/32 + 3/100 + 18/100 < 1/2⟭ is true.
Proof. By [exact @«sieveError»].

Theorem read_rationalCase. For all k, j, z : Nat,
  if ⟬k⟭ ≤ ⟬j+z⟭, then
  if ⟬j+1⟭ ≤ ⟬k⟭,
  then 1 ≤ z.
Proof. By [(intros; omega)].

Theorem read_complexCase. For all k, p, a, j, z, s, c : Real,
  if 0 < k, then
  if ⟬a⟭ ≤ ⟬j+z+k*p⟭, then
  if ⟬j⟭ = ⟬2*k*c⟭, then
  if ⟬z⟭ ≤ ⟬2*k*s⟭,
  then ⟬(a-k*p)/(2*k)⟭ ≤ ⟬c+s⟭.
Proof. By [exact @«complexCase»].

end RecomputedCharge
