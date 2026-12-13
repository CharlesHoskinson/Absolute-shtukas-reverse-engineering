import CubicGrid
import Formula

namespace CubicGrid

Theorem read_pullback. For all b, c, v : Int,
  ⟬(3*b-c)*(4*b-c)*v - c*(3*b-c) ^ 2 =
    (3*b-c)*(4*b-c)*(v-c-b) + 4*b ^ 2*(3*b-c)⟭ is true.
Proof. By [exact @«pullback»].

Theorem read_congruence. For all b, c, v, n : Int,
  if ⟬n ∣ 4*b ^ 2⟭ is true,
  then ⟬(n ∣ (3*b-c)*(4*b-c)*v - c*(3*b-c) ^ 2) ↔ (n ∣ (3*b-c)*(4*b-c)*(v-c-b))⟭ is true.
Proof. By [exact @«congruence»].

Theorem read_cancel. For all n, e, w, r, t : Int,
  if ⟬r*e+t*n = 1⟭ is true,
  then ⟬(n ∣ e*w) ↔ (n ∣ w)⟭ is true.
Proof. By [exact @«cancel»].

Theorem read_depthGap. For all d, x, y, i, j : Int,
  if ⟬0 < d⟭ is true, then
  if ⟬x-y = d*(2*i+1) - 2*d*(2*j+1)⟭ is true,
  then ⟬d ≤ x-y ∨ d ≤ y-x⟭ is true.
Proof. By [exact @«depthGap»].

end CubicGrid
