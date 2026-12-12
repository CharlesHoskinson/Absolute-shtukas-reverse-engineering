import TraceBlock
import Formula

namespace Shtuka.TraceBlock
Theorem read_lattice. For all d, q, x : Int and s : Rat,
  ⟬∀ (_hq : (q : ℚ) ≤ s) (_hq' : s < (q : ℚ)+1), (0 ≤ (x : ℚ) + d + s) ↔ -(d+q) ≤ x⟭ is true.
Proof. By [exact @«lattice»].

Theorem read_dual. For all q, d : Int,
  ⟬-(-(d+q)) - d⟭ = ⟬q⟭.
Proof. By [(intros; omega)].

Theorem read_tameBound. For all e, t, n, D, r : Rat,
  if 0 < t, then
  if 0 < e, then
  if 0 ≤ r, then
  if ⟬t*D + r⟭ = ⟬e*(t-1) + e*t*n⟭,
  then ⟬D⟭ < ⟬e*n + e⟭.
Proof. By [exact @«tameBound»].

Theorem read_primal. For all d, e, n : Int and b : Rat,
  if b < 1, then
  if ⟬d⟭ < ⟬e*n+e⟭,
  then ⟬(d : ℚ) + b < e*(n : ℚ)+e⟭ is true.
Proof. By [exact @«primal»].

Theorem read_determinant. For all d, q, s : Rat,
  ⟬2*(d+q)-d-2*s⟭ = ⟬d+2*(q-s)⟭.
Proof. By [(intros; ring)].

Theorem read_archCorrection. For all logN, delta, mass, cost : Rat,
  if ⟬delta⟭ ≤ ⟬logN + cost⟭,
  then ⟬delta/2 + mass + logN - logN/2⟭ ≤ ⟬mass + logN + cost/2⟭.
Proof. By [(intros; linarith)].

Theorem read_reductionTwo. ⟬∀ {K : Type*} [Field K] (u x y : K)
    (_hu : u ^ 3=2),
    (1+2*y) ^ 2 - ((u ^ 2*x) ^ 3 + 1) = 4*(y ^ 2+y-x ^ 3)⟭ is true.
Proof. By [exact @«reductionTwo»].

Theorem read_reductionThree. ⟬∀ {K : Type*} [Field K] (u x y : K)
    (_hu : u ^ 4=3),
    (u ^ 3*y) ^ 2 - ((u ^ 2*x-1) ^ 3 + 1) = u ^ 6*(y ^ 2 - (x ^ 3-u ^ 2*x ^ 2+x))⟭ is true.
Proof. By [exact @«reductionThree»].

end Shtuka.TraceBlock
namespace Shtuka.TraceBlock
Theorem read_conductorCorrection. For all s, a, b, D, c : Real,
  if ⟬s⟭ ≤ ⟬-a⟭, then
  if ⟬s⟭ ≤ ⟬b-D⟭, then
  if 0 ≤ b, then
  if 0 ≤ a,
  then ⟬∀ (_hc : 0 ≤ c) (_hc' : c ≤ 1), s + c * max 0 D ≤ -(1-c)*a + c*b⟭ is true.
Proof. By [exact @«conductorCorrection»].

end Shtuka.TraceBlock
