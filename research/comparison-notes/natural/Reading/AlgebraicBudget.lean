import AlgebraicBudget
import Formula

namespace Shtuka.AlgebraicBudget
Theorem read_riccati. For all x, y, z : Rat,
  if ⟬x*(x-1)-2*x*(x-1)*z-(x-y) ^ 2⟭ = ⟬0⟭,
  then ⟬2*x*(1-x)*z⟭ = ⟬x-2*x*y+y ^ 2⟭.
Proof. By [(intros; linarith)].

Theorem read_sylvester. For all n, d, e : Int,
  if d ≤ n, then
  if ⟬e⟭ ≤ ⟬n+1⟭,
  then ⟬e*n + d*(n+1)-d*e⟭ ≤ ⟬n*(n+1)⟭.
Proof. By [exact @«sylvester»].

Theorem read_local_budget. For all w, lead, rest, eval, selected, credit : Rat,
  if ⟬lead + rest⟭ = ⟬0⟭, then
  if ⟬w*rest⟭ ≤ ⟬eval⟭, then
  if credit ≤ selected,
  then ⟬credit⟭ ≤ ⟬w*lead + eval + selected⟭.
Proof. By [exact @«local_budget»].

Theorem read_good. For all v, d, r, R : Int,
  if 0 ≤ d, then
  if r ≤ R, then
  if ⟬v⟭ < ⟬2*d⟭,
  then ⟬2*r*d+v⟭ < ⟬(2*R+2)*d⟭.
Proof. By [exact @«good»].

Theorem read_global_budget. For all s, n, t : Real,
  if 0 < n, then
  if ⟬4*n ^ 2*s⟭ ≤ ⟬40*n*t⟭,
  then ⟬n*s⟭ ≤ ⟬10*t⟭.
Proof. By [exact @«global_budget»].

Theorem read_rate. For all s, n, t, l : Real,
  if 0 ≤ s, then
  if 0 < l, then
  if ⟬s⟭ ≤ ⟬2000*l*n⟭, then
  if ⟬n*s⟭ ≤ ⟬10*t⟭,
  then ⟬s ^ 2⟭ ≤ ⟬20000*l*t⟭.
Proof. By [exact @«rate»].

end Shtuka.AlgebraicBudget
