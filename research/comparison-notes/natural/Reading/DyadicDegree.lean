import DyadicDegree
import Formula

namespace DyadicDegree
Theorem read_overlap. For all r, g, s, weight, mass : Real,
  if g ≤ r, then
  if ⟬r - g⟭ ≤ ⟬s⟭, then
  if 0 ≤ weight, then
  if ⟬mass⟭ ≤ ⟬2*weight⟭,
  then ⟬mass*(r-g)⟭ ≤ ⟬2*weight*s⟭.
Proof. By [exact @«overlap»].

Theorem read_charge. For all r, g, b : Real,
  if g ≤ r, then
  if 0 ≤ b,
  then ⟬g*b⟭ ≤ ⟬r*b⟭.
Proof. By [exact @«charge»].

Theorem read_degree. For all e, c, d, r, P, B, H, G : Real,
  if 1 ≤ c, then
  if ⟬2*c⟭ ≤ ⟬e+1⟭, then
  if ⟬B⟭ ≤ ⟬r*P⟭, then
  if ⟬2*B-r*P⟭ ≤ ⟬G⟭, then
  if ⟬B+(c-1)*G-r*(c-e+d/2)*P⟭ ≤ ⟬H⟭,
  then ⟬2*(e*B-H)⟭ ≤ ⟬r*d*P⟭.
Proof. By [exact @«degree»].

Theorem read_netLoss. For all e, B, H, r, d, P : Real,
  if ⟬2*(e*B-H)⟭ ≤ ⟬r*d*P⟭,
  then ⟬r*d⟭ ≤ ⟬r*d*(P+1)-2*(e*B-H)⟭.
Proof. By [(intros; linarith)].

end DyadicDegree
