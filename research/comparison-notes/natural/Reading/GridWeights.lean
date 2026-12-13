import GridWeights
import Formula

namespace GridWeights
Theorem read_first. For all a, b, e : Int,
  if ⟬0 ≤ b⟭ is true, then
  if ⟬b ≤ a⟭ is true, then
  if ⟬1 ≤ e⟭ is true,
  then ⟬(a-b)*(e-1) + max (2*b-a) 0 * max (e-2) 0 ≤ max (a*e-(a+b)) 0⟭ is true.
Proof. By [exact @«first»].

Theorem read_second. For all a, b, e : Int,
  if ⟬b ≤ a⟭ is true,
  then ⟬max (2*b-a) 0 * max (e-2) 0 ≤ max (b*e-(a+b)) 0⟭ is true.
Proof. By [exact @«second»].

Theorem read_cost. For all a, b : Int,
  ⟬a+b ≤ 3*((a-b)+max (2*b-a) 0)⟭ is true.
Proof. By [exact @«cost»].

Theorem read_transfer. For all z, t, i, j, p, q, c, d : Int,
  if ⟬q*(t*i) = p*z⟭ is true, then
  if ⟬d*(t*j) = c*z⟭ is true, then
  if ⟬z ≠ 0⟭ is true,
  then ⟬c*(q*i) = d*(p*j)⟭ is true.
Proof. By [exact @«transfer»].

end GridWeights
