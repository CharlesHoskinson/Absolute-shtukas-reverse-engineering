import IntervalRigidity
import Formula

namespace Shtuka.IntervalRigidity
Theorem read_mix. For all a, b, c, t, y : Real,
  if 0 ≤ t, then
  if t ≤ 2, then
  if ⟬b+t*y⟭ ≤ ⟬c⟭, then
  if ⟬a+(t-2)*y⟭ ≤ ⟬c⟭,
  then ⟬b+t/2*(a-b)⟭ ≤ ⟬c⟭.
Proof. By [exact @«mix»].

Theorem read_threshold. For all v, u : Real,
  if 0 < u, then
  if u ≤ v,
  then ⟬2*v/3⟭ ≤ ⟬2*u/3 + (v ^ 2-u ^ 2)/u ^ 2*(v-2*u/3)⟭.
Proof. By [exact @«threshold»].

Theorem read_filterSmall. For all a : Real,
  if 0 ≤ a, then
  if ⟬a⟭ ≤ ⟬3/4⟭,
  then ⟬64*a ^ 2*(1-a)*(3-4*a)⟭ ≤ ⟬9⟭.
Proof. By [exact @«filterSmall»].

Theorem read_filterLarge. For all a : Real,
  if ⟬3/4⟭ ≤ ⟬a⟭, then
  if a ≤ 1,
  then ⟬64*a ^ 2*(1-a)*(4*a-3)⟭ ≤ ⟬9⟭.
Proof. By [exact @«filterLarge»].

Theorem read_transfer. For all m, f, g, a, b, x, y : Int,
  if ⟬m⟭ ∣ ⟬x-y⟭, then
  if ⟬m⟭ ∣ ⟬f-g⟭, then
  if ⟬g⟭ = ⟬a*y+b⟭,
  then ⟬m⟭ ∣ ⟬f-(a*x+b)⟭.
Proof. By [exact @«transfer»].

end Shtuka.IntervalRigidity
