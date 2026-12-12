import NormalOrder
import Formula

namespace Shtuka.NormalOrder
Theorem read_peak. For all p, P, i, d, f, g : Int,
  if 1 < p, then
  if ⟬i⟭ ≤ ⟬P*d⟭, then
  if ⟬(p-1)*f⟭ = ⟬i-d⟭, then
  if ⟬(p-1)*g⟭ = ⟬P-1⟭,
  then ⟬P*f⟭ ≤ ⟬i*g⟭.
Proof. By [exact @«peak»].

Theorem read_root_margin. For all i, f, a : Int,
  if 1 ≤ i, then
  if ⟬f⟭ ≤ ⟬i-1⟭, then
  if 1 ≤ a,
  then ⟬a⟭ ≤ ⟬i*a-f⟭.
Proof. By [exact @«root_margin»].

Theorem read_second_precision. For all M, v, n, j : Int,
  if 0 < M, then
  if ⟬2*n*M⟭ ≤ ⟬v+j*M⟭, then
  if j < v,
  then ⟬(n+1)*M⟭ ≤ ⟬v+(v-n)*M⟭.
Proof. By [exact @«second_precision»].

Theorem read_first_failure. For all i, M, v, j, n, f : Int,
  if ⟬i*(v+(j-2*n)*M)⟭ < ⟬M*f⟭,
  then ⟬i*v + M*(i*(j-2*n)-f)⟭ < ⟬0⟭.
Proof. By [exact @«first_failure»].

end Shtuka.NormalOrder
