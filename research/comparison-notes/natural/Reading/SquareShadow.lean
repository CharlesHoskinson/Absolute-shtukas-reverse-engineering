import SquareShadow
import Formula

namespace SquareShadow
Theorem read_deficit. For all h, l, u, d, a, b, i, j, x, y : Int,
  if ⟬l = d*i⟭ is true, then
  if ⟬u = d*j⟭ is true, then
  if ⟬x*(h*(h-l)) + y*d = 1⟭ is true, then
  if ⟬b*(h-u) ^ 2 = a*(h*(h-l))⟭ is true,
  then ⟬d⟭ ∣ ⟬b-a⟭.
Proof. By [exact @«deficit»].

Theorem read_budget. For all h, l, u, d, a, b : Int,
  if 0 < l, then
  if l < u, then
  if u < h, then
  if 0 < b, then
  if ⟬d⟭ ∣ ⟬b-a⟭, then
  if ⟬b*(h-u) ^ 2 = a*(h*(h-l))⟭ is true,
  then ⟬d*(h-l) < 2*b*u⟭ is true.
Proof. By [exact @«budget»].

end SquareShadow
