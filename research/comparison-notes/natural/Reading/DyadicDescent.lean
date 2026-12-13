import DyadicDescent
import Formula

namespace DyadicDescent

Theorem read_thresholds. For all E, b, d, t, x, y : Nat,
  if ⟬t = 0 ∨ t = b⟭ is true, then
  if b ≤ E, then
  if ⟬b ≤ d + 1⟭ is true, then
  if ⟬E % 2 = t % 2⟭ is true, then
  if ⟬d < E → d % 2 = 0⟭ is true, then
  if ⟬E ≤ 1 + d + 2*y⟭ is true, then
  if ⟬E ≤ 2*x ∨ b + 2*y ≤ 2*x⟭ is true,
  then ⟬E + t ≤ 2*(x + d/2) ∧ E ≤ t + 2*(y + d/2)⟭ is true.
Proof. By [exact @«thresholds»].

end DyadicDescent
