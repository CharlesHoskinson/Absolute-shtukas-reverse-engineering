import TraceBlocks
import Formula

namespace TraceBlocks
Theorem read_nine. For all a, n : Nat,
  if ⟬a⟭ ∣ ⟬4 * 3 ^ n⟭, then
  if 12 < a,
  then ⟬9⟭ ∣ ⟬a⟭.
Proof. By [exact @«nine»].

Theorem read_cube. For all a, f, n : Nat,
  if 0 < n, then
  if 0 < a, then
  if 2 ≤ f, then
  if ⟬f = a+3 ∨ a = f+3⟭ is true, then
  if ⟬a * f ^ 2⟭ = ⟬4 * 3 ^ n⟭,
  then ⟬(a = 3 ∧ f = 6 ∧ n = 3) ∨ (a = 9 ∧ f = 6 ∧ n = 4) ∨ (a = 12 ∧ f = 9 ∧ n = 5)⟭ is true.
Proof. By [exact @«cube»].

end TraceBlocks
