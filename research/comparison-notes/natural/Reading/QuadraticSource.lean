import QuadraticSource
import Formula

namespace QuadraticSource

Theorem read_charge. For all u, v : Real,
  if ⟬(u ≤ 3/8 ∧ 1/4 ≤ v) ∨ (u ≤ 5/16 ∧ 21/128 ≤ v) ∨
      (u ≤ 19/48 ∧ 1/4 ≤ v) ∨ (u ≤ 3/16 ∧ 1/32 ≤ v) ∨
      (u ≤ 5/24 ∧ 1/16 ≤ v) ∨ (u ≤ 1/6 ∧ 0 ≤ v)⟭ is true,
  then ⟬u-v ≤ 1/6⟭ is true.
Proof. By [exact @«charge»].

Theorem read_different. For all b, d : Real,
  if 3 ≤ b, then
  if ⟬b-1 ≤ d⟭ is true,
  then ⟬4*b*(1/6) ≤ d⟭ is true.
Proof. By [exact @«different»].

Theorem read_propagate. For all u, v, a, c : Real,
  if v ≤ c, then
  if ⟬u ≤ a + v/4⟭ is true, then
  if ⟬a + c/4 ≤ c⟭ is true,
  then u ≤ c.
Proof. By [exact @«propagate»].

end QuadraticSource
