import GhostVolume
import Formula

namespace GhostVolume

Theorem read_step. For all v, d : Real and i : Nat,
  if ⟬v ≤ 2 ^ i*d⟭ is true,
  then ⟬v + min v 1 ≤ 2 ^ (i+1)*d⟭ is true.
Proof. By [exact @«step»].

Theorem read_pair. For all l, h, m, r : Real,
  if m ≤ r, then
  if ⟬(l ≤ m ∧ h ≤ 7*r) ∨ (l ≤ 3*m ∧ h ≤ 4*r+m) ∨
      (l ≤ 4*m ∧ h ≤ 4*r)⟭ is true,
  then ⟬l+h ≤ 8*r⟭ is true.
Proof. By [exact @«pair»].

Theorem read_budget. For all m, r, j, D, X : Real,
  if 0 ≤ D, then
  if ⟬m*j ≤ 2*r⟭ is true, then
  if ⟬4*X ≤ m*j*D⟭ is true,
  then ⟬2*X ≤ r*D⟭ is true.
Proof. By [exact @«budget»].

end GhostVolume
