import ExtensionBudget
import Formula

namespace ExtensionBudget
Theorem read_balanced. For all X, Y, b, T : Real,
  if ⟬b ^ 2⟭ ≤ ⟬T ^ 2⟭,
  then ⟬X ^ 2 + T ^ 2 * Y ^ 2⟭ ≤ ⟬2*(X ^ 2 - b*X*Y + T ^ 2*Y ^ 2)⟭.
Proof. By [exact @«balanced»].

Theorem read_lower. For all P, a, c, b, T : Real,
  if ⟬b ^ 2⟭ ≤ ⟬T ^ 2⟭, then
  if ⟬1⟭ ≤ ⟬a ^ 2⟭, then
  if ⟬1⟭ ≤ ⟬c ^ 2⟭,
  then ⟬min (P ^ 2) (T ^ 2)⟭ ≤ ⟬(P*a) ^ 2 - b*(P*a)*c + T ^ 2*c ^ 2⟭.
Proof. By [exact @«lower»].

Theorem read_normForm. For all P, a, c, b, T : Real,
  ⟬(2*P*a-b*c) ^ 2+(4*T ^ 2-b ^ 2)*c ^ 2⟭ = ⟬4*((P*a) ^ 2-b*(P*a)*c+T ^ 2*c ^ 2)⟭.
Proof. By [(intros; ring)].

Theorem read_smallDisc. For all g, L, h, delta, eps, n, C : Real,
  if 0 < n, then
  if ⟬delta⟭ ≤ ⟬2*h⟭, then
  if 0 ≤ h, then
  if ⟬2⟭ ≤ ⟬n*eps⟭, then
  if ⟬g⟭ ≤ ⟬eps*h/2+C⟭, then
  if ⟬2*n*(L-g)⟭ ≤ ⟬delta⟭,
  then ⟬L⟭ ≤ ⟬eps*h+C⟭.
Proof. By [exact @«smallDisc»].

end ExtensionBudget
