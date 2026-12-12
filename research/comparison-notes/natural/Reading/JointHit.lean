import JointHit
import Formula

namespace Shtuka.JointHit
open Finset
Theorem read_correction. ⟬∀ (c : R), 5*c-35 = 0 ↔ c.val % 5 = 2⟭ is true.
Proof. By [exact @«correction»].

Theorem read_secondDivision. ⟬∀ (d : R), 5*(5-d) ^ 2 = 5*d ^ 2⟭ is true.
Proof. By [exact @«secondDivision»].

Theorem read_lastDivision. ⟬∀ (d : R), 5*(5-d) ^ 2-5 = d ^ 2*5-5⟭ is true.
Proof. By [exact @«lastDivision»].

Theorem read_coefficient. ⟬∀ (a : R), 5*a = 0 ↔ a.val % 5 = 0⟭ is true.
Proof. By [exact @«coefficient»].

Theorem read_projection. ⟬∀ {ι : Type}
    (s : Finset ι) (a c : ι → K)
    (b : K),
    ∑ i ∈ s, c i * (a i * b) = (∑ i ∈ s, c i * a i) * b⟭ is true.
Proof. By [exact @«projection»].

Theorem read_scalarImage. ⟬∀ (a : K), (∀ y : K, ∃ b : K, a * b = y) ↔ a ≠ 0⟭ is true.
Proof. By [exact @«scalarImage»].

Theorem read_threshold. For all j : Int,
  if 51 ≤ j,
  then ⟬175⟭ < ⟬100 + 2*j⟭.
Proof. By [(intros; linarith)].

Theorem read_compactTransfer. For all h, k, e, d : Rat,
  if 0 < d, then
  if 0 ≤ h, then
  if ⟬2⟭ ≤ ⟬d*e⟭, then
  if ⟬d*k⟭ ≤ ⟬2*h⟭,
  then ⟬k⟭ ≤ ⟬e*h⟭.
Proof. By [exact @«compactTransfer»].

Theorem read_jacobian. For all g, w, k, a, h, C, D, η : Rat,
  if 0 ≤ η, then
  if ⟬w⟭ ≤ ⟬k+g⟭, then
  if ⟬k⟭ ≤ ⟬η*a+D⟭, then
  if ⟬a⟭ ≤ ⟬C*h+D⟭,
  then ⟬w⟭ ≤ ⟬g+η*C*h+(η+1)*D⟭.
Proof. By [exact @«jacobian»].

end Shtuka.JointHit
