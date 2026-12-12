import GridMinimum
import Formula

namespace Shtuka.GridMinimum
Theorem read_gap. For all left, step : Real,
  if 0 ≤ step,
  then ⟬∀ (k : ℤ), left + k * step ≤ left ∨ left + step ≤ left + k * step⟭ is true.
Proof. By [exact @«gap»].

Theorem read_enclosure. For all lo, hi, x, left, step, b : Real and k : Int,
  if 0 ≤ step, then
  if lo ≤ x, then
  if x ≤ hi, then
  if ⟬b⟭ ≤ ⟬lo-left⟭, then
  if ⟬b⟭ ≤ ⟬left+step-hi⟭,
  then ⟬b⟭ ≤ ⟬|x - (left + k * step)|⟭.
Proof. By [exact @«enclosure»].

Theorem read_unique. For all x, u, v, step : Real,
  if ⟬step⟭ ≤ ⟬|u-v|⟭, then
  if ⟬2*|x-u|⟭ < ⟬step⟭,
  then ⟬|x-u|⟭ < ⟬|x-v|⟭.
Proof. By [exact @«unique»].

Theorem read_scale. For all d, w, W, c : Real,
  if 0 < w, then
  if w ≤ W, then
  if 0 ≤ c, then
  if ⟬c*W⟭ ≤ ⟬d⟭,
  then ⟬c⟭ ≤ ⟬d/w⟭.
Proof. By [exact @«scale»].

end Shtuka.GridMinimum
