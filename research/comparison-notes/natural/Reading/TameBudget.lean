import TameBudget
import Formula

namespace TameBudget

Theorem read_bound. For all g, t, h, s, r : Real,
  if 0 ≤ r, then
  if 0 ≤ s, then
  if s ≤ h, then
  if g ≤ r, then
  if ⟬g+t⟭ ≤ ⟬2*r⟭,
  then ⟬h*g + s*t + h*(2*r)⟭ ≤ ⟬4*h*r⟭.
Proof. By [exact @«bound»].

end TameBudget
