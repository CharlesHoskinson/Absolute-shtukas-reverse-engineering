import PellIndex
import Formula

namespace PellIndex
Theorem read_lift. For all a, d : Int,
  if ⟬¬ 5 ∣ a⟭ is true,
  then ⟬∃ c : ℤ, ¬ 5 ∣ c ∧
    5*a ^ 4*(5*d) + 20*a ^ 2*(5*d) ^ 3 + 4*(5*d) ^ 5 = 25*d*c⟭ is true.
Proof. By [exact @«lift»].

Theorem read_double. For all h, r : Int,
  ⟬(h ^ 2+2*r ^ 2) ^ 2 - 2*(2*h*r) ^ 2 = (h ^ 2-2*r ^ 2) ^ 2⟭ is true.
Proof. By [exact @«double»].

Theorem read_parity. For all h, r, a, b : Int,
  if ⟬h = 2*a+1⟭ is true, then
  if ⟬r = 4*b+2⟭ is true,
  then ⟬2*h*r = 8*(2*a*b+a+b)+4⟭ is true.
Proof. By [exact @«parity»].

Theorem read_error. For all x, y, c, d, T : Real,
  if ⟬c ^ 2 ≤ 1⟭ is true, then
  if ⟬d ^ 2 ≤ 1⟭ is true, then
  if ⟬x ^ 2 ≤ 2*T⟭ is true, then
  if ⟬y ^ 2 ≤ 10*T⟭ is true,
  then ⟬(x*c+y*d) ^ 2 ≤ 24*T⟭ is true.
Proof. By [exact @«error»].
end PellIndex
