import ToricTest
import Formula

namespace Shtuka.ToricTest
Theorem read_valuation. ⟬(17:ℤ) ^ 5-1 = 16*88741 ∧ ¬ 32 ∣ (17:ℤ) ^ 5-1⟭ is true.
Proof. By [exact @«valuation»].

Theorem read_forced. For all a, b : Int,
  if ⟬8⟭ ∣ ⟬b⟭, then
  if ⟬¬ 16 ∣ 8*a+b*2⟭ is true,
  then ⟬¬ 2 ∣ a⟭ is true.
Proof. By [exact @«forced»].

Theorem read_correction. For all d, b, q : Int,
  ⟬128 ∣ 8*(8*d)+64*(2*q)+64*b ↔ 2 ∣ d+b⟭ is true.
Proof. By [exact @«correction»].

Theorem read_coefficient. For all v, q : Int,
  ⟬512 ∣ 8*(32*v)+64*(4*q) ↔ 2 ∣ v+q⟭ is true.
Proof. By [exact @«coefficient»].

Theorem read_earlier. For all v, q : Int,
  ⟬256⟭ ∣ ⟬8*(32*v)+64*(4*q)⟭.
Proof. By [exact @«earlier»].

Theorem read_combine. For all z, w, t, a, c, h, bz, bw, q : Int,
  if ⟬2⟭ ∣ ⟬z+bz⟭, then
  if ⟬2⟭ ∣ ⟬w+bw⟭, then
  if ⟬2⟭ ∣ ⟬t+q⟭,
  then ⟬2⟭ ∣ ⟬(z-t*(w-2*a*h)-2*c*h) - (bz+q*bw)⟭.
Proof. By [exact @«combine»].

end Shtuka.ToricTest
