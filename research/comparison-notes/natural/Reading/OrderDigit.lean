import OrderDigit
import Formula

namespace Shtuka.OrderDigit
Theorem read_removeRadical. For all s, r : Int,
  ⟬(1+s-r) ^ 5 - (1-5*r) - ((1+s) ^ 5-6) + (r ^ 5-5)⟭ = ⟬-5*r*s*(4+6*s+4*s ^ 2+s ^ 3)+10*r ^ 2*(1+s) ^ 3-10*r ^ 3*(1+s) ^ 2+5*r ^ 4*(1+s)⟭.
Proof. By [exact @«removeRadical»].

Theorem read_removeRadicalRing. ⟬∀ {R : Type*} [CommRing R] (s r : R)
    (_hr : r ^ 5 = 5)
    (_hs : (1+s) ^ 5 = 6),
    (1+s-r) ^ 5 - (1-5*r) = 5*r*(-s*(4+6*s+4*s ^ 2+s ^ 3)+2*r*(1+s) ^ 3-2*r ^ 2*(1+s) ^ 2+r ^ 3*(1+s))⟭ is true.
Proof. By [exact @«removeRadicalRing»].

Theorem read_oneDigit. For all x, a : Int,
  ⟬(a+x) ^ 5 - a ^ 5 - 5*a ^ 4*x - x ^ 5⟭ = ⟬5*x ^ 2*(2*a ^ 3+2*a ^ 2*x+a*x ^ 2)⟭.
Proof. By [(intros; ring)].

Theorem read_doubled. ⟬∀ (x : ZMod 5), 3*(2*x)=x⟭ is true.
Proof. By [exact @«doubled»].

Theorem read_translation. ⟬∀ (a b : ZMod 5) (_h : a+b=b), a=0⟭ is true.
Proof. By [exact @«translation»].

Theorem read_separate. ⟬∀ (a b : ZMod 5) (_h : a=3*a) (_k : 2*b=3*b), a=0 ∧ b=0⟭ is true.
Proof. By [exact @«separate»].

Theorem read_powerDepth. For all d, h, s : Int,
  if 1 ≤ d, then
  if 2 ≤ h, then
  if 1 ≤ s,
  then ⟬d + 2⟭ ≤ ⟬d*h+s⟭.
Proof. By [exact @«powerDepth»].

Theorem read_mixedDepth. For all d : Int,
  if 1 ≤ d,
  then ⟬4*(2*d+1)⟭ > ⟬4*(d+1)+1⟭.
Proof. By [exact @«mixedDepth»].

end Shtuka.OrderDigit
