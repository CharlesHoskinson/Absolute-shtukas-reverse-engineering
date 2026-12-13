import MarkedSigns
import Formula

namespace MarkedSigns

Theorem read_toricSlope. ⟬∀ {R : Type*} [CommRing R] (u : R) (_h : u ^ 4 = -1),
    -(u ^ 2)*(1+u) = (1+u-u ^ 3)*(1-u)⟭ is true.
Proof. By [exact @«toricSlope»].

Theorem read_slopeSquare. ⟬∀ {R : Type*} [CommRing R] (s : R) (_h : s ^ 2 = 2),
    (1+s) ^ 2 = 2*(1+s)+1⟭ is true.
Proof. By [exact @«slopeSquare»].

Theorem read_isogeny. ⟬∀ {R : Type*} [CommRing R] (w : R) (_h : w ^ 2 = 2*w+1),
    (4*w ^ 2+8-16)*(4*w ^ 2)+16 = 2*8*(4*w ^ 2)⟭ is true.
Proof. By [exact @«isogeny»].

end MarkedSigns
