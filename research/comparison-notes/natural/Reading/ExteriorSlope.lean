import ExteriorSlope
import Formula

namespace ExteriorSlope

Theorem read_derivative. ⟬∀ {R : Type*} [CommRing R]
    (h p w : R),
    (1-h ^ 2) * p - (h ^ 2 * (1-h ^ 2)+(p-h ^ 2) ^ 2+w) =
      (p-h ^ 2) * (1-p)-w⟭ is true.
Proof. By [exact @«derivative»].

Theorem read_exterior. ⟬∀ {R : Type*} [CommRing R] [LinearOrder R] [IsStrictOrderedRing R]
    (c s t r x : R) (_ht : t < 1) (_hct : t < c)
    (_hr : 0 < r) (_hrx : r < x) (_h : 0 < s ∨ 1 < c+x * s),
    0 < c-t+r * s⟭ is true.
Proof. By [exact @«exterior»].

Theorem read_half. ⟬∀ {R : Type*} [CommRing R] [LinearOrder R] [IsStrictOrderedRing R]
    (b e : R) (_hb : 7 < 2 * b) (_he : 0 < e),
    (1-2 * e) * (2 * b-1) < 4 * (b-2)⟭ is true.
Proof. By [exact @«half»].

end ExteriorSlope
