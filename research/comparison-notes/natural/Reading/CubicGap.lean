import CubicGap
import Formula

namespace CubicGap

Theorem read_repeated. ⟬∀ {K : Type*} [CommRing K] (b x : K)
    (_hz : x ^ 3 - (x - 1) ^ 2 * (x - b) = 0)
    (_hd : 2 * (b + 2) * x - (2 * b + 1) = 0),
    4 * b = 1⟭ is true.
Proof. By [exact @«repeated»].

Theorem read_necessary. ⟬∀ {K : Type*} [CommRing K] [LinearOrder K] [IsStrictOrderedRing K]
    (g h t p w y : K) (_hg : 0 < g) (_hgt : g < t) (_hth : t < h) (_hh : h < 1)
    (_hp : p = g + w) (_hw : h = p + w) (_hy : y = w ^ 2),
    0 < y ∧ y < p ^ 2 ∧ y < (1 - p) ^ 2 ∧ (p - t) ^ 2 < y⟭ is true.
Proof. By [exact @«necessary»].

end CubicGap
