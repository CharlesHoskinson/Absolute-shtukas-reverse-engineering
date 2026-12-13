import NormFive
import Formula

namespace NormFive

Theorem read_conjugates. ⟬∀ {R : Type*} [CommRing R]
    (a r : R) (_h : a ^ 2 = 1+r),
    (6+11 * r+2 * a) * (6+11 * r-2 * a) = 32+128 * r+121 * r ^ 2⟭ is true.
Proof. By [exact @«conjugates»].

Theorem read_scaledProduct. ⟬∀ {R : Type*} [CommRing R]
    (r : R) (_h : 215 * r ^ 2 = 96),
    215 * (32+128 * r+121 * r ^ 2) = 64 * (17 ^ 2+430 * r)⟭ is true.
Proof. By [exact @«scaledProduct»].

Theorem read_dyadic. ⟬∀ {R : Type*} [CommRing R]
    (z : R),
    (1+2 * z-2 * z ^ 2+4 * z ^ 3-10 * z ^ 4) ^ 2 - (1+4 * z) =
      100 * z ^ 8-80 * z ^ 7+56 * z ^ 6-56 * z ^ 5⟭ is true.
Proof. By [exact @«dyadic»].

Theorem read_unitComparison. ⟬∀ {R : Type*} [CommRing R]
    (z : R),
    -5 * (1+10 * z+z ^ 2-2 * z ^ 3+5 * z ^ 4)+(1+z) ^ 2 =
      -4-48 * z-4 * z ^ 2+10 * z ^ 3-25 * z ^ 4⟭ is true.
Proof. By [exact @«unitComparison»].

end NormFive
