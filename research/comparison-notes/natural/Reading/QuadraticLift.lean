import QuadraticLift
import Formula

namespace QuadraticLift

Theorem read_productSquare. ⟬∀ {R : Type*} [CommRing R] (x y : R) (_h : x ^ 2 + y ^ 2 = 1),
    (x + y - 1) ^ 2 = 2 * (1-x) * (1-y)⟭ is true.
Proof. By [exact @«productSquare»].

Theorem read_oneSign. ⟬∀ {R : Type*} [CommRing R] (x y : R) (_h : x ^ 2 + y ^ 2 = 1),
    (-x+y-1)*y = -(x+y-1)*(1+x)⟭ is true.
Proof. By [exact @«oneSign»].

Theorem read_bothSigns. ⟬∀ {R : Type*} [CommRing R] (x y : R) (_h : x ^ 2 + y ^ 2 = 1),
    (-x-y-1)*x*y = -(x+y-1)*(1+x)*(1+y)⟭ is true.
Proof. By [exact @«bothSigns»].

Theorem read_correction. ⟬∀ (z e p f w : Bool),
    (((z ^^ e) && (p ^^ f)) ^^ (e && (w ^^ p)) ^^ (e && f) ^^
        (z && f) ^^ (e && w)) = (z && p)⟭ is true.
Proof. By [exact @«correction»].

end QuadraticLift
