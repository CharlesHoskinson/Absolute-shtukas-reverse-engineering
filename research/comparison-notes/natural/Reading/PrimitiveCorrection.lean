import PrimitiveCorrection
import Formula

namespace PrimitiveCorrection

Theorem read_quarticNorm. ⟬∀ {R : Type*} [CommRing R] (x : R) (_h : x ^ 2 = 1290),
    (363 + 9*x) ^ 2 - 3*(162 + 5*x) ^ 2 = 3*(93 + 3*x) ^ 2⟭ is true.
Proof. By [exact @«quarticNorm»].

Theorem read_support. ⟬∀ (a b c : Bool),
    (28 : BitVec 8) ^^^ (if a then 1 else 0) ^^^ (if b then 64 else 0) ^^^
      (if c then 128 else 0) =
    216 ^^^ (if a then 1 else 0) ^^^ (if b then 0 else 192) ^^^
      (if b ^^ c then 132 else 0) ^^^ (if b ^^ c then 0 else 2 ^^^ 6)⟭ is true.
Proof. By [exact @«support»].

end PrimitiveCorrection
