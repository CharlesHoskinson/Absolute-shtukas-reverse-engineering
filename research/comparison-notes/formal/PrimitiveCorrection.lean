import Mathlib.Tactic.Ring

namespace PrimitiveCorrection

/-- Norm over K of the quadratic radical used for the order-four character. -/
theorem quarticNorm {R : Type*} [CommRing R] (x : R) (h : x ^ 2 = 1290) :
    (363 + 9*x) ^ 2 - 3*(162 + 5*x) ^ 2 = 3*(93 + 3*x) ^ 2 := by
  calc
    _ = 3*(93 + 3*x) ^ 2 - 21*(x ^ 2 - 1290) := by ring
    _ = _ := by rw [h]; ring

/-- Bits from low to high stand for 3, 7-, 7+, 17-, 17+, 43, real-, real+. -/
theorem support (a b c : Bool) :
    (28 : BitVec 8) ^^^ (if a then 1 else 0) ^^^ (if b then 64 else 0) ^^^
      (if c then 128 else 0) =
    216 ^^^ (if a then 1 else 0) ^^^ (if b then 0 else 192) ^^^
      (if b ^^ c then 132 else 0) ^^^ (if b ^^ c then 0 else 2 ^^^ 6) := by
  cases a <;> cases b <;> cases c <;> decide

end PrimitiveCorrection

#print axioms PrimitiveCorrection.quarticNorm
#print axioms PrimitiveCorrection.support
