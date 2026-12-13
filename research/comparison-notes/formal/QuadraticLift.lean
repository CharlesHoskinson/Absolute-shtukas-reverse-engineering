import Mathlib.Tactic.Ring

namespace QuadraticLift

/-- The first Steinberg factor and its conjugate under interchange. -/
theorem productSquare {R : Type*} [CommRing R] (x y : R) (h : x^2 + y^2 = 1) :
    (x + y - 1)^2 = 2 * (1-x) * (1-y) := by
  calc
    _ = 2 * (1-x) * (1-y) + (x^2 + y^2 - 1) := by ring
    _ = _ := by rw [h]; ring

theorem oneSign {R : Type*} [CommRing R] (x y : R) (h : x^2 + y^2 = 1) :
    (-x+y-1)*y = -(x+y-1)*(1+x) := by
  calc
    _ = -(x+y-1)*(1+x) + (x^2 + y^2 - 1) := by ring
    _ = _ := by rw [h]; ring

theorem bothSigns {R : Type*} [CommRing R] (x y : R) (h : x^2 + y^2 = 1) :
    (-x-y-1)*x*y = -(x+y-1)*(1+x)*(1+y) := by
  calc
    _ = -(x+y-1)*(1+x)*(1+y) + (x^2+y^2-1) := by ring
    _ = _ := by rw [h]; ring

/-- Binary coboundary calculation with the target index already transported. -/
theorem correction (z e p f w : Bool) :
    (((z ^^ e) && (p ^^ f)) ^^ (e && (w ^^ p)) ^^ (e && f) ^^
        (z && f) ^^ (e && w)) = (z && p) := by
  cases z <;> cases e <;> cases p <;> cases f <;> cases w <;> decide

end QuadraticLift

#print axioms QuadraticLift.productSquare
#print axioms QuadraticLift.oneSign
#print axioms QuadraticLift.bothSigns
#print axioms QuadraticLift.correction
