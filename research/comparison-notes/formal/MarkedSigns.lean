import Mathlib.Tactic.Ring

namespace MarkedSigns

/-- Tangent slope on the nodal cubic for the toric eighth root. -/
theorem toricSlope {R : Type*} [CommRing R] (u : R) (h : u ^ 4 = -1) :
    -(u ^ 2)*(1+u) = (1+u-u ^ 3)*(1-u) := by
  calc
    _ = (1+u-u ^ 3)*(1-u) - (u ^ 4+1) := by ring
    _ = _ := by rw [h]; ring

/-- The doubled toric slope w has square 2w+1. -/
theorem slopeSquare {R : Type*} [CommRing R] (s : R) (h : s ^ 2 = 2) :
    (1+s) ^ 2 = 2*(1+s)+1 := by
  calc
    _ = 2*(1+s)+1 + (s ^ 2-2) := by ring
    _ = _ := by rw [h]; ring

/-- Clear the two denominators in the last isogeny value V=2. -/
theorem isogeny {R : Type*} [CommRing R] (w : R) (h : w ^ 2 = 2*w+1) :
    (4*w ^ 2+8-16)*(4*w ^ 2)+16 = 2*8*(4*w ^ 2) := by
  calc
    _ = 2*8*(4*w ^ 2)+16*(w ^ 2-(2*w+1))*(w ^ 2+2*w-1) := by ring
    _ = _ := by rw [h]; ring

end MarkedSigns

#print axioms MarkedSigns.toricSlope
#print axioms MarkedSigns.slopeSquare
#print axioms MarkedSigns.isogeny
