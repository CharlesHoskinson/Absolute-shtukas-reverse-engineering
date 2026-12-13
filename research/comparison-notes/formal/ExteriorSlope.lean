import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace ExteriorSlope

variable {R : Type*} [CommRing R] [LinearOrder R] [IsStrictOrderedRing R]

omit [LinearOrder R] [IsStrictOrderedRing R] in
theorem derivative (h p w : R) :
    (1-h^2)*p - (h^2*(1-h^2)+(p-h^2)^2+w) =
      (p-h^2)*(1-p)-w := by ring

theorem exterior (c s t r x : R) (ht : t < 1) (hct : t < c)
    (hr : 0 < r) (hrx : r < x) (h : 0 < s ∨ 1 < c+x*s) :
    0 < c-t+r*s := by
  rcases le_total 0 s with hs | hs
  · linarith [mul_nonneg hr.le hs]
  · have hx := h.resolve_left (not_lt.mpr hs)
    linarith [mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr hrx.le) hs]

theorem half (b e : R) (hb : 7 < 2*b) (he : 0 < e) :
    (1-2*e)*(2*b-1) < 4*(b-2) := by
  linarith [mul_pos he (show 0 < 2*b-1 by linarith)]

end ExteriorSlope

#print axioms ExteriorSlope.derivative
#print axioms ExteriorSlope.exterior
#print axioms ExteriorSlope.half
