import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace VertexFrame

variable {R : Type*} [CommRing R]

theorem frame (a b c z : R) :
    (z-a)*(c-b) - (z-b)*(c-a) = (b-a)*(c-z) := by ring

theorem interior (f t w : R) :
    (f-t)^2 + w - t*(1-t) - (f-t)*(1-2*t) = w - f*(1-f) := by ring

theorem critical (b y r : R) (h : r*(b-y)^2 = 1-y^2) :
    ((1+r)*y-r*b)^2 = 1+(1-b^2)*r := by
  linear_combination (1+r)*h

theorem cyclic (f t w : R) :
    t*(1-t)+(f-t)^2+w-2*t*(1-f) = f^2+w-t := by ring

end VertexFrame

#print axioms VertexFrame.frame
#print axioms VertexFrame.interior
#print axioms VertexFrame.critical
#print axioms VertexFrame.cyclic
