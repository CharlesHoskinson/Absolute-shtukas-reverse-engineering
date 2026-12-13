import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace NormFive

variable {R : Type*} [CommRing R]

theorem conjugates (a r : R) (h : a^2 = 1+r) :
    (6+11*r+2*a)*(6+11*r-2*a) = 32+128*r+121*r^2 := by
  linear_combination -4*h

theorem scaledProduct (r : R) (h : 215*r^2 = 96) :
    215*(32+128*r+121*r^2) = 64*(17^2+430*r) := by
  linear_combination 121*h

theorem dyadic (z : R) :
    (1+2*z-2*z^2+4*z^3-10*z^4)^2 - (1+4*z) =
      100*z^8-80*z^7+56*z^6-56*z^5 := by ring

theorem unitComparison (z : R) :
    -5*(1+10*z+z^2-2*z^3+5*z^4)+(1+z)^2 =
      -4-48*z-4*z^2+10*z^3-25*z^4 := by ring

end NormFive

#print axioms NormFive.conjugates
#print axioms NormFive.scaledProduct
#print axioms NormFive.dyadic
#print axioms NormFive.unitComparison
