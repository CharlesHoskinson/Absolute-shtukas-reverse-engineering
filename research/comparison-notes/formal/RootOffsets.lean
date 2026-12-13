import Mathlib.Tactic.Ring

namespace RootOffsets

/-- Both chains use the same translated cubic, with parameter w. -/
theorem translated (K : Type) [Field K] (w : K) :
    (1+w)^4 = 1+w^4+6*w^2+2*(2*w*(1+w^2)) := by
  ring

/-- Clear the first abscissa from the second quotient. -/
theorem second (K : Type) [Field K] (x y a : K) :
    x*x+a*x+y*y-x*(2*y+a) = (x-y)^2 := by
  ring

/-- The selected bits add to an even integer for any lifts of the offsets. -/
theorem offsets (a b c d : ℤ) :
    ((3+8*a)/4+(8*b)/4+(5+8*c)/4+(5+8*d)/4)%2 = 0 := by
  omega

#print axioms translated
#print axioms second
#print axioms offsets
end RootOffsets
