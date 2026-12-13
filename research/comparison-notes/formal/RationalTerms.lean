import Mathlib.Tactic.Ring

namespace RationalTerms

/-- Adding the quartic term to coordinate three forces a change in
    coordinate two. The second coordinate is unique modulo sixteen. -/
theorem recover (y z a k b : ℤ) (h : (6*(y-z) + 16*(a+2*k+b)) % 32 = 0) :
    (y-z-8*a-8*b) % 16 = 0 := by
  omega

/-- In the comparison with the projected sum the two changes cancel. -/
theorem cancel (a k b : ℤ) :
    6*(8*(a+b))+4*(4*(a+2*k+b)) = 32*(2*(a+b)+k) := by
  ring

#print axioms recover
#print axioms cancel
end RationalTerms
