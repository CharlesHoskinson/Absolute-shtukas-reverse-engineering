import Mathlib.Tactic.Ring

namespace WordReduction

/-- Associativity in the lifted scalar coordinate follows from the cocycle law. -/
theorem assoc (a b c x y z w : ℤ) (h : x+y=z+w) :
    (a+b-x)+c-y = a+(b+c-z)-w := by
  omega

/-- Changing the two independent generator lifts changes a word only
    through the two exponent parities. -/
theorem parity (a b v i m n : ℤ) :
    16*((v+2*m)*a+(i+2*n)*b) = 16*(v*a+i*b)+32*(m*a+n*b) := by
  ring

/-- After matching orientations the known integer differs from the
    four offset bits by an even integer. -/
theorem reduceBits (l m n r h j : ℤ) :
    h+(l+m+h)+(1+h)+j+(1-h)+(1-h)+(r+j+1-h)
      +(1+n+h)+1+1+(1-h) = l+m+n+r+2*(4+j) := by
  ring

#print axioms assoc
#print axioms parity
#print axioms reduceBits
end WordReduction
