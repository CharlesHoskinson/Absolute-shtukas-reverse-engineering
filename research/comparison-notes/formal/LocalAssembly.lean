import Mathlib.Tactic.Ring

namespace LocalAssembly

/-- The local residual is binary even when neither scalar character
    admits division by two. -/
theorem residual (F b t q p : ℤ) (h : (2*q - 8*F + 2*t) % 32 = 0) (hp : (b-2*t - 16*p) % 32 = 0) :
    (2*q - 16*p - 8*F + b) % 32 = 0 := by
  omega

/-- Matching the root label at the two ramified primes removes a
    possible half-integer from the normalized expression. -/
theorem assembly (l k r u : ℤ) :
    16+24+(18-16*l)+28+16+(26-16*l)+32*k+32*r-32*u =
    32*(4-l+k+r-u) := by
  ring

/-- Two separate parity conditions describe the character shifts. -/
theorem shifts (a b c d e f g : ℤ) (h : (a+c+e)%2=0) (j : (b+d+f+g)%2=0) :
    (a+b+c+d+e+f+g)%2=0 := by
  omega

#print axioms residual
#print axioms assembly
#print axioms shifts
end LocalAssembly
