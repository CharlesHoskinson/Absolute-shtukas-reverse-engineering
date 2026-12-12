import SignedTrace
import Formula

namespace Shtuka.SignedTrace
Theorem read_rowShift. For all M, a, t : Int,
  ⟬(2*(a+2*M*t)) ^ 4 - (2*a) ^ 4⟭ = ⟬M*(64*t*(a+M*t)*((a+2*M*t) ^ 2+a ^ 2))⟭.
Proof. By [(intros; ring)].

Theorem read_signProduct. For all x : Int,
  ⟬(1-x)*(1+x)⟭ = ⟬1-x ^ 2⟭.
Proof. By [(intros; ring)].

Theorem read_markSum. ⟬∀ {R : Type*} [CommRing R] (p m z ev half cyc : R)
    (_odd : 16*(p+m)=ev-half)
    (_even : 16*(z+ev)=half)
    (_constant : 16*cyc = 0),
    16*(p+m+z+cyc) = -15*ev⟭ is true.
Proof. By [exact @«markSum»].

Theorem read_signed. ⟬∀ {R : Type*} [CommRing R] (p m z ev half c c' : R)
    (_odd : 16*(p+m)=ev-half)
    (_even : 16*(z+ev)=half)
    (_constant : 16*c' = -15*c),
    16*(2*(p+m+z)+c') = -15*(2*ev+c)⟭ is true.
Proof. By [exact @«signed»].

Theorem read_residue. For all a, b, c, x, y, z : Int,
  if ⟬a+b⟭ = ⟬c⟭,
  then ⟬b*(y-z)-a*(z-x)⟭ = ⟬a*x+b*y-c*z⟭.
Proof. By [exact @«residue»].

Theorem read_inverseDiag. ⟬(4 : ℚ)/5 - 124/5 = -24⟭ is true.
Proof. By [exact @«inverseDiag»].

Theorem read_beta. ⟬(4 : ℚ)/5 + 2*(124/5) = 252/5⟭ is true.
Proof. By [exact @«beta»].

Theorem read_rank. ⟬∀ {K : Type*} [Field K] (s t m n a b : K)
    (_hs : s ≠ 0)
    (_ht : t ≠ 0)
    (_hm : m ≠ 0)
    (_h : a*s+b*n=0)
    (_g : b*t*m=0),
    a = 0 ∧ b = 0⟭ is true.
Proof. By [exact @«rank»].

Theorem read_clear25. ⟬(252 : ZMod 25)*(-15)=5*(-3)*252 ∧ (-120 : ZMod 25)=5*(-24)⟭ is true.
Proof. By [exact @«clear25»].

Theorem read_residueFive. ⟬(252 : ZMod 5)*(-3) ≠ 0 ∧ (-24 : ZMod 5)*(96-119) ≠ 0 ∧ ((13 : ZMod 5) ^ 6 - 1) ≠ 0⟭ is true.
Proof. By [exact @«residueFive»].

end Shtuka.SignedTrace
