import RootOffsets
import Formula

namespace RootOffsets

Theorem read_translated. ⟬∀ (K : Type) [Field K] (w : K),
    (1+w) ^ 4 = 1+w ^ 4+6*w ^ 2+2*(2*w*(1+w ^ 2))⟭ is true.
Proof. By [exact @«translated»].

Theorem read_second. ⟬∀ (K : Type) [Field K] (x y a : K),
    x*x+a*x+y*y-x*(2*y+a) = (x-y) ^ 2⟭ is true.
Proof. By [exact @«second»].

Theorem read_offsets. ⟬∀ (a b c d : ℤ),
    ((3+8*a)/4+(8*b)/4+(5+8*c)/4+(5+8*d)/4)%2 = 0⟭ is true.
Proof. By [exact @«offsets»].

end RootOffsets
