import DyadicCover
import Formula

namespace DyadicCover

Theorem read_squareCover. For all b, c : Int,
  ⟬(c-b) ^ 2 + 4*b*c = (b+c) ^ 2⟭ is true.
Proof. By [exact @«squareCover»].

Theorem read_cubeCover. For all b, c : Int,
  ⟬4*b ^ 3 - c*(3*b-c) ^ 2 = (b-c) ^ 2*(4*b-c)⟭ is true.
Proof. By [exact @«cubeCover»].

Theorem read_cubeEven. For all t : Int,
  ⟬4*(2*(2*t+1)) ^ 3 = 32*(2*(4*t ^ 3+6*t ^ 2+3*t)+1)⟭ is true.
Proof. By [exact @«cubeEven»].

Theorem read_cubeOdd. For all t, u : Int,
  ⟬3*(2*t)-(2*u+1) = 2*(3*t-u-1)+1⟭ is true.
Proof. By [exact @«cubeOdd»].

Theorem read_cubeResidue. For all b, c : Int,
  ⟬c*(3*b-c) ^ 2 = c ^ 3 + b*(9*b*c-6*c ^ 2)⟭ is true.
Proof. By [exact @«cubeResidue»].

end DyadicCover
