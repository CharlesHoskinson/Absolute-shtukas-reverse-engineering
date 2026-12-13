import ArtinWords
import Formula

namespace ArtinWords

Theorem read_tame. ⟬∀ (p o n l delta qf qi w : ℤ) (m : ℤ) (_h : p - 1 = 2*m),
    -qf*p*(o*n)+p*qi*(o*(n*m-l)+(p-1)*delta)+p*m*qi*(o*n)+32*w
      +p*o*(n*qf+l*qi) = p*((p-1)*qi)*(o*n+delta)+32*w⟭ is true.
Proof. By [exact @«tame»].

Theorem read_split. ⟬∀ (d e k : ℤ) (_h : d + e = 1 + 2*k),
    32*((11+d)+(-10+e)) = 64*(1+k)⟭ is true.
Proof. By [exact @«split»].

end ArtinWords
