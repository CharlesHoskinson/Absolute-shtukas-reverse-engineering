import WordReduction
import Formula

namespace WordReduction

Theorem read_assoc. ⟬∀ (a b c x y z w : ℤ) (_h : x+y=z+w),
    (a+b-x)+c-y = a+(b+c-z)-w⟭ is true.
Proof. By [exact @«assoc»].

Theorem read_parity. ⟬∀ (a b v i m n : ℤ),
    16*((v+2*m)*a+(i+2*n)*b) = 16*(v*a+i*b)+32*(m*a+n*b)⟭ is true.
Proof. By [exact @«parity»].

Theorem read_reduceBits. ⟬∀ (l m n r h j : ℤ),
    h+(l+m+h)+(1+h)+j+(1-h)+(1-h)+(r+j+1-h)
      +(1+n+h)+1+1+(1-h) = l+m+n+r+2*(4+j)⟭ is true.
Proof. By [exact @«reduceBits»].

end WordReduction
