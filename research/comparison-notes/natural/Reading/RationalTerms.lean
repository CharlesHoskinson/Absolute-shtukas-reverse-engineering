import RationalTerms
import Formula

namespace RationalTerms

Theorem read_recover. ⟬∀ (y z a k b : ℤ) (_h : (6*(y-z) + 16*(a+2*k+b)) % 32 = 0),
    (y-z-8*a-8*b) % 16 = 0⟭ is true.
Proof. By [exact @«recover»].

Theorem read_cancel. ⟬∀ (a k b : ℤ),
    6*(8*(a+b))+4*(4*(a+2*k+b)) = 32*(2*(a+b)+k)⟭ is true.
Proof. By [exact @«cancel»].

end RationalTerms
