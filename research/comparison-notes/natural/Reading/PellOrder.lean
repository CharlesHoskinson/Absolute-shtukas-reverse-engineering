import PellOrder
import Formula

namespace PellOrder

Theorem read_realShift. ⟬∀ (z j m s : ℤ),
    z ^ 2-8*(j-s*m) ^ 2 = (z ^ 2-8*j ^ 2)+16*j*s*m-8*(s*m) ^ 2⟭ is true.
Proof. By [exact «realShift»].

Theorem read_orderSquare. ⟬∀ (z p s g m : ℤ) (_hz : g ∣ z) (_hp : g ∣ p-s),
    g ^ 2 ∣ z ^ 2-8*(p*m-s*m) ^ 2⟭ is true.
Proof. By [exact «orderSquare»].

Theorem read_twoFactors. ⟬∀ (x y z j : ℤ),
    x*(z*x-4*j*y)-2*y*(z*y-2*j*x) = z*(x ^ 2-2*y ^ 2)⟭ is true.
Proof. By [exact «twoFactors»].

Theorem read_pellExpansion. ⟬∀ (x y z j r : ℤ),
    (z-2*r*j)*(x+r*y) = (z*x-4*j*y)+r*(z*y-2*j*x)-2*(r ^ 2-2)*j*y⟭ is true.
Proof. By [exact «pellExpansion»].

end PellOrder
