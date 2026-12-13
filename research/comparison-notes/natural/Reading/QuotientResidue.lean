import QuotientResidue
import Formula

namespace QuotientResidue

Theorem read_raw. ⟬∀ (b h t : ℤ),
    512*b ^ 3 - 576*b*h ^ 2 - (8*b-12*t)*16*(4*b ^ 2-3*h ^ 2) =
      192*(t*(4*b ^ 2-3*h ^ 2)-b*h ^ 2)⟭ is true.
Proof. By [exact «raw»].

Theorem read_cubic. ⟬∀ (b h t : ℤ),
    2*(3*t-b)*(3*t ^ 2-2*b*t-h ^ 2)-3*(t ^ 2-h ^ 2)*(t-b) =
      t*(4*b ^ 2-3*h ^ 2)-b*h ^ 2 + 15*t ^ 2*(t-b)⟭ is true.
Proof. By [exact «cubic»].

Theorem read_square. ⟬∀ (d s t b h i j : ℤ) (_unit : i*s+j*d=1)
    (_cut : d ∣ h ^ 4) (_hit : d ∣ t*s-b*h ^ 2), d ∣ t ^ 2⟭ is true.
Proof. By [exact «square»].

Theorem read_transfer. ⟬∀ (d s t b h i j a : ℤ) (_unit : i*s+j*d=1)
    (_cut : d ∣ h ^ 4) (_hit : d ∣ t*s-b*h ^ 2),
    d ∣ t*(s+a*t)-b*h ^ 2⟭ is true.
Proof. By [exact «transfer»].

end QuotientResidue
