import PellResidue
import Formula

namespace PellResidue

Theorem read_shift. ⟬∀ (b h t v : ℤ),
    (t-2*v)*(4*b ^ 2-3*h ^ 2)-b*h ^ 2 =
    t*(4*b ^ 2-3*h ^ 2)-b*h ^ 2-2*v*(4*b ^ 2-3*h ^ 2)⟭ is true.
Proof. By [exact «shift»].

Theorem read_endpoint. ⟬∀ (b h : ℤ),
    b*(4*b ^ 2-3*h ^ 2)-b*h ^ 2 = 4*b*(b-h)*(b+h)⟭ is true.
Proof. By [exact «endpoint»].

Theorem read_cancel. ⟬∀ (d s j a b : ℤ) (_unit : a*s+b*d=1)
    (_hit : d ∣ s*j), d ∣ j⟭ is true.
Proof. By [exact «cancel»].

Theorem read_detect. ⟬∀ (d s j a b c : ℤ) (_unit : a*s+b*d=1),
    d ∣ c*d-s*j ↔ d ∣ j⟭ is true.
Proof. By [exact «detect»].

end PellResidue
