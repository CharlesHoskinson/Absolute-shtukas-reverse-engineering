import ShadowOrder
import Formula

namespace Shtuka.ShadowOrder
open Polynomial
variable {K : Type} [Field K]
Theorem read_eliminate. ⟬∀ (l r u t dl dr n : K[X])
    (_h : t * (u * dl * r + (l+r-u)*dr*l) = n*l*r*(l+r)),
    l*r*(n*(l+r)-t*(dl+dr)) = t*(u-l)*(dl*r-l*dr)⟭ is true.
Proof. By [exact «eliminate»].

Theorem read_supported. ⟬∀ (h u t dh n : K[X]) (_hs : h ∣ t*u*dh), h ∣ (2*u-h)*(n*h-t*dh)⟭ is true.
Proof. By [exact «supported»].

Theorem read_contact. ⟬∀ (l r h t b v w j : K[X]) (a c d : ℕ)
    (_hl : l.natDegree = h.natDegree)
    (_hr : r.natDegree = h.natDegree)
    (_ht : t.natDegree = 1)
    (_hb : b.natDegree + d ≤ h.natDegree)
    (_hv : v.natDegree + c ≤ h.natDegree)
    (_hw : w.natDegree + a + 1 ≤ 2*h.natDegree)
    (_he : l*r*j = t*v*w)
    (_hs : h ∣ b*j)
    (_hn : t*v*w ≠ 0)
    (_hbn : b ≠ 0),
    a+c+d ≤ h.natDegree⟭ is true.
Proof. By [exact «contact»].

end Shtuka.ShadowOrder
