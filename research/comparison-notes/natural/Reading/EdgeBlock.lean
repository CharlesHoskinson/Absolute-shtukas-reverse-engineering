import EdgeBlock
import Formula

namespace EdgeBlock

Theorem read_cross. ⟬∀ {R : Type*} [CommRing R] (q r x y u v a b : R)
    (_h : x = r * y + q * a) (_g : v = r * u + q * b),
    q ∣ x * u - v * y⟭ is true.
Proof. By [exact @«cross»].

Theorem read_spacing. ⟬∀ (q x y z w : ℤ) (_h : q ∣ x*w - z*y)
    (_hlt : z*y < x*w), z*y + q ≤ x*w⟭ is true.
Proof. By [exact @«spacing»].

end EdgeBlock
