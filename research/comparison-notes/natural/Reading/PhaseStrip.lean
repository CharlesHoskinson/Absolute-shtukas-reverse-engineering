import PhaseStrip
import Formula

namespace PhaseStrip

Theorem read_containsInteger. ⟬∀ (m l u : ℤ) (_hm : 0 < m),
    (l - 1) / m < u / m ↔ ∃ k : ℤ, l ≤ k * m ∧ k * m ≤ u⟭ is true.
Proof. By [exact @«containsInteger»].

Theorem read_cancelLine. ⟬∀ {R : Type*} [CommRing R] (a b x y z p q r : R),
    (y-x) * ((r-(a*z+b))-(p-(a*x+b))) -
    (z-x) * ((q-(a*y+b))-(p-(a*x+b))) =
    (y-x) * (r-p)-(z-x) * (q-p)⟭ is true.
Proof. By [exact @«cancelLine»].

end PhaseStrip
