import MovingDepth
import Formula

namespace MovingDepth

Theorem read_factorColumns. ⟬∀ (s t a b c d e f g h i : ℤ),
    det (s*a) b (t*c) (s*d) e (t*f) (s*g) h (t*i) =
    s*t*det a b c d e f g h i⟭ is true.
Proof. By [exact «factorColumns»].

Theorem read_replaceLift. ⟬∀ (k j a b c d e f g h i : ℤ),
    det a b (c-k*a-j*b) d e (f-k*d-j*e) g h (i-k*g-j*h) =
    det a b c d e f g h i⟭ is true.
Proof. By [exact «replaceLift»].

Theorem read_forceZero. ⟬∀ (q z : ℤ) (_hd : q ∣ z) (_hl : -q < z) (_hu : z < q),
    z = 0⟭ is true.
Proof. By [exact «forceZero»].

end MovingDepth
