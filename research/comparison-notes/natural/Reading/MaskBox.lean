import MaskBox
import Formula

namespace MaskBox
Theorem read_capacity. ⟬∀ {u m w k a b : ℕ}
    (encode : Box u (w*m) b → Fin k → Fin w → Box u m a)
    (_inj : Function.Injective encode),
    b ^ ((w*m+1) ^ u) ≤ ((a ^ ((m+1) ^ u)) ^ w) ^ k⟭ is true.
Proof. By [exact @«capacity»].

Theorem read_digit. ⟬∀ {x base w : ℕ}
    (_h : x < base ^ (w+1)),
    ∃ d y : ℕ, d < base ∧ y < base ^ w ∧ x = d + base*y⟭ is true.
Proof. By [exact @«digit»].

end MaskBox
namespace MaskBox
Theorem read_contact. ⟬∀ {K : Type*} [Field K] (a b j k : K)
    (_hne : j ≠ k)
    (_hj : a+j*b=0)
    (_hk : a+k*b=0),
    ∀ t : K, a+t*b=0⟭ is true.
Proof. By [exact @«contact»].

Theorem read_block. ⟬∀ {m x y : ℕ} (_hy : y ≤ m) (_hx : y ≠ 0 → m ≤ x+1), (m-1)*y ≤ m*x⟭ is true.
Proof. By [exact @«block»].

end MaskBox
namespace MaskBox
Theorem read_contactUnit. ⟬∀ {R : Type*} [CommRing R] (a b j k : R)
    (_hu : IsUnit (j-k))
    (_hj : a+j*b=0)
    (_hk : a+k*b=0),
    ∀ t : R, a+t*b=0⟭ is true.
Proof. By [exact @«contactUnit»].

end MaskBox
