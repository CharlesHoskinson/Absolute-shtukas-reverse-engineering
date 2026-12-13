import MovingDenominator
import Formula

namespace MovingDenominator

Theorem read_primitive. ⟬∀ {R : Type*} [CommRing R] (x y e r : R) (k : ℕ)
    (_hc : IsCoprime x y) (_hx : e ∣ r * x ^ k) (_hy : e ∣ r * y ^ k),
    e ∣ r⟭ is true.
Proof. By [exact @«primitive»].

Theorem read_cancel. ⟬∀ (q r e c u v z : ℤ) (k : ℕ)
    (_he : e ≠ 0) (_hr : r ≠ 0) (_hd : e ∣ r) (_hc : c = e * z)
    (_hi : r * q ^ k = u * c + v * e),
    |q ^ k| ≤ |u * z + v|⟭ is true.
Proof. By [exact @«cancel»].

Theorem read_exponents. ⟬∀ (d e : ℕ) (_hd : 0 < d) (_he : 0 < e),
    d + 3*e - 1 ≤ (d+2)*e⟭ is true.
Proof. By [exact @«exponents»].

end MovingDenominator
