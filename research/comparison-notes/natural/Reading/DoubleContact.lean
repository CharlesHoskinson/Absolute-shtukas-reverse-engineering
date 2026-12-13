import DoubleContact
import Formula

namespace DoubleContact
open Polynomial

Theorem read_bracket. ⟬∀ {R : Type*} [CommRing R] (p u v c d : R),
    p * u * (d - c) - (1 - p) * v * c =
    p * (u - 1) * (d - c) - (1 - p) * (v - 1) * c + (p * d - c)⟭ is true.
Proof. By [exact @«bracket»].

Theorem read_bound. ⟬∀ {K : Type*} [Field K] [CharZero K] (g l m b : K[X]) (r d : ℕ)
    (_hg : g ≠ 0) (_hz : g.coeff 0 = 0) (_hd : g.natDegree ≤ d)
    (_hl : IsCoprime X l) (_hm : X ^ (r - 1) ∣ m) (_hb : X ^ r ∣ b)
    (_he : l * derivative g = m * b) (_hr : 0 < r),
    2 * r ≤ d⟭ is true.
Proof. By [exact @«bound»].

end DoubleContact
