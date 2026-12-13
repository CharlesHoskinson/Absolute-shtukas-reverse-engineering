import RealContact
import Formula

namespace RealContact

Theorem read_parity. ⟬∀ (a b : ℕ) (_hodd : b % 2 = 1) (_hs : 4 ∣ b + a)
    (_hd : 4 ∣ b * (b - a)) (_hlt : a < b), False⟭ is true.
Proof. By [exact @«parity»].

Theorem read_residual. ⟬∀ {R : Type*} [Field R]
    (t p y u v b : R)
    (_hy : 2 * t * (1 - t) * u = t * (1 - t) + (p - t) ^ 2 + y)
    (_hv : 2 * (1 - 2*t) * u + 2 * t * (1 - t) * v =
      1 - 2*t + 2 * (p - t) * (u - 1) + b)
    (_hb : t * (1 - t) * b = 2 * (p - t) * y),
    t * (1 - t) * (2 * (1 - 2*t) * u + 2 * t * (1 - t) * v -
      (1 - 2*t) - 2 * (p - t) * (u - 1)) =
    2 * (p - t) * (2 * t * (1 - t) * u - t * (1 - t) - (p - t) ^ 2)⟭ is true.
Proof. By [exact @«residual»].

end RealContact
