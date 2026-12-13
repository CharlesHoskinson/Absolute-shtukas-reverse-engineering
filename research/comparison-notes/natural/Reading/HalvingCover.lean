import HalvingCover
import Formula

namespace HalvingCover

Theorem read_image. ⟬∀ {K : Type*} [CommRing K] (a b v w : K)
    (_h : w ^ 2 = v * (v ^ 3 - a) * (v ^ 3 - b)),
    (v * w) ^ 2 = v ^ 3 * (v ^ 3 - a) * (v ^ 3 - b)⟭ is true.
Proof. By [exact @«image»].

Theorem read_lift. ⟬∀ {K : Type*} [Field K] (a b x y v : K) (_hv : v ≠ 0)
    (_hr : v ^ 3 = x) (_h : y ^ 2 = x * (x - a) * (x - b)),
    (y / v) ^ 2 = v * (v ^ 3 - a) * (v ^ 3 - b)⟭ is true.
Proof. By [exact @«lift»].

Theorem read_descent. ⟬∀ {G A : Type*} [AddCommGroup A] (act : G → A →+ A)
    (x y p q : A) (_hp : x + x = p) (_hq : y + y = q)
    (_hc : ∀ g, act g x - x = act g y - y),
    ∃ z, (∀ g, act g z = z) ∧ p - q = z + z⟭ is true.
Proof. By [exact @«descent»].

end HalvingCover
