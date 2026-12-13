import ForcedOrders
import Formula

namespace ForcedOrders
variable {p : ℕ} [Fact p.Prime]

Theorem read_initial. ⟬∀ {x y d k : ℕ} (_odd : Odd p) (_lt : y ^ d < x ^ d)
    (_hit : p ∣ x ^ d - y ^ d) (_unit : ¬ p ∣ x ^ d)
    (_free : ¬ p ∣ k),
    padicValNat p (x ^ (d*k) - y ^ (d*k)) = padicValNat p (x ^ d - y ^ d)⟭ is true.
Proof. By [exact @«initial» p _].

Theorem read_opposite. ⟬∀ {x y d k : ℕ} (_odd : Odd p) (_oddK : Odd k)
    (_hit : p ∣ x ^ d + y ^ d) (_unit : ¬ p ∣ x ^ d)
    (_free : ¬ p ∣ k),
    padicValNat p (x ^ (d*k) + y ^ (d*k)) = padicValNat p (x ^ d + y ^ d)⟭ is true.
Proof. By [exact @«opposite» p _].

end ForcedOrders
