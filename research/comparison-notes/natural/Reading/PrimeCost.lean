import PrimeCost
import Formula

namespace PrimeCost

Theorem read_tangent. ⟬∀ (x D : ℝ) (_hx : 0 < x) (_hd : 0 < D),
    Real.log (30*x) ≤ Real.log (30*D) + x/D - 1⟭ is true.
Proof. By [exact «tangent»].

Theorem read_count. ⟬∀ (k L a S : ℝ) (_hk : 0 < k) (_hl : 0 < L)
    (_hp : k*a + k*Real.log k - k ≤ S),
    k*(a+Real.log L) ≤ S+L⟭ is true.
Proof. By [exact «count»].

Theorem read_charge. ⟬∀ (D k L S z cost : ℝ) (_hd : 0 < D) (_hl : 0 ≤ L)
    (_hz : 1 ≤ z) (_hk : k*D ≤ S+L)
    (_hc : cost ≤ k*(z-1)+S/D),
    cost*D ≤ (S+L)*z⟭ is true.
Proof. By [exact «charge»].

end PrimeCost
