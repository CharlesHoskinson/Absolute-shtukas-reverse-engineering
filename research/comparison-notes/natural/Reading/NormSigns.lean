import NormSigns
import Formula

namespace NormSigns

Theorem read_exchange. ⟬∀ (K : Type) [Field K] [CharZero K] (x y : K),
    ((x+y)/2) ^ 2 = (x ^ 2+y ^ 2+2*x*y)/4 ∧
    ((x+y)/2)*((x-y)/2) = (x ^ 2-y ^ 2)/4⟭ is true.
Proof. By [exact @«exchange»].

Theorem read_trace. ⟬∀ (K : Type) [Field K] [CharZero K] (B C r : K) (_h : r ^ 2 = 5),
    -C*((85*B+7*r)*(5-r)+(85*B-7*r)*(5+r))/20 = C*(7-85*B)/2⟭ is true.
Proof. By [exact @«trace»].

Theorem read_toric. ⟬∀ (K : Type) [Field K] [CharZero K] (r : K) (_h : r ^ 2 = 2),
    (4+2*r)*(2+2*r) = 4*(3+2*r)*r⟭ is true.
Proof. By [exact @«toric»].

end NormSigns
