import DepthCharge
import Formula

namespace DepthCharge

Theorem read_cubic. ⟬∀ (a b : ℤ),
    (a+b)*(a ^ 2-a*b+b ^ 2)=a ^ 3+b ^ 3⟭ is true.
Proof. By [exact «cubic»].

Theorem read_distance. ⟬∀ (a b : ℤ),
    b ^ 3-b*(a ^ 2-a*b+b ^ 2)=a*b*(b-a)⟭ is true.
Proof. By [exact «distance»].

Theorem read_smallCross. ⟬∀ (j k p q d : ℤ)
    (_hj : 0 < j) (_hk : 0 < k) (_hp : 0 < p) (_hq : 0 < q)
    (_hjp : 3*j < d) (_hkp : 3*k < d) (_hpd : p < d) (_hqd : q < d),
    -(d ^ 2) < 3*(j*q-k*p) ∧ 3*(j*q-k*p) < d ^ 2⟭ is true.
Proof. By [exact «smallCross»].

end DepthCharge
