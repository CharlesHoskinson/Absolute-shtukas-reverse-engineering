import OrdinaryBarrier
import Formula

namespace OrdinaryBarrier
Theorem read_squareBlock. For all s : Real,
  ⟬4*(cubic s ^ 3 + 1)⟭ = ⟬3*(cubic s + 1)*(1+3*s ^ 2)*(12*s ^ 2+1) ^ 2⟭.
Proof. By [exact @«squareBlock»].

Theorem read_traceMetric. For all u, v : Real,
  ⟬((u+v)/2) ^ 2 + ((u-v)/2) ^ 2⟭ = ⟬(u ^ 2+v ^ 2)/2⟭.
Proof. By [(intros; ring)].

Theorem read_obstruction. ⟬∀ {h L r a c g t E : ℝ}
    (_ht : 0 ≤ t)
    (_height : 9*t ≤ 2*h+E)
    (_size : g ≤ 3*t+E)
    (_rad : 2*r ≤ g+a)
    (_triv : r ≤ g)
    (_block : c ≤ 5*t+E)
    (_cost : 2*h ≤ 2*L+2*r+max 0 (c-a)+E),
    t ≤ 2*L+4*E⟭ is true.
Proof. By [exact @«obstruction»].

end OrdinaryBarrier
