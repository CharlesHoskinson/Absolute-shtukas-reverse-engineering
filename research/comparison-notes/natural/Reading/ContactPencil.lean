import ContactPencil
import Formula

namespace ContactPencil
open Polynomial
variable {K : Type} [Field K]

Theorem read_scaled. ⟬∀ (w f g : K[X]),
    derivative (w*f)*(w*g) - (w*f)*derivative (w*g) =
      w ^ 2*(derivative f*g-f*derivative g)⟭ is true.
Proof. By [exact «scaled»].

Theorem read_tangent. ⟬∀ (p w f g : K[X]) (a b : K) (m n : ℕ)
    (_hw : p ^ m ∣ w) (_hf : p ^ n ∣ f-C a) (_hg : p ^ n ∣ g-C b),
    p ^ (m+m+(n-1)) ∣ derivative (w*f)*(w*g) - (w*f)*derivative (w*g)⟭ is true.
Proof. By [exact «tangent»].

Theorem read_repeatRoot. ⟬∀ (p x y z : K[X]) (a b : K)
    (_hx : p ∣ x) (_hz : p ∣ z) (_h : p ^ 2 ∣ x-z),
    p ^ 2 ∣ C a*y*(x-z)+C b*x*z⟭ is true.
Proof. By [exact «repeatRoot»].

Theorem read_degreeBound. ⟬∀ (d e l s u v w : Int)
    (_first : d+e ≤ s)
    (_second : d+2*e+l ≤ s+u+v+w)
    (_left : s+u+l ≤ 2*d) (_right : s+v+l ≤ 2*d) (_last : s+w+l ≤ 2*d),
    4*(e+l) ≤ 3*d⟭ is true.
Proof. By [exact «degreeBound»].

end ContactPencil
