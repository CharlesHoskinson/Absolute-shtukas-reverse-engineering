import OrbitDescent
import Formula

namespace OrbitDescent

Theorem read_invariant. ⟬∀ f n m : ℤ,
    (f*m-n) ^ 2-f*((f-1)*m-n)*((f*m-n)-((f-1)*m-n)) = n ^ 2-f*m*(n-m)⟭ is true.
Proof. By [exact @«invariant»].

Theorem read_descent. ⟬∀ f n m : ℤ, 4 ≤ f → 2*m ≤ n →
    n < (f-1)*m → f*m*(n-m) < n ^ 2 →
    0 < (f-1)*m-n ∧ (f-1)*m-n < m ∧ 2*((f-1)*m-n) ≤ f*m-n⟭ is true.
Proof. By [exact @«descent»].

Theorem read_support. ⟬∀ f x y : ℤ, 4 ≤ f → 2*y ≤ x → 0 ≤ y →
    2*(x-y) ≤ (f-1)*x-f*y ∧ 0 ≤ x-y⟭ is true.
Proof. By [exact @«support»].

Theorem read_transfer. ⟬∀ f a h d t : ℤ,
    a*(d-t)-h*(f*(d-t)-d) = (f*h-a)*t-((f-1)*h-a)*d⟭ is true.
Proof. By [exact @«transfer»].

end OrbitDescent
