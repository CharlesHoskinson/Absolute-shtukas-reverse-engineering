import HorizontalDegree
import Formula

namespace HorizontalDegree
open Polynomial

Theorem read_degree_sum. ⟬∀ {K : Type*} [Field K] [CharZero K] (x y z : K[X]),
    x.natDegree ≠ 0 → y.natDegree ≠ 0 → derivative z = x * derivative y →
    z.natDegree = x.natDegree + y.natDegree⟭ is true.
Proof. By [exact @«degree_sum»].

Theorem read_collision_value. ⟬∀ {K : Type*} [Field K] (m : ℕ) (t s : K),
    s = t ^ m → s ^ m = 2*t + 2 →
    2*(m:K)*t ^ (m+1) - (s ^ (m+1) - 2*((m:K)+1)*s) =
      2*t ^ m*(((m:K)-1)*t + (m:K))⟭ is true.
Proof. By [exact @«collision_value»].

Theorem read_stationary. ⟬∀ {K : Type*} [Field K] [CharZero K] (f g : K[X]) (a : K),
    (derivative f).eval a = (derivative g).eval a → (f-g).natDegree ≠ 0 →
    (derivative (f-g)).eval a = 0 ∧ derivative (f-g) ≠ 0 ∧
    (derivative (f-g)).natDegree < (f-g).natDegree⟭ is true.
Proof. By [exact @«stationary»].

end HorizontalDegree
