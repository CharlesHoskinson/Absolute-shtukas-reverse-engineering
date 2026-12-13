import QuinticChart
import Formula

namespace QuinticChart
open Polynomial
variable {K : Type} [Field K]

Theorem read_partitions. ⟬∀ (p q r : ℕ) (_pos : 1 ≤ p) (_pq : p ≤ q) (_qr : q ≤ r)
    (_pair : q+r ≤ 5) (_total : 6 ≤ p+q+r),
    (p=1 ∧ q=1 ∧ r=4) ∨ (p=1 ∧ q=2 ∧ r=3) ∨
    (p=2 ∧ q=2 ∧ r=2) ∨ (p=2 ∧ q=2 ∧ r=3)⟭ is true.
Proof. By [exact «partitions»].

Theorem read_critical. ⟬∀ (f g : K[X]) (k : K),
    derivative (f-C k*g)*g-(f-C k*g)*derivative g =
      derivative f*g-f*derivative g⟭ is true.
Proof. By [exact «critical»].

Theorem read_remainder. ⟬∀ (d f g a b : K[X]) (k : K)
    (_hf : d ∣ f-a) (_hg : d ∣ g-b) (_h : d ∣ f-C k*g),
    d ∣ a-C k*b⟭ is true.
Proof. By [exact «remainder»].

Theorem read_determinant. ⟬∀ (a b c d k : K) (_h : a=k*c) (_j : b=k*d),
    a*d-b*c=0⟭ is true.
Proof. By [exact «determinant»].

Theorem read_strictRatio. ⟬∀ (d r : ℕ) (_large : 3 ≤ d) (_four : d ≠ 4)
    (_order : r ≤ 2) (_three : d=3 → r ≤ 1) (_five : d=5 → r ≤ 1),
    3*r ≤ d⟭ is true.
Proof. By [exact «strictRatio»].

end QuinticChart
