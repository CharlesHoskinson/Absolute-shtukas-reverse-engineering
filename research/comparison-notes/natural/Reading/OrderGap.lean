import OrderGap
import Formula

namespace OrderGap

Theorem read_price. ⟬∀ (x y : ℝ) (_hx : 0 < x) (_hy : x ≤ y)
    (_base : 1 ≤ Real.log (30*x)),
    x * Real.log (30*y) ≤ y * Real.log (30*x)⟭ is true.
Proof. By [exact «price»].

Theorem read_pair. ⟬∀ (x y : ℝ) (_hx : 0 ≤ x) (_hy : x ≤ y),
    3*x*y ≤ 2*(x+y)*max x (y-x)⟭ is true.
Proof. By [exact «pair»].

Theorem read_single. ⟬∀ (a : ℕ) (_ha : 1 ≤ a),
    9*(a : ℝ) ^ 2 ≤ 12 + 4*a*((a : ℝ) ^ 2-1)⟭ is true.
Proof. By [exact «single»].


Theorem read_plusSingle. ⟬∀ (x t : ℝ) (_hx : 0 ≤ x) (_ht : 0 ≤ t),
    3*x*x+5*t*x ≤ 4*(t+x)*max t x ∧
    3*x*x+6*t*x ≤ 4*(t+x)*max t x+t*t⟭ is true.
Proof. By [exact «plusSingle»].

Theorem read_plusPair. ⟬∀ (x y t : ℝ) (_hx : 0 ≤ x) (_hy : x ≤ y) (_ht : 0 ≤ t),
    6*x*y + t*(x+y) ≤ 4*(t+x+y)*max x (y-x)⟭ is true.
Proof. By [exact «plusPair»].

end OrderGap
