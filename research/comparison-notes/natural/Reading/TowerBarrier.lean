import TowerBarrier
import Formula

namespace TowerBarrier
variable {R : Type*} [CommRing R]
Theorem read_pell. ⟬∀ (x : R) (n : ℕ), c x n ^ 2 + (4-x ^ 2)*(pair x n).1 ^ 2 = 4⟭ is true.
Proof. By [exact «pell»].

Theorem read_incompatible. ⟬∀ (x : R) (n : ℕ) (_h : (4:R) ≠ 0) (_a : c x n = 0) (_b : (pair x n).1 = 0), False⟭ is true.
Proof. By [exact «incompatible»].

Theorem read_gap. ⟬∀ {x : ℝ} (_a : 0 < x) (_b : x < 2), |x-1| < 1⟭ is true.
Proof. By [exact «gap»].

end TowerBarrier
namespace TowerBarrier
Theorem read_sumBound. ⟬∀ {m j h a D : ℝ}
    (_hj : 0 ≤ j) (_hj' : j ≤ m)
    (_ha : 0 ≤ a) (_ha' : a ≤ 2*m*h)
    (_est : D ≤ 4*j*a)
    (_small : 16*m ^ 2*h < 1),
    D < 1⟭ is true.
Proof. By [exact @«sumBound»].

end TowerBarrier
