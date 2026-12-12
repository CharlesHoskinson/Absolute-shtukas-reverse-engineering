import QuadraticCost
import Formula

namespace QuadraticCost
Theorem read_norm. ⟬∀ {u t : ℝ}
    (_ht : t ^ 2 = u ^ 2+1),
    (u+t) ^ 2 * (u-t) ^ 2 = 1 ∧ (1-(u+t) ^ 2)*(1-(u-t) ^ 2) = -4*u ^ 2⟭ is true.
Proof. By [exact @«norm»].

Theorem read_support. ⟬∀ {w₁ w₂ D A : ℝ}
    (_h : 2 ≤ D)
    (_hw : 0 ≤ w₁)
    (_cost : D*w₁ + 2*w₂ ≤ D*A),
    2*(w₁+w₂) ≤ D*A⟭ is true.
Proof. By [exact @«support»].

Theorem read_weight. ⟬∀ {h base L k e : ℝ}
    (_pos : 0 < h)
    (_gap : base ≤ h+e)
    (_small : L < h-e)
    (_cost : k*h-base ≤ L)
    (_hk : 2 ≤ k),
    False⟭ is true.
Proof. By [exact @«weight»].

Theorem read_floorGain. For all a, b : Nat,
  ⟬a/2 ≤ (a+b)/2 ∧ (a+b)/2 ≤ a/2+b⟭ is true.
Proof. By [(intros; omega)].

end QuadraticCost
namespace QuadraticCost
Theorem read_traceGap. For all t : Real,
  if 1 < t, then
  if t < 2,
  then ⟬∀ (z : ℤ) (_hz : (z:ℝ)*t = t ^ 2+1), False⟭ is true.
Proof. By [exact @«traceGap»].

Theorem read_countBound. For all Y, errors : Real,
  if 256 ≤ Y, then
  if 0 ≤ errors, then
  if ⟬errors ^ 2⟭ ≤ ⟬2*Y⟭,
  then ⟬Y/16⟭ < ⟬Y/2 - (1/9+1/6)*Y - errors - Y/64⟭.
Proof. By [exact @«countBound»].

end QuadraticCost
