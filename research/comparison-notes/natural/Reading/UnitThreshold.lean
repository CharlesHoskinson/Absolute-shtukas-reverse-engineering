import UnitThreshold
import Formula

namespace Shtuka
Theorem read_below_unit. For all g, h, x : Real,
  if g < h,
  then ⟬|((g + h) / 2 - x) / ((h - g) / 2)| < 1 ↔ g < x ∧ x < h⟭ is true.
Proof. By [exact @«below_unit»].

Theorem read_period_boundary. For all z, c : Real,
  if 0 < c, then
  if ⟬z - c⟭ ≠ ⟬0⟭, then
  if ⟬z + c⟭ ≠ ⟬0⟭,
  then ⟬|z / c|⟭ ≠ ⟬1⟭.
Proof. By [exact @«period_boundary»].

Theorem read_progression_window. For all left, right : Real and a, c, k : Int,
  ⟬∀
    (_ha :
    (a : ℝ) < left) (_ha' : left <
    (a : ℝ) + 1)
    (_hc :
    (c : ℝ) < -right) (_hc' : -right <
    (c : ℝ) + 1),
    left <
    (k : ℝ) ∧
    (k : ℝ) < right ↔ a < k ∧ k < -c⟭ is true.
Proof. By [exact @«progression_window»].

Theorem read_power_chain. ⟬∀ {R : Type*} [CommRing R] (p x : R)
    (n : ℕ),
    (∃ y, p ∣ y ∧ x = p ^ n * y) ↔ p ^ (n + 1) ∣ x⟭ is true.
Proof. By [exact @«power_chain»].

end Shtuka
