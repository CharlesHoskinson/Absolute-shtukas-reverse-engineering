import Mathlib.RingTheory.Coprime.Lemmas
import Mathlib.Algebra.Order.Ring.Abs
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace MovingDenominator

theorem primitive {R : Type*} [CommRing R] (x y e r : R) (k : ℕ)
    (hc : IsCoprime x y) (hx : e ∣ r * x ^ k) (hy : e ∣ r * y ^ k) :
    e ∣ r := by
  obtain ⟨a,b,h⟩ := hc.pow_left (m := k) |>.pow_right (n := k)
  obtain ⟨u,hu⟩ := hx
  obtain ⟨v,hv⟩ := hy
  refine ⟨a*u+b*v, ?_⟩
  linear_combination a * hu + b * hv - r * h

theorem cancel (q r e c u v z : ℤ) (k : ℕ)
    (he : e ≠ 0) (hr : r ≠ 0) (hd : e ∣ r) (hc : c = e * z)
    (hi : r * q ^ k = u * c + v * e) :
    |q ^ k| ≤ |u * z + v| := by
  obtain ⟨s,hs⟩ := hd
  have hn : s ≠ 0 := by
    intro h
    exact hr (by rw [hs,h,mul_zero])
  have h : s * q ^ k = u * z + v := by
    apply mul_left_cancel₀ he
    rw [hs,hc] at hi
    linear_combination hi
  rw [← h, abs_mul]
  exact le_mul_of_one_le_left (abs_nonneg _) (Int.one_le_abs hn)

theorem exponents (d e : ℕ) (hd : 0 < d) (he : 0 < e) :
    d + 3*e - 1 ≤ (d+2)*e := by
  obtain ⟨a, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hd.ne'
  obtain ⟨b, rfl⟩ := Nat.exists_eq_succ_of_ne_zero he.ne'
  simp only [Nat.succ_mul, Nat.mul_succ]
  omega

end MovingDenominator

#print axioms MovingDenominator.primitive
#print axioms MovingDenominator.cancel
#print axioms MovingDenominator.exponents
