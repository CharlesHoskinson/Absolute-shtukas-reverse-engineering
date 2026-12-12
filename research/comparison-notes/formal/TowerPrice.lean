import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace TowerPrice

theorem degree (m d n h : ℕ) (hn : 0 < n) (hd : 0 < d) (bound : d ≤ m)
    (e : m * (n*h) = n*d) : d = m := by
  have he : m*h = d := Nat.eq_of_mul_eq_mul_left hn (by rw [← e]; ring)
  have hh : 1 ≤ h := Nat.pos_of_ne_zero (by intro hz; rw [hz, mul_zero] at he; omega)
  have := Nat.mul_le_mul_left m hh
  omega

theorem product (b T q : ℤ) :
    (2*q+b)^2+(4*T^2-b^2) = 4*(T^2+b*q+q^2) := by ring

theorem avoid (L v b T : ℤ) :
    (L+v*b)*(L-v*b)-v^2*(4*T^2-b^2) = L^2-4*v^2*T^2 := by ring

theorem scale (x y : ℝ)
    (sep : 2*y ≤ x ∨ 2*x ≤ y) : x+y ≤ 3*|x-y| := by
  rcases sep with h | h
  · linarith [le_abs_self (x-y)]
  · linarith [neg_le_abs (x-y)]

theorem total (s c a e r t : ℝ) (charge : c ≤ a+e)
    (identity : s = c-a+r) (spread : r ≤ t) : c+s ≤ a+2*e+t := by linarith

#print axioms degree
#print axioms product
#print axioms avoid
#print axioms scale
#print axioms total
end TowerPrice
