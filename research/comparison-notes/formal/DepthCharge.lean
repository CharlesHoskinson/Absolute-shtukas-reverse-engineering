import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace DepthCharge

theorem cubic (a b : ℤ) :
    (a+b)*(a^2-a*b+b^2)=a^3+b^3 := by ring

theorem distance (a b : ℤ) :
    b^3-b*(a^2-a*b+b^2)=a*b*(b-a) := by ring

theorem smallCross (j k p q d : ℤ)
    (hj : 0 < j) (hk : 0 < k) (hp : 0 < p) (hq : 0 < q)
    (hjp : 3*j < d) (hkp : 3*k < d) (hpd : p < d) (hqd : q < d) :
    -(d^2) < 3*(j*q-k*p) ∧ 3*(j*q-k*p) < d^2 := by
  have hd : 0 < d := by omega
  constructor
  · nlinarith [mul_lt_mul_of_pos_right hkp hp, mul_lt_mul_of_pos_left hpd hd]
  · nlinarith [mul_lt_mul_of_pos_right hjp hq, mul_lt_mul_of_pos_left hqd hd]

end DepthCharge
