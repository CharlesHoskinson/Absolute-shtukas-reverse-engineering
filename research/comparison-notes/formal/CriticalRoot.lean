import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

namespace CriticalRoot

theorem critical (k y p : ℤ) :
    (k-1)*(y+p)+y = k*y+(k-1)*p := by ring

theorem vanish (k p : ℤ) :
    (k-1)*p + (0-(k-1)*p) = 0 := by ring

theorem scaledNorm (b T q r : ℤ) :
    (2*q+b*r)^2+(4*T^2-b^2)*r^2 = 4*(q^2+b*q*r+T^2*r^2) := by ring

theorem cubic (p x a : ℤ) :
    (x-2*p)^2*(x+p)-27*a = x^3-3*p*x^2+4*p^3-27*a := by ring

theorem cubicDisc (p a : ℤ) :
    4*p^3*a-27*a^2 = a*(4*p^3-27*a) := by ring

theorem interval (x R p k : ℝ) (h : |x-k*R| ≤ 2*k*p) :
    k*(R-2*p) ≤ x ∧ x ≤ k*(R+2*p) := by
  rw [abs_le] at h
  constructor <;> linarith

theorem oddCorrection (k d : ℕ) (hk : k%2=1) (hd : d%2=1) (hl : d < k) :
    (k-1-d)%2=1 := by omega

#print axioms critical
#print axioms vanish
#print axioms scaledNorm
#print axioms cubic
#print axioms cubicDisc
#print axioms interval
#print axioms oddCorrection
end CriticalRoot
