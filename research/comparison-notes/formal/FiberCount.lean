module

public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith

/-! Algebra in the sparse unordered-fiber argument. The determinant
estimate, root and norm bounds, and field counting are separate inputs. -/
@[expose] public section
namespace Shtuka.FiberCount

theorem window (d : ℝ) (hd : 2 ≤ d) :
    2 + 2*(d-1) - (7/8)*(3*d-1) ≤ -3/8 := by linarith

theorem scale (k d : ℝ) :
    d*k - (d*(k+1)-1) = 1-d := by ring

theorem smallDisk (d r x : ℝ) (hd : 2 ≤ d)
    (hr : 0 ≤ r) :
    (1-d)*r + 2*(d-1)*x ≤ 2*(d-1)*x := by
  have := mul_nonpos_of_nonpos_of_nonneg (show 1-d ≤ 0 by linarith) hr
  linarith

theorem chord (a b c m x : ℝ) :
    (x-m)*c + m*(a*x^2+b*x+c) - x*(a*m^2+b*m+c) = a*x*m*(x-m) := by ring

theorem radius (m x h : ℝ) (hx : 0 < x) (hm : 0 ≤ m) (hl : m ≤ x)
    (a u v w : ℝ) (ha : 1 ≤ 2*a)
    (hu : u ≤ h) (hv : v ≤ h) (hw : -h ≤ w)
    (he : (x-m)*u+m*v-x*w = a*x*m*(x-m)) :
    m*(x-m) ≤ 4*h := by
  have t := mul_le_mul_of_nonneg_left ha (show 0 ≤ x*m*(x-m) from
    mul_nonneg (mul_nonneg hx.le hm) (by linarith))
  have t₁ := mul_le_mul_of_nonneg_left hu (show 0 ≤ x-m by linarith)
  have t₂ := mul_le_mul_of_nonneg_left hv hm
  have t₃ := mul_le_mul_of_nonneg_left hw hx.le
  apply le_of_mul_le_mul_left _ hx
  linarith only [t,t₁,t₂,t₃,he]

theorem reducedFactor (r i : ℕ) (hi : 1 ≤ i) (hr : i ≤ r) :
    i+(2*(r-i)) ≤ 2*r-1 := by omega

end Shtuka.FiberCount
#print axioms Shtuka.FiberCount.window
#print axioms Shtuka.FiberCount.scale
#print axioms Shtuka.FiberCount.smallDisk
#print axioms Shtuka.FiberCount.chord
#print axioms Shtuka.FiberCount.radius
#print axioms Shtuka.FiberCount.reducedFactor
