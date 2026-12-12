module

public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Basic.Real.Basic

/-!
# Two denominators on one grid

All coprimality and grid witnesses are explicit. The asymptotic analytic
input and the inhomogeneous logarithm estimate are outside this file.
-/

@[expose] public section
namespace Shtuka.SecondShadow

theorem transfer (l h u p q : ℤ) (eq : q*(u-l) = p*(h-l)) :
    q*u = p*h+(q-p)*l := by linarith

theorem reduced_factor (d a b x y z : ℤ) (bez : x*a+y*d = 1)
    (mul : a*b = d*z) : b = d*(x*z+y*b) := by
  calc
    b = (x*a+y*d)*b := by rw [bez, one_mul]
    _ = x*(a*b)+d*(y*b) := by ring
    _ = d*(x*z+y*b) := by rw [mul]; ring

theorem original_large (l h u p q i j a b : ℤ)
    (eq : q*u = p*h+(q-p)*l) (orig : j*u = i*h)
    (bez : a*l+b*h = 1) : h ∣ j*(q-p) := by
  refine ⟨a*(q*i-j*p)+b*j*(q-p), ?_⟩
  have step : j*(q-p)*l = h*(q*i-j*p) := by
    linear_combination q*orig - j*eq
  linear_combination a*step - j*(q-p)*bez

theorem separation (h j p q : ℤ) (hj : 0 < j)
    (hp : 0 < p) (hlt : p < q) (div : h ∣ j*(q-p)) :
    h < j*q := by
  have bound := Int.le_of_dvd (mul_pos hj (sub_pos.mpr hlt)) div
  linarith [mul_pos hj hp]

theorem error_identity (t y f v ell : ℝ) (grid : y = t+(1-t)*v) :
    v*ell-1 = (y-f)*ell + (f*ell-1) - t*(1-v)*ell := by
  rw [grid]
  ring

end Shtuka.SecondShadow
#print axioms Shtuka.SecondShadow.transfer
#print axioms Shtuka.SecondShadow.reduced_factor
#print axioms Shtuka.SecondShadow.original_large
#print axioms Shtuka.SecondShadow.separation
#print axioms Shtuka.SecondShadow.error_identity
