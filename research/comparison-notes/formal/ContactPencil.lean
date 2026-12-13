import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.RingTheory.Coprime.Lemmas
import Mathlib.Tactic.Ring

namespace ContactPencil
open Polynomial
variable {K : Type} [Field K]

theorem scaled (w f g : K[X]) :
    derivative (w*f)*(w*g) - (w*f)*derivative (w*g) =
      w^2*(derivative f*g-f*derivative g) := by
  rw [derivative_mul, derivative_mul]
  ring

theorem tangent (p w f g : K[X]) (a b : K) (m n : ℕ)
    (hw : p^m ∣ w) (hf : p^n ∣ f-C a) (hg : p^n ∣ g-C b) :
    p^(m+m+(n-1)) ∣ derivative (w*f)*(w*g) - (w*f)*derivative (w*g) := by
  have df := pow_sub_one_dvd_derivative_of_pow_dvd hf
  have dg := pow_sub_one_dvd_derivative_of_pow_dvd hg
  rw [derivative_sub, derivative_C, sub_zero] at df dg
  rw [scaled, pow_add, pow_add, pow_two]
  exact mul_dvd_mul (mul_dvd_mul hw hw)
    (dvd_sub (dvd_mul_of_dvd_left df g) (dvd_mul_of_dvd_right dg f))

theorem repeatRoot (p x y z : K[X]) (a b : K)
    (hx : p ∣ x) (hz : p ∣ z) (h : p^2 ∣ x-z) :
    p^2 ∣ C a*y*(x-z)+C b*x*z := by
  have hprod := mul_dvd_mul hx hz
  rw [← pow_two] at hprod
  rw [mul_assoc (C b)]
  exact dvd_add (dvd_mul_of_dvd_right h _) (dvd_mul_of_dvd_right hprod _)

theorem degreeBound (d e l s u v w : Int)
    (first : d+e ≤ s)
    (second : d+2*e+l ≤ s+u+v+w)
    (left : s+u+l ≤ 2*d) (right : s+v+l ≤ 2*d) (last : s+w+l ≤ 2*d) :
    4*(e+l) ≤ 3*d := by omega

end ContactPencil
