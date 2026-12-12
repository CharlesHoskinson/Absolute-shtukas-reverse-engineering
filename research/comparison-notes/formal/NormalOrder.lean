module

public import Mathlib.Tactic.Linarith
public import Mathlib.Algebra.Order.Ring.Int

/-! Scalar estimates for normal root corrections. The digit formula
and the bounds on the digit sum are hypotheses. -/
@[expose] public section
namespace Shtuka.NormalOrder

theorem peak (p P i d f g : ℤ) (hp : 1 < p)
    (digits : i ≤ P*d) (legendre : (p-1)*f=i-d)
    (power : (p-1)*g=P-1) : P*f ≤ i*g := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr hp)
  linarith only [digits, congrArg (P * ·) legendre, congrArg (i * ·) power]

theorem root_margin (i f a : ℤ) (hi : 1 ≤ i) (hf : f ≤ i-1)
    (ha : 1 ≤ a) : a ≤ i*a-f := by
  linarith [mul_nonneg (sub_nonneg.mpr hi) (sub_nonneg.mpr ha)]

theorem second_precision (M v n j : ℤ) (hm : 0 < M)
    (test : 2*n*M ≤ v+j*M) (live : j < v) :
    (n+1)*M ≤ v+(v-n)*M := by
  linarith [mul_le_mul_of_nonneg_right (show j+1 ≤ v by omega) hm.le]

theorem first_failure (i M v j n f : ℤ)
    (failure : i*(v+(j-2*n)*M) < M*f) :
    i*v + M*(i*(j-2*n)-f) < 0 := by
  linarith only [failure]

end Shtuka.NormalOrder
#print axioms Shtuka.NormalOrder.peak
#print axioms Shtuka.NormalOrder.root_margin
#print axioms Shtuka.NormalOrder.second_precision
#print axioms Shtuka.NormalOrder.first_failure
