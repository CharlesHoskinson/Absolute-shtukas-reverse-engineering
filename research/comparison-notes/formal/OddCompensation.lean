module

public import Mathlib.Algebra.Ring.Basic
public import Mathlib.Tactic.Ring

/-! Algebra of two odd pivot rows. All arithmetic and duality inputs
are separate hypotheses. -/
@[expose] public section
namespace Shtuka.OddCompensation
variable {R : Type*} [CommRing R]

theorem interpolate (a b c d i x y : R) (h : (a*d-b*c)*i=1) :
    ((x*d-y*c)*i)*a + ((y*a-x*b)*i)*c = x ∧
    ((x*d-y*c)*i)*b + ((y*a-x*b)*i)*d = y := by
  constructor
  · calc
      _ = x*((a*d-b*c)*i) := by ring
      _ = x := by rw [h, mul_one]
  · calc
      _ = y*((a*d-b*c)*i) := by ring
      _ = y := by rw [h, mul_one]

theorem pivot (a c i x y : R) (h : i*a=1) :
    x*a + y*c = 0 ↔ x = -(y*c*i) := by
  constructor
  · intro eq
    calc
      x = x*(i*a) - (x*a+y*c)*i := by rw [h, eq, zero_mul, sub_zero, mul_one]
      _ = -(y*c*i) := by ring
  · intro eq
    rw [eq]
    calc
      _ = y*c*(1-i*a) := by ring
      _ = 0 := by rw [h, sub_self, mul_zero]

theorem adjust (s t a b c d u v : R)
    (h : c = s*a) (h' : d = 4*t + s*b) :
    (-4*u*s)*a + 4*u*c = 0 ∧ (-4*u*s)*b + 4*u*d = 16*u*t ∧
    (-4*u*s)*v + 4*u*t = 4*u*(t-s*v) := by
  rw [h,h']
  constructor
  · ring
  constructor <;> ring

theorem through32 (x y a b i j : R) :
    16*(x+2*i) - ((1+2*a)*(16*x)+2*b*(16*y)) + 32*j =
      32*(i-a*x-b*y+j) := by ring

theorem ideal_factor (q r z : R) (h : q = z*r) :
    4*r ∣ 4*q := by
  exact ⟨z, by rw [h]; ring⟩

end Shtuka.OddCompensation
#print axioms Shtuka.OddCompensation.interpolate
#print axioms Shtuka.OddCompensation.pivot
#print axioms Shtuka.OddCompensation.adjust
#print axioms Shtuka.OddCompensation.through32
#print axioms Shtuka.OddCompensation.ideal_factor
