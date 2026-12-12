module

public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.NormNum

/-! Scalar identities for a contact-one transfer and the rotation obstruction. -/
@[expose] public section
namespace Shtuka.TraceTransfer

theorem normDepth (m k : ℤ) (h : 4*k=3*(m-1)) : 3*m-4*k=3 := by linarith

theorem primeExponent (d k : ℤ) (h : 4*k=3*(5*d-1)) :
    k = 3 + 5*(k-3*d) := by linarith

theorem shift (m b h t : ℤ) : (b-h+m*t)-b=m*t-h := by ring

theorem block {R : Type*} [CommMonoid R] (h k hh kk w : R)
    (segments : h*kk=k*hh) :
    (kk*w)*h = (hh*k)*w := by
  calc
    _ = h*kk*w := by ac_rfl
    _ = (hh*k)*w := by rw [segments,mul_comm k hh]

theorem mixed {R : Type*} [CommMonoid R] (p q a b c d : R)
    (ratio : p*b=q*a) :
    (p*c)*(b*d)=(q*d)*(a*c) := by
  calc
    _ = p*b*(c*d) := by ac_rfl
    _ = (q*d)*(a*c) := by rw [ratio]; ac_rfl

theorem project (x : ZMod 5) : (4:ZMod 5)*(x+2*(3*x)+4*(3^2*x)+8*(3^3*x))=x := by
  have h : (4:ZMod 5)*(1+2*3+4*3^2+8*3^3)=1 := by decide
  calc
    _ = (4*(1+2*3+4*3^2+8*3^3))*x := by ring
    _ = x := by rw [h, one_mul]

theorem opposite (u a b : ℤ) : 2*((-5*u)*a+5*u*b) = -10*u*(a-b) := by ring

theorem unitDigit : (-2:ZMod 5)*23 ≠ 0 := by decide

theorem commonClear : (5:ZMod 25)*(-10)*23=0 := by decide

theorem nextDigit : (5:ZMod 125)*(-10)*23 ≠ 0 := by decide

end Shtuka.TraceTransfer
#print axioms Shtuka.TraceTransfer.normDepth
#print axioms Shtuka.TraceTransfer.primeExponent
#print axioms Shtuka.TraceTransfer.shift
#print axioms Shtuka.TraceTransfer.block
#print axioms Shtuka.TraceTransfer.mixed
#print axioms Shtuka.TraceTransfer.project
#print axioms Shtuka.TraceTransfer.opposite
#print axioms Shtuka.TraceTransfer.unitDigit
#print axioms Shtuka.TraceTransfer.commonClear
#print axioms Shtuka.TraceTransfer.nextDigit
