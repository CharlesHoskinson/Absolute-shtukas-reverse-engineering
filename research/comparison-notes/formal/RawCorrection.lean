module
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Abel

/-! Scalar identities for the weight-two correction at 25. -/
@[expose] public section
namespace Shtuka.RawCorrection

theorem traceStep {R : Type*} [CommRing R] (d t p : R) :
    (5-d)*t + (d-t)*p = d*(5-t)+(d-t)*(p-5) := by ring

theorem divideStep {R : Type*} [CommRing R] (d : R) :
    (5-d)^2=d*(d-10)+25 := by ring

theorem lastStep {R : Type*} [CommRing R] (p : R) : p-10 = -5+(p-5) := by ring

theorem splitSum {R : Type*} [CommRing R] (a b c d e f g i j : R) :
    (a*f+b*g+c*f^2+d*f*g+e*g^2) +
    ((a+2*c*f+d*g)*i+(b+d*f+2*e*g)*j+c*i^2+d*i*j+e*j^2) =
    a*(f+i)+b*(g+j)+c*(f+i)^2+d*(f+i)*(g+j)+e*(g+j)^2 := by ring

theorem cross : (-6:ZMod 25)*5= -5 := by decide
theorem secondT : (-6:ZMod 25)*4=2*(-12) := by decide
theorem secondW (x : ZMod 25) : 4*(5-x)=2*(10-2*x) := by ring
theorem thirdT : (-6:ZMod 25)*24=2*3 := by decide
theorem thirdW : (24:ZMod 25)=2*12 := by decide
theorem pair (x : ZMod 25) : 13*(2*x)=x := by
  rw [← mul_assoc, show (13:ZMod 25)*2=1 by decide, one_mul]

theorem inclusion (x : ZMod 25) : 5*x=0 ↔ x.val%5=0 := by
  revert x
  decide

theorem combined {R : Type*} [AddCommGroup R] (h a b c x y z : R)
    (ha : b = h-a+x) (hb : y=c) (hc : z=0) :
    h=(a+b+c)-(x+y+z) := by
  rw [ha,hb,hc]
  abel

end Shtuka.RawCorrection
#print axioms Shtuka.RawCorrection.traceStep
#print axioms Shtuka.RawCorrection.divideStep
#print axioms Shtuka.RawCorrection.lastStep
#print axioms Shtuka.RawCorrection.splitSum
#print axioms Shtuka.RawCorrection.cross
#print axioms Shtuka.RawCorrection.secondT
#print axioms Shtuka.RawCorrection.secondW
#print axioms Shtuka.RawCorrection.thirdT
#print axioms Shtuka.RawCorrection.thirdW
#print axioms Shtuka.RawCorrection.pair
#print axioms Shtuka.RawCorrection.inclusion
#print axioms Shtuka.RawCorrection.combined
