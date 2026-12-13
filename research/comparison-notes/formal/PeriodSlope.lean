import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

namespace PeriodSlope

variable {R : Type*} [CommRing R] [LinearOrder R] [IsStrictOrderedRing R]

theorem odds (a j u v : R) (ha : 0 < a) (hj : 0 < j) (hu : 0 < u) (hv : 0 < v) :
    let t := j + 2*v
    let f := t + u
    let B := f*(a+f)
    let D := t*(a+t+2*u)
    let W := (u+v)^2
    let M := D + u^2 + W
    0 < 2*B*u*(M+2*W) + a*(2*B*D-M^2) := by
  dsimp
  ring_nf
  positivity

theorem power (a j u v : R) (ha : 0 < a) (hj : 0 < j) (hu : 0 < u) (hv : 0 < v) :
    let t := j + 2*v
    let f := t + u
    let D := t*(a+t+2*u)
    let W := (u+v)^2
    let M := D + u^2 + W
    0 < 2*f*(D*a+u*(M+2*W)+t*M)-M^2 := by
  dsimp
  ring_nf
  positivity

end PeriodSlope

#print axioms PeriodSlope.odds
#print axioms PeriodSlope.power
