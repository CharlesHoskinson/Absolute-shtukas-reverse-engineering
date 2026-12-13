import Mathlib.Tactic.Ring

namespace NormSigns

/-- A change from the two conjugates to their half sum and difference. -/
theorem exchange (K : Type) [Field K] [CharZero K] (x y : K) :
    ((x+y)/2)^2 = (x^2+y^2+2*x*y)/4 ∧
    ((x+y)/2)*((x-y)/2) = (x^2-y^2)/4 := by
  constructor <;> ring

/-- Trace after dividing by the square of the fifth-root difference. -/
theorem trace (K : Type) [Field K] [CharZero K] (B C r : K) (h : r^2 = 5) :
    -C*((85*B+7*r)*(5-r)+(85*B-7*r)*(5+r))/20 = C*(7-85*B)/2 := by
  calc
    _ = C*(14*r^2-850*B)/20 := by ring
    _ = _ := by rw [h]; ring

/-- The product of doubling functions on the toric specialization. -/
theorem toric (K : Type) [Field K] [CharZero K] (r : K) (h : r^2 = 2) :
    (4+2*r)*(2+2*r) = 4*(3+2*r)*r := by
  calc
    _ = 8+12*r+4*r^2 := by ring
    _ = 12*r+8*r^2 := by rw [h]; ring
    _ = _ := by ring

#print axioms exchange
#print axioms trace
#print axioms toric
end NormSigns
