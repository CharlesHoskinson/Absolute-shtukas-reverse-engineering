module

public import Mathlib.Algebra.Group.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Tactic.Ring

/-! Algebraic steps for a triangular Galois action and the
three-depth determinant. No Galois realization is assumed by Lean. -/
@[expose] public section
namespace Shtuka.ThreeDepth
variable {R G : Type} [CommRing R] [Group G]

theorem commutator (k : R) (u a b : G → R)
    (cross : ∀ g h, b (g*h) = b g + b h + k * u g * a h)
    (s t h : G) (mult : h*(t*s)=s*t) (kernel : u h=0) :
    b h = k * (u s * a t - u t * a s) := by
  have eq := congrArg b mult
  rw [cross h, cross t, cross s, kernel] at eq
  linear_combination eq

theorem reference (k d logt rho y : R) :
    k * (2*d*y - 2*logt*(rho*d)) = 2*k*d*(y-rho*logt) := by
  ring

theorem unique_minimum (x y z : ℤ) (xy : x < y) (yz : y < z) :
    4*x+2*y+z < x+2*y+4*z ∧
    4*x+2*y+z < x+4*y+2*z ∧
    4*x+2*y+z < 2*x+y+4*z ∧
    4*x+2*y+z < 2*x+4*y+z ∧
    4*x+2*y+z < 4*x+y+2*z := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem residual (h v x a : R) (vanish : v=0)
    (labels : v=215*a + 96*x) (mark : h=0) :
    215*(a+h) = -96*x := by
  rw [mark, add_zero]
  linear_combination vanish - labels

end Shtuka.ThreeDepth
#print axioms Shtuka.ThreeDepth.commutator
#print axioms Shtuka.ThreeDepth.reference
#print axioms Shtuka.ThreeDepth.unique_minimum
#print axioms Shtuka.ThreeDepth.residual
