import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic.Ring

namespace SteinbergLift

/-- A coboundary of a function on a quotient is symmetric on pairs
    whose images commute, even if the source elements do not commute. -/
theorem obstruction (G Q : Type) [Group G] [Group Q] (p : G → Q) (f : Q → ℤ)
    (g h : G) (hp : ∀ a b, p (a*b) = p a * p b) (hc : p g * p h = p h * p g) :
    f (p h) - f (p (g*h)) + f (p g) = f (p g) - f (p (h*g)) + f (p h) := by
  rw [hp, hp h g, hc]
  ring

/-- Triviality of both mixed restrictions implies constancy on fibers. -/
theorem descent (G Q V : Type) [Group G] [Group Q] [AddCommGroup V]
    (p : G → Q) (b : G → G → V)
    (hp : ∀ x y, p (x*y) = p x * p y)
    (hd : ∀ x y z, b x y + b (x*y) z = b x (y*z) + b y z)
    (hk : ∀ x k, p k = 1 → b x k = 0 ∧ b k x = 0)
    (x y r s : G) (hx : p x = p r) (hy : p y = p s) :
    b x y = b r s := by
  have he : p 1 = 1 := by
    have h := hp 1 1
    rw [one_mul] at h
    exact mul_left_cancel (show p 1 * p 1 = p 1 * 1 by rw [mul_one]; exact h.symm)
  have ha : p (r*x⁻¹) = 1 := by rw [hp, ← hx, ← hp, mul_inv_cancel, he]
  have hb : p (y⁻¹*s) = 1 := by rw [hp, ← hy, ← hp, inv_mul_cancel, he]
  have h := hd (r*x⁻¹) x y
  rw [(hk x _ ha).2, (hk (x*y) _ ha).2, zero_add, zero_add, inv_mul_cancel_right] at h
  have k := hd r y (y⁻¹*s)
  rw [(hk (r*y) _ hb).1, (hk y _ hb).1, add_zero, add_zero, mul_inv_cancel_left] at k
  exact h.symm.trans k

/-- The two mixed numerators before the top-digit adjustment. -/
theorem mixed (U B C X M Z : ℤ) :
    (B+C)*X+U*M-B*X-C*X = U*M ∧ M*U+Z*C-C*Z = U*M := by
  constructor <;> ring

#print axioms obstruction
#print axioms descent
#print axioms mixed
end SteinbergLift
