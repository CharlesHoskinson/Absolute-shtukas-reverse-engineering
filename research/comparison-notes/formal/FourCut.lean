import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace FourCut

theorem residual (s b : ℤ) :
    (2*s+b)^2-5*s*((2*s+b)-s) = b^2-b*s-s^2 := by ring

theorem lengths (a t c : ℕ) (ha : 0 < a) (hc : a < c) :
    let b := a+t
    let d := b+c
    let n := 2*c+3*a+t
    b < d ∧ d < d+a ∧ d+a < n-a ∧ n-a < n ∧
    c+t < d+a ∧ 2*(c-1)+3*(a-1)+(t+1)=n-4 := by
  dsimp
  omega

theorem transfer (e d h a f : ℤ) (hd : e-1 ≤ d) (ha : a ≤ h)
    (hf : f = 0 ∨ f = 1) (cover : f = 0 → a+1 ≤ h) :
    -f ≤ h-a+d-e := by
  rcases hf with h0|h1
  · linarith [cover h0]
  · linarith

theorem rescale (h a z : ℤ) : (h+z)-(a+z) = h-a := by ring

end FourCut
#print axioms FourCut.residual
#print axioms FourCut.lengths
#print axioms FourCut.transfer
#print axioms FourCut.rescale
