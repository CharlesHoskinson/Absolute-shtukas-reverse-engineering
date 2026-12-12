import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace SelectivePacking

/-- The two possible terms in the packet count at freed cube mass z. -/
def Pack (q t A R h e z : ℝ) : Prop :=
  q ≤ t-A-z+e ∨ q ≤ R-h+A+2*z+e

/-- If the first term covers this prefix, it also covers the next,
unless the middle-case bound already holds. -/
theorem step {q t A R h e z b P D : ℝ}
    (h₀ : q ≤ t-A-z+e) (h₁ : Pack q t A R h e (z+b))
    (hb : b ≤ P) (ht : 4*t ≤ 3*h-R+9*P+2*A)
    (hp : P ≤ 2*R+D/2-3*q+e) :
    q ≤ t-A-(z+b)+e ∨ 45*q ≤ h+27*R+13*D/2+19*e := by
  rcases h₁ with h₁|h₁
  · exact Or.inl h₁
  · right; linarith

theorem select {q t A R h e b c f P D : ℝ}
    (ha : A ≤ 3*P) (hb : b ≤ P) (hc : c ≤ P) (hf : f ≤ P)
    (hp : P ≤ 2*R+D/2-3*q+e)
    (ht : 4*t ≤ 3*h-R+9*P+2*A)
    (hu : 4*(t-A-(b+c+f)) ≤ 3*h-R+3*P)
    (h₀ : Pack q t A R h e 0)
    (h₁ : Pack q t A R h e (0+b))
    (h₂ : Pack q t A R h e (0+b+c))
    (h₃ : Pack q t A R h e (0+b+c+f)) :
    10*q ≤ 7*R-h+3*D/2+4*e ∨
    45*q ≤ h+27*R+13*D/2+19*e ∨
    13*q ≤ 3*h+5*R+3*D/2+7*e := by
  rcases h₀ with a|a
  · right
    rcases step a h₁ hb ht hp with u|u
    · rcases step u h₂ hc ht hp with v|v
      · rcases step v h₃ hf ht hp with w|w
        · right; linarith
        · exact Or.inl w
      · exact Or.inl v
    · exact Or.inl u
  · left; linarith

/-- Arithmetic identity for reconstructing the second point. -/
theorem recover {K : Type*} [Field K] (s t w a : K)
    (hs : s = a*t) (hw : s+1 = w*(t+1)) :
    (a-w)*t = w-1 := by
  rw [hs] at hw
  rw [sub_mul, show a*t = w*(t+1)-1 from eq_sub_of_add_eq hw]
  ring

end SelectivePacking
#print axioms SelectivePacking.step
#print axioms SelectivePacking.select
#print axioms SelectivePacking.recover
