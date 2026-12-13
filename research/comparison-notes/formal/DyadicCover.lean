import Mathlib.Tactic.Ring

namespace DyadicCover

theorem squareCover (b c : ℤ) :
    (c-b)^2 + 4*b*c = (b+c)^2 := by ring

theorem cubeCover (b c : ℤ) :
    4*b^3 - c*(3*b-c)^2 = (b-c)^2*(4*b-c) := by ring

theorem cubeEven (t : ℤ) :
    4*(2*(2*t+1))^3 = 32*(2*(4*t^3+6*t^2+3*t)+1) := by ring

theorem cubeOdd (t u : ℤ) :
    3*(2*t)-(2*u+1) = 2*(3*t-u-1)+1 := by ring

theorem cubeResidue (b c : ℤ) :
    c*(3*b-c)^2 = c^3 + b*(9*b*c-6*c^2) := by ring

end DyadicCover
