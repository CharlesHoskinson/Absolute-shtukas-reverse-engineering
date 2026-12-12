import TraceDepth
import Formula

namespace Shtuka.TraceDepth
Theorem read_fifth. For all x : Int,
  ⟬(1+x) ^ 5-1-x ^ 5⟭ = ⟬5*x*(1+2*x+2*x ^ 2+x ^ 3)⟭.
Proof. By [(intros; ring)].

Theorem read_shifted. For all x : Int,
  ⟬(1+x)*(1-x-2*x ^ 2-2*x ^ 3-x ^ 4)-1⟭ = ⟬-x ^ 2*(3+4*x+3*x ^ 2+x ^ 3)⟭.
Proof. By [(intros; ring)].

Theorem read_race. For all e, m, b : Int,
  ⟬(5*m+4*b) - (5*e+m)⟭ = ⟬4*b - (5*e-4*m)⟭.
Proof. By [(intros; ring)].

Theorem read_low. For all e, m, b, c : Int,
  if ⟬4*c⟭ = ⟬5*e-4*m⟭, then
  if b < c,
  then ⟬5*m+4*b < 5*e+m ∧ 25*e-4*(5*m+4*b) = 4*(5*c-4*b)⟭ is true.
Proof. By [exact @«low»].

Theorem read_high. For all e, m, b, c : Int,
  if ⟬4*c⟭ = ⟬5*e-4*m⟭, then
  if c < b,
  then ⟬5*e+m < 5*m+4*b ∧ 25*e-4*(5*e+m) = 4*c⟭ is true.
Proof. By [exact @«high»].

Theorem read_normStep. For all m, a : Int,
  if ⟬4*a⟭ = ⟬5*m-1⟭,
  then ⟬4*(5*m+a)⟭ = ⟬5*(5*m)-1⟭.
Proof. By [(intros; linarith)].

Theorem read_endpoint. For all m : Int,
  if 25 ≤ m,
  then ⟬6 < 25 ∧ 6 < 5*m-4⟭ is true.
Proof. By [exact @«endpoint»].

Theorem read_thresholds. ⟬(5*2-4 : ℤ) = 6 ∧ (5*6-4 : ℤ) = 26 ∧ (5*26-4*16 : ℤ) = 66 ∧ (5*66-4*21 : ℤ) = 246 ∧
    (125 : ℤ) < 246⟭ is true.
Proof. By [exact @«thresholds»].

end Shtuka.TraceDepth
