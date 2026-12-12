import TraceSeparation
import Formula

namespace Shtuka.TraceSeparation
Theorem read_fifthStep. For all u : Rat,
  if ⟬u⟭ ≤ ⟬1/4⟭,
  then ⟬5*u⟭ ≤ ⟬1+u⟭.
Proof. By [(intros; linarith)].

Theorem read_contact. For all s, m : Rat,
  if 1 ≤ m, then
  if ⟬s=0 ∧ m=1 ∨ s=1 ∧ m=5 ∨ 2 ≤ s⟭ is true,
  then ⟬9/4⟭ ≤ ⟬s+1+5/(4*m)⟭.
Proof. By [exact @«contact»].

Theorem read_tame. For all a, b : Int,
  ⟬(a - 3*b + 2) - ((a - b) - 2*(b-1))⟭ = ⟬0⟭.
Proof. By [(intros; ring)].

Theorem read_separator. ⟬∀ (x : ZMod 25) (_h : (13 ^ 2-3*13+2)*x=0), x=0⟭ is true.
Proof. By [exact @«separator»].

Theorem read_inverse. ⟬(2 : ZMod 25)*13 = 1⟭ is true.
Proof. By [exact @«inverse»].

Theorem read_higherContact. For all d, k : Int,
  if 2 ≤ d, then
  if 2 ≤ k,
  then ⟬d+1⟭ ≤ ⟬d*k⟭.
Proof. By [exact @«higherContact»].

Theorem read_logError. For all d, k, v : Int,
  if 2 ≤ d, then
  if 2 ≤ k, then
  if ⟬4*v⟭ ≤ ⟬k-1⟭,
  then ⟬5⟭ < ⟬4*(d*k-v-(d-1))⟭.
Proof. By [exact @«logError»].

Theorem read_digit. For all e, gap : Int,
  if ⟬4*gap⟭ ≤ ⟬e⟭,
  then ⟬5*e-4*gap⟭ ≥ ⟬4*e⟭.
Proof. By [(intros; linarith)].

Theorem read_branchStep. For all m : Int,
  if 25 ≤ m,
  then ⟬5*(5*(m-1)-4)-4*41 = 25*m-209 ∧ 25*m-209 > 66⟭ is true.
Proof. By [exact @«branchStep»].

Theorem read_fields. ⟬(5*26-4*16 : ℤ)=66 ∧ (5*66-4*21 : ℤ)=246 ∧ (5*121-4*16 : ℤ)=541 ∧ (5*541-4*416 :
    ℤ)=1041 ∧ (5*3041-4*416 : ℤ)=13541⟭ is true.
Proof. By [exact @«fields»].

end Shtuka.TraceSeparation
