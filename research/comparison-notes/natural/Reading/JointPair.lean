import JointPair
import Formula

namespace Shtuka.JointPair
Theorem read_digit. ⟬∀ (a : ZMod 25), 5*a = 0 → a.val % 5 = 0⟭ is true.
Proof. By [exact @«digit»].

Theorem read_missed. ⟬(5:ZMod 25) ≠ 0 ∧ (5:K) = 0⟭ is true.
Proof. By [exact @«missed»].

Theorem read_xFirst. ⟬∀ (a b : K), -(1*a)-26*b = -a-b⟭ is true.
Proof. By [exact @«xFirst»].

Theorem read_xSecond. ⟬∀ (a b c : K), -(6*a)-31*b+26*c = -a-b+c⟭ is true.
Proof. By [exact @«xSecond»].

Theorem read_eliminate. ⟬∀ (c e u v s : K)
    (_hc : c = 0)
    (_he : -c-e = 0)
    (_hv : -u-v = 0)
    (_hs : s = -u-v+e),
    s = 0⟭ is true.
Proof. By [exact @«eliminate»].

Theorem read_opposite. ⟬∀ (a b x : ZMod 25) (_h : 5*x = 0) (_k : ∃ t, a-b = 5*t), a*x + b*(-x) = 0⟭ is true.
Proof. By [exact @«opposite»].

Theorem read_tail. For all j : Int,
  if 63 ≤ j,
  then ⟬175⟭ < ⟬50 + 2*j⟭.
Proof. By [(intros; linarith)].

Theorem read_unpaired. For all j : Int,
  if 13 ≤ j,
  then ⟬35⟭ < ⟬10 + 2*j⟭.
Proof. By [(intros; linarith)].

end Shtuka.JointPair
