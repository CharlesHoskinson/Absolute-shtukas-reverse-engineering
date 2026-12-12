import PlaneSign
import Formula

namespace Shtuka.PlaneSign
Theorem read_cubic. For all k, n : Int,
  if k ≤ 9, then
  if ⟬10⟭ ≤ ⟬k+n⟭,
  then 1 ≤ n.
Proof. By [(intros; linarith)].

Theorem read_positiveSquare. For all m : Int,
  if 2 ≤ m,
  then ⟬0⟭ < ⟬(4*m+1) ^ 2-12*m ^ 2⟭.
Proof. By [exact @«positiveSquare»].

Theorem read_loss. For all m, p : Int,
  if 2 ≤ m, then
  if 0 < p,
  then ⟬3*p⟭ < ⟬2*m*p⟭.
Proof. By [exact @«loss»].

Theorem read_height. For all w, g, c, e, d : Rat,
  if ⟬w⟭ ≤ ⟬c+3*g+e⟭, then
  if ⟬-d⟭ ≤ ⟬-c⟭,
  then ⟬w⟭ ≤ ⟬3*g+(e+d)⟭.
Proof. By [(intros; linarith)].

Theorem read_chain. For all b : Rat,
  if ⟬b⟭ < ⟬1/2⟭,
  then ⟬b < (b+2)/5 ∧ (b+2)/5 < 1/2⟭ is true.
Proof. By [exact @«chain»].

Theorem read_tame. ⟬∀ (a : ZMod 5) (_h : 2*a = 4*a), a = 0⟭ is true.
Proof. By [exact @«tame»].

Theorem read_trace. ⟬∀ (d : ZMod 25), 5*(5-d) ^ 2 = 5*d ^ 2⟭ is true.
Proof. By [exact @«trace»].

end Shtuka.PlaneSign
