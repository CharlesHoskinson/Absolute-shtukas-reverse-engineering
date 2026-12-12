import TwoBlock
import Formula

namespace Shtuka.TwoBlock
Theorem read_recover. ⟬∀ (u v : K), -u ^ 2+(u+v)*u = u*v⟭ is true.
Proof. By [(intros; ring)].

Theorem read_cancel. ⟬∀ (u v : K), (u+v)*u-u ^ 2=(u+v)*v-v ^ 2⟭ is true.
Proof. By [(intros; ring)].

Theorem read_correction. ⟬∀ (b : ZMod 25), -30*b+5*b=0⟭ is true.
Proof. By [exact @«correction»].

Theorem read_determinant. ⟬∀ (u v : K), u*(u*v)-v*(u*v)=u*v*(u-v)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_criterion. ⟬∀ (u v c e : K), (c*u+e*v=0 ∧ (c+e)*u*v=0) ↔ vanishes u v c e⟭ is true.
Proof. By [exact @«criterion»].

Theorem read_coeff. ⟬∀ (x : ZMod 25), 5*x=0 ↔ x.val%5=0⟭ is true.
Proof. By [exact @«coeff»].

Theorem read_shiftLoss. For all s, b : Int,
  if 6 ≤ s, then
  if 0 ≤ b, then
  if ⟬s ≤ 8 → 1 ≤ b⟭ is true,
  then ⟬70⟭ < ⟬20+4*s+15+20*b⟭.
Proof. By [exact @«shiftLoss»].

Theorem read_maskCard. For all m, n, r : Rat,
  if 0 < m, then
  if ⟬m*n*r⟭ ≤ ⟬m*m⟭,
  then ⟬n*r⟭ ≤ ⟬m⟭.
Proof. By [exact @«maskCard»].

Theorem read_maskShift. For all eps, a, t : Rat,
  if ⟬1-eps⟭ ≤ ⟬a/t⟭, then
  if 0 < t,
  then ⟬(1-eps)*t⟭ ≤ ⟬a⟭.
Proof. By [exact @«maskShift»].

end Shtuka.TwoBlock
