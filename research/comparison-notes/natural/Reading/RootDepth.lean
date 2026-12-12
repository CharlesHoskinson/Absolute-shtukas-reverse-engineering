import RootDepth
import Formula

namespace Shtuka.RootDepth
open Finset
Theorem read_propagate. ⟬∀ {A : Type} [AddCommGroup A]
    (P : ℕ → A →+ A) (Rj Yj r y : ℕ → A)
    (b : ℕ)
    (_h0 : Yj 0 = b • Rj 0)
    (_hr : ∀ j, Rj (j+1) = r j + P j (Rj j))
    (_hy : ∀ j, Yj (j+1) = y j + P j (Yj j))
    (_hc : ∀ j, y j = b • r j)
    (a : ℕ),
    Yj a = b • Rj a⟭ is true.
Proof. By [exact @«propagate»].

Theorem read_nextSlot. For all i, j, b, q : Nat,
  ⟬5*i % (5*q) = 5*(i%q) ∧ 5*(b*j) = b*(5*j)⟭ is true.
Proof. By [exact @«nextSlot»].

Theorem read_coefficient. ⟬∀ (i j : R), 5*j + 25*j*i = 5*j⟭ is true.
Proof. By [exact @«coefficient»].

Theorem read_lastStep. ⟬∀ (x : R) (_h : 5*x=0), x.val%5=0⟭ is true.
Proof. By [exact @«lastStep»].

Theorem read_mark. ⟬∀ (x : R), (-120:R)*x = 5*((-24:R)*x)⟭ is true.
Proof. By [exact @«mark»].

Theorem read_residue. ⟬(64:ZMod 5)*(119-96) ≠ 0⟭ is true.
Proof. By [exact @«residue»].

Theorem read_tail. For all v, l, m : Int,
  if ⟬5*m⟭ < ⟬2*(v*l)⟭,
  then ⟬7*m⟭ < ⟬2*m+2*(v*l)⟭.
Proof. By [(intros; linarith)].

Theorem read_error. For all l, m : Int,
  if 0 < m, then
  if ⟬2*m⟭ < ⟬l⟭,
  then ⟬7*m⟭ < ⟬4*m+2*l⟭.
Proof. By [(intros; linarith)].

Theorem read_digitCost. For all k, v : Int,
  if ⟬k*v⟭ = ⟬2⟭,
  then ⟬7⟭ < ⟬2*(k*v+2)⟭.
Proof. By [(intros; linarith)].

Theorem read_joint. ⟬∀ {ι : Type}
    (s : Finset ι) (a c : ι → R)
    (z : R)
    (_hz : 5*z=0)
    (b : R)
    (_h : ∑ i ∈ s, c i * a i = 5*b),
    ∑ i ∈ s, c i * (a i * z) = 0⟭ is true.
Proof. By [exact @«joint»].

end Shtuka.RootDepth
