import JointTrace
import Formula

namespace Shtuka.JointTrace
Theorem read_tShift. ⟬∀ (a b : K), pair (31*a) (6*b) = pair a b⟭ is true.
Proof. By [exact @«tShift»].

Theorem read_xShift. ⟬∀ (a b c : K), extra (26*a) (1*b) (1*c) = extra a b c⟭ is true.
Proof. By [exact @«xShift»].

Theorem read_derivativeZero. ⟬∀ (a b c : K), 30*a + 5*b + 25*c = 0⟭ is true.
Proof. By [exact @«derivativeZero»].

Theorem read_obstruction. ⟬∀ (a b c d e r s : K)
    (_r25 : r = pair (pair a b) (extra c d e))
    (_mixed : pair (pair (31*a) (6*b)) (extra (26*c) (1*d) (1*e)) = 0)
    (_last : pair r s = 0),
    r = 0 ∧ s = 0⟭ is true.
Proof. By [exact @«obstruction»].

Theorem read_combine. ⟬∀ {R : Type*} [CommRing R] (p d a b c y : R)
    (k : R)
    (_h : d*b = 5*k*c+a),
    d*y*(a+p*k*c) = d ^ 2*y*b+d*y*(p-5)*k*c⟭ is true.
Proof. By [exact @«combine»].

Theorem read_smallPair. For all k : Int,
  if 2 ≤ k,
  then ⟬35⟭ < ⟬20*k⟭.
Proof. By [(intros; linarith)].

Theorem read_bigIndex. For all l : Int,
  if 32 ≤ l,
  then ⟬175⟭ < ⟬50+4*l⟭.
Proof. By [(intros; linarith)].

Theorem read_middleIndex. For all l : Int,
  if 7 ≤ l,
  then ⟬35⟭ < ⟬10+4*l⟭.
Proof. By [(intros; linarith)].

Theorem read_five. For all m : Int,
  if 5 ≤ m,
  then ⟬124⟭ < ⟬25*m⟭.
Proof. By [(intros; linarith)].

Theorem read_two. For all m : Int,
  if 2 ≤ m,
  then ⟬30⟭ < ⟬25*m⟭.
Proof. By [(intros; linarith)].

Theorem read_coefficientLoss. ⟬∀ (x : ZMod 25), (25:ZMod 25)*x = 0⟭ is true.
Proof. By [exact @«coefficientLoss»].

Theorem read_finiteCost. For all b, n : Int,
  if 0 ≤ b, then
  if 1 ≤ n,
  then ⟬b⟭ ≤ ⟬n*b⟭.
Proof. By [exact @«finiteCost»].

end Shtuka.JointTrace
