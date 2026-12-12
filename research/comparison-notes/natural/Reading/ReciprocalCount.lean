import ReciprocalCount
import Formula

namespace ReciprocalCount
Theorem read_budget. ⟬∀ {A B C H q : ℝ}
    (_ord : A ≤ B)
    (_hb : B ≤ H)
    (_mx : H ≤ 1)
    (_rad : 2*(A+B)+C ≤ 1)
    (_row : 2*q ≤ B+C+max q (2*A))
    (_pair : q ≤ A+B)
    (_large : 4 < 9*q),
    q ≤ B+C ∧ A+B+C-q ≤ 1-2*q ∧ 2*(1-2*q) < q-A-C ∧ 2 < 9*(q-A-C) ∧ A+C/2+H/2-q ≤ 2*(1-2*q) ∧ A+C/2+H/2-q < H-B⟭ is true.
Proof. By [exact @«budget»].

Theorem read_crossing. ⟬∀ {c t u cap item : ℝ}
    (_prior : 2*c ≤ t)
    (_cost : 2*item ≤ t ∨ item ≤ u)
    (_h₁ : t < cap)
    (_h₂ : u+t/2 < cap),
    c+item < cap⟭ is true.
Proof. By [exact @«crossing»].

Theorem read_contradictionFromSelection. ⟬∀ {q A C H x y : ℝ}
    (_cost : x < q-A-C)
    (_gain : A+C/2+H/2-q < y-x)
    (_pack : q ≤ max (A+C+x) (A+C/2+H/2-(y-x))),
    False⟭ is true.
Proof. By [exact @«contradictionFromSelection»].

Theorem read_determinantGap. For all x, l, η, K : Real,
  if 0 ≤ x, then
  if 0 < l, then
  if ⟬K⟭ < ⟬η*(2*l-1)⟭,
  then ⟬x*l*(l-1)+K*l⟭ < ⟬(x/2+η)*l*(2*l-1)⟭.
Proof. By [exact @«determinantGap»].

end ReciprocalCount
namespace ReciprocalCount
Theorem read_circle. For all A, B : Int,
  ⟬(A-B) ^ 2+4*A*B⟭ = ⟬(A+B) ^ 2⟭.
Proof. By [(intros; ring)].

Theorem read_square. For all A, B : Int,
  ⟬-16*A*B+4*(A+B) ^ 2⟭ = ⟬4*(A-B) ^ 2⟭.
Proof. By [(intros; ring)].

Theorem read_absorb. ⟬∀ {h M R V c ε K : ℝ}
    (_height : 2*h = M)
    (_abc : M ≤ R + V + (ε/2)*M + K)
    (_rad : 2*V ≤ M + c),
    h ≤ R + c/2 + ε*h + K⟭ is true.
Proof. By [exact @«absorb»].

end ReciprocalCount
