import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace ReciprocalCount

theorem budget {A B C H q : ℝ} (ord : A ≤ B) (hb : B ≤ H)
    (mx : H ≤ 1) (rad : 2*(A+B)+C ≤ 1)
    (row : 2*q ≤ B+C+max q (2*A)) (pair : q ≤ A+B)
    (large : 4 < 9*q) :
    q ≤ B+C ∧ A+B+C-q ≤ 1-2*q ∧
    2*(1-2*q) < q-A-C ∧ 2 < 9*(q-A-C) ∧
    A+C/2+H/2-q ≤ 2*(1-2*q) ∧
    A+C/2+H/2-q < H-B := by
  have hv : q ≤ B+C := by
    rcases max_choice q (2*A) with h | h <;> rw [h] at row <;> linarith
  exact ⟨hv, by linarith, by linarith, by linarith, by linarith, by linarith⟩

theorem crossing {c t u cap item : ℝ} (prior : 2*c ≤ t)
    (cost : 2*item ≤ t ∨ item ≤ u) (h₁ : t < cap)
    (h₂ : u+t/2 < cap) : c+item < cap := by
  rcases cost with h|h <;> linarith

theorem contradictionFromSelection {q A C H x y : ℝ}
    (cost : x < q-A-C) (gain : A+C/2+H/2-q < y-x)
    (pack : q ≤ max (A+C+x) (A+C/2+H/2-(y-x))) : False := by
  rcases max_choice (A+C+x) (A+C/2+H/2-(y-x)) with h|h <;> rw [h] at pack <;> linarith

theorem determinantGap (x l η K : ℝ) (hx : 0 ≤ x) (hl : 0 < l)
    (hs : K < η*(2*l-1)) :
    x*l*(l-1)+K*l < (x/2+η)*l*(2*l-1) := by
  nlinarith [mul_lt_mul_of_pos_right hs hl, mul_nonneg hx hl.le]

#print axioms budget
#print axioms crossing
#print axioms contradictionFromSelection
#print axioms determinantGap
end ReciprocalCount

namespace ReciprocalCount
theorem circle (A B : ℤ) : (A-B)^2+4*A*B=(A+B)^2 := by ring
theorem square (A B : ℤ) : -16*A*B+4*(A+B)^2=4*(A-B)^2 := by ring
theorem absorb {h M R V c ε K : ℝ}
    (height : 2*h = M) (abc : M ≤ R + V + (ε/2)*M + K)
    (rad : 2*V ≤ M + c) :
    h ≤ R + c/2 + ε*h + K := by
  nlinarith [congrArg (fun t => ε*t) height]
#print axioms circle
#print axioms square
#print axioms absorb
end ReciprocalCount
