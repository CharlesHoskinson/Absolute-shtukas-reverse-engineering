import Mathlib.LinearAlgebra.Matrix.Diagonal

namespace CounterReuse

def jump {I R : Type*} [DecidableEq I] [Ring R] (a b : I) (x : I) : R :=
  (if x = b then 1 else 0) - (if x = a then 1 else 0)

theorem isolate {I R : Type*} [DecidableEq I] [Ring R] [Nontrivial R]
    (h : (-1 : R) ≠ 1) {a b c d : I} (ab : a ≠ b)
    (e : jump (R := R) a b = jump c d) : a = c ∧ b = d := by
  have ha := congrFun e a
  have hb := congrFun e b
  constructor
  · by_contra ac
    by_cases ad : a = d
    · subst d; simp [jump, ab, ac, h] at ha
    · simp [jump, ab, ac, ad] at ha
  · by_contra bd
    by_cases bc : b = c
    · subst c; simp [jump, Ne.symm ab, bd, Ne.symm h] at hb
    · simp [jump, Ne.symm ab, bd, bc] at hb

theorem common {I K : Type*} [Fintype I] [DecidableEq I] [Field K]
    (W : Matrix I I K) (A B C D : Matrix I I K) (x y : K)
    (hx : W * A = x • A) (hy : W * B = y • B)
    (ha : A * C = 1) (hb : B * D = 1) [Nonempty I] : x = y := by
  have u := congrArg (fun M => M * C) hx
  have v := congrArg (fun M => M * D) hy
  simp only [Matrix.mul_assoc, ha, hb, Matrix.mul_one, Matrix.smul_mul] at u v
  obtain ⟨i⟩ := ‹Nonempty I›
  simpa using congrArg (fun M : Matrix I I K => M i i) (u.symm.trans v)

end CounterReuse
#print axioms CounterReuse.isolate
#print axioms CounterReuse.common
