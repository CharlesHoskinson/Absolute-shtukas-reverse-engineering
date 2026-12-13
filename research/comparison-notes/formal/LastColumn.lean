import Mathlib.LinearAlgebra.Span.Basic

namespace LastColumn

variable {K A : Type} [Field K] [Ring A] [Module K A]

def change (moves : List (A × A)) : A :=
  (moves.map fun m => m.1 * m.2).sum

theorem visible (V : Submodule K A) (moves : List (A × A))
    (h : ∀ m ∈ moves, m.1 * m.2 ∈ V) :
    change moves ∈ V := by
  unfold change
  induction moves with
  | nil => simp
  | cons m ms ih =>
    simp only [List.map_cons, List.sum_cons]
    exact V.add_mem (h m (by simp)) (ih (fun n hn => h n (by simp [hn])))

theorem recover (V : Submodule K A) (moves : List (A × A)) (x y : A) (c : K)
    (hc : c ≠ 0) (h : ∀ m ∈ moves, m.1 * m.2 ∈ V)
    (hy : y ∈ V) (he : change moves - y = c • x) :
    x ∈ V := by
  have ht := V.sub_mem (visible V moves h) hy
  rw [he] at ht
  simpa only [inv_smul_smul₀ hc] using V.smul_mem c⁻¹ ht

end LastColumn
#print axioms LastColumn.visible
#print axioms LastColumn.recover
