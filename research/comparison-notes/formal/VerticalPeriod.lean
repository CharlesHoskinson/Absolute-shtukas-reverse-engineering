module
public import Mathlib.Algebra.Group.Hom.Basic
public import Mathlib.Algebra.BigOperators.Pi

/-! Exactness and period comparisons, with geometric hypotheses explicit. -/
@[expose] public section
namespace Shtuka.VerticalPeriod
variable {A B C D E P : Type} [AddCommGroup A] [AddCommGroup B]
  [AddCommGroup C] [AddCommGroup D] [AddCommGroup E] [AddCommGroup P]

theorem liftPeriod (m : ℕ) (thin : A →+ C) (change : B →+ C)
    (thickBoundary : B →+ D) (thinBoundary : C →+ E) (res : D →+ E)
    (ordinary : A →+ P) (period : C →+ P)
    (exactness : ∀ c, thinBoundary c = 0 → ∃ a, thin a = c)
    (weighted : ∀ b, thinBoundary (change b) = m • res (thickBoundary b))
    (torsion : ∀ e : E, m • e = 0)
    (compatible : ∀ a, period (thin a) = ordinary a) (b : B) :
    ∃ a, ordinary a = period (change b) := by
  obtain ⟨a, ha⟩ := exactness (change b) ((weighted b).trans (torsion _))
  exact ⟨a, (compatible a).symm.trans (congrArg period ha)⟩

theorem splitStep (inc : A →+ B) (proj : B →+ C) (sec : C →+ B)
    (exactness : ∀ b, proj b = 0 → ∃ a, inc a = b)
    (rightInv : ∀ c, proj (sec c) = c) (b : B) :
    ∃ a, b = inc a + sec (proj b) := by
  obtain ⟨a, ha⟩ := exactness (b - sec (proj b)) (by rw [map_sub, rightInv, sub_self])
  exact ⟨a, by rw [ha, sub_add_cancel]⟩

theorem uniqueStep (inc : A →+ B) (proj : B →+ C) (sec : C →+ B)
    (inj : Function.Injective inc) (zero : ∀ a, proj (inc a) = 0)
    (rightInv : ∀ c, proj (sec c) = c) (a a' : A) (c c' : C)
    (h : inc a + sec c = inc a' + sec c') : a = a' ∧ c = c' := by
  have e := congrArg proj h
  simp only [map_add, zero, rightInv, zero_add] at e
  subst c'
  exact ⟨inj (add_right_cancel h), rfl⟩

omit [AddCommGroup A] in
theorem block {I : Type} [Fintype I] (x : I → I → P)
    (off : ∀ l k, l ≠ k → x l k = 0)
    (strict : I → P) (integral : ∀ k, ∑ l, x l k = strict k)
    (ordinary : A → I → P)
    (lift : ∃ a, ∀ l, ordinary a l = ∑ k, x l k)
    (forbidden : ∀ a, ordinary a ≠ strict) : False := by
  classical
  obtain ⟨a, ha⟩ := lift
  apply forbidden a
  funext k
  rw [ha, ← integral k]
  apply Finset.sum_congr rfl
  intro l _
  by_cases h : l = k
  · rw [h]
  · rw [off l k h, off k l (Ne.symm h)]

#print axioms liftPeriod
#print axioms splitStep
#print axioms uniqueStep
#print axioms block
end Shtuka.VerticalPeriod
