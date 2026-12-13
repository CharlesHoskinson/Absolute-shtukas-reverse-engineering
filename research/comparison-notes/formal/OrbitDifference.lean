import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith

namespace OrbitDifference

def vanishes {X : Type} (f : X → ℚ) (x : X) : List (X → X) → Prop
  | [] => f x = 0
  | T :: ts => vanishes f x ts ∧ vanishes (f ∘ T) x ts

theorem subtract {X : Type} (f g : X → ℚ) (x : X) (ts : List (X → X))
    (hf : vanishes f x ts) (hg : vanishes g x ts) :
    vanishes (fun y => f y - g y) x ts := by
  induction ts generalizing f g with
  | nil =>
    simp only [vanishes] at *
    rw [hf, hg, sub_self]
  | cons T ts ih =>
    rw [vanishes] at hf hg ⊢
    exact ⟨ih _ _ hf.1 hg.1, ih (f ∘ T) (g ∘ T) hf.2 hg.2⟩

theorem survive {X : Type} (x : X) (step : (X → ℚ) → (X → X) → X → ℚ)
    (choice : ∀ f T, step f T = f ∨ step f T = fun y => f (T y) - f y)
    (ts : List (X → X)) (f : X → ℚ) (h : vanishes f x ts) :
    ts.foldl step f x = 0 := by
  induction ts generalizing f with
  | nil => exact h
  | cons T ts ih =>
    rw [vanishes] at h
    rw [List.foldl_cons]
    apply ih
    rcases choice f T with a | a
    · rw [a]
      exact h.1
    · rw [a]
      exact subtract (f ∘ T) f x ts h.2 h.1

theorem escape (s : ℕ) (hs : 0 < s) (d : ℕ → ℚ) (b : ℚ)
    (start : d 0 ≤ s) (finish : 0 ≤ d (4*s))
    (drop : ∀ i < 4*s, d (i+1) + 3/8*b ≤ d i) :
    b ≤ 2/3 := by
  have bound (i : ℕ) (hi : i ≤ 4*s) : d i + i*(3/8*b) ≤ s := by
    induction i with
    | zero => simpa using start
    | succ i ih =>
      rw [Nat.cast_succ]
      linarith [drop i hi, ih (Nat.le_of_succ_le hi)]
  have h := bound (4*s) le_rfl
  simp only [Nat.cast_mul, Nat.cast_ofNat] at h
  have pos : 0 < (s : ℚ) := by exact_mod_cast hs
  by_contra! bad
  nlinarith

end OrbitDifference
#print axioms OrbitDifference.subtract
#print axioms OrbitDifference.survive
#print axioms OrbitDifference.escape
