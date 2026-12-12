module
public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Algebra.BigOperators.Pi

/-! Finite assembly of branch tests with overlapping support. -/
@[expose] public section
namespace Shtuka.CoverTrace
open Finset
variable {A I B J : Type} [AddCommGroup A] [Fintype I] [Fintype B] [Fintype J]

theorem diagonal (x : I → I → A) (off : ∀ l k, l ≠ k → x l k = 0) (k : I) :
    ∑ l, x l k = x k k := by
  classical
  exact sum_eq_single_of_mem k (mem_univ _) (fun l _ h => off l k h)

theorem row (x : I → I → A) (off : ∀ l k, l ≠ k → x l k = 0) (l : I) :
    ∑ k, x l k = x l l := by
  classical
  exact sum_eq_single_of_mem l (mem_univ _) (fun k _ h => off l k (Ne.symm h))

theorem collapse [DecidableEq I] (x : B → J → I → A) (label : B → J → Option I)
    (off : ∀ b j k, label b j ≠ some k → x b j k = 0) (k : I) :
    ∑ b, ∑ j, x b j k =
      ∑ b, ∑ j, (if label b j = some k then ∑ i, x b j i else 0) := by
  classical
  apply sum_congr rfl
  intro b _
  apply sum_congr rfl
  intro j _
  split
  next h =>
    symm
    apply sum_eq_single_of_mem k (mem_univ _)
    intro i _ hi
    exact off b j i (by rw [h]; exact fun e => hi (Option.some.inj e).symm)
  next h => exact off b j k h

theorem assemble (x : B → I → I → A) (off : ∀ b l k, l ≠ k → x b l k = 0)
    (period : I → A) (integrate : ∀ k, ∑ b, ∑ l, x b l k = period k) (k : I) :
    ∑ b, ∑ i, x b k i = period k := by
  rw [← integrate k]
  exact sum_congr rfl fun b _ => (row (x b) (off b) k).trans (diagonal (x b) (off b) k).symm

theorem noLift {V : Type} [AddCommGroup V] (p : V →+ (I → A))
    (x : B → I → I → A) (off : ∀ b l k, l ≠ k → x b l k = 0)
    (period : I → A) (integrate : ∀ k, ∑ b, ∑ l, x b l k = period k)
    (v : B → V) (unit : ∀ b k, p (v b) k = ∑ i, x b k i)
    (obstruction : ∀ t, p t ≠ period) : False := by
  apply obstruction (∑ b, v b)
  funext k
  rw [map_sum, Finset.sum_apply]
  exact (sum_congr rfl fun b _ => unit b k).trans (assemble x off period integrate k)

#print axioms diagonal
#print axioms row
#print axioms collapse
#print axioms assemble
#print axioms noLift
end Shtuka.CoverTrace
