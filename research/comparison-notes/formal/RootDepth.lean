module
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Data.ZMod.Basic
public import Mathlib.Algebra.BigOperators.Ring.Finset

/-! Scalar and inductive implications for a fixed coefficient precision at all root depths. -/
@[expose] public section
namespace Shtuka.RootDepth
open Finset
abbrev R := ZMod 25

theorem propagate {A : Type} [AddCommGroup A] (P : ℕ → A →+ A)
    (Rj Yj r y : ℕ → A) (b : ℕ) (h0 : Yj 0 = b • Rj 0)
    (hr : ∀ j, Rj (j+1) = r j + P j (Rj j))
    (hy : ∀ j, Yj (j+1) = y j + P j (Yj j))
    (hc : ∀ j, y j = b • r j) (a : ℕ) : Yj a = b • Rj a := by
  induction a with
  | zero => exact h0
  | succ a ih => rw [hy,hr,hc,ih,map_nsmul,smul_add]

theorem nextSlot (i j b q : ℕ) : 5*i % (5*q) = 5*(i%q) ∧
    5*(b*j) = b*(5*j) := by
  constructor
  · exact Nat.mul_mod_mul_left 5 i q
  · ring

theorem coefficient (i j : R) : 5*j + 25*j*i = 5*j := by
  rw [show (25:R)=0 by decide]
  simp

theorem lastStep (x : R) (h : 5*x=0) : x.val%5=0 := by
  revert h x
  decide
theorem mark (x : R) : (-120:R)*x = 5*((-24:R)*x) := by
  rw [← mul_assoc]
  rfl
theorem residue : (64:ZMod 5)*(119-96) ≠ 0 := by decide
theorem tail (v l m : ℤ) (h : 5*m < 2*(v*l)) :
    7*m < 2*m+2*(v*l) := by linarith
theorem error (l m : ℤ) (hm : 0 < m) (h : 2*m < l) :
    7*m < 4*m+2*l := by linarith
theorem digitCost (k v : ℤ) (h : k*v=2) : 7 < 2*(k*v+2) := by linarith
theorem joint {ι : Type} (s : Finset ι) (a c : ι → R) (z : R)
    (hz : 5*z=0) (b : R) (h : ∑ i ∈ s, c i * a i = 5*b) :
    ∑ i ∈ s, c i * (a i * z) = 0 := by
  simp only [← mul_assoc,← sum_mul,h]
  rw [mul_comm 5, mul_assoc,hz,mul_zero]
end Shtuka.RootDepth
#print axioms Shtuka.RootDepth.propagate
#print axioms Shtuka.RootDepth.nextSlot
#print axioms Shtuka.RootDepth.coefficient
#print axioms Shtuka.RootDepth.lastStep
#print axioms Shtuka.RootDepth.mark
#print axioms Shtuka.RootDepth.residue
#print axioms Shtuka.RootDepth.tail
#print axioms Shtuka.RootDepth.error
#print axioms Shtuka.RootDepth.digitCost
#print axioms Shtuka.RootDepth.joint
