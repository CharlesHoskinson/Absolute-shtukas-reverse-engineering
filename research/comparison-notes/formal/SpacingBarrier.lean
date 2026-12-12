module

public import Mathlib.Data.Fintype.Pigeonhole
public import Mathlib.Algebra.Order.Archimedean.Real.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring

/-!
# Collision and mesh bounds
The assignment of integers to the box, the metric estimate and the
effective radical comparison are external inputs.
-/

@[expose] public section
namespace Shtuka.Spacing

theorem collision {α : Type} [Fintype α] (f : α → ℕ) (hf : Function.Injective f)
    (m : ℕ) (hm : 0 < m) (h : m < Fintype.card α) :
    ∃ a b, f a ≠ f b ∧ f a % m = f b % m := by
  let g : α → Fin m := fun x => ⟨f x % m, Nat.mod_lt _ hm⟩
  obtain ⟨a,b,ne,eq⟩ := Fintype.exists_ne_map_eq_of_card_lt g (by simpa using h)
  exact ⟨a,b,fun e => ne (hf e),congrArg Fin.val eq⟩

theorem nearest (x a d : ℝ) (hd : 0 < d) :
    ∃ k : ℤ, 2*|x-(a+k*d)| ≤ d := by
  let y := (x-a)/d+1/2
  refine ⟨⌊y⌋, ?_⟩
  have h := mul_le_mul_of_nonneg_right (Int.floor_le y) hd.le
  have j := mul_lt_mul_of_pos_right (Int.lt_floor_add_one y) hd
  have e : y*d = x-a+d/2 := by
    unfold y
    rw [add_mul,div_mul_cancel₀ _ hd.ne']
    ring
  rw [show (2:ℝ)*|x-(a+⌊y⌋*d)| = |2*(x-(a+⌊y⌋*d))| by
    rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)]]
  exact abs_le.mpr ⟨by linarith,by linarith⟩

theorem mesh (m h r p q : ℝ) (hr : r ≤ h) (hp : 0 ≤ p) (hq : 0 < q)
    (cost : m*q ≤ 8*p*r) : m ≤ 8*p*h/q := by
  apply (le_div_iff₀ hq).mpr
  exact cost.trans (mul_le_mul_of_nonneg_left hr (by linarith))

theorem independent (a b c d : ℤ) (nz : a*d-b*c ≠ 0)
    (m : ℤ) (div : m ∣ a*d-b*c) : m ≤ |a*d-b*c| := by
  apply Int.le_of_dvd (abs_pos.mpr nz)
  rcases le_total 0 (a*d-b*c) with h|h
  · rwa [abs_of_nonneg h]
  · rw [abs_of_nonpos h]
    exact dvd_neg.mpr div

end Shtuka.Spacing
#print axioms Shtuka.Spacing.collision
#print axioms Shtuka.Spacing.nearest
#print axioms Shtuka.Spacing.mesh
#print axioms Shtuka.Spacing.independent
