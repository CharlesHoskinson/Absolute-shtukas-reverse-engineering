module

public import Mathlib.Algebra.Polynomial.Derivative
public import Mathlib.Algebra.Polynomial.AlgebraMap
public import Mathlib.Tactic.Ring

/-!
# Three marked fibers

The geometric inputs are stated separately in the proof note.
Here we check the scalar inequalities and the final function-field contradiction.
-/

@[expose] public section

namespace Shtuka

/-- The overlap of two multiplicities is controlled by the overlap after scaling. -/
theorem overlap_bound (f g N : ℕ) (hn : 1 ≤ N) :
    N * f ≤ N * min f g + (N * f - g) := by
  rcases le_total f g with h | h
  · rw [min_eq_left h]
    omega
  · rw [min_eq_right h]
    have hh := Nat.mul_le_mul_right g hn
    rw [one_mul] at hh
    omega

/-- Total discrepancy from three nonconstant ratio functions. Each hypothesis
is the scale-adjusted fiber bound for one mark. -/
theorem three_fiber_budget (N d a b c : ℕ)
    (ha : N * d ≤ N * (b + c) + a)
    (hb : N * d ≤ N * (a + c) + b)
    (hc : N * d ≤ N * (a + b) + c) :
    3 * N * d ≤ (2 * N + 1) * (a + b + c) := by
  calc
    _ = N * d + N * d + N * d := by ring
    _ ≤ _ := Nat.add_le_add (Nat.add_le_add ha hb) hc
    _ = _ := by ring

/-- If one ratio is constant, the complementary fiber alone suffices at N ≥ 3. -/
theorem constant_ratio_budget (N d a : ℕ) (hn : 3 ≤ N) (ha : N * d ≤ a + d) :
    3 * N * d ≤ (2 * N + 1) * a := by
  have h3 := Nat.mul_le_mul_right d hn
  have h2 : 2 * d ≤ a := by omega
  have hm := Nat.mul_le_mul_left N h2
  have hn' := Nat.mul_le_mul_right a hn
  rw [show N * (2 * d) = 2 * (N * d) by ring] at hm
  rw [show 3 * N * d = 3 * (N * d) by ring,
      show (2 * N + 1) * a = 2 * (N * a) + a by ring]
  omega

open Polynomial

/-- Two simultaneous power identities for a transcendental function are
impossible in characteristic zero. Injectivity expresses transcendence. -/
theorem incompatible_powers {K L : Type*} [Field K] [CharZero K] [Field L] [Algebra K L]
    (f g : L) (inj : Function.Injective (aeval f : K[X] →ₐ[K] L))
    (a b : K) (ha : a ≠ 0) (N : ℕ) (hn : 1 < N)
    (h0 : g = algebraMap K L a * f ^ N)
    (h1 : g - 1 = algebraMap K L b * (f - 1) ^ N) : False := by
  have he : C a * (X : K[X]) ^ N - 1 = C b * (X - C 1) ^ N := by
    apply inj
    simp [← h0, h1]
  have hd := congrArg (fun P : K[X] ↦ eval 1 (derivative P)) he
  have hne : (N : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hs : derivative (((X : K[X]) - 1) ^ N) = C (N : K) * (X - 1) ^ (N - 1) := by
    simpa using derivative_X_sub_C_pow (1 : K) N
  simp [derivative_mul, hs, derivative_X_pow, zero_pow
    (show N - 1 ≠ 0 by omega), ha, hne] at hd

end Shtuka

#print axioms Shtuka.overlap_bound
#print axioms Shtuka.three_fiber_budget
#print axioms Shtuka.constant_ratio_budget
#print axioms Shtuka.incompatible_powers

namespace Shtuka

/-- Combine the constant and nonconstant alternatives without choosing a case
in advance. Each pair of hypotheses comes from a ratio of marked functions. -/
theorem cusp_budget (N d a b c : ℕ) (hn : 3 ≤ N)
    (ha : N * d ≤ N * (b + c) + a ∨ N * d ≤ a + d)
    (hb : N * d ≤ N * (a + c) + b ∨ N * d ≤ b + d)
    (hc : N * d ≤ N * (a + b) + c ∨ N * d ≤ c + d) :
    3 * N * d ≤ (2 * N + 1) * (a + b + c) := by
  rcases ha with ha | ha
  · rcases hb with hb | hb
    · rcases hc with hc | hc
      · exact three_fiber_budget N d a b c ha hb hc
      · exact constant_ratio_budget N d _ hn (by omega)
    · exact constant_ratio_budget N d _ hn (by omega)
  · exact constant_ratio_budget N d _ hn (by omega)

end Shtuka

#print axioms Shtuka.cusp_budget
