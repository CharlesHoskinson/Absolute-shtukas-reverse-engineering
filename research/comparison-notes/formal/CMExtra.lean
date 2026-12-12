module

public import CMSeparation
public import Mathlib.Data.Nat.Prime.Int
public import Mathlib.Algebra.Prime.Lemmas

/-!
# Two further compact Hodge anchors

These are arithmetic exclusions with explicit local divisibility and Bezout inputs.
The accompanying argument supplies the inputs from the Frey grid.
-/

@[expose] public section
namespace Shtuka.CMExtra
open Shtuka.CM

/-- First shape polynomial. -/
def k4 (l h : ℤ) := l^2 - 34*l*h + h^2
/-- Second shape polynomial. -/
def k7 (l h : ℤ) := 256*l^2 - 256*l*h + h^2
/-- First affine deviation. -/
def j4 (l h u : ℤ) := 6*u-l-h
/-- Second affine deviation. -/
def j7 (l h u : ℤ) := 42*u-32*l-5*h

/-- The four integral forms without their fixed content. -/
theorem identities (l h u : ℤ) :
    (j4 l h u)^2 - k4 l h = 12*(3*u^2-u*(l+h)+3*l*h) ∧
    2*(j4 l h u)^2 + k4 l h = 3*(24*u^2-8*u*(l+h)+l^2-10*l*h+h^2) ∧
    (j7 l h u)^2 - 25*k7 l h = 84*(21*u^2-32*l*u-5*h*u-64*l^2+80*l*h) ∧
    (j7 l h u)^2 - 4*k7 l h = 21*(84*u^2-128*l*u-20*h*u+64*l*h+h^2) := by
  unfold j4 j7 k4 k7
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

/-- Local data at an odd divisor of the right gap, with explicit coprimality. -/
def right (l h u q a b : ℤ) : Prop :=
  q ∣ h-l ∧ q ∣ h-u ∧ a*q+b*h = 1

/-- Local data at a divisor of the whole gap. -/
def whole (l h u q a b : ℤ) : Prop :=
  q ∣ h ∧ q ∣ u ∧ a*q+b*l = 1

/-- The first exceptional square forces every eligible right divisor to divide four. -/
theorem first_right (l h u q a b : ℤ) (s : right l h u q a b)
    (e : (j4 l h u)^2 = k4 l h) : q ∣ 4 := by
  obtain ⟨dl, du, co⟩ := s
  apply cancel_sq q h a b 4 co
  have eq : 4*h^2 = (h-l)*(3*h-u) + (h-u)*(h+3*u) := by
    unfold j4 k4 at e
    linarith only [e]
  rw [eq]
  exact dvd_add (dvd_mul_of_dvd_left dl _) (dvd_mul_of_dvd_left du _)

/-- The second first-shape equality forces the whole divisor to be a unit. -/
theorem first_whole (l h u q a b : ℤ) (s : whole l h u q a b)
    (e : 2*(j4 l h u)^2 + k4 l h = 0) : q ∣ 1 := by
  obtain ⟨dh, du, co⟩ := s
  apply cancel_sq q l a b 1 co
  have eq : 1*l^2 = h*(10*l-h) + u*(8*(l+h)-24*u) := by
    unfold j4 k4 at e
    linarith only [e]
  rw [eq]
  exact dvd_add (dvd_mul_of_dvd_left dh _) (dvd_mul_of_dvd_left du _)

/-- The first second-shape equality forces the whole divisor to divide 64. -/
theorem second_whole (l h u q a b : ℤ) (s : whole l h u q a b)
    (e : (j7 l h u)^2 = 25*k7 l h) : q ∣ 64 := by
  obtain ⟨dh, du, co⟩ := s
  apply cancel_sq q l a b 64 co
  have eq : 64*l^2 = h*(80*l-5*u) + u*(21*u-32*l) := by
    unfold j7 k7 at e
    linarith only [e]
  rw [eq]
  exact dvd_add (dvd_mul_of_dvd_left dh _) (dvd_mul_of_dvd_left du _)

/-- The other second-shape equality is incompatible with a nonunit right divisor. -/
theorem second_right (l h u q a b : ℤ) (s : right l h u q a b)
    (e : (j7 l h u)^2 = 4*k7 l h) : q ∣ 1 := by
  obtain ⟨dl, du, co⟩ := s
  apply cancel_sq q h a b 1 co
  have eq : 1*h^2 = (h-l)*(64*h-128*u) + (h-u)*(84*u-64*h) := by
    unfold j7 k7 at e
    linarith only [e]
  rw [eq]
  exact dvd_add (dvd_mul_of_dvd_left dl _) (dvd_mul_of_dvd_left du _)

/-- Remove at most m factors of two from the left factor of a product. -/
theorem strip (n m : ℕ) (x y : ℤ) (h : ¬ (2 : ℤ)^(m+1) ∣ x)
    (d : (2 : ℤ)^m * 2^n ∣ x*y) : (2 : ℤ)^n ∣ y := by
  induction m generalizing x with
  | zero =>
    simp only [pow_zero, one_mul] at d
    exact Int.prime_two.pow_dvd_of_dvd_mul_left n (by simpa using h) d
  | succ m ih =>
    by_cases hx : 2 ∣ x
    · obtain ⟨z, rfl⟩ := hx
      apply ih z
      · intro hz
        apply h
        rw [pow_succ' _ (m+1)]
        exact mul_dvd_mul_left 2 hz
      · rw [pow_succ', mul_assoc, mul_assoc] at d
        exact (mul_dvd_mul_iff_left (by decide : (2 : ℤ) ≠ 0)).mp d
    · exact Int.prime_two.pow_dvd_of_dvd_mul_left n hx
        ((dvd_mul_left _ _).trans d)

/-- A square cannot have odd valuation five. -/
theorem no32 (x : ℤ) (h : 64 ∣ x^2-32) : False := by
  have d : (2 : ℤ)^2 * 2^3 ∣ x*x := by rw [← sq]; norm_num; omega
  by_cases hx : (2 : ℤ)^3 ∣ x
  · obtain ⟨t, ht⟩ := hx
    have hd : 64 ∣ x^2 := ⟨t^2, by rw [ht]; ring⟩
    omega
  · exact hx (strip 3 2 x x hx d)

/-- The dyadic right-gap case at the first anchor. -/
theorem first_even (l h x : ℤ) (d : 16 ∣ h-l) (odd : ¬ 2 ∣ l) :
    x^2 ≠ k4 l h := by
  intro e
  obtain ⟨t, ht⟩ := d
  obtain ⟨z, hz⟩ : ∃ z : ℤ, l = 2*z+1 := ⟨l/2, by omega⟩
  have hh : h = l+16*t := by omega
  apply no32 x
  rw [e, hh, hz]
  unfold k4
  exact ⟨4*t^2-8*t*(2*z+1)-2*z^2-2*z-1, by ring⟩

/-- Whole gap a high power of two at the second anchor. -/
theorem second_even (l h x : ℤ) (n : ℕ) (hh : h = 2^n) (hd : 256 ∣ h)
    (odd : ¬ 2 ∣ l) (hp : 0 < h) (lo : h < 256*l) (hi : 250*l ≤ h) :
    x^2 ≠ 25*k7 l h := by
  intro e
  unfold k7 at e
  have less : x^2 < (80*l)^2 := by nlinarith only [e, mul_pos hp (sub_pos.mpr lo)]
  have neg : -80*l < x := by
    by_contra! bad
    nlinarith [mul_nonneg_of_nonpos_of_nonpos (show x+80*l ≤ 0 by omega)
      (show x-80*l ≤ 0 by omega)]
  have pos : x < 80*l := by
    by_contra! bad
    nlinarith [mul_nonneg (show 0 ≤ x+80*l by omega) (show 0 ≤ x-80*l by omega)]
  have d : (2 : ℤ)^5 * 2^(n+3) ∣ (x-80*l)*(x+80*l) := by
    obtain ⟨t, ht⟩ := hd
    refine ⟨25*(t-l), ?_⟩
    rw [pow_add, ← hh]
    have ht' : h*h = h*(256*t) := congrArg (h * ·) ht
    linarith only [e, ht']
  have sz : (2 : ℤ)^(n+3) = 8*h := by rw [pow_add, ← hh]; ring
  by_cases hx : (2 : ℤ)^(5+1) ∣ x-80*l
  · have hy : ¬ (2 : ℤ)^(5+1) ∣ x+80*l := by norm_num at hx ⊢; omega
    rw [mul_comm (x-80*l)] at d
    have hm := strip (n+3) 5 _ _ hy d
    rw [sz] at hm
    have hle := Int.le_of_dvd (by omega : 0 < -(x-80*l)) (dvd_neg.mpr hm)
    omega
  · have hm := strip (n+3) 5 _ _ hx d
    rw [sz] at hm
    have hle := Int.le_of_dvd (by omega : 0 < x+80*l) hm
    omega

/-- Either an odd divisor witnesses nonvanishing or the dyadic right gap does. -/
theorem k4_ne (l h u : ℤ)
    (cases : (∃ q a b, right l h u q a b ∧ ¬ q ∣ 4) ∨ (16 ∣ h-l ∧ ¬ 2 ∣ l)) :
    (j4 l h u)^2 ≠ k4 l h := by
  intro e
  rcases cases with ⟨q, a, b, s, nd⟩ | ⟨d, odd⟩
  · exact nd (first_right l h u q a b s e)
  · exact first_even l h _ d odd e

/-- The high dyadic whole-gap alternative and the odd-divisor alternative. -/
theorem k7_ne (l h u : ℤ) (hp : 0 < h) (lo : h < 256*l) (hi : 250*l ≤ h)
    (cases : (∃ q a b, whole l h u q a b ∧ ¬ q ∣ 64) ∨
      (∃ n : ℕ, h = 2^n ∧ 256 ∣ h ∧ ¬ 2 ∣ l)) :
    (j7 l h u)^2 ≠ 25*k7 l h := by
  intro e
  rcases cases with ⟨q, a, b, s, nd⟩ | ⟨n, hh, hd, odd⟩
  · exact nd (second_whole l h u q a b s e)
  · exact second_even l h _ n hh hd odd hp lo hi e

/-- Real transfer from a quadratic lower estimate and a certified secant error. -/
theorem real_transfer (x err a : ℝ)
    (hx : 9*a^2 ≤ 16*x^2) (he : |err| ≤ a/4) : a/2 ≤ |x-err| := by
  have bound : 3*a/4 ≤ |x| := by
    by_contra! h
    have hn := mul_pos (sub_pos.mpr h) (show 0 < 3*a/4+|x| by linarith [abs_nonneg x])
    nlinarith [sq_abs x]
  have triangle := abs_add_le (x-err) err
  rw [sub_add_cancel] at triangle
  linarith

end Shtuka.CMExtra
#print axioms Shtuka.CMExtra.identities
#print axioms Shtuka.CMExtra.first_right
#print axioms Shtuka.CMExtra.first_whole
#print axioms Shtuka.CMExtra.second_right
#print axioms Shtuka.CMExtra.second_whole
#print axioms Shtuka.CMExtra.strip
#print axioms Shtuka.CMExtra.no32
#print axioms Shtuka.CMExtra.first_even
#print axioms Shtuka.CMExtra.second_even
#print axioms Shtuka.CMExtra.k4_ne
#print axioms Shtuka.CMExtra.k7_ne
#print axioms Shtuka.CMExtra.real_transfer
