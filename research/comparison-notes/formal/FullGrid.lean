module

public import CMExtra

/-!
# Full grid divisors for two quadratic Hodge targets

The reduction to coprime parameters and the prime support inputs are supplied
in the accompanying argument. No analytic or arithmetic geometry axioms.
-/

@[expose] public section
namespace Shtuka.FullGrid

def q4 (l h u : ℤ) := u^2-l*h
def q7 (l h u : ℤ) := 7*u^2-12*l*u-h*u+6*l*h

/-- The three pair products carry the full divisor. -/
theorem both (l h u g : ℤ) (a : g ∣ (l-u)*(h-u))
    (b : g ∣ (l-u)*u) (c : g ∣ (h-u)*u) :
    g ∣ q4 l h u ∧ g ∣ q7 l h u := by
  have e : q4 l h u = -((l-u)*(h-u)+(l-u)*u+(h-u)*u) := by unfold q4; ring
  have f : q7 l h u = 6*((l-u)*(h-u))-6*((l-u)*u)+5*((h-u)*u) := by
    unfold q7; ring
  rw [e, f]
  exact ⟨dvd_neg.mpr (dvd_add (dvd_add a b) c),
    dvd_add (dvd_sub (dvd_mul_of_dvd_right a _) (dvd_mul_of_dvd_right b _))
      (dvd_mul_of_dvd_right c _)⟩

/-- The square exception after the odd prime test. -/
theorem square_end (r s : ℤ) (odd : ¬ 2 ∣ s) (sum : 4 ∣ s+r)
    (dy : 4 ∣ s*(s-r)) : False := by
  have d : 4 ∣ s*(s+r) := dvd_mul_of_dvd_right sum _
  obtain ⟨a,ha⟩ := dvd_add d dy
  have e : s*s = 2*a := by linarith
  exact odd ((Int.prime_two.dvd_mul.mp (show (2:ℤ) ∣ s*s from ⟨a,e⟩)).elim id id)

/-- With u=dp and L=dq the common divisor d must divide p-6q. -/
theorem reduced (d p q h a b : ℤ) (pos : d ≠ 0) (co : a*d+b*h=1)
    (eq : q7 (d*q) h (d*p) = 0) :
    (p-6*q)*h=d*p*(7*p-12*q) ∧ d ∣ p-6*q := by
  have e : (p-6*q)*h=d*p*(7*p-12*q) := by
    apply mul_left_cancel₀ pos
    unfold q7 at eq
    linarith only [eq]
  refine ⟨e, a*(p-6*q)+b*p*(7*p-12*q), ?_⟩
  linarith only [congrArg (fun t : ℤ => (p-6*q)*t) co, congrArg (fun t : ℤ => b*t) e]

/-- Any common factor coming from support would divide 1. -/
theorem denominator (d p q a b : ℤ) (co : a*p+b*q=1)
    (div : d ∣ p-6*q) (support : q ≠ 1 → ∃ n : ℤ, 1 < n ∧ n ∣ q ∧ n ∣ d) :
    q = 1 := by
  by_contra h
  obtain ⟨n,hn,hq,hd⟩ := support h
  have hp : n ∣ p := by
    have e := dvd_add (dvd_trans hd div) (dvd_mul_of_dvd_right hq (6:ℤ))
    rwa [sub_add_cancel] at e
  have one := dvd_add (dvd_mul_of_dvd_right hp a) (dvd_mul_of_dvd_right hq b)
  rw [co] at one
  have := Int.le_of_dvd (by decide : (0:ℤ)<1) one
  omega

/-- Only the slope 31 survives the compact interval. -/
theorem slope (l h p : ℤ) (pl : 0 < l) (pp : 1 < p)
    (lo : 250*l ≤ h) (hi : h < 256*l) (eq : (p-6)*h=l*p*(7*p-12)) :
    p = 31 := by
  have gt : 6 < p := by
    by_contra! bad
    have pos := mul_pos (mul_pos pl (show 0 < p by omega)) (show 0 < 7*p-12 by omega)
    linarith [mul_nonpos_of_nonpos_of_nonneg (show p-6 ≤ 0 by omega) (show 0 ≤ h by omega)]
  have low : 250*(p-6) ≤ p*(7*p-12) := by
    apply le_of_mul_le_mul_left _ pl
    linarith only [eq,mul_le_mul_of_nonneg_left lo (show 0 ≤ p-6 by omega)]
  have high : p*(7*p-12) < 256*(p-6) := by
    apply lt_of_mul_lt_mul_left _ pl.le
    linarith only [eq,mul_lt_mul_of_pos_left hi (show 0 < p-6 by omega)]
  by_cases e : p = 7
  · subst p; norm_num at high
  by_cases f : p ≤ 30
  · nlinarith [mul_nonneg (show 0 ≤ p-8 by omega) (show 0 ≤ 30-p by omega)]
  by_contra bad
  have h32 : 32 ≤ p := by omega
  nlinarith [mul_nonneg (show 0 ≤ p-32 by omega) (show 0 ≤ p-32 by omega)]

/-- The residual slope contradicts support at 41. -/
theorem last (l h : ℤ) (eq : (31-6)*h=l*31*(7*31-12))
    (support : 41 ∣ h → 41 ∣ 31*l) (co : 41 ∣ h → ¬ 41 ∣ l) : False := by
  have e : 5*h=1271*l := by linarith
  have d : 41 ∣ h := ⟨h-248*l, by linarith⟩
  obtain ⟨k,hk⟩ := support d
  exact co d ⟨4*k-3*l, by linarith⟩

end Shtuka.FullGrid
#print axioms Shtuka.FullGrid.both
#print axioms Shtuka.FullGrid.square_end
#print axioms Shtuka.FullGrid.reduced
#print axioms Shtuka.FullGrid.denominator
#print axioms Shtuka.FullGrid.slope
#print axioms Shtuka.FullGrid.last
