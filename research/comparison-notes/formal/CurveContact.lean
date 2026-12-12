module

public import Mathlib.Algebra.Polynomial.Degree.Domain
public import Mathlib.Algebra.Polynomial.Derivative
public import Mathlib.RingTheory.Coprime.Lemmas
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.LinearCombination

/-! Contact of an algebraic branch with the symmetric shape.
The global residue identity and the support divisibility are inputs. -/
@[expose] public section
namespace Shtuka.CurveContact
open Polynomial
variable {K : Type} [Field K]

theorem wronskian (p l r : K[X]) (a : ℕ) (h : p^a ∣ l-r) :
    p^(a-1) ∣ derivative l*r-l*derivative r := by
  have hd := pow_sub_one_dvd_derivative_of_pow_dvd h
  have h0 := dvd_trans (pow_dvd_pow p (Nat.sub_le a 1)) h
  have hw := dvd_sub (dvd_mul_of_dvd_left hd r) (dvd_mul_of_dvd_left h0 (derivative r))
  rw [derivative_sub] at hw
  convert hw using 1
  ring

theorem identity (l r u : K[X])
    (hp : u*derivative l*r + (l+r-u)*derivative r*l = 0) :
    l*r*derivative (l+r) = (l-u)*(derivative l*r-l*derivative r) := by
  rw [derivative_add]
  linear_combination hp

theorem multiplicity (p l r u q : K[X]) (a b c : ℕ)
    (ha : p^a ∣ l-r) (hb : p^b ∣ u+u-(l+r)) (hc : p^c ∣ l-u)
    (hp : u*derivative l*r + (l+r-u)*derivative r*l = 0)
    (hq : (u+u-(l+r))*derivative (l+r) = (l+r)*q)
    (cop : IsCoprime p (l*r*(l+r))) :
    p^(b+(c+(a-1))) ∣ q := by
  have h := mul_dvd_mul hb (mul_dvd_mul hc (wronskian p l r a ha))
  rw [← pow_add, ← pow_add, ← identity l r u hp] at h
  apply cop.pow_left.dvd_of_dvd_mul_left
  convert h using 1
  linear_combination -(l*r)*hq

theorem contact (p l r u q : K[X]) (a b c n : ℕ)
    (ha : p^a ∣ l-r) (hb : p^b ∣ u+u-(l+r)) (hc : p^c ∣ l-u)
    (hp : u*derivative l*r + (l+r-u)*derivative r*l = 0)
    (hq : (u+u-(l+r))*derivative (l+r) = (l+r)*q)
    (cop : IsCoprime p (l*r*(l+r))) (hn : q ≠ 0)
    (hs : (u+u-(l+r)).natDegree ≤ n)
    (hh : (l+r).natDegree ≠ 0) :
    (b+(c+(a-1)))*p.natDegree + 1 ≤ n := by
  have hd := natDegree_le_of_dvd (multiplicity p l r u q a b c ha hb hc hp hq cop) hn
  rw [natDegree_pow] at hd
  have hh0 : l+r ≠ 0 := by intro hz; simp [hz] at hh
  have h := natDegree_mul_le (p := u+u-(l+r)) (q := derivative (l+r))
  rw [hq, natDegree_mul hh0 hn] at h
  have ht := natDegree_derivative_lt hh
  omega

theorem shiftedWronskian (p l r : K[X]) (z : K) (a : ℕ)
    (h : p^a ∣ l-C z*(l+r)) :
    p^(a-1) ∣ derivative l*r-l*derivative r := by
  have hd := pow_sub_one_dvd_derivative_of_pow_dvd h
  have h0 := dvd_trans (pow_dvd_pow p (Nat.sub_le a 1)) h
  have hw := dvd_sub (dvd_mul_of_dvd_left hd (l+r))
    (dvd_mul_of_dvd_left h0 (derivative (l+r)))
  rw [derivative_sub, derivative_mul, derivative_C, derivative_add] at hw
  convert hw using 1
  ring

theorem shiftedContact (p l r u q : K[X]) (z y : K) (a b n : ℕ)
    (ha : p^a ∣ l-C z*(l+r)) (hb : p^b ∣ u-C y*(l+r))
    (hp : u*derivative l*r + (l+r-u)*derivative r*l = 0)
    (hq : (u-C y*(l+r))*derivative (l+r) = (l+r)*q)
    (cop : IsCoprime p (l*r*(l+r))) (hn : q ≠ 0)
    (hs : (u-C y*(l+r)).natDegree ≤ n)
    (hh : (l+r).natDegree ≠ 0) :
    (b+(a-1))*p.natDegree + 1 ≤ n := by
  have hw := shiftedWronskian p l r z a ha
  have hd := mul_dvd_mul hb (dvd_mul_of_dvd_right hw (l-u))
  rw [← pow_add, ← identity l r u hp] at hd
  have hq0 : p^(b+(a-1)) ∣ q := by
    apply cop.pow_left.dvd_of_dvd_mul_left
    convert hd using 1
    linear_combination -(l*r)*hq
  have hdeg := natDegree_le_of_dvd hq0 hn
  rw [natDegree_pow] at hdeg
  have hh0 : l+r ≠ 0 := by intro hz; simp [hz] at hh
  have h := natDegree_mul_le (p := u-C y*(l+r)) (q := derivative (l+r))
  rw [hq, natDegree_mul hh0 hn] at h
  have ht := natDegree_derivative_lt hh
  omega

end Shtuka.CurveContact
#print axioms Shtuka.CurveContact.wronskian
#print axioms Shtuka.CurveContact.identity
#print axioms Shtuka.CurveContact.multiplicity
#print axioms Shtuka.CurveContact.contact
#print axioms Shtuka.CurveContact.shiftedWronskian
#print axioms Shtuka.CurveContact.shiftedContact
