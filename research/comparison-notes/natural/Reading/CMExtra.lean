import CMExtra
import Formula

namespace Shtuka.CMExtra
open Shtuka.CM
Theorem read_identities. For all l, h, u : Int,
  ⟬(j4 l h u) ^ 2 - k4 l h = 12*(3*u ^ 2-u*(l+h)+3*l*h) ∧ 2*(j4 l h u) ^ 2 + k4 l h =
    3*(24*u ^ 2-8*u*(l+h)+l ^ 2-10*l*h+h ^ 2) ∧ (j7 l h u) ^ 2 - 25*k7 l h =
    84*(21*u ^ 2-32*l*u-5*h*u-64*l ^ 2+80*l*h) ∧ (j7 l h u) ^ 2 - 4*k7 l h =
    21*(84*u ^ 2-128*l*u-20*h*u+64*l*h+h ^ 2)⟭ is true.
Proof. By [exact @«identities»].

Theorem read_first_right. For all l, h, u, q, a, b : Int,
  ⟬∀ (_s : right l h u q a b) (_e : (j4 l h u) ^ 2 = k4 l h), q ∣ 4⟭ is true.
Proof. By [exact @«first_right»].

Theorem read_first_whole. For all l, h, u, q, a, b : Int,
  ⟬∀ (_s : whole l h u q a b) (_e : 2*(j4 l h u) ^ 2 + k4 l h = 0), q ∣ 1⟭ is true.
Proof. By [exact @«first_whole»].

Theorem read_second_whole. For all l, h, u, q, a, b : Int,
  ⟬∀ (_s : whole l h u q a b) (_e : (j7 l h u) ^ 2 = 25*k7 l h), q ∣ 64⟭ is true.
Proof. By [exact @«second_whole»].

Theorem read_second_right. For all l, h, u, q, a, b : Int,
  ⟬∀ (_s : right l h u q a b) (_e : (j7 l h u) ^ 2 = 4*k7 l h), q ∣ 1⟭ is true.
Proof. By [exact @«second_right»].

Theorem read_strip. For all n, m : Nat and x, y : Int,
  if ⟬¬ (2 : ℤ) ^ (m+1) ∣ x⟭ is true, then
  if ⟬(2 : ℤ) ^ m * 2 ^ n ∣ x*y⟭ is true,
  then ⟬(2 : ℤ) ^ n ∣ y⟭ is true.
Proof. By [exact @«strip»].

Theorem read_no32. For all x : Int,
  if ⟬64⟭ ∣ ⟬x ^ 2-32⟭,
  then ⟬False⟭ is true.
Proof. By [exact @«no32»].

Theorem read_first_even. For all l, h, x : Int,
  if ⟬16⟭ ∣ ⟬h-l⟭, then
  if ⟬¬ 2 ∣ l⟭ is true,
  then ⟬x ^ 2⟭ ≠ ⟬k4 l h⟭.
Proof. By [exact @«first_even»].

Theorem read_second_even. For all l, h, x : Int and n : Nat,
  if ⟬h⟭ = ⟬2 ^ n⟭, then
  if ⟬256⟭ ∣ ⟬h⟭, then
  if ⟬¬ 2 ∣ l⟭ is true, then
  if 0 < h, then
  if ⟬h⟭ < ⟬256*l⟭, then
  if ⟬250*l⟭ ≤ ⟬h⟭,
  then ⟬x ^ 2⟭ ≠ ⟬25*k7 l h⟭.
Proof. By [exact @«second_even»].

Theorem read_k4_ne. For all l, h, u : Int,
  if ⟬(∃ q a b, right l h u q a b ∧ ¬ q ∣ 4) ∨ (16 ∣ h-l ∧ ¬ 2 ∣ l)⟭ is true,
  then ⟬(j4 l h u) ^ 2⟭ ≠ ⟬k4 l h⟭.
Proof. By [exact @«k4_ne»].

Theorem read_k7_ne. For all l, h, u : Int,
  if 0 < h, then
  if ⟬h⟭ < ⟬256*l⟭, then
  if ⟬250*l⟭ ≤ ⟬h⟭, then
  if ⟬(∃ q a b, whole l h u q a b ∧ ¬ q ∣ 64) ∨ (∃ n : ℕ, h = 2 ^ n ∧ 256 ∣ h ∧ ¬ 2 ∣ l)⟭ is true,
  then ⟬(j7 l h u) ^ 2⟭ ≠ ⟬25*k7 l h⟭.
Proof. By [exact @«k7_ne»].

Theorem read_real_transfer. For all x, err, a : Real,
  if ⟬9*a ^ 2⟭ ≤ ⟬16*x ^ 2⟭, then
  if ⟬|err|⟭ ≤ ⟬a/4⟭,
  then ⟬a/2⟭ ≤ ⟬|x-err|⟭.
Proof. By [exact @«real_transfer»].

end Shtuka.CMExtra
