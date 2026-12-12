import DepthBudget
import Formula

namespace Shtuka.DepthBudget
variable {R : Type} [CommRing R]
Theorem read_even_term. ⟬∀ (h t : R), (264*h - 384*t) - 2*(-252*h) = 2*(384*h - 192*t)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_eliminate. ⟬∀ (x y z w a b : R), (a*x+b*z)*w - (a*y+b*w)*z = a*(x*w-y*z)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_paired_order. For all d, e, u, c : Int,
  if d < e,
  then ⟬(2*d-1+u+c)+(e-1+u) < (2*e-1+u+c)+(d-1+u) ∧ (2*d-1+u+c)+(e-1+u)-(d-1+u) = d+e-1+u+c
    ∧ (2*d-1+u+c)+(e-1+u)-(d-1+u)-(e-1+u) = d+c⟭ is true.
Proof. By [exact «paired_order»].

Theorem read_weighted_lower. For all d, e, c, s, t, m : Int,
  if d < e, then
  if 0 ≤ t, then
  if m ≤ s, then
  if m ≤ t,
  then ⟬d+c+s ≤ d+c+s+t-m ∧ d+c+t ≤ d+c+s+t-m ∧ d+c ≤ d+c+s+t-m ∧ d+c+s+t-m < e+c+s+t-m⟭ is true.
Proof. By [exact «weighted_lower»].

Theorem read_joint_bound. For all d, e, c, u, b : Int,
  if ⟬b+(d-1+u)⟭ ≤ ⟬(2*d-1+u+c)+(e-1+u)⟭,
  then ⟬b⟭ ≤ ⟬d+e-1+u+c⟭.
Proof. By [(intros; linarith)].

Theorem read_marked_change. ⟬∀ (i j a b c : R), (i+2*j)*(b-c) - i*(3*(b+c)) + 2*i*(a+b+c) = 2*(i*a+j*b+(-i-j)*c)⟭ is true.
Proof. By [(intros; ring)].

Theorem read_mark_determinant. ⟬∀ (i j : R), (i+2*j)*2 - (-2*i)*(-1) = 4*j⟭ is true.
Proof. By [(intros; ring)].

Theorem read_index_zero. For all a, t : Int,
  if a ≤ 0, then
  if t ≤ 0, then
  if ⟬0⟭ ≤ ⟬a+t⟭,
  then ⟬a = 0 ∧ t = 0⟭ is true.
Proof. By [exact «index_zero»].

end Shtuka.DepthBudget
