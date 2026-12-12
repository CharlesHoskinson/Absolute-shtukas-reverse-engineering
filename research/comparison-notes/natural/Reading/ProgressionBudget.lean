import ProgressionBudget
import Formula

namespace ProgressionBudget
Theorem read_block. For all s, c, m, u : Real,
  if c ≤ u, then
  if ⟬2*m⟭ ≤ ⟬u+c⟭, then
  if ⟬s⟭ ≤ ⟬m + max (s-c) 0 / 2⟭,
  then s ≤ u.
Proof. By [exact @«block»].

Theorem read_margin. For all q, u, p : Real,
  if ⟬u⟭ = ⟬1-2*q⟭, then
  if ⟬25/58⟭ < ⟬q⟭, then
  if ⟬5*q-2⟭ ≤ ⟬p⟭,
  then ⟬3*u < q ∧ u < p ∧ (2-3*q)/5 < p⟭ is true.
Proof. By [exact @«margin»].

Theorem read_selection. For all q, u, t, g, x, a, b, c : Real,
  if ⟬3*u⟭ < ⟬q⟭, then
  if ⟬a+b⟭ ≤ ⟬u⟭, then
  if c ≤ u, then
  if 0 ≤ a, then
  if ⟬t+q⟭ ≤ ⟬g+a+3*b+2*c⟭, then
  if ⟬4*x⟭ ≤ ⟬g⟭, then
  if g ≤ t,
  then ⟬t < g+2*c ∧ t < g+3*b ∧ 4*x ≤ t⟭ is true.
Proof. By [exact @«selection»].

Theorem read_bound. For all q, u, p, x, b, c : Real,
  if ⟬u⟭ = ⟬1-2*q⟭, then
  if ⟬5*q-2⟭ ≤ ⟬p⟭, then
  if ⟬4*x⟭ ≤ ⟬2*u⟭, then
  if ⟬p⟭ ≤ ⟬x+b⟭, then
  if ⟬p⟭ ≤ ⟬x+c⟭, then
  if ⟬4*x+3*b+2*c⟭ ≤ ⟬2-3*q⟭,
  then ⟬q⟭ ≤ ⟬25/58⟭.
Proof. By [exact @«bound»].

end ProgressionBudget
