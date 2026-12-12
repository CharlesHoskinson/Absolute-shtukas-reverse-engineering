import CuspBudget
import Formula

namespace Shtuka
Theorem read_overlap_bound. For all f, g, N : Nat,
  if 1 ≤ N,
  then ⟬N * f⟭ ≤ ⟬N * min f g + (N * f - g)⟭.
Proof. By [exact @«overlap_bound»].

Theorem read_three_fiber_budget. For all N, d, a, b, c : Nat,
  if ⟬N * d⟭ ≤ ⟬N * (b + c) + a⟭, then
  if ⟬N * d⟭ ≤ ⟬N * (a + c) + b⟭, then
  if ⟬N * d⟭ ≤ ⟬N * (a + b) + c⟭,
  then ⟬3 * N * d⟭ ≤ ⟬(2 * N + 1) * (a + b + c)⟭.
Proof. By [exact @«three_fiber_budget»].

Theorem read_constant_ratio_budget. For all N, d, a : Nat,
  if 3 ≤ N, then
  if ⟬N * d⟭ ≤ ⟬a + d⟭,
  then ⟬3 * N * d⟭ ≤ ⟬(2 * N + 1) * a⟭.
Proof. By [exact @«constant_ratio_budget»].

open Polynomial
Theorem read_incompatible_powers. ⟬∀ {K L : Type*} [Field K] [CharZero K] [Field L] [Algebra K L] (f g : L)
    (_inj : Function.Injective (aeval f : K[X] →ₐ[K] L)) (a b : K)
    (_ha : a ≠ 0)
    (N : ℕ)
    (_hn : 1 < N)
    (_h0 : g = algebraMap K L a * f ^ N)
    (_h1 : g - 1 = algebraMap K L b * (f - 1) ^ N),
    False⟭ is true.
Proof. By [exact @«incompatible_powers»].

end Shtuka
namespace Shtuka
Theorem read_cusp_budget. For all N, d, a, b, c : Nat,
  if 3 ≤ N, then
  if ⟬N * d ≤ N * (b + c) + a ∨ N * d ≤ a + d⟭ is true, then
  if ⟬N * d ≤ N * (a + c) + b ∨ N * d ≤ b + d⟭ is true, then
  if ⟬N * d ≤ N * (a + b) + c ∨ N * d ≤ c + d⟭ is true,
  then ⟬3 * N * d⟭ ≤ ⟬(2 * N + 1) * (a + b + c)⟭.
Proof. By [exact @«cusp_budget»].

end Shtuka
