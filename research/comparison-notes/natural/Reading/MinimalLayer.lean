import MinimalLayer
import Formula

namespace MinimalLayer
Theorem read_coefficient. ⟬∀ {ι : Type}
    (s : Finset ι)
    (v : ι → ℂ)
    (B : ℝ)
    (m : ℕ)
    (_h : ∀ i ∈ s, ‖v i‖ ≤ B),
    ‖(∑ i ∈ s, v i) /
    (m : ℂ)‖ ≤ (s.card : ℝ)*B/m⟭ is true.
Proof. By [(intro ι s v B m h
            rw [norm_div, Complex.norm_natCast]
            apply div_le_div_of_nonneg_right _ (Nat.cast_nonneg _)
            exact (norm_sum_le _ _).trans ((Finset.sum_le_sum h).trans_eq (by simp)))].

Theorem read_marked. For all e, d : Int,
  if ⟬e-1⟭ ≤ ⟬d⟭,
  then ⟬-1⟭ ≤ ⟬d-e⟭.
Proof. By [(intros; linarith)].

Theorem read_transfer. For all e, d, a : Int,
  if ⟬e-1⟭ ≤ ⟬d⟭, then
  if 0 ≤ a,
  then ⟬∀ (f : ℤ) (_hf : f = 0 ∨ f = 1) (_cover : f = 0 → 1 ≤ a), -f ≤ a+d-e⟭ is true.
Proof. By [exact @«transfer»].

Theorem read_rigidity. For all n, ram, marked, missing : Int,
  if ⟬ram⟭ ≤ ⟬2*n-2⟭, then
  if marked ≤ 3, then
  if ⟬missing+marked⟭ = ⟬3*n-ram⟭, then
  if ⟬missing⟭ ≤ ⟬n-1⟭,
  then ⟬ram = 2*n-2 ∧ marked = 3 ∧ missing = n-1⟭ is true.
Proof. By [exact @«rigidity»].

Theorem read_logistic. For all x, y : Int,
  ⟬y ^ 2-4*x*(y-x)⟭ = ⟬(y-2*x) ^ 2⟭.
Proof. By [(intros; ring)].

end MinimalLayer
