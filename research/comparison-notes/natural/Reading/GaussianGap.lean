import GaussianGap
import Formula

namespace Shtuka.GaussianGap
Theorem read_support. ⟬∀ {K : Type*} [Field K] (B Y T scale unit k : K)
    (_hB : B ≠ 0)
    (_hY : Y ≠ 0)
    (_hs : scale ≠ 0)
    (_hu : unit ≠ 0)
    (_hexp : scale*T = unit*k),
    B*T*Y = 0 ↔ k = 0⟭ is true.
Proof. By [exact @«support»].

Theorem read_depth. For all r, n, v : Nat,
  if ⟬v⟭ = ⟬n*r+1⟭,
  then ⟬2*v⟭ = ⟬2*n*r+2⟭.
Proof. By [exact @«depth»].

Theorem read_fixedFraction. For all k, H, P, C : Real,
  if ⟬H⟭ ≤ ⟬k*(P+C)⟭,
  then ⟬H - k*C⟭ ≤ ⟬k*P⟭.
Proof. By [exact @«fixedFraction»].

Theorem read_mesh. ⟬∀ (b a b' a' : ℤ) (_ha : a ∣ a') (_hne : b*a' ≠ b'*a), a ∣ b*a'-b'*a ∧ b*a'-b'*a ≠ 0⟭ is true.
Proof. By [exact @«mesh»].

Theorem read_branch. For all x, y, k, u, v, b, d, δ : Real,
  if ⟬k*(y-x)⟭ ≤ ⟬u-v⟭, then
  if 2 ≤ k, then
  if ⟬u+x⟭ ≤ ⟬b+δ⟭, then
  if ⟬b-δ⟭ ≤ ⟬v+y⟭, then
  if ⟬d⟭ ≤ ⟬y-x⟭,
  then ⟬(k-1)*d⟭ ≤ ⟬2*δ⟭.
Proof. By [exact @«branch»].

Theorem read_logGap. For all T, U, C, m : Real,
  if ⟬m*T⟭ ≤ ⟬U+C⟭, then
  if ⟬2*C⟭ ≤ ⟬m*T⟭,
  then ⟬m*T⟭ ≤ ⟬2*U⟭.
Proof. By [(intros; linarith)].

Theorem read_translated. For all R, M, q, δ : Real,
  if 0 < M, then
  if ⟬1⟭ ≤ ⟬|q|⟭, then
  if ⟬|R-q*M|⟭ ≤ ⟬δ⟭,
  then ⟬M⟭ ≤ ⟬|R|+δ⟭.
Proof. By [exact @«translated»].

end Shtuka.GaussianGap
