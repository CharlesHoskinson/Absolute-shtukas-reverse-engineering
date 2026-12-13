import HarmonicArtin
import Formula

namespace HarmonicArtin
open Finset

Theorem read_schur. ⟬∀ {ι : Type} (s : Finset ι) (A : ι → ι → ℝ) (x w : ι → ℝ) (C : ℝ),
    (∀ i j, 0 ≤ A i j) → (∀ i j, A i j = A j i) →
    (∀ i, 0 ≤ w i) →
    (∀ i ∈ s, ∑ j ∈ s, A i j * w j ≤ C) →
    ∑ i ∈ s, ∑ j ∈ s, A i j * w i * w j * x i * x j ≤
      C * ∑ i ∈ s, w i * x i ^ 2⟭ is true.
Proof. By [exact @«schur»].

Theorem read_corner. For all a, b, c, t : Real,
  if ⟬a ≤ t/2⟭ is true, then
  if ⟬b ≤ t/2⟭ is true, then
  if t ≤ c,
  then ⟬(a+b-2*c)/2 ≤ -t/2⟭ is true.
Proof. By [exact @«corner»].

end HarmonicArtin
