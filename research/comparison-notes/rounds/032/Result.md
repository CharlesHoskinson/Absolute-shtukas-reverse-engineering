# Round 32. The prescribed A244 reference admits an integral lift on the pinned inputs

**Local conditional deduction.** For the marked AT-1 fiber at two, both strict pairings of Δ₈ vanish. The new step relative to [Round 31](../031/Result.md) is the 119 pairing. The 714 digit agrees with [upstream IR3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/417f46b5f4ffa246029ddca24f0b5f259001ab9e/checkpoints/CP-IR03-marked-digit.md). This argument depends on A205, A210, A230, A239, A244, the marked Tate inputs and IR2. It does not identify the integral lift or prove that either marked scalar vanishes.

## Arithmetic

Use [IR2.9](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/37858588decf6b442356d11251ab4ca09700bf19/research/independent/02-quadratic-transfer.md) for the prescribed mod-eight reference and [its extension to 119](Second.md). Over K=Q(r) with r²=96/215 the argument is (1+r)((1−5r/12)/(1+5r/12))¹⁰/5²⁰. The two rational corrections evaluate on 30 and 119/215. Each entry below combines all terms over one rational place with the same local trivializer.

| strict class | modulus | 2 | 3 | 5 | 7 | 17 | 43 | real | sum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|714, label 15|32|16|16|10|28|16|10|0|96|
|714, label 7|32|16|16|26|28|16|26|0|128|
|119, either label|128|64|64|32|96|64|64|0|384|

For 714 the [direct evaluation source](artinsum.py) uses label 15, with [small-place corrections](Rational.md). The [IR3 replay source](frames.py) covers both labels. The common Weil pairing forces the same label at 5 and 43. Mixing the two would give a spurious 16. The [119 calculation source](second.py) is constant at each place across the retained frames.

In both computations the contribution over K is F−t′v. Transport the second split trivialization by the inverse shear action on v+X(a). For 119 the full shift with multiplicative roots is 80m₀+64m₂. The scripts keep only 64m₂ **for the scalar contraction**. Reusing that shortcut in a full cocycle equation can give a defect of 96m₀ at 7. See the [transport audit](transport-review.md). The joint row-span solve tests changes of v. The [offset calculation](Offsets.md) treats changes of radicals.

## Why the two tests suffice

[A244](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) puts Δ₈ in 4A[8]. For the fine dual D=C₁₆⊕C₈⊕C₂⊕C₂ this implies Δ₈ kills D[4]. The order-sixteen 714 element has odd first coordinate. The order-eight 119 element has even first coordinate and, by independence of their socles, odd second coordinate. Thus they span D/D[4] by odd determinant on the two long coordinates. Perfect duality gives Δ₈=0. By the coefficient exact sequence, y₈* is the reduction of an integral class. This selects the infinite branch of A244 for this reference. The argument would fail for an arbitrary order-two element without the subgroup inclusion.

## Erratum

In [Round 30](../030/Result.md) the intermediate exponent of f₀(A₁₆) at 5 and 43 should read −3/8. Squaring it gives valuation −3/4. The final marked root in the code was correct. See [Phases](Phases.md).
