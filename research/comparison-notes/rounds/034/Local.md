# Selecting the four possible integral translates

Use the assumptions and signed cocycle V of [Round 33](../033/Result.md), in particular [its root convention](../033/root-review.md). This is a conditional calculation on the single weight-four fiber at two.

## Local restrictions

At 3,5,7,17,43 take the common oriented B₀ frames. The [frame argument](frame-review.md) uses inversion of the entire Tate identification, the full elliptic image and the Weil pairing. This gives orientations 31,31,1,1,31 modulo 32. With respect to the signed logarithm of λ⁻¹, the offsets of √2, Λ₈ and M₈ are as follows.

|p|√2|Λ₈|M₈|
|---|---:|---:|---:|
|3|0|1|0|
|5|1|2|5|
|7|1|7|5|
|17|0|7|3|
|43|0|4|3|

These use [the leads at 3](../030/Phases.md) and [the other four leads](../032/Phases.md). The marked eighth roots matter even when their lower powers alone would pass a phase filter. In preliminary tests keeping only lower powers gave competing right sides. With the signed roots, all remaining choices give the same tests. The [norm audit](roots-review.md) covers the sign of √15, the ordered norm signs, real conjugation and higher root changes. It is essential to change the two norm bits simultaneously with the 15-root.

For odd p write F,J for the dual actions of arithmetic Frobenius and inertia. The relation on the two values is the matrix

    M = (1−J^p, F−Σ_{j=0}^{p−1}J^j).

At infinity use 1+D(conjugation). Compute LMR diagonal at modulus 2²⁰. Divide each nonzero row of LM by the corresponding pivot. This gives integral equations whose reductions cut out the reduction of the integral kernel, since the divided rows reduce to independent rows of R⁻¹ and exhaust the rational rank. See [the linear argument](linear-review.md) for the integral justification. All finite pivots divide 16. The real zero rows are exact.

## Corrections of the mod-32 reference

Use the seven rational generators −1,2,3,5,7,17,43. A candidate is V plus 8 times two quartic Kummer rows at indices 1,3 and 16 times a binary character at index 2. The coefficients in that order belong to (ℤ/4)^14 × (ℤ/2)^7. Odd-place corrections use the oriented tame residue log and valuation, real ones the sign. Changing a quartic root changes these rows by an integral coboundary modulo 32. See [places.py](places.py) and [local.py](local.py).

The 28 equations after division by eight have three unit and nine double pivots modulo four, with nine free columns. Discarding the seven redundant high bits leaves 2²⁰ pointwise solutions. A particular solution in the above order is

    (0,2,1,0,0,1,0)   (0,1,0,0,1,0,0)   (0,1,1,0,0,0,0).

The [direct solve check source](check.py) lifts this solution and eighteen generating displacements back through the original equations at modulus 4096, for both signs at all six places. It also checks the higher offsets. All 228 substitutions passed. The set already equals the everywhere locally integral candidates by the size argument in [the audit](linear-review.md). This last equality uses integral existence from Round 32.

**The uncorrected V modulo sixteen has no lift even to modulus 64.** At 17 a divided row with pivot four is (0,1,0,0,0,16,8,20,0,0) modulo 32. Its value on V is 24, hence eight modulo sixteen. Any change by sixteen leaves it eight modulo sixteen. The undivided row therefore fails modulo 64. V itself supplies the lift to modulus 32. This failure concerns V mod sixteen and leaves the lift of the mod-eight class intact.

## The two remaining tests

Projecting to the two odd parities gives exactly (51,14)+I₅ in squareclass notation. The nine directions and the stable seven are checked against [A210](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md). Take

    y₁₆ = V mod 16 + 8(e₁χ₅₁ + e₃χ₁₄).

Write Δ₁₆ for its integral coefficient boundary. Relative to any pointwise normalized integral Y, the difference is 8c with c in I₅. Thus Δ₁₆=δ₂(c) in 4A[8]. By A210 and [A205](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A35-explicit-119-hyperplane.md) its two pairings on the actual strict 714 and 119 classes are C₁+C₂ and C₂ respectively. Here C₁,C₂ are the coordinates of c on (1,−1190),(−34,1) modulo the stable directions. These are the values required for each possible answer, not measured pairing results.

|714|119|C₁|C₂|representative relative to V|
|---:|---:|---:|---:|---|
|0|0|0|0|(10,14)|
|1|0|1|0|(10,210)|
|1|1|0|1|(6,14)|
|0|1|1|1|(6,210)|

Each row represents 128 mod-sixteen cocycles. Exactly one row is attained by normalized integral lifts. The pointwise difference from an integral lift is eight times a cocycle, so lifting y₁₆ to F_N is equivalent to c belonging to I_(N−3). This gives terminal precision F₈ if the 714 bit is one, F₁₀ if only the 119 bit is one, and integral lifting if both vanish. Imposing local integrality through modulus 32 as well gives the same residual tests by [AP146](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/85-strict-termination-and-all-synchronization.md).
