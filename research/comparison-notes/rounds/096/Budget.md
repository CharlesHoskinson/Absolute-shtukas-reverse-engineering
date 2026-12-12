# The exact degree budget for a line comparison

Local deduction pending independent review. Fix a number field F of degree d, δ=log |disc F|/d, and Hermitian lines C,I over its integers. Write M=Hom(C,I), g=deg C−deg I with normalized degrees. In the three-marked problem take C unmodified and I the original trace dual of reduced contacts, so g=h−δ−R. Use the maximum of all archimedean operator norms.

For k≥1 let a_k be the log minimum nonzero integral section norm of M^k divided by k. Let b_n be the infimum of log minimum norms on M extended as a line over fields E/F of degree ≤n. Both lattices and all metrics are pulled back. In particular I is **not** recomputed over E. This operation is also distinct from comparing into a restriction of scalars as in IR64. Then

    b_n = min_{1≤k≤n} a_k,             g ≤ b_n ≤ a_n ≤ g + δ/(2n).       (1)

The minimum is attained. For n=1 and the three-marked source, [round 94](../094/Extraction.md) identifies it with the unrestricted IR65 optimum. Raising the IR65 weight alone leaves the target fixed and need not realize (1).

## Proof

For a section over E of degree k over F (meaning [E:F]=k), take its relative norm in M^k. In any local frame its coefficient is a norm of a local integer and the frame transition is raised to k. At every embedding the norm is the product over the k extensions. This proves b_n≥min a_k. Conversely write a minimizing section of M^k in a generic frame m as α m^k. Adjoin a kth root β of α. Then βm is integral because its kth power is integral in every local frame. Its log maximum is exactly a_k and its field has degree ≤k. This proves equality. The lower bound is the product formula with the nonnegative finite index. For the upper bound use weighted Minkowski as in [IR65 §9](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/472f66f882c7c008995bcf94acb0e31ea934090a/research/independent/67-qwitt-planes.md), now on M^n of degree −ng. The real interval and complex disk volume factors give a bound exp(ng+δ/2), using a limit of slightly larger radii.

## Quantifying the extension

For a minimizer of M^k let J be its integral zero ideal. The degree formula gives log NJ/d≤k(a_k−g)≤δ/2. For the root construction above,

    δ_E−δ ≤ log k + (1−1/k) log NJ/d.                              (2)

Indeed at each finite place express the section in a local frame, with coefficient c of order ord J. The corresponding integral root generates the local field extension. Its monic minimal polynomial divides X^k−c integrally, so the different divides the ideal of the derivative kβ_local^(k−1) (the monogenic order bound). Summing the orders with normalized weights proves (2). Outside kJ this extension is unramified. The root chosen from a nonminimal k can have smaller degree. The normalized bound still uses k.

## Quantifiers

For 0<ε≤1 the degree bound g≤εh/2+O_ε(1) implies b_n≤εh+O_ε(1) with n=ceil(2/ε), uniformly in F. If δ≥2h the original b₁ is already ≤0 since R≥0. Otherwise δ/(2n)≤εh/2. Conversely g≤b_n, so the all-epsilon versions are equivalent. No small degree bound has been proved for g. This identifies exactly what is lost by requiring an original-field section.

If the marked ideal and different are recomputed over E, the target enlarges. At a place above ramification index e the extra allowance is the relative different exponent minus (e−1) at a marked prime, and the whole relative different exponent elsewhere, by [IR68b §7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/616e8beedcb7fe51a0a13467aaf0202594c77d87/research/independent/70b-qwitt-boundary.md). Thus a small cost for the recomputed problem alone need not bound g with no loss. [Round 95](../095/Gap.md) is the special case of an everywhere unramified extension.
