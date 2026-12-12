# A smaller exceptional set by fixing only some prime powers

Local theorem pending independent review. In the notation of [round 85](../085/Bound.md), for each number field F of degree d let δ=log |disc F|/d, R be the normalized log radical, h the max height and h₂ the Euclidean triple height. For distinct projective triples a+b=c with abc≠0 put U=h₂−R−δ−½log 3. For H≥2 and 0≤ε≤1, put α=1−ε and E=1+H/log(H+2). The count with h₂≤H and U≥εh₂ is at most

    exp(d (C(α) H + O(E))),
    C(α) = min(2α/3, max((1+27α)/45, (3+5α)/13)).

At ε=0 this gives 28/45 over Q and uniformly over individual number fields. This improves our preceding estimates near ε=0. The [variable cutoff bound](../085/Bound.md) remains available for smaller α. No literature priority or pointwise conclusion is claimed.

## Inputs and bins

We have R+δ≤αH and R+δ≤h. As before bin to unit accuracy h and all normalized log masses used below. There are constantly many parameters of size O(H) so this contributes only O(log(H+2)) to normalized log counts. Work with a representative of a nonempty bin and let q be its log cardinality divided by d. All subsequent inequalities admit O(E) slack. Use pair counting from [Energy](../085/Energy.md), so q≤R−M for M=max r_i, and q≤2R/3. For k=2,3 use [projective row counting](Projective.md) with every multiplicity divisible by k on one coordinate. The class number satisfies log #Cl(F)/d≤δ/2+O(E) by Minkowski's ideal bound and the uniform ideal count (δ≤H). Thus each such block has normalized log radical at most

    P = 2R + δ/2 − 3q

up to O(E). In particular the combined mass of exact multiplicities 2 and 4 is at most 3P, and the mass of exact multiplicity 3 on each coordinate is at most P. This is where using all even multiplicities at once matters.

Write t for the total radical mass at multiplicities ≥2. Write A,B,C for the masses at exact multiplicities 2,3,4, with B_i the three individual cube masses. Counting multiplicity excess gives

    4t ≤ 3h−R + 3A + 2B + C ≤ 3h−R + 9P + 2A.              (1)

Indeed the total excess is Σ h_i−R≤3h−R. Terms of multiplicity ≥5 have excess at least four.

## Selective packing

Free all exact squares and a prefix of the three exact cube blocks in any fixed order. Let z be the freed cube mass and L=A+2z the freed excess. Fix the ideals of all remaining prime powers of multiplicity ≥2, at cost t−A−z by the radical ideal count. In [Packing](../085/Packing.md), the sum of normalized log norms left unfixed is R−(t−A−z)+L. Consequently for every prefix,

    q ≤ max(t−A−z, R−h+L).                                  (2)

Here the bin records t,A,C,B_i and the individual fixed masses or one can subdivide further by these. Formula (2) uses the whole fixed prime powers for the determinant and their radicals to count choices.

If the second term pays for q already with squares alone, q+h−R≤A≤3P. Thus 10q≤7R−h+3δ/2≤6αH, using h≥R+δ. Otherwise consider the first prefix where the second term pays for q, allowing the same fixed O(E) slack for all prefixes. Immediately before that step the first term must pay and L≥q+h−R−2P. Combining (1) and (2) there gives

    4q ≤ 3h−R+9P−2L,
    45q ≤ h+27R+13δ/2 ≤ (1+27α)H.

Finally if the second term never pays then q≤t−A−B. Using the first half of (1) gives 4q≤3h−R+C−A−2B≤3h−R+3P. Hence 13q≤3h+5R+3δ/2≤(3+5α)H. The first case is dominated by (1+27α)/45. This proves the stated maximum. All substitutions involve fixed coefficients only. [Lean](../../formal/SelectivePacking.lean) records the scalar implications with explicit slack.

For rational points with Z in place of R, [the square-root gap](../084/Gap.md) changes R≤αH and R≤h by O(√H), within the error budget. This trace version uses the stated q-Witt inputs. The radical version uses no scalar determinant hypothesis. It still permits exponentially many exceptions.
