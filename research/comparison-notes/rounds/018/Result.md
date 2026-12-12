# Round 18. Sharp derived annihilator of the AP181 exterior comparison

## Actual chart

Use [AP181 §§1, 2, 4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/114-total-cartier-log-support-correction.md) on the p-flat root atlas B, with ambient A and f=V^M−a. Put

    M=p^n, r^M=p, b=r^v, D=Mv, N=Mn, L=2N−min(v,N).

Here D,N,L are r-orders. Thus b^M=p^v=r^D and M=r^N. Use the actual second unit equation W^M=1−bV. Let C_q be the cone of the comparison of the qth derived exterior powers of the relative log cotangents for the total and strict equations, q≥1. Write Ann_D(A) for scalars in A acting by the zero morphism on this object of the derived category of A. No passage to the scaled normal family is needed.

**Theorem.** For E(q)=min(qD,D+L),

    Ann_D(A) = (r^E(q), f r^D).

Its contraction to B is (r^E(q)). In fact the two terms of the ideal have explicit chain homotopies on the quotient representative. The contraction is detected on the first cohomological degree of the derived restriction to f=0. For q≥2 the exponent for killing all ordinary cohomology groups before restriction is E(q−1), as proved below. At q=1 both exponents are D.

## Normalization and explicit homotopies

Use the presentation in AP181. Rescale the first relation in both complexes by V^(1−M), take e=dV, w=W^(M−1)dW, l=V^(1−M)dlog t. Thus the strict columns are

    x=M e−f l,   y=b e+M w.

The total first column is r^D x. The exterior comparison is termwise injective. Its quotient in degree −q+h is a sum over j≥1, i≥0, j+i+h=q, of

    A/(r^(jD)) ⊗ Λ^h(e,w,l)

with divided powers of the first and second relations indexed by j,i. Use the sign convention in which the differential lowers j and wedges by x on the left, or lowers i and wedges by y. At j=1 the first term is zero. The first map uses reduction. The identity on the exterior factor and the divided-power description give this differential with no integer multipliers.

For a functional u with u(y)=0 take the homotopy that raises j by one, multiplies by r^D, and contracts by u. It is well defined between the displayed quotients. Its anticommutator with the y differential vanishes. For j>1 the two composites in the x direction have the common scalar r^D, and contraction against exterior multiplication gives r^D u(x). At j=1 both this scalar action and the other composite vanish by the modulus. At h=0 contraction itself is zero, as required by the same identity. Thus r^D u(x) acts null-homotopically.

Take u=−l* to get f r^D. Take u=(M e*−b w*)/r^min(v,N) to get r^(D+L). The remaining bound r^(qD) holds termwise. These homotopies are independent of q and use the actual cross term b.

## Detecting sharpness on the strict divisor

Every displayed quotient has f regular by the monic calculation of AP181. Thus reduction of this bounded complex modulo f computes derived restriction to S=A/(f), by the two-term resolution of S. In degree −q the following cycle over S has exact annihilator (r^E(q)) there. Set

    z_q=r^(qD−E(q)),
    z_(q−1)=−(M/b) z_q   if q≥2 and v<N,

and take all remaining coordinates zero. Here z_j denotes the coefficient with first index j. The qth entry alone forces the claimed order since r is regular on S, and the second entry is also killed by that scalar. For q=1 there is no outgoing differential. For v≥N the bound E(q)≤D+N makes M z_q vanish in modulus r^((q−1)D). For v<N the two e contributions cancel, while M z_(q−1) vanishes in that modulus by E(q)≤D+2N−v. This also kills any next e contribution. There are no incoming boundaries.

A derived annihilator must therefore lie in (r^E(q),f). Before restriction the cycle with only j=q coefficient r^((q−1)D) has exact annihilator (r^D), because the first lowering reduces modulo that very power and there is no second lowering. Intersecting (r^E(q),f) with (r^D) gives (r^E(q), f r^D) by regularity of f modulo r^D. The base contraction follows because S is faithfully free over B. This proves the derived formula. The displayed restricted cycle generates a copy of S/(r^E(q)) even after forgetting to B.

## What survives on ordinary cohomology

For q=1 the single quotient gives the result. For q≥2 the initial term can have larger exponent than r^((q−1)D), but the l component of the differential forces f z_j=0 modulo r^((j−1)D) separately for every j≥2. Regularity forces each such coefficient into that ideal. Thus the bottom cycles are killed by r^D. All later terms are killed termwise by r^((q−1)D). Combined with the homotopies this gives the upper bound E(q−1).

For sharpness take the restricted cycle construction for q−1, with the same scalar coefficients now over A, and wedge by l. It is a cycle in degree −q+1 since the extra f term wedges to zero. Reduction modulo f leaves the same l coefficients. No boundary from degree −q has any l part modulo f. Hence any annihilator belongs to (r^E(q−1), f). The bottom cycle still forces membership in (r^D). This proves that the simultaneous ordinary cohomology annihilator is (r^E(q−1), f r^D). See also the [separate computation](Cohomology.md).

## After forgetting ambient linearity

There is a stronger comparison than cohomology alone. As an ordinary B-complex the annihilator of the identity in the derived category is exactly (r^E(q−1)) for q≥2. The lower bound follows from the preceding cycle. To prove the upper bound only the scalar r^((q−1)D) remains to check. It acts as zero on all terms except the last j=q summand in degree −q. On that summand its action factors through reduction modulo r^D. To exhibit a homotopy, project the next term onto its j=q−1, l component. On the differential from degree −q this reads −f z_q modulo r^((q−1)D). Reduce modulo r^D, apply a B-linear left inverse to multiplication by −f on A/(r^D), and send the result into the top-index summand by multiplication by r^((q−1)D). Such a left inverse exists by the exact sequence with quotient S/(r^D), free over B/(r^D), with explicit monomial representatives. The return differential kills this image. This proves the upper bound by a single ordinary B-linear homotopy. It does not respect the A action in general.

Consequently forgetting to the base can lower the derived cost, and it does so precisely for q≥2 with (q−1)D<D+L. The result concerns the affine module comparison of AP181. It does not identify a pushforward of supported gauges or a comparison of two marked cup homotopies.
