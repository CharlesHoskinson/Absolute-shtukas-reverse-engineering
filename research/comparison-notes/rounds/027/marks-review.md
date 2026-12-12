# Audit of the AT-1 indexed lattice

The lattice and exponent in [Marks](Marks.md) follow under the pinned AP19–20 normalization and norm-compatible smoothing-five theta construction. I checked the level factor, the square-root sign ambiguity, the global torsion test and the absence of an extra factor two in the odd witness rows.

## Theta normalization

[A120–121](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A23-logarithm-dyadic-filtration.md) identifies the level-four projection at an exact order-two point as [4]Q. For NQ=P the vector [2]Q belongs to E[N]. Doubling that vector multiplies its ordinary fourth power by 16 even over ℤ/N. The tower transition on [2]Q agrees with multiplication by two on Q, so projection formula and the norm identity give the compatible tower before this multiplication by 16. Finiteness of coefficient invariants gives the continuous H¹ class. The [AP19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) arithmetic convention takes the ordinary raw [4] trace, divides by 4! once and divides by −4(5²−5⁻⁴). This agrees with [AP34b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md). The level normalization of the auxiliary rational logarithm moment in A121 must not be applied a second time to the AP19 classes. The resulting scalar on M_P is −625/93744, of order −4.

For descent one can use just the rational S-unramified hypothesis on the indexed classes. Since the scalar is nonzero and the normalized transformation is rationally invertible, the same rational descent holds for each M_P. On the kernel of the quotient to G_S the lattice action is trivial. An integral cocycle whose rational restriction there is zero in cohomology is identically zero on that kernel. Hence the representative descends integrally even without extending any theta chart across bad reduction.

The divisor and recurrence give Θ=C/ψ₅ with ψ₅(P_i)=g′(e_i)⁶. The norm computation uses the inverse branch with derivative 1/2 on the factor vanishing to order 24. Consequently C³=2²⁴(∏g′)⁶. A rational cube root fixes C=2⁸(∏g′)². The rational square roots from Marks at 0,1,λ are respectively

    −14161/1290,    −147456/25585,    46225/714.

Their squares have product 2²⁴. The pair products with the last entry have squareclasses λ−1 and −λ. Reversing any square-root sign changes the half-trace digit by χ_(−1) times a pure fourth power, which lies among the global torsion reductions below. Therefore the free-image parity test is independent of these sign choices.

## Global divisibility

The fourth-power section modulo four is constant on the whole torsor because two lifts of a fixed vector modulo two differ by twice a vector. In particular the section descends and is invariant. Its Kummer factor after transfer is Θ(P), by the iterated norm identity. This is a square, proving vanishing modulo two and divisibility in integral H¹. Under T/2→T/4 the mod-two cocycle of h_i maps to the mod-four Kummer cocycle of h_i² with that coefficient. A discrepancy between this half and the reduction of any chosen integral half comes from the mod-four degree-zero boundary. Lifting the invariant to T and dividing its coboundary by two identifies that boundary with reduction of integral torsion.

The two scalar checks are ord₂(−48c)=ord₂(4·252c/5)=0. Thus the cyclic differences are integral and the digit of 2η is the sum of the three half-trace digits. Write a,b,e for the characters of λ,1−λ,−1. On the even monomials numbered 0,2,4 the primal degree-zero boundaries are

    (e,0,0), (b,a,0), (0,e,0), (0,b,a), (0,0,e).

This uses the untransposed [CB72](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/50-actual-dyadic-selmer-lifting.md) derivative and the extra twist. Independence of a,b,e forces rank five. There are no higher discrete invariants since an element of order four would lift a nonzero invariant modulo two. These boundaries exhaust the torsion reductions. The vector (b+e,0,a+e) is outside their span. Its vanishing in the free quotient at two locally is consistent with the global obstruction, since b vanishes locally there and the a contribution at degree four can then be removed with the fourth boundary.

## Lattice and marks

At the odd witnesses 3,7,5 the potentially split Tate quotient is integral on the base after the fourth power kills the quadratic sign, as stated in [CB52](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md). The three normalized depth-one rows therefore force all indexed coordinates into ℤ₂. Since η,ξ_a,ξ_b have determinant ±3, the primitive 2η and integral differences cut out exactly the even-sum lattice. In this lattice the replacement of ξ_a by v has determinant 119. The saturated global plane has basis 2η,v, and ξ_b/119 maps to the unit f-coordinate. Thus a₂=0. The AP20 inverse matrix has diagonal 4/5 and off-diagonal 124/5, so D₄¹=5 and ord₂ D₄=11. The cleared mark orders are 10 and 11.

In the signed local convention Z=(0,3/2,3/2) and H=(0,23/167,−311/167), giving v=167H+96η. Although H is globally integral, its dyadic normalization dividing by eight up to a unit is not. The [CB76](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/55-actual-marked-evaluation-at-two.md) local primitive Z′ together with the scale of order one gives t₂=1. The primitive global indexed mixed line therefore has index two in the CB98 evaluation comparison.

A rational calculation checked all three square roots, their product and pair squareclasses, the scalar orders, fourth-power invariance for all pairs of lifts modulo four, and all 32 torsion reductions. The calculation assumes the named theta comparison and does not independently construct the Eisenstein realization.
