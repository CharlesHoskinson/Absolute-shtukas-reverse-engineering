# Global indexed lattice at two on AT-1

**Result under the pinned theta-moment comparison.** For weight four on 96+119=215 the global pure indexed lattice in the AP19 basis is

    Λ₂ = { (x_a,x_b,x_c) ∈ ℤ₂³ : x_a+x_b+x_c ∈ 2ℤ₂ }
       = ⟨2η, ξ_a, ξ_b⟩.

Consequently **a₂=0** on the unscaled CB98 line. With CB76's local t₂=1 this gives index two, so the primitive global line has exactly one missing binary digit. The two actual rational marks have saturated global lattice ⟨2η,v⟩ for v=(96,119,−215). This is a calculation from the source inputs below. In particular the primitivity of the local η in CB76 does not imply integral global η.

## Dividing the raw theta trace once

Use the original curve y²=g(x)=x(x−1)(x−λ), λ=96/215, and S of [CB72](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/50-actual-dyadic-selmer-lifting.md). Put T=Sym⁴ T₂E(1). The labels a,b,c correspond to the abscissae 1,0,λ respectively. Use the normalized smoothing-five theta function Θ of [AP19–20](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) with its division norm, as in [A120–122](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A23-logarithm-dyadic-filtration.md). At a nonzero point P of order two define the integral trace M_P at precision N=2^h by

    Tr_[N]Q=P κ_N(Θ(Q)) [2]Q^4,

where the last factor denotes the ordinary fourth power of the N-torsion point [2]Q. These are compatible by the [2] norm identity. The integral classes are unramified outside S, since away from S the division scheme is finite étale with tautological point disjoint from the origin and the five-torsion divisor, and the smoothing unit has good integral model there. Alternatively one may work first over the absolute group and descend integral representatives of S-unramified rational classes, since the kernel acts trivially on T.

The ordinary raw [4] moment is exactly 16 M_P. Thus the rational level-four Eisenstein class in the named normalization is

    E_P = −16 M_P / (4·4!·(5²−5⁻⁴)) = c M_P,    ord₂(c)=−4.

Here 5⁶−1=8·1953. The factorial is the single ordinary symmetric conversion of [AP34b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md).

We need the absolute value of the smoothing unit as a rational number with its sign, not only its ratios. In the division polynomial normalization it is Θ=C/ψ₅ from the divisor 25[O]−[5]⁻¹[O]. At the three points P_i above roots e_i of g the division polynomial gives ψ₅(P_i)=g′(e_i)⁶, since ψ₃(P_i)=−g′(e_i)² and ψ₅(P_i)=−ψ₃(P_i)³. See also the [translated cusp calculation](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/29-translated-cusp-and-original-prime-orders.md). Apply Norm_[2] Θ=Θ at the leading term near O. The branch through O contributes 2⁻²⁴ times the leading term because [2] has derivative two and the zero order is 24. The other three branches contribute their values at P_i. Hence

    ∏ Θ(P_i)=2²⁴,     C³=2²⁴ ∏ g′(e_i)⁶,
    Θ(P_i)=h_i²,     h_i=16(∏ g′(e_j))/g′(e_i)³.

The cube root is unique over ℚ. In squareclasses h_i is −g′(e_i) since the product of the three derivatives is minus a square.

Modulo four the fourth power of [2]Q is constant over the entire division fiber. Indeed reduction of [2]Q to E[2] is P, and changing a lift by twice any vector leaves its fourth power unchanged modulo four. This is an invariant coefficient, so the projection formula gives M_P modulo four as the Kummer class of Θ(P) times that fourth power. In particular M_P is divisible by two in global integral H¹. More precisely the class of M_P/2 modulo two in the free image is represented by

    κ₂(h_i) P_i^4

modulo reductions of integral torsion. To verify the ambiguity, map this finite class into H¹(T/4) by the coefficient inclusion. Its image equals the reduction of M_P by the square formula. The kernel of that inclusion on H¹ consists of boundaries of H⁰(T/2), which reduce from integral two-torsion by the connecting map for multiplication by two.

## Detecting the obstruction for η

By AP19, ξ_i is −24 times a cyclic difference of the E classes, and η=(252/5)Σ E_i. Thus all ξ_i and 2η are integral. Modulo two, 2η is the sum of the three displayed half-trace reductions up to torsion, since 4(252/5)c is a unit. Write x=P₀ at zero, y=P₁ at one, so P_λ=x+y. In additive squareclass notation put a=χ_λ, b=χ_(1−λ), e=χ_(−1). Then the reduction of 2η is represented by

    (b+e)x⁴ + (a+e)y⁴.

Indeed h₀h_λ has squareclass λ−1 and h₁h_λ has squareclass −λ. The characters a,b,e are independent by valuation at 3, valuation at 7 and the real sign.

Here the possible torsion must be removed globally. By the [CB72 elliptic matrix](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/50-actual-dyadic-selmer-lifting.md), with the final Tate twist included, the five degree-zero connecting classes on the primal monomials v_j=x^(4−j)y^j are

    e v₀,    b v₀+a v₂,    e v₂,    b v₂+a v₄,    e v₄.

This follows by subtracting the identity modulo four and dividing by two. They are independent, hence no nonzero invariant modulo two lifts to an invariant modulo four. Rational invariants vanish by good Frobenius weights. The integral H¹ torsion is therefore killed by two and the displayed list spans its reductions. Matching the v₀ and v₄ coordinates of 2η would require both odd-index columns, leaving a+b in the middle coordinate, impossible even after adding e. Thus 2η is primitive in the free image. In particular η is not globally integral.

Each indexed coordinate of an integral global class must be integral at two. Use the three odd depth-one witnesses 3,7,5 and the integral even-weight Tate quotient over the base from [CB52](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/30-dual-reciprocity-and-relaxed-selmer.md). A possible quadratic splitting sign disappears on Sym⁴, so no factor two from base extension is needed. In the standard indexed lattice η,ξ_a,ξ_b have determinant three. The divisibility and obstruction above now give exactly Λ₂ as claimed.

## Marks and evaluation line

Use the cyclic conventions ξ_a=g_b−g_c and ξ_b=g_c−g_a. Then v=119ξ_a−96ξ_b, so 2η,v,ξ_b form an integral basis of Λ₂. In particular the primitive global lift of the unit-coordinate quotient is ξ_b/119 by [CB41](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/23-weight-four-real-quotient.md). The [AP70.3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md) image in the mixed rational cohomology is exactly ℤ₂ z. This does not replace the original integral extension with its cleared columns D₄η,D₄v. For the specific AP20 denominator ord₂(D₄)=11, so their orders in the saturated global marked plane are 10 and 11 respectively.

At two set X=ξ_a, Z=ξ_b+X/2+η and H=X−(96/167)Z. Thus v=167H+96η, and the global saturated marked basis may equally be written 2η,H. Local [CB76](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/55-actual-marked-evaluation-at-two.md) instead normalizes H by a factor of order −3 and Z by one of order −1, up to the consistent orientation. The cyclic differences, v and H are globally integral. The individual g_i, η and ξ_j+η are not. Neither Z nor the normalized H′,Z′ is globally integral, as seen directly from their indexed coordinates. The unit-coordinate basis z is global in the mixed image despite these distinctions. [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md) then gives j=a₂+t₂=1.
