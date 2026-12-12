# Audit of the theta trace and the 714 residual

I could not falsify the discrepancy in [Socle](Socle.md). It is exactly eight modulo sixteen on the stated inputs. The identification is with the unique nonzero point of 8D, a stronger statement than merely having order two.

## Check directly on the A210 witness arrays

I read the literal W arrays of the [independent CB93 replay](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/computations/CP069/check_a210_independent.js). For the first cocycle of **each** of the four witness triples the only odd entries among the 55 coefficients are at zero-based offsets 45 and 54. With the [A210 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A36-strict-714-stable-rank.md) layout the first 30 entries are the six translations. The remaining five blocks are the section generators. Thus all translation and diagonal values vanish modulo two, the upper shear gives m₀, and the lower shear gives m₄. The section formulas identify the two characters as b/2=χ_μ and c/2=χ_λ modulo two for elliptic entries b,c. This checks the order of the labels without assuming it from the name 714. The coefficient action is trivial modulo two, so agreement on generators proves the residual identity. Inverting either radical preserves its character.

Write ι_N for the map into discrete cohomology induced by sending a residue modulo N to its lift divided by N. Then

    8 ι₃₂(2β) = ι₂(β mod 2).

The factor 2 in the numerator is essential. The identity is on coefficient maps and does not require injectivity on cohomology. Strictness and the order-sixteen assertion use A210 and CB93. I did not replay the higher local primitive solves here.

## Check the normalization and the discrete quotient

The AP19 ordinary projection at level four multiplies the [2] trace by 2⁴. At smoothing five its scalar becomes c=−625/93744 of order −4, by the single factorial and smoothing denominator in [AP34b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md). Hence the scalar on the half traces in 2η is 4(252/5)c, a unit. An additional level-four or factorial conversion would invalidate this equality. The absolute normalization in [Marks](../027/Marks.md) uses the inverse [2] branch through the origin, giving the factor 2^(−24) and product 2²⁴ over the nonzero half periods. It fixes the rational constant on the inverse fifth division polynomial.

Writing λ=96/215 and μ=1−λ, the square roots at abscissae 0,1,λ respectively can be taken as

    −14161/1290,    −147456/25585,    46225/714.

Their products with the last root at the two extreme monomials have squareclasses −μ and −λ, since the λ-point contributes (x+y)⁴=x⁴+y⁴ modulo two. Independently, the AP19 isolated and moving valuation scalars are −4/189 and 31/1512. After division by 2c they have respective orders five and zero. Thus at witnessing primes 7,3,5 the corresponding square roots have even valuation in the isolated channel and odd valuation in the other two. This agrees with the extreme characters χ_μ on x⁴ and χ_λ on y⁴. The capped check tested these parities, the norm product, all eight square-root sign patterns and the four witness arrays.

There are two different quotient issues. The possible ambiguity in halving the mod-four trace lies in the reduction of integral torsion. Also either extreme sign character is itself the reduction of a connecting torsion class by the twisted primal derivative in [CB72](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/50-actual-dyadic-selmer-lifting.md). For any integral torsion class u the image ι₂(u mod 2) vanishes, because this map on integral classes factors through the rational class u/2. Therefore both ambiguities vanish, proving

    η mod integral image = ι₂(m₀χ_μ+m₄χ_λ) = 8x₇₁₄.

In particular A210 independently confirms the nonintegrality of η once the trace digit is known. The local integrality used for the trace formula follows at two from CB76. At each odd place the top Tate quotient is integral over the base after the even twist cancellation. Its valuation has integral image equal to ℤ₂ because an integral cyclic difference has valuation ±1 there. Thus the rational class η of valuation one has an integral local lift. The real rational class is zero.

## Why the discrepancy cannot vanish

For g in U₄ of residual c₁ modulo global torsion, naturality gives 8∂₁₆g=∂₂(c₁). This is nonzero by the stable residual space in [CB93](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/79-exact-stable-rank-and-coupled-tail.md). Local integral lifts make ∂₁₆g fine. Every character of exact order sixteen on the group of type (16,8,2,2) has odd numerator on its order-sixteen generator, hence value 1/2 on 8x₇₁₄. Adding a class included from modulus eight changes the character by one killed by eight and cannot change this value.

For the compact-support check let G lift g and let G_v be integral local cocycles agreeing with G modulo sixteen after coboundary adjustment. In the differential (da,loc a−db) the compact pair (dG/16,(G−G_v)/16) rationalizes to (0,−G_v/16) after subtracting d(G/16,0). Pairing with η gives the stated sum of local numerators divided by sixteen, up to common sign. The real rational term vanishes. With the primal-first sign in [Relations](Relations.md) the five odd terms are all negative because the valuation of η is one in every channel. This gives η(g)−Σ R_v(g)=8 modulo sixteen. Reversing all signs leaves eight unchanged. No value of η(g) alone or of the A244 bit follows.
