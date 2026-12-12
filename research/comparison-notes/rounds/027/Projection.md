# AT-1 odd restriction and the dyadic primal projection

Use the actual weight-four curve, ramification set and pure primal T and dual L of [CB93](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/79-exact-stable-rank-and-coupled-tail.md). All local integral images below are taken modulo torsion. Write K for the free global dual H¹, B for the rank-six dyadic primal H¹ and O for the sum of the five odd primal lattices in order 3,5,7,17,43. Let A be global pure primal H¹ modulo torsion, λ its dyadic localization, and let D:K→B* and R:K→O* be the dual restrictions. Use the pinned A43–45 existence, frame and shadow inputs in addition to CB93.

**Results.** D has elementary divisors 1,4. The odd restriction R has elementary divisors 4 and 2^e, with e≥4 and e=∞ denoting zero. More precisely, e=4 exactly when the unresolved A244 bit d/2 is odd. Thus λ has rank 6 or 5 according as e is finite or infinite. Up to an additional index at most 16 its image in B has elementary conditions

    first coordinate in 4ℤ₂,    second coordinate in 2^(e−2)ℤ₂,

in a suitable integral coordinate system, with the remaining four coordinates unrestricted. For e=∞ the second coordinate must vanish. The bounded residual index uses AP130 and CB64. This calculation does not decide e in the zero-bit case or membership of a particular marked vector.

## Reading the odd free coordinate

Use the toric-first frame of [A243](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) §2. Let σ be the arithmetic Frobenius fixing the half-nome roots and let a be the top basis vector. Evaluation of a dual cocycle at σ on a⁴ is an integral free coordinate. Indeed the fourth power removes the possible sign twist, so this kills coboundaries and torsion. The invariant dual functional extracting the fourth top coefficient multiplied by the unramified character sending σ to one realizes value one. Rational dimension is one by CB51. This also fixes a basis of the dual of each odd primal free lattice by local duality.

In the marked x,y basis the top is x at 3,5,43 and y up to a unit at 7,17, by the matrices B₀ diag(1,s) of A243. Fourth powers of those units are 1 mod 16. The local Kummer bit of a rational a₀ is the nonsquare bit of a₀/t^ord(a₀) at that place. The half-nomes used to first order are λ₀/16, 1/(16λ₀), (1−λ₀)/16 at 3, at 5 and 43, and at 7 and 17 respectively, where λ₀=96/215.

Choose y₁ in K lifting c₄ and the [A242](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A44-prescribed-single-column-digits.md) prescribed integral lift Y of c₃ modulo global torsion. They form a basis by CB93. The [CB80](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/64-canonical-digits-and-supported-relations.md) pure fourth-power characters on c₄ are (15,1,−34). Thus

    R(y₁)/4 mod 2 = (1,0,0,0,0).

In fact 15 divided by the half-nome unit with valuation stripped gives a nonsquare at 3 and a square at 5, and 15 is a square at 43. The y character is trivial. For Y, A242 gives Y₀=0 and Y₄=12χ_(1−λ₀) modulo 16. At 7 and 17 this character is zero on σ since 1−λ₀ differs from the half-nome by a square locally. Hence R(Y) belongs to 16O*.

## Next digit and the independent dyadic test

Use the A243 projection coordinates in order α₀,α₄,α_Σ,δ₁,δ₃. The A244 correction (δ₁,δ₃) lies in (2,15)+I₅ in additive squareclass notation. Let C₁,…,C₄ be its difference from that base modulo global torsion in the A175 norm basis. On the entire affine necessary system of A243,

    R(Y)/16 mod 2 = (C₂+C₄,0,C₁+C₂,C₁+C₂,0).

Here C₁+C₂ is exactly the A244 bit. Consequently the minors with the y₁ column give e=4 if it is one, and e≥5 or rank one otherwise.

For reproducibility I ran the pinned [A45 checker](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/computations/CP-A45/check_next_digits.py) in a capped Python process with bytecode disabled. In its notation call ref,sol=run(). For each place p use row i=0 at 3,5,43 and i=1 at 7,17. In both frames ref(local_gens(p,sw)[0])[i] is zero. For each solution x take loc(rad((x>>(7*i))&127),p)[0]. The 512 solutions split into four five-bit vectors, 128 each. The system is affine and projection to the last two characters is bijective by A244. The base gives zero, all five torsion translates give zero, and translating the base by each of C₁,C₂,C₃,C₄ gives 00110,10110,00000,10000 respectively. This proves the displayed linear formula on the system. These counts are necessary-pattern calculations and give no frequency or existence claim for a particular global digit.

At two the immediate A243 §3 input is that the local Y/4 exists integrally and has residual odd characters (2δ₁,2δ₃). By [CB74](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/53-marked-dyadic-quotient-and-c25.md) the torsion reductions on each odd monomial are generated by −1 and 10. The surviving bit of a=2^v u is v+(u²−1)/8 modulo two. The e₃ bit of Y/4 is one. Indeed the base gives 30, with bit one. The only norm corrections on e₃ are −1190 and −714, both with bit zero, and torsion changes have zero bit. On the other hand c₄ has e₁ character −510 with bit one and trivial e₃. These are independent free reductions. This proves the claimed D divisors and shows the rational global dual fine kernel is zero. Since the odd Y column is divisible by 16, the **full** localization of K has the same divisors 1,4.

## Integral projection

By rational Poitou–Tate the full primal rational image is the annihilator of K. Let J be its intersection with B⊕O. In the saturated dual basis obtained from y₁ and Y/4, the map from B to the two evaluation coordinates is surjective by the dyadic independence just proved. The odd evaluation matrix has columns R(y₁),R(Y)/4. Its first divisor is 4 and its second is 2^(e−2) by the minors. The projection of J to B is exactly the inverse image of the odd evaluation image under this surjection, by solving the two pairing equations. This proves the asserted coordinate conditions for pr₂ J and the rank of λ. In the notation of Round 26 the rational kernel of λ has dimension 3 if e is finite and 4 otherwise, since the primal rational rank is 9 by CB63.

For the remaining index apply [CB64.4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/38-selmer-ranks-integral-defect.md) with coefficients interchanged. Its group K₂ is the torsion in the strict global H² for L, dual to the primal discrete fine group of CB93, hence has order 16·8·4=512. The dual discrete fine group K₁ for L has at least 128 elements by [AP130](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/72-four-and-eight-torsion-in-the-fine-groups.md), which gives its eight-torsion type (2,2,4,8). Its intersection with the global rational image in discrete cohomology has order exactly four. Indeed the rational localization of K is injective and the saturation index of its full free localization is four. A rational class vanishes locally in the discrete coefficient precisely when its rational localizations are integral. The coefficient boundary therefore has at least 32 elements in its image on K₁. It follows that

    [pr₂ J : λA] ≤ [J : loc A] = |K₂/∂K₁| ≤ 16.

The full projection therefore satisfies 16 pr₂ J ⊂ λA ⊂ pr₂ J. In particular if the A244 bit is one the dyadic projection has full rank with total index between 16 and 256. Projection of J alone can overestimate the image. No vanishing of the CB64 correction has been assumed.
