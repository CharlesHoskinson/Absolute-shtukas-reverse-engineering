# Exact dyadic index on the AT-1 fiber

**Local conditional deduction.** Assume [Round 34](../034/Result.md), including the normalized integral Y, the signed local identifications and the duality and synchronization inputs in [Round 27](../027/Result.md). For this weight-four fiber the free dyadic image has index 128. Its quotient is C₄ ⊕ C₄ ⊕ C₈. Here Cₙ is cyclic of order n. This strengthens the [32, 64 or 128 bound](../034/rank-review.md). It gives no uniform positivity estimate.

Use [Projection](../027/Projection.md) notation. B is the free dyadic primal lattice, O is the free odd lattice, A is global primal cohomology modulo torsion and J is the saturated full localization image. By the odd minor at 3 and 5 the projection of J is exactly the set of X in B satisfying

    X(D₁) ∈ 4ℤ₂,     X(D₂) ∈ 8ℤ₂,

where D₁ and D₂ are the free localizations of y₁ and Y divided by 1 and 4 respectively. Indeed the two scaled odd columns after division by 4 and 8 have a unit minor. Modulo two these local dual vectors and local torsion span precisely the odd plane on e₁,e₃ by [Residual](../027/Residual.md) and Projection.

## A third independent test

Take the sum c₁+c₂+c₄ in the signed norm basis of [Digits](../027/Digits.md). By [AP137](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/79-synchronized-integral-local-reductions.md) choose a global mod-32 representative admitting integral local lifts through eight. Add the global integral torsion cocycle (D−1)(e₁+e₄)/2 for the dual action D and reduce modulo eight. Call this class V in U₃. Its five odd free values vanish modulo eight by the table in Digits and the odd evaluations in [Scalar](../027/Scalar.md). In particular the two bits (0,1)+(1,1)+(1,0) cancel.

The residual pair on e₁,e₃ before correction is (15,−1190), locally (−1,10) at two. The first derivative in [CB79](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/60-global-fourth-power-characters.md) gives the torsion residual (−1,1290), also (−1,10) locally. Thus an integral local lift H of V has zero residual and equals 2h by coefficient exactness. Since the residual action is trivial, evenness holds on cocycle values too.

Evaluate on x⁴, y⁴ and (x+y)⁴ modulo eight and divide by four. In multiplicative squareclasses [CB80](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/64-canonical-digits-and-supported-relations.md) gives the product

    (1,10,−119) (15,10,−51) (15,1,−34) = (1,1,−714).

CB79 gives the torsion triple (1290,1,−714). The corrected triple at two is (10,1,1). This calculation applies to H because the fourth powers are invariant modulo eight under the marked action, so coboundaries do not change the evaluations. Write Hᵢ for monomial values and HΣ for the last evaluation. Then h₀ and h₄ are even and

    (HΣ − H₀ − H₄)/4 = H₁ + 3h₂ + H₃ ≡ h₂ ≡ χ₁₀ mod 2.

This nonzero middle character survives the local torsion quotient. The free class of h modulo four is well defined since H is fixed modulo eight in integral cohomology. Perfect free local duality makes evaluation on D₁,D₂,h surjective onto ℤ₂³. Reciprocity on V therefore imposes a further independent condition X(h) ∈ 4ℤ₂. The product 4·8·4 reaches the upper bound in Round 34, proving equality.

## Direct sufficiency and the full defect

Here is a second argument avoiding that upper bound. For g in U₄ choose residual c₁ exactly by subtracting torsion. Correct g by the integral torsion from e₄. At two this cancels the residual (1,10) and leaves the pure triple unchanged. For a synchronized c₁ representative the triple at two is (1,10,1). The same calculation gives local half h_g with middle χ₁₀ and zero extreme reductions. This remains true for g since its difference at level three from that representative lies in the coefficient inclusion of U₂. After halving, the difference reduces into the odd plane by [Digits](../027/Digits.md). Thus h_g−h lies in the span of D₁,D₂ modulo two and local torsion.

For a tuple in J with dyadic part X, write E for its total evaluation. Then E(V) mod 8 and E(g) mod 16 are even with halves of equal parity. Indeed the odd g values are divisible by four, and X is even on both Dᵢ. The joint kernel is precisely loc A. To see this, U₁ is killed since odd values vanish and the dyadic reductions lie in the odd plane. At levels two and three the residuals of V,g,Y,y₁ and torsion span. At level four omit V, and from five onward omit g as well by [AP146](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/85-strict-termination-and-all-synchronization.md). Subtract these representatives and use coefficient inclusion from the preceding level, which doubles evaluations. Now apply the finite duality and compactness argument of Scalar to the tuple. Necessity follows by reciprocity.

The first half E(V)/2 ranges over C₄ by the three independent coordinates. With X fixed, the odd relation R₇−αR₃−βR₅ annihilating the integral dual basis has α even by evaluation on y₁. Its value on g is four modulo eight by Digits. This varies the second half by a generator of 2C₈ while preserving the first. Hence

    J/loc A ≅ {(a,b) ∈ C₄ ⊕ C₈ | a ≡ b mod 2} ≅ C₈ ⊕ C₂.

This also proves that the three conditions suffice by adjusting b to zero whenever a is zero. The kernel lost upon projection has order four.

## Consequence for the dual discrete fine group

Under the additional [CB64.4 and AP130 inputs of Projection](../027/Projection.md), use the coefficient swap there. The strict H² group has order 512, so the boundary image has order 512/16 = 32. Its kernel on the dual discrete fine group has order four by full saturation divisors 1,4. The group therefore has order 128, already attained by its eight-torsion in AP130. Its type is C₂² ⊕ C₄ ⊕ C₈. There is no element of order sixteen under these hypotheses. This conclusion concerns the dual discrete group only.
