# All five odd free coordinates can be prescribed at once

**Local conditional deduction.** On AT-1 at weight four, the projection of the global integral primal localization to the five odd free lattices is split surjective. Even with odd free values fixed to zero, the full saturation defect C₂ ⊕ C₈ is visible at two. This proves the full defect calculation of [Round 35](../035/Result.md) without using the prescribed mod-eight lift of Round 32, the signed mod-64 calculation or the CB64 upper bound. The exact index of the projection to two still uses the odd minor of Round 34.

Use [Round 27](../027/Projection.md) through A243, including the existence of the **mod-four** normalized integral Y, CB93, the synchronized residual spaces and free local duality. In B* at two write D₁=loc₂ y₁ and D₂=loc₂ Y/4. These are independent modulo two. Their reductions together with local torsion exhaust the odd plane. Both extreme monomial coordinates of appropriate integral representatives are divisible by four. For y₁ this is CB80, and for D₂ it follows by dividing the mod-sixteen vanishing of [A243 §3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/CP-A45-next-b-digit-and-reference-boundary.md) by four. For representatives of the four torsion reductions use global torsion by [Residual](../027/Residual.md) and [CB79](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/60-global-fourth-power-characters.md). In odd place order 3,5,7,17,43 put r₁=R(y₁), r₂=R(Y)/4. Both rows are divisible by four. No second odd pivot is assumed.

## Separating the halves

Use the corrected V in U₃ and g in U₄ from [Round 35](../035/Result.md), with dyadic integral lifts 2h, 2h_g. The preceding round's local calculation is independent of the high odd precision. In order x⁴,y⁴,(x+y)⁴ the triples after division by four and reduction modulo two are

    V  (χ₁₀, 0, 0),      g  (0, χ₁₀, 0).

For g one may use any U₄ representative with the specified corrected residual. Its reduction differs from the synchronized one by inclusion from U₂. Pure evaluations vanish modulo four on U₂ by subtracting synchronized representatives and using the odd plane on U₁. Thus this difference contributes zero modulo eight. In particular h and h_g have identical nonzero middle reduction χ₁₀ and even extremes.

Choose a,b in {0,1} and a torsion lift τ making h_g−h−aD₁−bD₂−τ zero modulo two. It equals 2k in integral cohomology. On cocycles the equality may be arranged by subtracting a coboundary, which changes pure values by multiples of eight. The extreme reductions of k are **both χ₁₀**. Indeed the extreme values of h_g−h are twice that character modulo four, and the three subtractions have extremes divisible by four. This last divisibility is essential. Merely knowing the odd plane modulo two would lose the conclusion.

It follows that D₁,D₂,h,k extend to an integral basis of B*. The successive tests are independence on the odd plane modulo torsion, the middle character of h and the extremes of k. This gives four independent coordinates for a primal X by perfect free duality.

## Integral section

For an odd primal tuple t write Xᵢ=X(Dᵢ). Choose X₁=−r₁(t), X₂=−r₂(t), putting (X,t) in the saturated image J. Let R_g be any integral representative of the odd row on g modulo sixteen. It is divisible by four. On V the odd row vanishes modulo eight. The remaining conditions are exactly

    X(h) = 0 mod 4,
    X(h) + aX₁ + bX₂ + 2X(k) + R_g(t)/2 = 0 mod 8.

These are the pairings on V and g divided by two. For completeness, the tuple kills U₁ since Xᵢ are even and the odd free rows vanish there. Modulo torsion the residuals of V,g,Y,y₁ span at levels two and three. Omit V at four, and omit g as well thereafter by [AP146](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/85-strict-termination-and-all-synchronization.md). After subtracting representatives the predecessor under coefficient inclusion remains locally integral and evaluations double. This proves annihilation at every level. [Finite duality and compactness](../027/Scalar.md) give global integral realization up to local torsion.

Set X(h)=0 and X(k)=−(aX₁+bX₂)/2−R_g(t)/4, with both unused coordinates zero. This linear choice is integral for every t. Lift the five basis tuples separately to obtain a section into global free cohomology. Its k coordinate reduces to t₇+t₁₇ modulo two by [Digits](../027/Digits.md) and the odd columns of Scalar.

For t=0 the saturated image has X₁=X₂=0. On h,k the actual image has basis (4,−2),(0,4) with the two unused coordinates unrestricted. The determinant is 16 and the first divisor is two. Since the section is already integral, this computes J/loc A as C₂ ⊕ C₈ even if the odd rank is unknown.

## The dual discrete fine group

With [CB64.4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/38-selmer-ranks-integral-defect.md) and CB93 as in Projection, the boundary image on the dual discrete fine group K(L) has order 512/16=32. Its rational kernel is C₄ generated by Y/4 modulo the global integral image, by full localization divisors 1,4. Hence |K(L)|=128 before invoking [AP130](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/72-four-and-eight-torsion-in-the-fine-groups.md). AP130 supplies the type C₂² ⊕ C₄ ⊕ C₈.

There is a fine half of this particular rational generator. Choose u in U₁ matching the free reduction of D₂ at two, possible by Residual. Map u to discrete coefficients via L/2 → L[1/2]/L. Then Y/8−u/2 is locally zero. At two the free reductions cancel, at odd places R(Y) is divisible by sixteen and u has torsion lifts, and at infinity rational classes vanish. Integral torsion maps to zero through rational cohomology. Doubling gives Y/4, so this half has exact order eight. This does not divide the generator inside the rational kernel.

Consequently the boundary quotient K(L)/⟨Y/4⟩ has type C₄ ⊕ C₂³. Indeed the order-eight half generates a direct summand by its odd coordinate on the unique long factor. Quotienting that summand by its doubles leaves C₂. This identifies the subgroup type beyond its order.
