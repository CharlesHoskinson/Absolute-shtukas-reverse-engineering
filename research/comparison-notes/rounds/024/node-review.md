# Audit of the first-node correction

**Verdict.** The gap bound and the sharpness argument in [FirstNode](FirstNode.md) hold for the stated even weights k≥4 and good primes, assuming the A164 basis and the AP65 coordinates. The sharp example has **u=6, d=87847**. The exceptional digit is independent of the unit part of t in this example, which also gives a realization by a primitive global triple.

## Weighted minimum

For n=M or M−1, all nodes are distinct units modulo p. Dividing the first column of A164 by p and removing the row units leaves the correction p^(p−2)η₀^(p−1) E(1/p). Each Lagrange coefficient of this correction has order p−2−(n−1)=λ_n≥1. The corrected first coefficient is f₁/(1+δ₁), a unit. The remaining coefficients have lower bound min(r,λ_n), attained at every j≥2 unless r=λ_n. At equality the ratios f_j/δ_j reduce to a common unit times j/(j−1), distinct for 2≤j≤n. At most one coefficient can gain an extra digit. If it is the last, the preceding coefficient attains the original order. Its denominator loses exactly one digit. Column one caps the shifted minimum at n−1. This yields the claimed B_n even if the last coefficient is exactly zero.

For n=M−1 the omitted weighted column belongs to the span of the first n projected columns since their unweighted matrix is invertible and its weight exponent M exceeds every retained exponent. Thus the projected minimum is the quotient order by the saturated bottom. The raw error after scaling by the moving leading term has order at least 2d, well beyond both caps. Projection cannot lower the order, and shortening the list increases λ_n by one and the extra cancellation allowance by at most one. Hence 0≤g=1+B_(M−1)−B_M≤3. The other nodes have g≤1 by [Minors](Minors.md). If g>0 the moving primitive reduction is on the bottom line. The analytic part divided by p^T also reduces there or to zero, so its wedge with the primitive moving class has order at least T+1 before undoing that division. This supplies strict dominance even when ν+g=T.

## Exact digits at eleven

I checked all ten candidates by capped exact rational Lagrange interpolation. At n=6 the residues of f₆/11⁴ and δ₆/11⁴ are 2u and 1. The first-column multiplier is one modulo 11. The unique last-column cancellation therefore occurs at u=6. In that case the corrected valuations for n=7 and 6 are

    (0,3,3,3,3,3,3),     (0,4,4,4,4,5).

They give B₇=3, B₆=5, s=d−4 and s′=d−1. For every other u the projected minimum is B₆=4, including candidates where an earlier coefficient cancels.

In [AP19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md) the constants b₆=8/675 and r₆=−127/128 reduce to 2 and 7. Thus α,β,ψ₀ reduce to 10,7,3 respectively. [AP48b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/26-fixed-cyclotomic-constants.md) applies with m=4, and (2⁶−1)B₄=−63/30 reduces to 10. Its generator is multiplied by −2⁴/6! in the isolated constant and by ψ₀ in the even vector, both units. Therefore ν=0 and b=3; the mixed order agrees since 11 does not divide d.

## Optional global check

Take C=11^87847, A=60 and B=C−60. The triple is primitive and positive. The three odd witnesses 3,7,11 have depths 1,1,87847 respectively, since C≡39 modulo 49. The actual half-nome at 11 has depth 87847. The auxiliary η₀ may differ from one, but η₀¹⁰≡1 modulo 11 and the only critical digit in the above test is unchanged. Thus under the same indexed hypotheses this triple realizes t₁₁=3 at weight six. The witness depths are all units at 11. The AP20 denominators are also units there since the inverse residue factors are units and neither 5⁸ nor 13⁸ is one modulo 11. AP19 and AP70.3 therefore give a₁₁=0, yielding index 11³ on this factor of the CB98 boundary evaluation line. This last conclusion uses the global indexed assumptions in addition to the local gap calculation.
