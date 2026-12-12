# Image on the subgroup fixing the Tate frame

Keep the depth-one root channel and the signed difference in [Signed.md](Signed.md). This statement is about the generic local class. Take the algebraic union F∞ of the cyclotomic fields Q₅(μ_(5^n)), and L∞ obtained by adjoining to F∞ compatible fifth-power towers of 5 and all three marked units. Use no completion of this union. Let J=Gal(Q̄₅/L∞). All twists are trivial on J. The chosen roots split the Tate representation on J since q=t². For even k=4 a possible nonsplit quadratic twist cancels in the symmetric power as in [AP34b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md).

**Result.** In the compatible ordinary symmetric monomial coordinates, the restriction of the signed raw g-moment to J is a continuous homomorphism with image

    0 ⊕ ℤ₅⁴ ⊂ ℤ₅⁵,

where the zero is the pure top coordinate. Using the rational identification (34.1) of AP34b, the restriction of its nominal level-four Kings difference has the same image in these coordinates, since its multiplier −1/(4·4!) is a 5-adic unit. This claim uses that identification as upstream input. It does not certify Kings's comparison independently or fix the additional scalar for a normalized isolated cusp.

## Why a field extension does not kill the mod-five witness

Only the mod-five independence over L∞ is needed. The proof of [Moment.md](Moment.md) works over F∞: any individual fifth root acquired by a rational number would already be in a finite cyclotomic field. The same rational independence of t and a unit d with ord₅(d−1)=1 follows. For c⁵=t the Galois extension K=F∞(c) has degree five and contains no fifth root of such d. The extension L∞/F∞ is abelian since the ratios on each chosen radical give an injection into a product of groups of roots of unity fixed by F∞. Extend c↦ζ₅ c to σ on L∞. For a fifth root y in L∞ of a K element, every τ over K acts on y by a fifth root of unity, so σy/y lies in K.

At precision five, use the odd rows of [Signed.md](Signed.md) through ℓ=5. The remaining odd rows vanish by the stated AP34b tail bound. In the first moment shift, the denominator d is still 1−2t modulo 25. The preceding paragraph therefore proves that [H] remains nonzero over L∞. Every constant moment is a fifth power there, since the field contains the required principal-unit radicals. The same differences give independence of all four Kummer classes over ℤ/5. This argument is necessary because restriction of independent characters to a larger field can destroy independence.

## Passage to the image

For an element x of L∞, a choice of a fifth root defines a character on J by the ratio of its translates to itself. A character is zero exactly when the root is in L∞, by the fixed-field property. Products give sums of characters. Hence the four coordinates are independent linear functionals modulo five and their simultaneous image is the full four-dimensional vector space. The zeroth coordinate vanishes at every precision by [Rank.md](Rank.md) applied to every constant moment and the AP34b truncation.

The generic moment tower is compatible by the monic distribution of [AP166](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/100-finite-power-row-gauge-transfer.md) or AP34b. Use compatible choices U and ζ along the tower. Restriction to J eliminates coboundaries, so these give compatible homomorphisms. Choose four elements of J mapping to a basis modulo five. Their image matrix has unit determinant and hence spans ℤ₅⁴. The image is closed by compactness, so contains their full ℤ₅-span. This proves the claim.

The calculation is on one marked channel, after restriction. It is independent of the higher log-lift problem and supplies no Archimedean estimate.
