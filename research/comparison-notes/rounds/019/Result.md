# What the mixed Hodge detector sees after ambient transfer

## A factorization before integrating

Use [AP171](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/105-five-finite-gauge-and-exterior-defect.md), [AP176](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md) and the ordinary oriented diagram of [AP177](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md). Work on the indicated common splitting atlas B′, M=5 or 25. No extra root of 1−Z is adjoined. Write T_i^M=u_i². Set

    U=T_i^((M+1)/2)/u_i,     A=ε U^ℓ,     c=bA,      S=V/A.

Then U²=T_i, U^M=u_i, A^M=εu_i^ℓ=a, S^M=1 and η_i=V⁴/T_i^(2ℓ)=S⁴. This keeps both signs and the entire wrap in AP171. The cover is the original one. The same change is compatible with raising T_i,V to fifth powers at the depth change, since U_25^5=U_5 under that transition.

Restrict the raw ambient line X to its affine chart with 1−Z invertible, containing the whole Cartier row C with equation F=Z^M−c^M. On P=X×P¹ use homogeneous coordinates [S₀:S₁], S=S₁/S₀. Define two Cartier divisors

    H: S₁^M=S₀^M,       W: Z S₀=c S₁.

Here H is the base change of μ_M in the projective line over the integers, W is exactly the incidence blowup after the coordinate change V=A S, and W∩H is the row D. The second equation is regular on H by monicity in Z before localization. The equation of H on W is regular on the first chart by monicity and on the overlap, and its zeros avoid both coordinate sections. Thus the intersection is also the derived pullback. It lies over C with the actual equation since on S₀≠0,

    F=(Z−cS) Σ_(i=0)^(M−1) Z^(M−1−i)(cS)^i + c^M(S^M−1).

Let τ_j be the ordinary syntomic supported Gysin on the universal line of the finite class [S⁴]_M to tensor power j on μ_M. Here [ ]_M is the degree zero weight one finite Kummer section, not the unit as a ring coefficient. At j=0 take 1. Use the positive orientation and write w for the unit Gysin of W with support on W. For the jth pure term in AP171's split fourth symmetric power, the class on P **before projective integration**, with support on the intersection then enlarged to the inverse image of C, is

    binom(4,j) (2ℓ)^(4−j) · w cup pr₂*(τ_j) cup pr₁*K_M(1−Z).           (1)

The fixed basis vectors and the common Tate shifts are understood. This equality uses ordinary open-complement support. Here is the support bookkeeping. Pull back the oriented Cartier Gysin of H along W. Tor independence identifies it with the Gysin of D in W, with the section pulled back from μ_M. Its zero restriction away from D comes from the zero source under proper base change, just as in AP177. The incidence push of this restriction is multiplication by w by the oriented projection formula. In terms of support fibers, take the external product of the two zero restrictions on the two opens and restrict along the diagonal. The two restrictions agree on their intersection by the tensor product of the zero sources. Equivalently the domain before the final Gysin is the tensor of the two proper pushed units of H and W, identified by proper base change and projection with the proper pushed unit of D. On the complement of D that domain is zero. This pins the supported map without selecting an additional nullhomotopy. The last Kummer class extends over X and pulls back to the actual unit 1−bV. Formula (1) follows in precisely the ordinary oriented base-change and product setting of AP177. It does not use a comparison between logarithmic support and open support.

## A vanishing test with coefficients retained

Take the multiplicative derived Hodge projection used in AP176. On open-complement supports use its map of fibers induced by restriction. In weight d the target is the dth derived exterior cotangent power over the integers shifted by −d and p-completed, with derived coefficient reduction for finite coefficients. For j≥1 the image of τ_j is zero. Its weight is j+1, and on both the universal projective line and its open complement the exterior power in degree j+1 is zero since the relative cotangent over the integers is a line. One can work over the integers and complete, or over the p-adic integers since the p-completed absolute cotangent of the latter over the integers vanishes: reduction modulo p is the base change along the flat extension to the p-adic integers with identical special fibers. This argument also works with the finite coefficient cone. The statement is about the universal supported class before singular base change. It does not assert that higher Hodge grades of P vanish.

Consequently every positive-bottom term of (1) has zero image in the corresponding Hodge group with ordinary support. This also holds for its integral coefficient Bockstein: the finite projection vanishes and the connecting map is natural for the integral comparison. Alternatively the Leibniz boundary formula puts the Bockstein on the universal supported factor because both the incidence class and the final Kummer factor lift integrally. There is no appeal to exactness of a differential in unfiltered de Rham cohomology.

## Passing through projective integration

For the ordinary syntomic cochains of the projective bundle with support pulled back from C, the oriented projective bundle formula follows by taking fibers of the two projective bundle formulas on X and X minus C. In its two coordinates integration is linear over the base, sends the point class to one, and sends the unit to the pullback of the universal integral of the unit. In particular if both coordinates have zero Hodge image the integrated image is zero. This only uses the projective bundle formula of the ordinary oriented theory in AP177.

For completeness, zero Hodge image of the full projective class implies zero images of both coordinates. On this trivial bundle the absolute cotangent is the sum of the pulled-back base complex and the projective relative line. In any finite exterior degree d its derived exterior power is the direct sum of the base degree d and the base degree d−1 tensored with that line. The two-chart Laurent calculation gives the cohomology of the projective structure sheaf in degree zero alone, and of the relative line in degree one alone with generator dS/S on the overlap. The first Chern class of the projective point has this latter image up to sign by the dlog transition function formula for the oriented Chern class (take the boundary of the transition unit S and use the unit comparison of AP176). Thus pullback and multiplication by the point class give the two Hodge coordinates. The argument commutes with restriction to the complement, finite cones, completion and coefficient reduction. No general commutation theorem for singular pushforwards and Hodge projections is needed.

This proves vanishing of the ordinary supported Hodge image after integration for every positive-bottom term, and of the corresponding Bockstein image, on this split chart under the indicated ordinary coefficient comparisons. The same argument applies to a further cup by a class extending over X. It does not apply automatically to a homotopy with another source ideal.

## Limits

At ℓ=1 and j=1 the two pullbacks on the ordinary row overlap still differ by the nonzero mixed class of AP176, whose Hodge Bockstein is detected by dX wedge dY. That test is **before** support transfer. The calculation here explains why one cannot carry its nonvanishing through this product and infer a nonzero Hodge obstruction to the ambient supported class. Neither the finite syntomic image itself nor a nullhomotopy over the single total logification has been computed by the vanishing of this projection. The splitting atlas is essential to specifying a bottom component. No descent of these separate components through changes of frame is asserted.
