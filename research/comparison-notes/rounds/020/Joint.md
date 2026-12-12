# A test on the actual common-bottom coefficient

Use [Result.md](Result.md) with the channel inclusions of [Endpoints.md](Endpoints.md). Let P(x) be the sum of the three included classes of the same indexed input x with fixed scalar weights w_i. Work at the marked point with the [AKS23](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/87-three-channel-kummer-compression.md) quotient by the invariant relation, or in the uncompressed joint coefficient. Use the monomial lattice with the final twist understood. This is a test on the primal generic cohomology classes. No preferred triple of weights is imposed by the dual compatibility.

## Detecting the marked span

Evaluate a cocycle on the commutator h of Result.md. All classes have zero pure top there since their top characters are additive on Γ. Thus its first-bottom image is defined independently of top lifts. Coboundaries vanish because h acts trivially. In the compressed coefficient the image of P(x) is

    Σ_i w_i D_i(x) X_i³ Y,

where X_i are the three top directions modulo the bottom Y. The three cubic vectors span a primitive rank-three submodule: the AKS23 relation coefficients are (286,502,477) modulo 625, each a unit. Taking two tops as a basis, the remaining one is A X+B X′ with A,B units. Its cube has mixed coefficient 3A²B, a unit. Thus compression has an integral left inverse on these three columns. Without compression the columns are distinct monomials.

For unit weights, including the three relation coefficients themselves, this preserves all the elementary divisors of [Result.md](Result.md). The same holds for the stacked comparison

    (ι₀ z₀(x)−ι_* z_*(x), ι₁ z₁(x)−ι_* z_*(x))

in two copies of the common coefficient: the first pair recovers the two individual cubic coefficients by a left inverse and the second recovers the third. Here z_i denotes the indicated class at endpoint i. In particular the following quotient calculation is unchanged by this pair of differences.

Let ξₐ=g_b−g_c, so v=215ξₐ+96ξ. The alternating representative of the globally selected class is ξₐ+η by [Reference.md](Reference.md). Modulo the two marks it has the same projection as −96ξ/215. Its evaluation in the free quotient by the saturated marked image therefore has valuation exactly 9. Equivalently the image is nonzero modulo 5¹⁰ and zero modulo 5⁹ in that quotient. This last assertion concerns reduction of the evaluated integral lattice, without any claim of a lift of the rational input to a particular finite supported complex. It also explains why looking only at precision 5 or 25 cannot certify the three-column determinant in this quotient.

## Arbitrary weights

If all three weights are nonzero the rank remains three rationally. Let s_i=ord₅(w_i) in depth order 1,2,5. In the rational span of the three cubic vectors, normalize the annihilating functional of the two weighted marks to be primitive integral. The evaluation on ξₐ+η then has valuation

    11+Σ s_i − min(2+s₁+s₂, 6+s₁+s₃, 8+s₂+s₃).

Indeed the unweighted determinant on (η,v,ξₐ) has order 11. The three minors on (η,v) have orders 2,6,8 by the row table: on any pair the smaller-depth row supplies η and the larger-depth row supplies the leading ξ component of v. The other term has strictly larger order. Weighting multiplies the minors by the corresponding products. Primitive normalization removes their common order. This argument also permits negative s_i, with the evaluation then interpreted rationally.

With only two nonzero weights the same nonzero minor proves that the two marks fill the two-dimensional detected space rationally. Thus the three-input test is essential for separating a residual modulo both marks by this method. Two individual endpoint differences taken together retain enough information. A further projection or a change of the two marked conditions requires a fresh argument.
