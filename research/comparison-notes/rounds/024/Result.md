# A basis from transported Tate moments and a persistent bottom loss

This basis argument is a variant of [Brox A164](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/research/kummer-frobenius/A32/odd-primes.md). The noncollision order formula there has priority. We use the bottom loss even when the doubled residue collides. See [overlap and refinement](Prior.md).

## Setting and statement

Let k≥4 be even and p>k+2 a good normalization prime as in [CB39](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md). Assume [AP34](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md), the actual rational moment formulas of [AP65](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md) with AP63/67, and the integral determinant and powering comparison of [CB25](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/15-cyclotomic-boundary-integral-lattices.md). Work at a matching Tate place with t of depth d≥1, q=t². Use L for the integral-image lattice in the zero-top-valuation rational cohomology of Sym^k H_q(1). Our orders concern this actual lattice. The original f=1 basis is z. The unmodified local mixed order of z is t_p in [CB98](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/91-compact-support-and-jet-determinants.md).

* If p does not divide d, transporting the moving differences from depths 1 through k and adjoining the pure bottom generator gives a basis of L.
* Suppose d≥k+1 and d modulo p avoids 0,1,…,k. In particular this holds for p>d. Then the mixed order is **at least one**, even if the cyclotomic bottom vanishes. The pure marked order equals the mixed order. This extends the depth k+1 test of CB39 to simultaneous tests for multiple weights.
* If also 2d modulo p avoids 1,…,k (for instance p>2d), the exact inverse order formula of AP66.4 holds in this generally nondiagonal basis, with the critical digit measured in the new basis. See [Minors](Minors.md).

These statements are deductions from the listed reconstruction inputs. In particular they use the rational specialization theorem for positive multiplicative moments at auxiliary Tate parameters. No integral comparison of a relative Hodge realization is assumed.

## Basis

Take t₀ of depth one with t/t₀^d a Teichmüller unit. It exists since raising principal units to d is invertible when p∤d. Set t_i=t₀^i for 1≤i≤k. The ratio of t² and (t₀²)^d has canonical compatible p-power roots in the prime-to-p roots of unity. It makes no change to the Kummer shear or to the adapted period frame. Apply CB25's powering map from H_(t₀²) to H_(t_i²) with multiplier i, invert this integral isomorphism, and follow with the powering map of multiplier d into H_q. On the Hodge rows the resulting multiplier is (d/i)^j in grade j, for 0≤j≤k. This argument uses two integer powers. It requires no choice of a fractional Tate isogeny.

For the auxiliary moving vector at t_i one may simply take the local signed series AP34.1 multiplied by α from CB39. Its terms are integral ordinary symmetric moments with integral maps, its scalar −α/(2k!) is integral, and the finite tail bound of AP34 implies convergence. Its top valuation is zero by the norm identity. AP63 on each positive moment followed by the odd parity sum gives AP65.1. Thus the auxiliary data need no global family with integral labels at all the smaller depths. See [transport details](Transport.md).

Write Γ_j=(−2)^j(k)_j with falling factorial, U=2^k α/k!, and V(x)=(U Γ_j x^j)_{0≤j≤k}. All diagonal factors are p-units. Denote the transported vectors by M_i. In the adapted frame,

    M_i = t_i (V(d/i)+O(p)),        X = t (V(1)+O(p)),

where X is the actual isolated moving difference in the target, oriented as in AP65. The errors are coordinate-wise. For positive depth e and series index n≥2 the excess (n−1)e−(k+1)ord_p(n) is at least one since n−1≥(p−1)ord_p(n) and p>k+2. This justifies the leading terms without applying an integral assertion to an arbitrary rational coordinate change.

Let E be the last coordinate vector in the adapted frame. The actual pure bottom generator is p^(k+1) E up to a unit by CB25. The columns

    M₁,…,M_k, p^(k+1) E

are in L. Their determinant has order 1+…+k+(k+1) by the Vandermonde determinant on the first k rows, since d/i are pairwise distinct units modulo p. CB25 gives exactly this order for L by the saturated Tate filtration. Equality of lattices follows from containment and equality of determinant orders. This basis depends on the unit part of the parameter. No diagonal lattice in the adapted frame is asserted.

## The persistent loss

For y_i=d/i in the residue field let P(x)=∏_{i=1}^k(x−y_i), and L_i(x)=∏_{j≠i}(x−y_j)/(y_i−y_j). Ordinary interpolation of monomials through degree k gives

    V(x)=Σ_i L_i(x)V(y_i)+U Γ_k P(x) E.

Indeed for degrees below k the interpolation is exact, and the missing monic degree k term is P. The normalized columns M_i/t_i and E form a unit determinant matrix over the coordinate ring ℤ_p. Inverting that matrix modulo p therefore computes precisely the leading coefficients of X/t before restoring column denominators.

If d modulo p avoids 0 through k then P(1) and every L_i(1) are nonzero. In the actual L basis the first k coordinate orders of X are d−i and the last is s=d−k−1. Thus X/p^s is primitive with reduction supported entirely on the bottom generator. In particular its image modulo the saturated bottom has order exactly one. This conclusion uses the full basis even when the original X reduces to zero.

The analytic part of the even direction Z has coordinate orders ≥2d in the adapted frame, hence ≥2d−k−1 in L by the same unit determinant matrix. Its remaining constant is integral on the bottom by the good-prime hypotheses. For H=X−rZ with ord_p r=d the vector H/p^s is integral primitive with the same reduction as X/p^s. Therefore Z reduces into its span. In the free quotient by the rational H-line this gives order b≥1. Finiteness follows from the nonzero minor AP65.3. In the [AP70](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/43-mixed-coefficient-quotient.md) mixed realization the other mark η is integral and its projected valuation d is a unit. Projection along η identifies the image lattice with the same quotient of L. The f-value on Z is a unit, so t_p=b. Only the unit valuation and the cited integral classes are used in this last step.

The argument works separately for every eligible k at the same t. In particular p>d and d above every chosen k force simultaneous loss on all those lines. This says nothing yet about a growing band for which d may be below many weights.
