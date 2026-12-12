# Audit of the three endpoint tests

**Verdict.** Result.md gives the stated Smith exponents and saturation valuations on the fixed indexed span. The globally selected cyclic direction ξₐ has residual valuation **9**; the moving-pair direction ξ=ξ_c has valuation **10**. Adding the sum mark η to ξₐ leaves its residual unchanged. These are statements about this three-row test at the place 5.

## Indices and reference

I compared [RA157](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/54-formal-boundary-residual-and-secondary-stencil.md), [AP19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/09-eisenstein-arithmetic-lattice.md), [AP35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/18-all-cusp-exterior.md) and [AP42](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/23-higher-boundary-detector.md). The global labels a,b,c mean the points at 1,0,λ. After the 1/λ change these are at x,0,1. The isolated index is c throughout the fixed family; the selected smaller integer is a=96. The depth order (1,2,5) is the deformation order (*,1,0), distinct from the cyclic order of the global labels. With the small positive branch x=16t+O(t²), the local positions of a,b,c are −t,+t,−1 by the Tate abscissa argument in [Reference.md](Reference.md). The valuations do not require that sign choice.

For the ordered commutator in the note, expanding z(στ)−z(τσ) gives 4 times the alternating product of χ_q and z₀ on σ,τ in the first-bottom coordinate. The commutator has trivial action, and its top cocycle coordinate is zero. The determinant of (2d,2 log₅(t)/log₅(6)) and (ρd,L/log₅(6)) yields exactly 8d(L−ρ log₅(t))/log₅(6) after the factor 4. The two Kummer characters surject on Z₅²: any rational fifth-power relation over the cyclotomic union would occur at a finite abelian cyclotomic level, impossible for a nontrivial degree-five radical, and valuation and principal-unit depth separate 5 and 6 over Q₅. Compactness then lifts surjectivity modulo five. The commutator belongs to J since the frame radicals give an abelian extension of that union.

The subtraction in Z removes the top logarithm of ρ times the AP42 augmentation reference R. It does not remove η, for which Z(η)=−252H₂ is nonzero. The separate exterior subtraction for the globally selected direction is ξₐ−ρ(ξₐ)η=ξₐ+η. It changes the test column but does not change its class modulo either the marked submodule or its saturation. The pure cyclotomic bottom has no first-bottom contribution. This test needs neither nonvanishing of AP42's constant nor the conditional higher filtered comparison.

## Determinants

With b₄=−4/189, r₄=−31/32 the difference and sum factors are −24 and 252/5. Write F,H₂,H₄′ as in the note and take the positive branch signs just fixed. The moving sum is (H₂−16H₄′)/3 and twice the isolated term is 32(−H₂+H₄′)/3. Thus the columns in the order ξ,η,κ are 16F, −252H₂, 264H₂−384H₄′ before the shared row multiplier. In particular the corresponding column matrix is triangular with unit diagonal at five.

After transforming to series columns, entry valuations in increasing depth are (0,1,3), (1,3,7) and (5,10,20). The six permutation costs in lexicographic order are 23,17,22,13,14,11. The unique least one is 11. The two-by-two minimum is 2 from the off-diagonal product in the first two rows and columns. The valuation-zero entry, this minor and the determinant give (0,2,9). For the marks v=−23ξ/2−215κ/2 and η, the same minor has valuation 2, since replacing ξ by the κ term incurs a factor 5 and the κ column has order at least that of η in each row. The least entry remains a unit. Appending ξ gives determinant valuation 12 and Smith exponents (0,2,10).

## Selected residual and leading units

Directly in RA157's lattice,

    ξₐ = g_b−g_c = −(ξ+κ)/2 = (v−96ξ)/215.

Thus modulo the rational marked plane ξₐ is 96 times ξ/(−215). Inserting ξₐ instead of ξ gives determinant valuation 11 and Smith exponents (0,2,9). With the primitive annihilating row w=(D(η)×D(v))/25 one has

    w·D(ξₐ+η) = w·D(ξₐ) = 96 w·D(ξ/(−215)).

Both sides have valuation 9. The representative ξ/(−215) is rational and need not be an integral vector before taking this functional. By contrast ξₐ is integral in the indexed lattice. Saturating refers to the marked image in the three-row target; it does not compute the integral lattice of a global mapping complex.

For a more explicit check, fix the commutator, basis and row order of Result.md, and the positive branch above. All three t_i/5^d reduce to 3 by AP171, and log₅(6)/5 reduces to 1. The leading residues after division by each entry's exact power of five are

| Depth | D(ξ) | D(η) | D(κ) | D(v) | D(ξₐ) | D(ξₐ+η) |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 4 | 1 | 3 | 4 | 3 | 3 |
| 2 | 3 | 2 | 1 | 3 | 1 | 1 |
| 5 | 4 | 1 | 3 | 4 | 3 | 3 |

Here Z(ξₐ)=−8F−132H₂+192H₄′ and Z(ξₐ+η)=−8F−384H₂+192H₄′. The cross product before division by 25 has entry valuations (8,6,2) and corresponding leading residues (3,1,3). The normalized determinants det(η,v,ξ)/5¹² and det(η,v,ξₐ)/5¹¹ reduce respectively to 1 and 3. These residues depend on the fixed conventions. In computing the determinant one must retain the H₄′ term of κ, because the H₂ part is proportional to η. The unique minimum on the series columns proves higher terms cannot change the displayed leading determinant residues.

I checked all eight moving-sign patterns by capped rational arithmetic on the leading series monomials, retaining that H₄′ term. The determinant valuations and cross-product orders are unchanged. Independent sign conventions on local frames affect the units. This calculation says nothing about a test that uses unrelated marking coefficients on the three rows or collapses them by a noninvertible operation.
