# When packet leakage forces matches

[IR77-U](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md) bounds packet leakage using partial permutations. A converse holds for rows whose unmatched inputs lie on a low-degree hypersurface avoiding the target. For dense rows there is a different constraint on **linear combinations of transports for distinct labels**. Both conclusions use the actual packet model and are conditional on its stated coordinate properties.

## A separator in the jet space

Use the [normal form and packet coordinates of W, §6](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L2367-L2509) as in IR77-U §3. At a split certificate prime p put P=p^(s−1), A=⌊a₀qP⌋ and L=4s²qP. Write V for the dual of the normal-form polynomials through Carnot degree L. The packet at g consists of the increment coefficient functionals through small weight A and their span. Its section F_g from the b-dimensional coordinate space is an isomorphism onto it under the common projection. The base is the matrix of zeroth Witt slots. Normalization preserves the base since the subgroup removed has zero base in every off-diagonal entry.

Suppose a polynomial H on base entries has Carnot degree h, giving step w weight w. Assume

    h(A+1) + sA ≤ L.                                             (1)

Then the packet at a base where H is nonzero meets the sum of **any number** of packets with bases on H=0 only at zero.

Indeed test on H^(A+1) times each small-weight monomial through A. These tests fit by (1). At any zero of H the expansion of H in the increment variables has no constant term. Each variable has small weight at least one, so every test kills the entire packet there. At a nonzero point, multiplication by the expanded power of H is a unit in the increment ring modulo monomials of weight >A. The original small-weight monomials give a basis in that quotient by the packet-coordinate isomorphism. Thus the multiplied tests still detect every vector of the selected packet.

In particular r packets with distinct bases form a direct sum if (1) holds for h=s(r−1). For each selected base take a product over the other bases of a distinguishing entry minus its value at that other base. This works at least for r≤4s since A≤qP/4 and A+1≤qP/2 for qP≥4.

## A converse for individual rows

For an invertible D by D scalar matrix R and input and output sections F⁻ and F⁺ in direct sum, set

    Δ = (R ⊗ I_V) F⁻ − F⁺ (R ⊗ I_b),      δ = rank Δ / (Db).

Call an input matched in a row if its base equals that row's output base. Suppose equality of bases here implies identical packet sections. This holds for fixed number-field masks at all sufficiently large split primes. Indeed unequal matrices differ in some nonzero entry of their difference, which stays nonzero away from the finitely many primes dividing its numerator or denominator. Equal evaluated matrices give the same Witt coordinates at the chosen place.

Select rows in which the unmatched inputs with nonzero coefficients lie on H=0 for some H satisfying (1) and nonvanishing at the row's target. H may depend on the row. In particular this covers rows with at most 4s−1 distinct unmatched bases. Form B from R by retaining only mismatched entries of selected rows and zeroing everything else. Then

    rank B ≤ δD.                                                  (2)

For v in ker Δ, cancel the matched terms in each selected row. The sum of unmatched packet vectors equals the output section applied to the corresponding row of (B ⊗ I_b)v. The separator makes this sum zero, and injectivity gives (B ⊗ I_b)v=0. Rank-nullity proves (2). For a stack of transports sharing the input, the same kernel inclusion gives the stacked B bound with the normalized stacked discrepancy rank.

If t rows were left out, zero those rows of R−B. The remaining matrix has rank at least D−δD−t. A nonsingular minor supplies a partial permutation of at least that size using equal bases. Thus the minimum missed fraction for **evaluated** matching is at most δ+t/D. To infer formal matching one needs a separate injectivity statement, such as [the first-profile test](../131/Evaluation.md). This argument does not supply conditional matchings on intermediate lists from a composite endpoint matrix.

In particular, for disjoint input and output bases at least (1−δ)D rows must each use at least 4s distinct input bases. Apply the same argument to the inverse for the reverse direction.

### A distribution test without a row restriction

For a single H satisfying (1), take the submatrix of R with input columns on H=0 and output rows off H=0. Its rank is at most δD. Indeed restrict the input to those columns. The same separation argument on the selected rows applies without any assumption on the other columns. If there are m input and n output indices on the hypersurface, the submatrix has rank at least m−n by invertibility. Applying the argument also to the inverse gives

    |m−n| ≤ δD.

The inverse has the same leakage since its discrepancy is the negative of Δ multiplied on the two sides by the corresponding invertible tensor maps. Thus dense low-leakage transport preserves the mass of every low-degree zero set to within δ. This includes individual base values by taking a generic linear form through one base avoiding the other finitely many bases over a sufficiently large field. It does not bound total variation independently of support size.

## Dense matrices with a common input

Fix one channel j in (U7). Take r labels whose central translations yᵢⱼ are pairwise distinct in the field, with (1) for h=s(r−1). Write Rᵢ for the corresponding matrices. At sufficiently large split primes the output packets for those labels are in direct sum **at each fixed row**. Indeed the output symbol is common and its central base entry changes by the translation. Let K be the common kernel of the discrepancies for these labels. For any scalars cᵢ, not all zero, put S=∑ cᵢ Rᵢ. Then

    r b rank S ≥ dim K,
    rank S ≥ (1 − exp(−λB₀) − r exp(−κB₀)) D / r.                 (3)

Here B₀ is the scale called B in (U1). The common error in (U7) is charged once. The second inequality uses the intersection of its common kernel with the kernels of the r individual errors. One can discard zero coefficients before applying the result.

To prove the first inequality choose a row basis J of S. On K record the b coordinates of (Rᵢ ⊗ I_b)v at rows J for every label i. If all recorded coordinates vanish, then

    (S ⊗ I_V) F⁻ v = ∑ cᵢ F⁺ᵢ (Rᵢ ⊗ I_b)v

vanishes at the basis rows, hence everywhere by the row relations of S. Directness at each row makes every term on the right zero. One nonzero cᵢ suffices to recover v=0 by injectivity and invertibility. This proves the dimension bound without a factor dim V. It also works for row-dependent coefficients if one fixed label has nonzero coefficient at every row.

The rank conclusions lift to the number field for field-valued combinations by reduction outside finitely many primes. For two distinct translations this constrains the rank of Rᵢ−Rₖ even though a simulation congruence can make the same difference zero modulo a prime power. Equal translations at a channel are excluded.

The factor r can occur in the abstract direct-sum argument. Over the prime field of order r take D=r, one input and one unshifted output for each field element, with the same section for the same element. For translation i take the permutation reading input j+i at row j. Leakage is zero. The sum over all i is the all-ones matrix of rank one. Ordinary univariate jets of order one tested through degree 2r−1 give the needed direct sum by interpolation. This finite example makes no sharpness claim in the large-prime regime with fixed labels.

## Why an unrestricted matching converse fails

Use the elementary line in [IR77-U §3, (U9)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md). With m nodes take the shift t=m. Input nodes 0,…,m−1 and output nodes m,…,2m−1, each repeated ν times on the same simple root, have disjoint bases for p>2m. The missed fraction is one. With σ tending to zero and q sufficiently large for each σ, (U9) gives leakage O(σ) for the Hermite translation matrix. Thus small leakage alone cannot force even a single matched base. This example concerns an elementary block, without the simultaneous simulation or global height requirements of the full lemma.

[Lean](../../formal/PacketPivot.lean) verifies the two dimension implications given detection and kernel inclusion. The [finite checks](check.py) illustrate the rank arguments in a univariate jet model. The packet arguments above are written deductions awaiting independent review.
