# Counting root fields by small determinants

**Local deduction pending review.** Use the family of [Result](Result.md). The same argument applies after [SC5.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/409426df1e18bc82e5c3b443a6e98e53b6447a2c/research/independent/second-construction/permutations.md) on the full interval. It requires only a rational monic family of total degree ≤2r, roots bounded by C_r X² for |x|≤3X, and integral root values at the tested integers.

Let P be an absolutely irreducible monic factor of Y-degree s≥2. Fix a number field K of degree ≤r. Count arguments at which some root of P lies in K, selecting one such y per argument. On a disk free of squarefree discriminant zeros, partition the selected pairs by the tuple of analytic branches giving σy for every embedding σ of K. There are at most r^r tuples since the ambient family is rational. Conjugates need not stay on P. The identity values do, which suffices for the intersection bound.

## Local determinant

Use a disk of radius R≤X centered at a real point u in [0,X]. Take a group in |x−u|≤W≤R/2 within one tuple. For k≥1 set N=s(k+1). Use the N columns

    x^i y^j,    0≤i≤k,   0≤j<s.

For any N rows the determinant Δ is an algebraic integer. Inside each embedding we may replace x by x−u in the columns without changing the determinant, by triangular column operations. Every column is now an analytic function on the disk, bounded by R^i(C_r X²)^j. Expanding at the center in the variable (x−u)/R, the coefficients have these same bounds by Cauchy. In the multilinear determinant expansion any repeated Taylor index gives zero. Sorting distinct indices costs at most N! choices of permutation. Summation over increasing indices costs at most (W/R)^(N(N−1)/2) times (1−W/R)^(−N), since the l-th index starting at zero is at least l. Bounding each monomial determinant by N! times the power of W/R gives

    |σΔ| ≤ (N!)² 2^N R^(Nk/2) (C_r X²)^(N(s−1)/2) (W/R)^(N(N−1)/2).      (1)

If the bound is less than one, the norm forces Δ=0. All N-row minors then vanish. A nonzero polynomial of total degree ≤k+s−1 and Y-degree <s vanishes on the tuple's selected pairs. It cannot contain P. Bézout gives ≤2r(k+s−1) distinct arguments. If fewer than N points were available the same O_r(k+1) estimate is immediate.

On the separated sample disk R=X/(4(J+1)), W=X^(1/8), k=2, the exponent of X in (1) divided by N/2 is

    2 + 2(s−1) − (7/8)(3s−1) ≤ −3/8.

This yields the uniform bounded count used in the sparse theorem.

## A full interval estimate

For a full interval there are O_r(X^(1/s) log X) arguments per field, uniformly in the coefficients and the field. To prove this choose k=ceil(log X), R≥1, W=exp(−10r) R^(1−1/s). In the logarithm of (1) divided by N/2 the terms involving log R combine to (1/s−1) log R≤0. The remaining upper bound is

    4 log N + 2 log 2 + (s−1)(log C_r+2 log X) − 10r(N−1),

negative for all sufficiently large X. The O_r(log X) bound per window follows.

Include 0 and X in the set of discriminant zeros for the purpose of measuring distance only. Arguments within distance two of this finite set cost O_r(1). For each dyadic R≥1 cover the real arguments at distance in [2R,4R) from the set by intervals centered at such arguments with radius W. Their union lies within O_r(1) real intervals of total length O_r(R), obtained by taking the real projections of disks about each marked point. A maximal W-separated choice uses O_r(1+R/W) centers. Every disk of radius R at these centers is available. Summing O_r(R^(1/s)) centers over dyadic scales costs O_r(X^(1/s)). This proves the count. The exponent cannot be reduced uniformly, since Y^s−x has an integral root at each s-th power. The logarithmic loss may be unnecessary.

Thus covering all roots at a fixed positive fraction of the full interval requires Ω_r(X^(1−1/s)/log X) different generated fields for this component. The positive fraction is fixed in the implied constant. In particular the bound remains a power saving as H approaches quadratic size. This conclusion concerns components with s≥2. A quadratic polynomial branch in x requires the separate radius test.

## Paying for a larger common field

A field of degree b has at most 4 b^(log₂ a) subfields of degree a≤b. Here is an elementary count. Pass to its normal closure with Galois group G and write H for the subgroup fixing the given field. Count subgroups J containing H with index a in G. Put n=[J:H]=b/a and l=floor(log₂ n). Choose l independent uniform elements of G. The event that all are in J has probability a^(−l). Conditional on this, require each new element to enlarge the subgroup generated so far with H unless it is already J.

After l successful enlargements the subgroup is J since its relative size is at least 2^l and a proper subgroup has relative size ≤n/2. Before step i+1, after i successes, the probability of failure when still proper is at most 1/2 and, for the **remaining** steps, the index in J falls by a factor at least two at each successful enlargement. Along any successful path the product of the success probabilities is therefore at least ∏_{j≥1}(1−2^(−j))≥1/4. To see this rigorously, generate a path by choosing uniformly outside the current subgroup until it equals J, then uniformly inside J. Its likelihood under ordinary independent draws in J is the product of these success probabilities times its probability in this modified experiment. The final proper index is at least two and earlier proper indices at least double successively. The infinite product bound follows by keeping the first factor and using 1−∑_{j≥2}2^(−j) for the rest.

The events of generating different J are disjoint. Hence there are at most 4a^l≤4 b^(log₂ a) such subgroups. This includes n=1 with an empty tuple. Summing over a≤r bounds the number of possible generated fields inside a degree-b field by 4r b^(log₂ r). Apply this to each field of a cover. For rank two the cost is linear in b.
