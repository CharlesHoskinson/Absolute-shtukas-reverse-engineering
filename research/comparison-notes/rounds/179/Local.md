# The local Taylor cost is confined to resonant valuations

This is a refinement of the [rational jet determinant](../178/Determinant.md). We use its notation, full-column-rank proof, row changes, symmetric normalization and distinct-column estimate. All limits in symmetric degree k are taken with the arithmetic data fixed. The argument concerns ordinary divided Taylor coefficients in characteristic zero.

Write e=v_p(1−z)>0 at a finite close place. Call such a prime exceptional for the weights when
$$
 \operatorname{dist}(α e,\mathbf Z)<βe .
$$
Write J for −log|1−z| at a close real place and zero otherwise. Set
$$
 R=J+\sum_{p\ \mathrm{exceptional}}v_p(1-z)\log p .
$$
The condition is independent of the nonzero rational row λ. We claim
$$
 \log P-\sum_p m_p\log p\ \ge
 -\frac{α}{2β}\log d-\frac{α H}{d}-β R
 -O\left(d+\frac{dα^2}{β}\log(4/α)\right). \tag{1}
$$
The absolute error has the same scope as in round 178. Only the Taylor loss at nonexceptional close primes needs a new argument.

## Two directions suffice at a close prime

Work over a finite extension with valuation v(p)=1. Use the first row (1,…,1) and complete with coordinate covectors 2 through d. In that frame the second row is (λ₁,λ₂−λ₁,…,λ_d−λ₁). An integral unimodular change among the last d−1 coordinates concentrates the differences in one coordinate b of minimum valuation, possibly zero if all differences vanish. This change can be made over the original p-adic integers by first factoring out the minimum power of p. It preserves the first row and the entire first jet filtration.

After subtracting the first Taylor polynomials we stretch the first coordinate by s of valuation −αe. The second row in this stretched frame is (λ₁/s,b,0,…,0). Its minimum valuation is exactly m_p. The two finite valuations, when both occur, differ by at least dist(αe,ℤ), as both λ₁ and b are rational p-adic scalars of integral valuation. Normalize by the dominant component. The remaining unit-determinant-in-absolute-value change in these two coordinates can be taken to be
$$
 \begin{pmatrix}1&c\\0&1\end{pmatrix}
 \quad\text{or}\quad
 \begin{pmatrix}c&1\\1&0\end{pmatrix}.
$$
In either case v(c)≥βe at a nonexceptional prime, with v(0)=∞. These are choices of the local U of round 178 and incur no extra determinant factor.

Fix the exponents of the last d−2 coordinates. The degree in the first two is then some m≤k. Index second-point output components by the exponent i of the first coordinate. Index input components by j, the exponent of the first coordinate in the first case and of the second in the second case. The symmetric matrix entry has valuation at least βe |i−j| whenever nonzero. Indeed it contains c to the power i−j, with i≥j, times an integer binomial coefficient, using the indicated interchange for the second matrix. The bound also holds when c vanishes.

## Distinct tail rows in an exterior product

Let h_j=j or m−j be the original first exponent of input j. In the first-point adapted integral frame let A_{j,n} denote the entire row vector of Taylor coefficients at 1, across all original columns, for input j and order n. Its entries are integral, including for negative Laurent exponents. The retained first rows run through n below a_j=ceil(αh_j). After row subtraction, the z row at output i and order l<ceil(βi) is a sum over j and t≥0 of multiples of
$$
 A_{j,a_j+t},\qquad
 U^{(m)}_{ij}\,s^{h_j}\binom{a_j+t}{l}(z-1)^{a_j+t-l}
$$
where the second expression is the multiplier and a zero binomial means the term is omitted. Here the fixed last coordinates are suppressed. Its valuation is at least
$$
                   e(t-l+β|i-j|). \tag{2}
$$
This follows because a_j−αh_j≥0. The sums converge since |z−1|_p<1. We may truncate first and pass to the limit in every minor.

In a nonzero alternating term of any maximal minor, repeated pairs (j,t) in the same block are impossible. Let n_j be the number assigned to input j, and let c_i be the number of output rows used at i. Set b_i=ceil(βi), f(n)=n(n−1)/2. Since the assigned t are distinct nonnegative integers for fixed j,
$$
 \sum t\ge\sum_j f(n_j),\qquad
 \sum l\le\sum_i f(b_i).
$$
The affine supporting line of f at the integer b_j may be given slope βj on integer arguments, since b_j−1≤βj≤b_j. Hence
$$
 \sum_j f(n_j)-\sum_i f(b_i)
 \ge β\sum_j j(n_j-b_j)
 =β\sum_{\mathrm{assignments}}(j-i)-β\sum_i i(b_i-c_i).
$$
The first sum on the right is paid for by β|i−j| in (2). Over all blocks at most O(r) rows are missing from a maximal minor, with r the number of degree-k monomials. Thus the determinant has valuation ≥−O(eβkr). This is o(D_k) in absolute loss, since D_k=rk(k+d)/(d(d+1)). The argument allows arbitrary deletions of rows from either center. If all z rows are present there is no loss at all. This is an estimate after the prescribed row normalizations, before undoing their determinants.

## Summing the places

Compared with the last section of round 178, the nonclose distinct-column estimate and the row determinant terms are unchanged. In particular the positive column cost net of the distinct-column saving is
$$
 β(d+1)δH-β^2(d+1)H/d=αβ(d+1)H/d
$$
up to O(β²). The stretch determinant contributes −αβ H up to the previous bounded errors. The |z|^{-l} factors at nonclose places sum to a bounded cost per unit l since |z|_p=1 at every finite close prime and |log |z||≤log 2 at close infinity. The remaining Taylor loss is at most β² R after division by D_k. Undoing the row changes, taking the limit and dividing by β proves (1). No uniform rate in k over varying arithmetic inputs is needed.
