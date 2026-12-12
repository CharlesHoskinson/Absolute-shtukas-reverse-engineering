# A sharp integer certificate on difference sets

**Local deduction for BN-01.** Work with [IR13](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/627ab77e26052ad9cffe69cea4306f14442a5201/research/independent/14-cyclic-tensor-criterion.md) and a common-residue mask J whose adjusted exponent ranges are strictly below 1/2. Suppose J contains i+D−D for a set D of d distinct residues, 2≤d≤q. A subgroup is unnecessary. Let

    M_{ab}=ρ_{i+a−b},     a,b in D.

Use ordinary integer sums when the mask lies in an interval of diameter less than N/2. More generally insert the sign of the integral power of z required to reduce i+a−b to the chosen label, as specified below. If det M is nonzero, then

    Q^(d−1) divides det M,       dG ≤ log Q + (d/2) log d.

If some prime ℓ has strictly smaller valuation on ρ_i than on all other corrections in this grid, the determinant is nonzero. This suffices even if ℓ divides the numerator or denominator of z. No condition on the adjusted valuations of individual labels is needed.

## Proof and effective test

Choose integer representatives for i and the elements of D. In row a and column b put j=i+a−b mod N and n=(i+a−b−j)/N. The signed correction is ρ_j sign(z)^n. For the rational matrix with entries w_j z^n, the entries are all u modulo Q. Subtracting the first row from all others gives divisibility of its determinant by Q^(d−1) in the localization. Every permutation term has sum class di. A transposition changes only two indices and preserves their sum modulo N. By [the width argument](Width.md), the adjusted exponents therefore have constant totals across all permutations. Factoring out this rational Q-unit gives exactly the signed correction determinant. On a short interval every transposition even preserves the ordinary index sum, so the sign can be dropped from the determinant up to one common sign.

The permutation tensor is integral, has diagonal coefficient one and norm d!. Each two-slot marginal cancels by interchanging the two remaining columns. The identity permutation has unique minimum valuation under the stated gap. Alternatively test the correction determinant directly over the integers. Hadamard bounds its absolute value by d^(d/2) Q^d exp(−dG), proving the inequality. When this upper bound is below Q^(d−1), every such matrix is singular. This rank test bypasses the denominator issue of IR13.3 for these masks.

The same reasoning works for any rectangular grid of labels i+a−b in J. If dG exceeds the right side then all d-rowed minors vanish, so the signed correction matrix has rank below d over the rationals. In particular on an arithmetic progression this tests ordinary Hankel matrices by reversing the columns.

## A positive example with z negative

Put Q=317, d=4, A=9·158·317³ and (a,b,c)=(1,2^A,2^A+1). Take z=−2^A by interchanging a,b in the ratio. The common divisor Q⁴ of c is checked by modular powering. Use j=217+72l for −3≤l≤3 and take the corrections in increasing order

    105, 99, 39, 73, 96, 9, 90.

The labels ρ_j 2^j have a common unit residue. With D={0,72,144,216} this is a centered difference grid. Only 73 is a unit at three. The determinant is exactly −317³. The original N=A is permitted by the direct proof in Width. To enforce even IR13's coprimality convention take N=A+1, f_j=j and e=A. Then W₂=432/(A+1). The example uses actual integer labels, with all indices ≤ A^(1/4). It does not assert that IR10 selects this particular Q, box or gain.

## Sharpness for every size

Fix d≥2. For B=2^t put Q=B^d−1 and A=td Q^(d−1). Take z=2^A, corresponding to the leg 2^A−1 of 1+(2^A−1)=2^A as in [IR11](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/da1f4f3df31e7138889420a9275254068ce4ea9e/research/independent/12-one-leg-height-bound.md). Then z=(1+Q)^(Q^(d−1)) is one modulo Q^d by iterated binomial expansion. Take D={0,t,…,(d−1)t}, i=dt and j=i+lt for |l|<d. Use f_j=j and ρ_j=B^((−l) mod d). All corrected labels are one modulo Q. One may take N=A+1 for sufficiently large t.

With row and column numbers starting at zero, M has entries B^((b−a) mod d). Its determinant has absolute value Q^(d−1). Indeed for the cyclic shift P with entries P_{a,a+1}=1 it is Σ_{l=0}^{d−1} B^l P^l. Multiplication by I−BP gives (1−B^d)I and det(I−BP)=1−B^d. The diagonal alone is odd. At the largest admissible gain G=log Q−(d−1)log B, one has

    dG − log Q = (d−1)log(1−B^(−d)) → 0.

Thus even with a unit diagonal certificate the coefficient one on log Q cannot be decreased uniformly for fixed d by adding an error depending only on d.

## Why an abundant mask alone is insufficient

Take instead Q=2^t+1, z=−2^A, A=t Q^(q−1), q≥2. Since Q is odd, binomial expansion gives z≡1 mod Q^q. Among indices from 1 through Y=⌊A^(1/4)⌋ take all multiples of 2t. Their corrections can all equal one and 2^j≡1 mod Q. They lie in one exact rounding box for the single exponent A. Their number is at least √Y for large t at fixed q. Take N=A+1 if desired. For fixed k≤q, eventually kY<N, so every cyclic class has a single ordinary sum. All products in that class are identical. Every tensor with vanishing marginals therefore has zero contraction, regardless of norm. This remains true on every submask. The example is a subcollection of a collision class. It does not preclude choosing a different class or exploiting additional hypotheses of IR10's contradiction sequence.

## An entire collision class with no useful contraction

For the last family take q=10 and t odd and large. Now (log Y)/4 ≥ (log Q)/2, so take the IR10 gain cap for this choice of modulus and index range. All indices in the residue-one class with positive corrections ≤√Q satisfy

    ρ_j=2^h,    0≤h≤(t−1)/2,    h+j≡0 mod 2t.

Indeed 2^t≡−1 modulo Q, so every inverse power is represented by ±2^h with 0≤h<t. The negative representatives have least positive residue at least Q−2^(t−1)>√Q. The positive powers are distinct and the given bound on h follows. In an r-slot marginal for 2≤r≤4 the ordinary index sum is fixed. The sums of the h values are therefore congruent modulo 2t and vary by at most 4(t−1)/2<2t. They agree exactly. The edge argument of Width forces all contractions to vanish on this entire class for each such r, even when several distinct correction integers occur. This tests the collision mechanism with the specified modulus. It makes no assertion that this example realizes IR10's particular selected-support parameters.

The cutoff four is exact for this example. For odd t≥11 take five exponents h=((t−1)/2,(t−1)/2,(t−1)/2,(t−1)/2,2), summing to 2t. Use j=2t−h in the corresponding slots and add 2t to the first index. Compare with five copies of j=2t. Both words sum to 10t. Their signed difference gives a valid k=r=5 tensor of norm two. Its correction contraction is 2^(2t)−1, nonzero. Its norm and marginal order do not give the desired height contradiction.
