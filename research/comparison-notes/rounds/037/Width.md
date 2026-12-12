# Removing narrow coordinates from IR13

**Local deduction.** Use the hypotheses of [IR13.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/627ab77e26052ad9cffe69cea4306f14442a5201/research/independent/14-cyclic-tensor-criterion.md). Write W_p for the range of δ at p on J. Replace E throughout IR13.1 and IR13.2 by

    E_r = Σ_{p : r W_p ≥ 1} W_p log p.

No loss depending on the number of primes or the number of components is required. In particular all the width cost disappears if every W_p < 1/r, even if k W_p is large. The same statement works for slot-dependent labels when every r-slot sum of ranges is below one on the coordinates discarded.

## Integral decomposition

Join two supported words when they agree outside some r slots. Every nonempty marginal fiber on the support belongs to a single connected component. Restriction of C to any component preserves every zero marginal, its cyclic class and its coefficient bound. Along one edge the difference of the sums of δ at p is an integer, since the change in the sum of indices is a multiple of N. Its absolute value is at most r W_p. It therefore vanishes at every discarded prime. This proves constancy on each component of the entire normalized exponent at such a prime.

If the contraction is nonzero, some component has nonzero contraction. Apply the divisibility expansion to this component alone. Removing the minimum exponent on the component at each prime now costs at most k E_r in the log upper bound. The removed factor is a Q-unit. Thus

    k(G−E_r) ≤ (r−1) log Q + log ||C||₁.

Fixing fewer than k−r+1 slots only reduces each range. The same estimate applies to every restriction, so the derivative and reverse-polynomial argument of IR13.2 is unchanged. For a negative z there can be a residual sign after factoring. If the indices lie in an interval of diameter less than N/r, the ordinary sum of indices itself is constant on each component. Then the sign is constant too.

## A cost for valuation separation

Suppose the designated word is i repeated k times, C there is nonzero, and i is the unique valuation minimum with gap γ at a discarded prime p. Use δ=0 for a prime outside the support of z. Some distinct completion of the marginal through the diagonal must occur. Its summed δ equals that on the diagonal. If d slots have changed, the product of the d new correction integers is divisible by

    p^(d v_p(ρ_i) + ceil(dγ)).

In particular constant correction valuation on J makes this impossible. More strongly, inside the entire component every term differing in d positions obeys that same bound. Since one changed slot cannot preserve the cyclic class, d≥2 for any other word. This last improvement makes p², rather than p, available for an integral unit gap. An extremum in the rounded exponents alone is insufficient.

## Specialization to the IR10 rounding box

Take N=A, q=d and the actual collision indices of [IR10](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/aa2f23d460efc4042f96de77baa8744197d6f342/research/independent/11-localized-height-bound.md), subject initially to the coprimality convention discussed below. The selected errors have range at most 1/m. At omitted primes the range is at most YL/(A log 2) ≤ 1/(8m log 2). Also Y≤A^(1/4). Thus for 2≤r<m and rY<A, E_r=0 and every component contraction is a fixed nonzero rational multiple of the contraction on the positive integers ρ alone. The constants need not be the same on different components. There is no inference that arbitrary components yield nonzero contractions.

For fixed r one can repartition each selected coordinate into r+1 equal intervals instead of m intervals, keeping the omitted coordinates as above. The box count costs at most s log(r+1). With M=⌊Q₀ exp(−G)⌋≥1 the largest residue and box class has at least YM/(Q₀(r+1)^s) indices. The gcd normalization of IR10 preserves the gain. This replaces the s log log U box cost for the tensor method only. It does not replace the width estimate in the independent interpolation determinant of IR10.

The proof of IR13.1 does not need gcd(N,Q)=1. The only division by N in a power of z is of an integer multiple of N. Both divisibility and the exponent computation thus still hold for N=A even if A has a prime factor in common with Q. In this short-interval specialization one can dispense with the cyclic modulus altogether by using ordinary equal sums, in which case the argument requires only the common residue modulo Q.

## A second obstruction at the gain cap

Suppose all coordinates are discarded, the ordinary sums are fixed on components and the corrections are positive integers bounded by M. On a single marginal fiber the products of the r variable corrections are congruent modulo Q. Indeed the r original labels multiply to u^r modulo Q and the unchanged prime monomial is invertible there. If M^r≤Q these products are identical as integers in [1,Q]. Multiplying by the unchanged corrections outside the fiber and following edges gives constant corrected product on every component. Its coefficient sum is zero by any one marginal, hence **every contraction is zero**. With signed corrections the same proof works if 2M^r<Q.

In particular at the IR10 gain cap G=(log Q₀)/2 this kills r=2 on the entire positive collision class, including after gcd normalization. For g dividing Q₀ the new M is at most √Q₀/g, whose square is at most Q₀/g. More generally a nonzero contraction with positive corrections needs r(log Q−G)>log Q in this narrow regime. Together with the improved IR13.1 this leaves the necessary window

    (r−1) log Q / k < G < (1−1/r) log Q

when seeking a contradiction even before the tensor norm cost. The left inequality is the desired size budget, not a consequence of nonvanishing. A contradiction argument could instead prove that a nonzero tensor must exist at the cap by independent arithmetic means. Point counts alone cannot do so.
