# An interval and arbitrary distant points

**Local deduction pending review.** Consider an arbitrary subset of {0,…,X} containing {0,…,M}, M→∞. Impose full [SC4 divisibility](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/409426df1e18bc82e5c3b443a6e98e53b6447a2c/research/independent/second-construction/rigidity.md) on pairs in the domain. The number of remaining points is unrestricted, even one. Suppose that

    |F(i)−F(j)| ≤ K |i−j|,      1≤K=o(M).

If limsup log X / √M < 1, then eventually F is affine on its whole domain. Conversely for any fixed c>2 and X=floor(exp(c√M)), a domain consisting of the interval and one point in [X/2,X] admits a nonaffine example with K=1. Thus the scale of the required interval is (log X)² in this setting. The constants leave a gap. A translated interval and translated ambient range obey the same argument, with X bounding the span.

## Transmission

Subtract F(0). On the initial interval the size is at most KM=o(M²). The interval theorem in [SC4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/409426df1e18bc82e5c3b443a6e98e53b6447a2c/research/independent/second-construction/rigidity.md) gives F(i)=a i with integer a and |a|≤K. At an additional point n the allowed discrepancies from this affine function are precisely the multiples of

    J(n,M)=lcm_{0≤i≤M} ((n−i)/rad(n−i))

if one considers the pairs with the interval alone and ignores size. Indeed the affine differences satisfy divisibility, so the condition on the discrepancy is simultaneous divisibility by those integers. Every prime with p²≤M+1 divides J because a complete residue system occurs among the differences. By the prime number theorem log J≥(1+o(1))√M uniformly. But |F(n)−a n|≤2KX, which is smaller than J under the stated assumptions. This proves the claim for each additional point separately. It uses only the prime-square congruences on pairs whose difference is divisible by p², including nonconsecutive multiples on this sparse domain.

In particular, if the original triple is 0,a,c and X=c, any small transverse derivative with this Lipschitz bound fails to extend across such an interval. The conclusion assumes bounds on the extension. It does not rule out a derivative on the triple itself.

## Examples on the other side

Write B=M+1 and average log J(n,M) over n in [X/2,X]. A prime contributes log p once for each k≥2 for which p^k divides at least one of the B differences. For p^k≤B this always happens. Otherwise the probability is at most B/p^k+O(B/X) by the union bound. Only p^k≤X need be considered, so all rounding errors together cost O(B log² X/√X). The contribution at k=2 is at most

    ∑_{p≤√B} log p + B ∑_{p>√B} (log p)/p² = (2+o(1))√B

by partial summation and the prime number theorem. For 3≤k≤log₂ B the small powers cost O(B^(1/3) log² B) in total. For the tails use all integers above B^(1/k), bounding the first term by log B + 1 after multiplication by B, and integrating B log t / t^k from B^(1/k) onward. This also gives O(B^(1/3) log² B) in total. Above log₂ B, summing the geometric series over k and then over all integers ≥2 gives O(1) (factor out 2 to the negative starting exponent and compare with the convergent sum of log t / t² over integers).

Thus some n has J≤exp((2+o(1))√M)<n−M. Take F zero on the interval and F(n)=J. It satisfies the full conditions with Lipschitz constant at most one. The triple 0,1,n is coprime and transverse, but its norm supplies no new general height comparison.

## A few missing values

There is also a version where the interval itself has holes. Suppose h values are missing among 0,…,M and limsup h log M /√M < √2/3. Assume the initial values left have size o(M²) after subtracting a constant. Multiply by the monic polynomial vanishing simply at the missing indices and extend by zero. The prime-square congruences hold across a hole because the multiplier vanishes modulo p at its partner. The log size is at most h log M + O(log M). By [the interval bound](Result.md) the extended list has degree O(√M/log M). Dividing out the prescribed roots gives a polynomial for the original data with the same degree bound.

If its degree D is positive, a run of D+1 consecutive surviving points exists since (D+1)h=o(M). The top unit difference is therefore a nonzero integer. There is also a progression of D+1 surviving points of step floor(M/(2D)), since among the first floor(M/2)+1 starting points each missing index forbids at most D+1 starts. The top difference here has absolute value at least floor(M/(2D))^D. Comparison with the size as in SC4 forces D≤1 (for D≥3 the ratio to M² diverges uniformly, by monotonicity of D log(M/(6D)) in this range). A surviving adjacent pair makes the slope integral.

For a distant point, every prime p²≤M+1 still has a matching index unless a matching index was removed. Each removed index can eliminate several primes for that point, so the same propagation constant is not asserted with holes.
