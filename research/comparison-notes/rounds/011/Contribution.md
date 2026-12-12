# How small can the physical minimum be from spacing alone?

This note uses the [AHE14 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). It records a limitation on possible strengthenings of the proposed lower estimate.

**Proposition.** For some absolute c>0 and arbitrarily large primitive high-dyadic triples L+R=H, the full physical extension size is at most

    exp(−c √(log H) / log log H).

**Proof.** Set h=log H. The integral progression of step M=d_L d_R d_H has a point within M/2 of Hf. Its physical size is at most M/(2Hw₀). Uniformly 1/w₀=O(1+h) by the complementary integral expansion of AHE19 applied at min(L,R)/H≥1/H, using continuity away from the cusp.

Let p be the r-th odd prime, P the product of the first r odd primes and N=4p. Of the (N+1)^r different products of those primes with exponents between zero and N, two agree modulo the largest power Q of two at most N^r. Cancel the odd gcd to obtain L<H. Then Q divides R=H−L and d_R≤8R/Q for large r. Also d_L d_H≤P. Hence

    M/H≤8P/Q≤16·4^(−r),     log Q<h≤Nr log p=O(r² log² r),

using the elementary Chebyshev bound p=O(r log r). Consequently r≫√h/log h and the factor 1+h is absorbed by decreasing the exponential constant. This proves the claim.

In particular a lower estimate by any fixed inverse polynomial in the stable height fails. The loss here is sublinear in the height after taking logarithms, so this does not contradict the proposed lower estimates with a fixed positive linear loss. The argument uses only smooth-number collisions and the grid spacing.
