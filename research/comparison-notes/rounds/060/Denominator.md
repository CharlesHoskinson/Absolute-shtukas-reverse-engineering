# A forced prime in the Gaussian construction

**Local deduction pending review.** Consider the [IR38](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3c9706c257c0b31f23d964a564bc3168442a7615/research/independent/40-gaussian-lifts.md) representation with the power restrictions initially removed. Let A,B be coprime positive odd integers, k positive even, and set

    Y+iX=(A+iB)^k / 2^(k/2),     D=(A²+B²)/2,     H=D^k,
    L=X²,     R=Y²,     x=B/A,     u=L−xXY.

Require XY≠0 and the high-dyadic [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) grid. Only the odd nodal conditions are needed below. The gap parameters are primitive by the conjugate argument of IR38. In particular a prime of D divides neither X nor Y. The imaginary part has a factor A, so u is integral.

## Exact denominator restriction

For every odd p dividing A,

    v_p(X)=v_p(A)+v_p(k),    v_p(Y)=0,    v_p(xXY)=v_p(k).

For proof work above p in the Gaussian integers. Both A+iB and A−iB are units and their ratio squared differs from one by a quantity of valuation v_p(A), by the difference of squares 4iAB. Raising to k/2 adds v_p(k) by odd-prime lifting of the exponent. Indeed a power prime to p preserves the valuation by the linear binomial term, and taking a p-th power adds one as all higher terms have strictly larger valuation. The extension at p is unramified. Taking the difference of the kth powers gives the assertion for X. The constant term of the real part is a unit. This proves all three formulas.

Since p divides L, the grid requires p to divide u. This holds exactly when p divides k. Hence **rad(A) divides the odd part of k**. Conversely, for the odd nodal conditions this suffices. At p dividing XY but not A the product xXY vanishes modulo p. At an odd prime of D, the identity

    AX−BY = 2^(1−k/2) D Im((A+iB)^(k−1))

forces p to divide u, since A is a unit. Dyadic admissibility is still a separate test.

## Consequences for dispersion

Write δ=max_p v_p(LRH) log p / log H. When x stays bounded, log H=k(2 log A+O(1)). For A>1 the primes dividing A account for at least 2 log A in log L. Thus

    δ ≥ 2 log A / (ω(A) log H),

where ω counts distinct primes and ω(A)≤ω(k). For the specified lift on a compact shape interval bounded physical size forces bounded x, by the formula in [Spacing](Spacing.md). If k were bounded and H unbounded then A would tend to infinity, so dispersion forces k to tend to infinity in this entire class. This conclusion uses no prime smoothness heuristic.

In the actual IR38 specialization k=2r, A=P^(nr), B=b^r, we have

    v_P(L)=2nr+2,      δ ≥ (2nr+2)log P / log H.

For bounded x and A tending to infinity this is at least (1−o(1))/k. In particular keeping r fixed and searching for smooth residual factors cannot achieve dispersion. The prime is forced even when P varies between rows. In the parameterization used by IR38, P is the largest prime of r.

## Test of the suggested direction

One possible approach was a smooth-value search at fixed r. It overlooked this factor of X. Smoothness of the largest prime alone also allows high powers of a small prime. The r=3 toy row forces v₃(L)=6n+2, independently of b, and cannot satisfy IR38's fixed valuation at three. This toy row is outside the original J≥5 hypothesis. The [same test source](check.py) checks the formula across coprime A,B at twenty even k. The suggested factor-two bound from Dirichlet approximation is also not an upper limit on exceptional approximations. The spacing proof counts such exceptions instead.
