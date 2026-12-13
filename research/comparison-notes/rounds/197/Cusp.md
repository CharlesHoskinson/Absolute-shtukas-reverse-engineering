# A varying integer factor in the deep cusp

For [H-004](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/47b4dfa66ea4ff19304bdda0d527523572f5788d/mailbox/arithmetic-hodge-extension.md) use the [AHE14 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and the [second coordinate](../009/Result.md). This is a local deduction pending review. Write X = log H. Assume L+R=H is primitive, high dyadic, with t=L/H ≤ H^(−κ) for fixed κ>0.

**Full minimum.** Suppose 16H/L is a product of a fixed finite list of rational bases raised to integer powers of size O(X), times one varying positive rational b of height at most exp(X^β). Assume R/d_R ≤ exp(X^α), where α,β>0 and α+β<1. Then the log of the full physical minimum is at least −O(X^(α+β)). In particular it exceeds −δ h_F eventually for every fixed δ>0. Neither the number nor the identities of the primes of b need be fixed.

Indeed let ℓ=log(16H/L). For L<u<H write (u−L)/R=p/q in lowest terms. Then q divides R/d_R and the physical norm S satisfies

    |pℓ−q| ≤ C q (S + tℓ).

This follows from the [cusp expansions](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/09-exceptional-shadow-separation.md) as in round 9. The form is nonzero since exp(q/p) is transcendental. Apply [Baker and Stewart §2](https://www.numdam.org/article/AST_1977__41-42__153_0.pdf#page=3), printed p.154, with the varying rational **last**. Include 2 and 3 among the fixed bases with zero coefficients if needed. Omit b=1. With their notation, the degree is one, the dimension bounded, Ω=O(1+log height(b)), Ω′ bounded and log(BΩ)=O(X^α), since the integer coefficients including the constant have size O(qX). Hence

    |pℓ−q| > exp(−C′ X^(α+β)).

Division by q costs at most X^α in the logarithm. The exponentially small tℓ is absorbed. For u≤L the norm is at least 1−O(tℓ), and for u≥H it exceeds one. This proves the claim using h_F=X/2+O(log X). For one lift only, the same argument needs just q≤exp(X^α). This weaker hypothesis does not bound competitors.

## Growing support with small conductor and a small lift

For j a positive multiple of four let q=5^j, b=(5^(j/2)+3)/4. Then b is odd, coprime to 15 and 8b divides q−9. Choose L=3^n, H=b 2^m, with 3^n ≡ b 2^m modulo 5q. The solutions form a translate of the [round 9 lattice](../009/Result.md) since 2 generates the units. Its covering radius O(q/log q) is translation invariant. Approximate

    n₀=q/7,   m₀=(n₀ log 3 + q/9 − log(16b))/log 2.

Thus X is comparable to q, t≤H^(−1/4) eventually and ℓ=q/9+O(q/log q). As 5q divides R, q divides R/rad(R). The lift u=L+9R/q satisfies d_L=3 dividing 9 and d_H=8 rad(b) dividing q−9, hence the grid. Also

    N=6 rad(b) rad(R) ≤ 6bR/q ≪ H/√X.

The number of primes of b is unbounded. Starting with any j, increase j by multiples of four preserving the exact valuations of every current prime by periodicity modulo each next prime power. The strictly larger b then has another prime. Iterate.

For this lift the cusp expansions and the logarithm argument above give

    exp(−O((log X)²)) ≤ S ≪ 1/log X,

since log b and log(qX) are O(log X). The full minimum tends to zero. Its lower bound on this sequence remains open unless one controls the other denominators. In particular no estimate for R/rad(R) from above was used in the construction.

## A complete finite example

Take j=4, n=53, m=186. Here R/rad(R)=625. The [rational check](check.py) verifies the prime factors with PARI, the grid and the unique minimum 0.086010 < S < 0.086011 with N<H/14. It uses ℓ≤4KKc/π≤ℓ/(1−t)² from the positive series and 0<g<t. The physical grid step exceeds twice the upper endpoint. Run python3 -B rounds/197/check.py with gp available.
