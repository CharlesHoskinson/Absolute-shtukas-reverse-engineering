# Removing the small primes from a competing lift

Use the [deep cusp and complementary denominator](../197/Cusp.md) for [H-004](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/47b4dfa66ea4ff19304bdda0d527523572f5788d/mailbox/arithmetic-hodge-extension.md). This local argument is pending review. All logarithms are natural.

There is an explicitly selectable sequence of primitive high-dyadic triples with X=log H tending to infinity, L/H≤H^(−1/4), unbounded prime support of H, N/H≤X^(−1+o(1)) and full physical minimum tending to zero. On this sequence set

    Y = √X log X / log log X,     B = √(log log X).

**Every lift with complementary denominator supported on primes ≤Y has log size ≥−O(X/B).** In particular this applies to the full minimum if no prime above Y divides R twice. More generally, for each fixed ε>0, a lift with physical size below exp(−εX) forces an integer D such that

    D² divides R,    every prime of D exceeds Y,    log D ≥ c(ε) X/B.

Thus a bad competitor requires a large square divisor built entirely from large primes. This conclusion uses no presumed upper bound for R/rad(R). It leaves the existence of such divisors open.

## Choosing the progression

Take b from the integers (5^(r/2)+3)/4 for r a positive multiple of four. As in [round 197](../197/Cusp.md), these can have arbitrarily many prime factors. Indeed increase r by multiples of four and twice the orders of 5 modulo the next powers of all current primes. This keeps their exact valuations and forces a new one. Now choose j arbitrarily large congruent to r modulo four and modulo the order of 5 modulo 8b. Then q=5^j satisfies 8b | q−9. We can require log b ≤ √(log log q). This freedom to delay j keeps the logarithm estimate uniform while the support grows.

Put L=3^n, H=b 2^m, R=H−L. Choose (n,m) in the coset 3^n ≡ b 2^m modulo 5q nearest to

    (q/7, ((q/7) log 3 + q/9 − log(16b))/log 2).

By the [lattice argument](../009/Result.md) the error is O(q/log q). Take a nonzero homogeneous lattice vector (a,s) of length O(√q), available by pigeonhole since the index is 4q. Use T=floor(20√q/log log q) consecutive translates by this vector centered at (n,m). Across the entire progression,

    X=(log(3)/7 + 1/9 + o(1))q,   ℓ=log(16H/L)=q/9+O(q/log log q).

In particular X<q eventually and L/H≤H^(−1/4). The admissible lift L+9R/q has physical size O(1/log log q) and N≤6bR/q by round 197. None of these bounds depend on which translate we choose.

## One deletion per prime

For any set of M≤T/2 primes, one translate has

    Σ_p v_p(R) log p ≪ M √q,

where the sum is over that set. Here is a proof including high valuations at repeated primes.

Skip primes dividing 6b, which divide no R. For each other p delete one index k of highest valuation e_k=v_p(R_k), choosing it separately for each prime. Write 2^s/3^a=A/C in lowest terms. Its height is exp(O(√q)), and A≠C. For i≠k, p^(e_i) divides A^|i−k|−C^|i−k| by dividing the two congruences modulo p^(e_i). Thus a positive e_i requires h=ord_p(A/C) to divide i−k. For w=v_p(A^h−C^h), lifting the exponent gives

    e_i ≤ w + v_p(|i−k|/h),       w log p ≪ h √q.

There are at most T/h nonzero differences divisible by h in this interval. Their quotient valuations sum to at most twice v_p(floor(T/h)!), at most 2T/(h(p−1)). Hence the sum of e_i log p away from k is O(T√q) for each prime. Summing and taking the least weight among the at least T/2 remaining indices proves the assertion.

Use all primes ≤√q log q/log log q. Their number is ≤T/2 eventually by the prime number theorem. Since X<q, the chosen translate satisfies

    Σ_{p≤Y} v_p(R) log p ≪ X / log log X.

## Returning to the physical metric

For L<u<H reduce (u−L)/R to P/Q. We have Q | R/rad(R). The [Baker–Stewart estimate](https://www.numdam.org/article/AST_1977__41-42__153_0.pdf#page=3) in round 197 with bases 2,3,b gives

    |Pℓ−Q| ≥ exp(−C B (log Q + log X)),
    |Pℓ−Q| ≪ Q(S + (L/H)ℓ),

where S is the physical size of this lift. If Q has only primes ≤Y then log Q ≪ X/B² and the first claim follows by absorbing the exponentially small error. Exterior lifts and u≤L are already bounded away from zero.

If S<exp(−εX), combining the inequalities gives log Q ≫_ε X/B. The primes ≤Y contribute only O(X/B²). For the others take D equal to the product of p^floor(v_p(R)/2) over p>Y dividing Q. Since 2 floor(e/2)≥e−1, the claimed square divisor follows. The same calculation gives log size ≥−o(X) for the full minimum whenever the largest such square root has log o(X/B).

[Exact finite check](check.py) checks a translated progression, including a wrong-step control, all pair valuation bounds against each maximizing index, and the selected smooth part. Run python3 -B rounds/198/check.py. The finite example tests the deletion lemma and grid only.
