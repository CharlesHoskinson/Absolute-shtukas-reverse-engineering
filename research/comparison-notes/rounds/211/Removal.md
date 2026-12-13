# Removing prime powers from the fixed-base test

Local deduction for H-004, pending independent review. The inputs are [Matveev in Bugeaud, Mignotte and Siksek, Theorem 9.4](https://arxiv.org/pdf/math/0403046#page=16) and [the valuation estimate from Stewart's Lemma 5](../206/Support.md). All logarithms are natural. Let

    N=3^n±1,   L=log n,   ℓ=log L.

The sign may vary. The results concern all sufficiently large exponents, including primes.

## Above a growing cutoff

Take fixed α,β≥0 with α+β<1/104. Discard all primes up to Y=n exp(α L/ℓ). Among the remaining primes of N choose any set E with S=Σ_{p∈E} log p ≤ β L²/ℓ². Discard their full powers too. The remaining product R satisfies

    log R ≥ n exp(−(β+o(1)) L/ℓ).                                      (1)

In particular the distinct primes above Y alone satisfy

    Σ_{p|N, p>Y} log p ≥ (1/104−α−o(1)) L²/ℓ².                          (2)

Indeed a fixed shortfall would allow deletion of all of them. For β>0 the guaranteed fraction of log N tends to zero. This estimate does not bound the radical by a positive power of N from below.

### How much can be lost below Y?

The full small-prime part has logarithm at most

    n exp(−(1/104−α−o(1)) L/ℓ).                                       (3)

Work with 3^(2n)−1. At two the cost is O(log n). For odd p let d be the order of 3 modulo p. The excess over v_p(3^d−1) costs at most log(2n) in total by lifting the exponent. For each d|2n the initial contributions at p≤Y sum to O(d), since their product divides 3^d−1. Also at most Y/d primes are possible and the first estimate of round 206 gives a second upper bound

    O(Y² exp(−log Y/(52 log log Y)) (log Y)² / d).

This uses eventual monotonicity, absorbing finitely many small primes into the constant. Put K=Y exp(−log Y/(104 log log Y)) log Y. For any fixed 0<w<1 use

    min(d,K²/d) ≤ d^w K^(1−w).

Moreover Σ_{d|2n} d^w ≤ (2n)^w exp(o(L/ℓ)). To see this, divide by (2n)^w and bound by ∏_{q|2n}(1−q^(−w))^(−1). Its logarithm is O_w(Σ_{q|2n} q^(−w))=O_w(L^(1−w)) by ordering the O(L) distinct primes. Thus the logarithmic cost of the small-prime part is at most

    n exp(−((1−w)(1/104−α)+o(1)) L/ℓ).

Take the upper limit first and then let w decrease to zero. This avoids losing a maximal divisor-count factor in (3).

### What is left after the second deletion?

Write F=N/∏_{p∈E}p^v_p(N), so F includes the small primes. Apply the real logarithmic form estimate to

    F · 3^(−n) · ∏_{p∈E} p^v_p(N) − 1 = ±3^(−n).

The number of selected primes is O(L²), exponents are O(n) and the height allowance for F is log(2F). A base equal to one can be omitted. Taking logarithms of the resulting bound on n log 3 gives

    log log(2F) ≥ L − Σ_{p∈E} log(30 log p) − O(ℓ).

For p>Y the sum is at most S log(30L)/L by monotonicity of log(30x)/x. Hence log(2F)≥n exp(−(β+o(1))L/ℓ). The small-prime cost (3) is of strictly smaller order, proving (1).

## A larger deletion allowance at every exponent

Now allow any set E of prime divisors of N, with no cutoff. Write S=Σ_{p∈E}log p, R=N/∏_{p∈E}p^v_p(N), and

    γ=max(0,log log(2R)/L),    b=S ℓ/L².

Uniformly for bounded b,

    b ≥ max((1−γ²)/2, 3/4−10γ) − o(1).                               (4)

For odd prime n the stronger bound b≥1−γ−o(1) holds. Thus for any fixed b₀<3/4, sets with b≤b₀ leave log R≥n^((3/4−b₀)/10−o(1)), even when each selected prime is removed with its entire multiplicity. For prime n the exponent can be replaced by 1−b₀. On the prime sequence the only odd-prime orders are n for the difference and 2n for the sum. The two-part is bounded, so the same logarithmic form argument with F including the two-part proves the prime assertion.

### Splitting the exponent

For t|n put m=n/t, μ=log m/L. Require t odd for the plus sign. For μ bounded away from zero the following estimate holds with an error uniform per factor,

    b ≥ τ(t) [ max(0,μ²−γ²)/2 − o(1) ].                              (5)

Here τ counts divisors. Factor N into Φ_d(3^m) over d|t for the minus sign and d=2e with e|t for the plus sign. Call a prime primitive in a factor if 3^m has order d at that prime. These prime sets are disjoint. By [the cyclotomic valuation argument](../207/Orders.md) the imprimitive part divides d for d>2. At d=1 all primes qualify and at d=2 only the prime two can be imprimitive, with bounded valuation.

For a given factor put E_d equal to its selected primitive primes. For 0≤z≤1 keep as separate bases only those in E_d with p>n^z. Put the rest of the factor into a single base F_d. Then

    log(2F_d) ≤ n^(max(z,γ)+o(1)).

Indeed the unselected part divides R. Primes p≤n^z in N contribute at most n^(z+o(1)) in logarithmic size by grouping initial powers by the order of 3, which is ≤n^z, and summing over the n^o(1) divisors of 2n. The excess costs at most log(2n), including an O(log(2n)) allowance at two. The elementary divisor estimate follows from τ(x)≪_ε x^ε by absorbing each exponent plus one into the corresponding prime power raised to ε outside a fixed finite set.

The normalized factor Φ_d(3^m)/3^(mφ(d)) differs from one by at most 2φ(d)3^(−m) by the root product, and is unequal to one by reduction modulo three. Matveev as above gives

    Σ_{p∈E_d, p>n^z} log(30 log p) ≥ L max(0,μ−max(z,γ)) − o(L).

Integrate over z from zero to one. Each summand is weighted by min(1,log p/L). Its weighted value is at most (log p/L) log(30L), including p≤n. The integral on the right is L max(0,μ²−γ²)/2 up to o(L). Summing over the disjoint sets proves (5). At t=1 this gives the first term in (4). If τ(t)→∞ and log t=o(L), (5) forces log R≥n^(1−o(1)) for every bounded b.

### Keeping the coefficient at small γ

If an allowed prime divisor q of n satisfies q≤n^(1/8), use t=q in (5). The result is at least 49/64−γ²−o(1), sufficient for (4). Otherwise write n=m for the difference and n=2^a m with m odd for the sum. The number k of prime factors of m with multiplicity is at most seven.

Use the [divisor cuts of round 210](../210/Gap.md) for d=e in the difference and d=2^(a+1)e in the sum, where e divides m and has at most two distinct prime factors. Include e=1. There are boundedly many such indices. For d≥3 let S_d be the sum of log p over selected primes of order d. At each cut the argument of round 210 gives

    S_d log(30 log d)/log d ≥ b_d − γL − O(log L).                    (6)

Here b_d is the logarithmic gap defined there. Multiply the imprimitive factor in the rational base by the unselected primitive part. This adds at most log R to the logarithmic height. Its logarithmic cost increases by at most γL+O(1), since the original height allowance was at least one. The number of selected primes is O(L²).

It suffices to treat γ≤3/40, since otherwise the desired second term in (4) is nonpositive. For e>1 the smallest prime of e exceeds n^(1/8). In the sum case the prime two precedes it. Thus b_d≥L/8−log 2 in both cases, so

    b_d − γL ≥ (1−8γ)b_d − 8γ log 2.

For e=1 allow the full loss γL. Multiply (6) by log d and sum, using disjointness of the selected primes. The retained indices have total score Σ (log d)b_d ≥ (3/4)L²−O(L) by round 210. The omitted indices d<3 have bounded score. The one possible exceptional index at e=1 has log d≤L+log 2. Hence

    S log(30 log(2n)) ≥ ((1−8γ)·3/4 − γ)L² − O(L log L).

The coefficient is 3/4−7γ, which suffices for (4). This proof weights the loss by the gap at each index. An unweighted count can fail when m has repeated prime factors.

## Scope for H-004

On low dyadic inputs 1,3^n,3^n±1, (2) is a lower bound from large primes alone in the AHE35 formula for 2h_F+s_K, up to a bounded additive error. Formula (4) strengthens the radical estimate by controlling what remains after a deletion. Neither bound shows that the remaining primes have bounded average multiplicity. The linear gain in n needed for this approach to P0 is open.

[Lean](../../formal/PrimeRemoval.lean) verifies the capped logarithmic cost, the two numerical bounds in the split and the interpolation inequality. [The replay](check.py) checks both signs, disjoint charging and removal of full powers. The logarithmic form applications and limiting arguments remain paper deductions.
