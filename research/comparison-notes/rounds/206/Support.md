# A prime cutoff independent of the support of the bases

Local deduction for H-004, pending independent review. The analytic input is [C. L. Stewart, Lemma 5 on page 8](https://arxiv.org/pdf/1008.1274v1#page=8) of [arXiv:1008.1274v1](https://arxiv.org/abs/1008.1274v1). The changes below are our argument. Stewart's stated Theorem 2 has a threshold depending on the number of primes in the bases.

## Two estimates

For coprime positive a>b, every N≥1 and every sufficiently large prime p not dividing ab,

    v_p(a^N−b^N) ≤ p exp(−log p/(52 log log p)) log a log(2N).        (1)

The threshold is absolute. Consequently the [round 190 estimate](../190/Moving.md) holds without any restriction on the prime support of ab, with the same cutoff N exp(log N/(104 log log N)) and absolute implied constant. In its large-order step apply (1) at N replaced by the order d≤p−1. The additional factor log(2d) costs only O(log log p) in the logarithm of that step. The small-order argument there already has absolute constants.

For coprime a,b≥2, positive r,s and primes p≥5 not dividing ab, put

    W=log a log b log(2 max(r,s)),     G(p)=p exp(−log p/(52 log log p)).

Then uniformly

    v_p(a^r−b^s) ≪ W G(p).                                           (2)

The same bound holds for the sum by doubling both exponents. In particular put

    Y(T)=√T exp(log T/(208 log log T)).

For any scale X with T=X/W tending to infinity,

    Σ_{5≤p≤Y(T)} v_p(a^r ± b^s) log p = o(X).                         (3)

All sums here are over primes. This bound allows unrelated exponents. The sum includes the first copy of each prime.

## Reserving a prime

Take the original generators to be a/b in (1), or a and b in (2), with respective exponent lists (N) or (r,−s). Reserve one prime with nonzero valuation in each generator. In the two-generator case coprimality ensures the reserved rows are diagonal. For a total of k generators append the smallest distinct primes other than p and the reserved primes. **The new primes may divide the original bases.** A relation evaluated at the reserved rows first kills the original exponents. The appended columns then form an identity matrix on their own rows. All generators are p-adic units and multiplicatively independent.

Give every appended generator exponent zero. Lemma 5 requires that the coefficients are not all zero. Its residue index δ is always at least one, including the deficient square-class case. This avoids any need for Kummer independence. Each auxiliary prime is at most the (k+1)st prime, irrespective of the original support.

For large p put L=log p, ℓ=log L, k=floor(L/(7e²ℓ)). In Lemma 5 the field is rational and the residue degree is one. The largest auxiliary logarithm is at most (1+o(1))ℓ by the prime number theorem. The max involving p is bounded by p(k/L)^k since its logarithm is L−o(L), while the other term has logarithm k+ℓ. The maximum involving exponents is O(k² log(2 max |b_i|)). Here b_i denote the signed exponent list. After division by the original height product and log(2 max |b_i|), the bound has logarithm at most

    L + k log((7e+o(1)) k ℓ/L) + O(log L)
      = L − (1/(7e²)+o(1)) L/ℓ.

Since 7e²<52, this gives (1) and (2). The finitely many smaller primes ≥5 in (2) use the same lemma on the original pair alone.

To see (3), bound the sum by O(W Y G(Y) log Y) using eventual monotonicity. Using the strict margin in the proof of (2), replace 52 by any fixed c between 7e² and 52 for sufficiently large p. With z=log T, the logarithm of the resulting upper bound divided by X is at most

    2 log Y − z − log Y/(c log log Y) + O(log log Y)
      = (1/104 − 1/(2c) + o(1)) z/log z → −∞.

This use of the strict margin accounts for the square root in the cutoff.

## Consequence for low dyadic triples

Suppose two absolute terms of a primitive triple are a^r,b^s with a,b≥2, and the third term C is at least H^κ for fixed κ>0, where H is the largest term. Set X=log H and use the W of (2). If T→∞, v₂(C)≤3 and v₃(C)=o(X), then

    Σ_{p>Y(T)} v_p(C) log p = log C − o(X).

In particular a failure of the [low dyadic bound](../205/Grid.md) in this range forces, for every fixed integer M, all but o(X) of log C to lie at primes above Y(T) of multiplicity greater than M. Indeed primes of bounded multiplicity cost at most M log rad(C), which is o(X) along a failure sequence by AHE35. This excludes failures with bounded average multiplicity in that tail. It does not give a power lower bound for the radical in general.

## Cubic midpoint with unrelated exponents

Use the [moving numerator](../159/Shifts.md) with D=3^n, j=y^m, y≥2 coprime to 6, 4 dividing n, j≡1 mod 16 and j≤D^(1−δ) for fixed δ>0. Include the [extra factor U](../189/Places.md). Then

    4AB = 3^(2n) − y^(2m),
    4C = 3(3^(2n−1) + y^(2m)),
    4U = 3^(2n+1) + y^(2m).

Take W=log 3 log y log(2 max(2n+1,2m)) and T=n/W. For T→∞, (3) applies to all three expressions with this common upper bound on their costs. The prime three contributes exactly one copy. For a fixed finite support of y the prime two costs o(n) by [round 189](../189/Places.md), taking P to include that support so that j cancels. Hence

    Σ_{p≤Y(T)} v_p(ABCU) log p = o(n).

In particular this holds for y=5 with no growth condition on gcd(n,m) or gcd(2n−1,2m). One may even take m=4 throughout. For unrestricted varying y the conclusion for primes ≥5 still holds, and the fixed-place argument bounds the contribution at two by log j+o(n). This suffices for the same o(n) conclusion whenever log j=o(n), including arbitrary eligible j with log j=o(n/log n) by setting y=j, m=1 and j>1.

The uncontrolled repetitions above Y(T) can still absorb a positive fraction of the height. The [Lean proof](../../formal/PrimePivot.lean) checks the valuation matrix argument. The [replay](check.py) checks overlapping prime support, both signs and the cubic identities. Neither verifies the analytic input or the global inequality.
