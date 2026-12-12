# Review of round 010's infinite-family arguments

**Verdict.** The conditional uniqueness argument and the modified construction are sound. The construction changes the tuning error, so it leaves open near-minimality for round 009's original rounding rule. A variant below gives an unbounded comparison factor between two lifts with the same numerator 9 and asymptotically equal second denominators.

## Uniqueness and its scope

With L = 3^n and H = 2^m, m ≥ 5, the AHE14 grid has integer step 24 rad(R). Signed displacements (f−u/H)/w₀ therefore form a two-sided arithmetic progression of step Δ in absolute units. The residual size S(u) is the absolute value of one term. Moving one step toward zero gives a strictly better term precisely when 2S(u) > Δ. Equality gives a tie, and strict inequality in the other direction gives uniqueness. This holds over the entire integer grid. Rearranging the strict improvement criterion gives exactly the stated strict lower bound on b.

For the original round 009 sequence, bΔ = 24(1−t)/(qw₀) tends to 8/3. In particular b S_min ≤ 4/3+o(1) without a hypothesis on b. If b = o(log q), round 009 gives b S(u) = o(1), sufficient for uniqueness. Neither this calculation nor the fixed-support lower estimate establishes an infinite subsequence with that b constraint.

## Modified sequence

Write A = 5^a with A ≤ j^(1/3) < 5A. The modulus is 5^(j+a+1), so the old index and shortest-vector proof applies with qA. The relative rounding error O(A/j) is o(A^(−1/2)) since A^(3/2)/j ≤ j^(−1/2). The limiting exponent ratio and the exponential cusp error are unchanged. The divisibility 5qA | R implies qA | R/rad(R), so A | b. It follows that S(u) ∼ A^(−1/2) and S_min/S(u) = O(A^(−1/2)). This ratio statement does not require ruling out a zero minimum.

For the explicit comparison lift, adding k·24R/(qA) replaces the second fraction by (9A+24k)/(qA). The physical spacing of this subprogression is 24(1−t)/(qA w₀), giving the claimed upper bound by rounding. To check its interior status explicitly, the target fraction (f−t)/(1−t) is asymptotic to 9/q, with rounding error at most 12/(qA). Thus the new numerator is strictly between zero and qA eventually. Its reduced denominator divides qA, and the round 009 fixed-support estimate guarantees positive size for this particular competitor. The modified first lift decays like an inverse sixth power of j up to constants, slower than the original O(1/j) upper bound. The comparison is therefore against the broader assumptions stated in round 010.

## Strengthening with two denominators comparable to log H

Here is an alternative construction. Let j tend to infinity through even integers, q = 5^j. This time let A be the largest power of 5 at most j^(1/4). Put

    B = A+24,    Q = (q/A)B,    N = 5qB².

Then B is coprime to 30, Q/q = 1+24/A, and both q and Q are 1 modulo 8 and coprime to 9. Use the lattice 3^n = 2^m modulo N. The homomorphism into the unit group has image size at most N and at least 4q by projection modulo 5q. No primitive-root assumption at primes dividing B is needed. A nonzero lattice vector has length at least log(N)/log(6) by clearing negative powers, as in round 009. The shortest length is O(√N) by pigeonholing. The reduced basis argument now gives rounding error O(N/log N) = O(q B²/j).

Take the round 009 target n₀ = q/7 and m₀ = (n₀ log 3 + Q/9 − log 16)/log 2. The error is o(q), giving n,m comparable to q and the same strict cusp exponent t ≤ H^(−1/4) eventually. Since N divides R, both q and Q divide R/rad(R). Indeed N/q = 5B² and N/Q = 5AB each contain every prime of N. Removing other primes of R cannot affect divisibility by q or Q. Thus u_D = L+9R/D for D = q,Q are admissible with these exact reduced denominators.

Now 9ℓ = Q + O(q B²/j). Using the round 009 physical estimate for both lifts gives

    S(u_Q) = O(B²/j),    S(u_q) ∼ 24/A,
    S_min/S(u_q) ≤ S(u_Q)/S(u_q) = O(A B²/j) = O(j^(−1/4)).

Here B²/j = o(1/A), and the cusp error is exponentially small. Both denominators are comparable to log H, their ratio tends to one, and both specified sizes have the positive lower bounds of round 009. No factorization of R or assertion about the actual minimizing index is required.

I checked the denominator congruences and identities for the first 500 even j and four power thresholds using capped integer arithmetic. This tests only the arithmetic parameters. The lattice and analytic claims above are proved by the estimates, independently of those finite checks.
