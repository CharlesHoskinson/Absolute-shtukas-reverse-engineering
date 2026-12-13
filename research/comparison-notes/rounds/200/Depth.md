# Why half the multiplicity cannot be imposed on the minimizing lift

We ask whether a minimizing lift could be required to agree with the colliding roots to at least half the gap multiplicity. This fails on a whole family even when tested only at odd primes. The following is a local argument pending review.

Use the [square denominator](Square.md). For L<u<H we have 0<a<b and

    d_L | b−a,      d_L R < 2 b u.

Indeed b(H−u)²=aRH, and reducing modulo d_L gives the divisibility since d_L divides L and u, and H is a unit there. Now d_L RH≤(b−a)RH=b(2Hu−u²−HL)<2bHu. These two steps are proved in [Lean](../../formal/SquareShadow.lean) with explicit coprimality witnesses, with [Natural Lean statements](../../natural/Reading/SquareShadow.lean).

In particular b cannot be one. At least one prime dividing RH has 2v_p(H−u)<v_p(RH). In fact on any deep cusp with S=o(1) we have b≥(1−o(1))d_L ℓ/2, since u/H∼1/ℓ. If the even gap is L then the entire deficit is at odd primes. For a prime dividing R, agreement with L and H through the proposed depth is equivalent to the condition on H−u. At a prime dividing H the same holds for 0 and H.

## Odd primes alone

Let j run through large multiples of four and put q=5^j, c=5^(j/2)+4. Then c is odd and prime to 15 and 3c divides q−16. Choose L=2^n, H=c 3^m, R=H−L with 5q | R and

    n=q/16+O(q/log q),     m=(n log 2+q/16−log(16c))/log 3+O(q/log q).

As in [round 9](../009/Result.md) the pairs lie in a lattice translate of index 4q because 2 generates the units modulo 5q. The homogeneous vectors are unchanged up to exchanging the two coordinates, so the same rounding proof applies. The support of c is unbounded along a subsequence by retaining the exact valuations of all its current primes and increasing j by a multiple of four and twice the orders of 5 at the next prime powers.

Here t≤H^(−κ) for some κ>0, ℓ=q/16+O(q/log q), and N≤6cR/q. The lift u=L+16R/q is admissible since d_L=8 divides 16, d_H=3 rad(c) divides q−16 and d_R divides R/q. It has S≪1/log q by the cusp expansions. Thus every minimizer has S=o(1) and lies in (L,H) eventually. Every one violates the proposed depth at some odd prime. The argument does not select a fixed prime on this infinite family.

For n=80,m=74,c=29,q=625 the [rational replay](check.py) proves the unique minimum lies between 0.181173 and 0.181174 using the full grid step and the period bounds of [round 197](../197/Cusp.md). At this minimizer v₃(H−u)=1 while v₃(H)=74, and v₅(H−u)=2 while v₅(R)=6. In particular a square dividing a gap would be insufficient as a negative control, since rounding half of two up still gives one.

## Scope of the grid obstruction

Write M=4N for the actual spacing. An interval of length 2X contains at least floor(2X/M) and at most floor(2X/M)+1 lifts. If X≥dM/2, any nonzero polynomial of degree below d misses at least one lift, hence [round 199](../199/Polynomial.md) forces T_k(G)≤W. Conversely T_k(G)≤W does **not** imply that the interval contains d lifts. One may simply use a large constant multiple of G as polynomial. Even a polynomial root needs the grid check. The counting argument gives only the forward implication.

For the actual small-size target the nearest lift gives S_min≤AM/(2H). Since A≪log H, any uniform S_min≥H^(−1+δ) implies M≫H^δ/log H. This explains why the high-multiplicity case is substantive. The implication alone does not make the proof of a new lower bound circular.
