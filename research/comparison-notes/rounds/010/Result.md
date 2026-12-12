# Round 10. Full minimum certificates at the second cusp

The [Round 9](../009/Result.md) lattice construction produces a specified small lift. Here are unconditional finite lower bounds on the **full** minimum for the four large samples, a proof of the actual minimizer for one, and a condition for uniqueness in the infinite family. Inputs are [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and the complementary integral bounds in Round 9. No transcendence measure is needed for these finite certificates.

## The remaining power factor

Let L=3^n, H=2^m, R=H−L, m≥5, n≥1, R>0 and q=5^j for even positive j with 5q|R. Write b=R/(q rad(R)), a positive integer. The lift u=L+9R/q is admissible as before. Set t=L/H and ℓ=log(16/t). The **exact** spacing in the physical metric is

    Δ=24 rad(R)/(H w₀)=24(1−t)/(b q w₀).

Consequently if 2S(u)<Δ the minimum equals S(u) uniquely. Conversely a strictly smaller lift forces b>12(1−t)/(q w₀ S(u)) when S(u)>0. For the rounded lattice sequence of Round 9, ℓ/q→1/9 and 1/w₀∼ℓ. Thus bΔ→8/3. Since S(u)=O(1/log q), along any subsequence with b=o(log q) the constructed lift eventually minimizes uniquely. No claim that this subsequence is infinite. Along the whole sequence S_min≤Δ/2 by rounding, so b S_min≤4/3+o(1). The earlier polylogarithmic lower bound on this particular lift does not rule out much smaller competitors at large b.

## A unique minimizer

For (j,n,m)=(4,91,237), [unique.py](unique.py) verifies

    R=5⁶ · 431 · 143017170904103 · 1782876198347438340407 · 128618164135073197222673453203.

Each large prime is proved recursively by factoring p−1 and exhibiting an element of order p−1 modulo p. This forces primality since the group of units has at most p−1 elements, strictly fewer for composite p. [Witnesses source](unique.py) are reproducible with Python integers. Here b=5. Rational logarithm bounds and ℓ≤1/w₀≤ℓ/(1−t)² give Δ>0.51. As 0<g<t and f=g+w₀, enclosing 1−(u/H−g)/w₀ certifies

    0.034123567655 ≤ S_min = S(u) ≤ 0.034123567656.

In particular the huge original denominator does occur at the true minimum in this example.

## A containing grid for all four cases

Take any certified squarefree divisor M of R. All admissible u satisfy u=0 mod 24 and u=H mod M. Thus the full grid is contained in a computable progression of step T=24M. Given lo≤Hf≤hi strictly between consecutive progression points a,a+T and w₀≤W, we obtain

    H S_min ≥ min(lo−a,a+T−hi)/W.

This works without completing the factorization or identifying the minimizing index. The [sieve](sieve.py) takes primes below one million. [grid.cpp](grid.cpp) independently checks primality, distinctness and divisibility. Results combine with the [specified upper bounds source](../009/certify.py) as follows.

| j | H | Lower bound on H S_min | Upper bound on S_min |
|---|---|---:|---:|
| 4 | 2^237 | 653694 | 0.034123567656 |
| 6 | 2^6987 | 503851059117582054801 | 0.006610569940 |
| 8 | 2^137107 | 166419 | 0.000012692361 |
| 10 | 2^3132433 | 307065513 | 0.000044617470 |

The first row is superseded by the sharper proof above. The other rows certify positivity and leave the minimizer unidentified. None yields a uniform exponent saving.

## Arithmetic and replay

Use the AHE14 AGM formulas. MPFR directed square roots and AGM values enclose w₀=AGM(1,√(1−t)) AGM(1,√t)/π. For g=t/2+Σ 2^i c_(i+1)², start a=1, b₀=√(1−t), c_(i+1)=(a_i−b_i)/2 with ordinary AGM updates. Each endpoint tracks two pairs of means, rounded up and down. Subtract opposite endpoints and intersect with nonnegative values. Sum i=0 through 7. For the first omitted c₉ the program checks its upper bound is at most 1/2, below the initial geometric input. Since c_(i+2)=c_(i+1)²/(4a_(i+2)), later terms in the weighted sum decrease by at least a factor of eight. Use 8/7 of the first omitted upper term. Both t and 1−t are exact at the working precision. The two precisions m+160 and m+320 gave identical integer bounds. This numerical argument trusts MPFR, GMP and the compiler.

Keep assertions enabled. Both certificate programs reject optimized modes that disable assertions. From the project root, in a memory-capped shell, use

```sh
set -eo pipefail
python3 -B rounds/010/sieve.py | diff - rounds/010/factors.txt
python3 -B rounds/010/unique.py | diff - rounds/010/unique.txt
bash rounds/010/run.sh | diff - rounds/010/grid.txt
bash rounds/010/run.sh higher | diff - rounds/010/repeat.txt
```

[GridMinimum.lean](../../formal/GridMinimum.lean) checks the progression dichotomy, enclosure, spacing test and scaling. The analytic inputs, program and primality certificates are outside that formalization.

## A small constructed lift can miss the minimum by an unbounded factor

There is no general transfer of near-minimality from the logarithmic denominator construction. In fact modify the sequence while retaining q=5^j, p=9, n,m comparable to q, and t≤H^(−1/4). Let j run through large even integers. Choose A as the largest power of 5 at most j^(1/3). Use the exponent lattice of Round 9 modulo 5qA. Its determinant is 4qA and the same shortest vector argument gives rounding error O(qA/log(qA))=O(qA/j). Aim at

    n₀=q/7,     m₀=(n₀ log 3 + (1+A^(−1/2))q/9 − log 16)/log 2.

Rounding changes the two coordinates by o(q), so all positivity and cusp conditions persist by the same strict limiting ratio. We have 5qA|R and b≥A since only one factor 5 is removed in rad(R). The original lift with p=9 remains admissible. Now

    9ℓ/q−1 = A^(−1/2)+O(A/j) ∼ A^(−1/2).

The metric error O(tℓ) is exponentially small in q. Thus S(u)∼A^(−1/2) tends to zero, whereas S_min≤Δ/2≤(4/3+o(1))/A. In particular S_min/S(u)→0. This does not contradict any lower bound asserted in Round 9. It rules out even a constant-factor comparison based only on the logarithmic denominator, the fixed support of LH and a lift tending to zero. This construction permits additional prime powers in R beyond the one forced here.

An explicit comparison lift is also available. Move u by an integer multiple of 24R/(qA), a multiple of the true step since qA divides R/rad(R). Rounding to the closest such point gives the same upper bound and keeps the new denominator dividing qA. Thus even two logarithmically small denominators up to a power of log log H can give very different physical sizes on the same grid.
