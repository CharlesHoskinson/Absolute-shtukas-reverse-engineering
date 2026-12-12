# A finite test of the Hodge extension programme

**Result.** Under the [AHE14 formula](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), the smallest interior size up to H = 4,194,304 lies strictly between 0.000697068634 and 0.000697068635. It occurs uniquely at (L,R,H) = (80000,453871,533871), j/D = 3800/13689. AHE14's exterior exclusion makes this the minimum over all lifts in this domain. This extrapolates neither to larger heights nor to other elliptic families.

| Upper H | Pass necessary test | Triples with interior lifts | Interior lifts | Triples with minimum below one |
|---:|---:|---:|---:|---:|
| 4,096 | 159 | 22 | 24 | 8 |
| 1,048,576 | 55,902 | 891 | 1,186 | 267 |
| 4,194,304 | 231,613 | 1,814 | 2,442 | 562 |

The first two rows reproduce the corresponding columns in [AHE21](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/11-extended-certified-grid-and-isogenies.md). The last row extends the range fourfold. All 1,186 intervals in the middle run exactly match the corresponding restricted rows of our larger run. We independently implemented the enumeration and arithmetic. We used the source's geometric reduction and classical elliptic-integral identities as inputs. We did not reprove them, compute the total eligible population, or audit the isogeny explanations for ties.

## Enumeration proof

Use positive L ≤ R, H=L+R, gcd(L,H)=1 and the unique even member divisible by 16. For odd n take d(n)=rad(n). At 2 replace the missing 2-factor of the odd radical by 4 for valuation four, 8 for larger valuation. Set d=0 on ineligible even inputs. The sieve multiplies all multiples of each odd prime by that prime just once.

For D=H/d(H), an interior solution requires positive j and D−j divisible by u=d(L) and v=d(R) respectively. Hence u+v≤D. Sorting L by u, retaining u<D, then filtering by the sum, order, parity and gcd loses no solution. Coprimality gives an inverse of u modulo v. Starting at u times the least positive representative of D/u modulo v and stepping by uv visits every interior solution exactly once.

## Interval proof

With t=L/H let M be the arithmetic-geometric mean of 1 and sqrt(1−t), and M' the complementary mean. Write g=1−E(t)/K(t), using parameter t. AHE14 equation 14.1 becomes

    size = |1 + π (g − j/D)/(M M')|.

The code uses scale 10^50 and rounds lower and upper endpoints outward by integer division and integer square root. The exact AGM iterates satisfy b_i ≤ M ≤ a_i. The classical gap series gives g=t/2 + sum over i≥0 of 2^i (a_i−b_i)^2/4. The next gap is at most half the previous one, so the uncomputed tail is at most twice its first term. The enclosure of π uses 16 arctan(1/5)−4 arctan(1/239) with 90 alternating terms in each and outward rounding of the first omitted term. The sign of g−j/D is handled before the absolute value. Every interval excludes zero and one, and the smallest upper bound is below every competing lower bound.

[Independent code](hodge_grid.py) · [2^20 table](hodge-grid-1048576.tsv) · [2^22 table](hodge-grid-4194304.tsv). From this directory run

```sh
python3 -B hodge_grid.py 4194304
```

## An explicit bound on the number of candidates

This is a refinement of [Brox’s power-part moment](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/110-hodge-power-part-density-and-review.md). It bounds the number of triples passing the necessary grid test, independent of the analytic formula.

Set Q(n)=n/rad(n), θ=1−δ with 0<δ<1. Write Q^θ=1*g under Dirichlet convolution. Then g is nonnegative, g(p)=0 and g(p^a)=p^((a−1)θ)−p^((a−2)θ) for a≥2. Summing over divisors gives sum over n≤X of Q(n)^θ ≤ X C, with

    log C ≤ sum_p (p^θ−1)/(p²(1−p^(−δ)))
          ≤ log(1+1/δ) + 3/δ.

Indeed 1/(1−e^(−x)) ≤ 1+1/x, and the sum of p^(−1−δ) is at most log ζ(1+δ) ≤ log(1+1/δ). Also sum 1/(p log p) is the integral from 1 to infinity of sum p^(−s). Bound the part up to 2 by integrating log(1+1/(s−1)), giving 2 log 2. Above 2, summing over all integers n≥2 costs at most (ζ(2)−1)/log 2 < 1.

Since d(n)≥rad(n), the test implies Q(H) Q(R) ≥ R ≥ H/2. For fixed H, summing Q(R)^θ gives at most C H. The candidate count up to X is therefore at most

    2^θ C sum_{H≤X} H^δ Q(H)^θ ≤ 2 C² X^(1+δ).

For log X>6 take δ=sqrt(6/log X). This gives the explicit bound

    2 X (1+sqrt(log X/6))² exp(2 sqrt(6 log X)).

The bound is asymptotic and loose at the tabulated sizes. It gives no uniform separation on the exceptional set. A single sequence may evade every density argument.
