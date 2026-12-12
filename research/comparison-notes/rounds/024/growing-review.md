# Audit of the adaptive band

## Leading coefficient needs correction

In the version of [Growing](Growing.md) audited here, the displayed scale e=floor(D⁴/((2C₀)⁵ log ℓ)) and all estimates through −2h/D+O(D log D) give

    D ∼ 2C₀ h^(1/5),
    (2h/D)/h^(4/5) = 2 h^(1/5)/D → 1/C₀.

Thus the proved loss coefficient at that scale is **1/C₀**. The claimed C₀ is stronger when C₀>1 and does not follow. For example C₀=2 yields 1/2. This is a gap in the quantitative inference, with no counterexample to the possibility of a larger actual loss. The qualitative obstruction to an o(h^(4/5)) lower-bound error survives.

## Stronger replacement with the whole band retained

Keep D=ℓ−1 and every congruence, and instead put

    e=floor(D⁴/(C₀⁵ log ℓ))−12.

For fixed C₀>0 this is eventually positive. Since J=e² and n<900ℓ^(e+1)e², writing L=log ℓ gives

    log n < D⁴/C₀⁵ − 11L + 2 log e + log 900
          ≤ D⁴/C₀⁵ − 3L + O_{C₀}(1).

Here 2 log e≤8L+O_{C₀}(1). Also log n≥D⁴/C₀⁵−O(L). Consequently h=D⁵/C₀⁵+O_{C₀}(D log D) and C₀ h^(1/5)<D strictly for all sufficiently large primes. Every requested integer weight is at most D−1, even if the real cutoff lies arbitrarily close to D. The resulting uniform estimate is

    deg D_k^bdy ≤ −(2/C₀) h^(4/5) + O_{C₀}(h^(1/5) log(2+h)).

Indeed h^(1/5)/D=1/C₀+O_{C₀}((log D)/D⁴). The subtraction of twelve ensures a one-sided margin before the integer cutoff. Merely setting the asymptotic scale without a margin could admit the weight D, where the hypothesis d≥k+1 can fail.

## Uniformity checks

* The root at 1 for even D has derivative 2D prime to ℓ, so the prescribed congruence gives exact order e. The witness depths D,e,D imply the stated containment by (2De)⁻¹ at all coefficient primes. The denominator three in the f-row and a cyclic difference with unit f-value bound the two sides by 6De and the AP20 denominator respectively. In particular the possibility of many prime divisors of e costs only log e. The finite calculation needs no uniform bound on the lcm over other witnesses.
* The discarded proportion in the progression is ≤2/D+2D log₂(U)/e²=o(1) at both scales. For all sufficiently large ℓ the primes p>D other than ℓ are coprime to 450ℓ. All surviving prime divisors outside each weight's exceptions satisfy p>d≥D. The hypotheses of Result and the valuation witnesses give a_(p,k)=0 and t_(p,k)≥1 simultaneously wherever required. A bound on the sum of excluded logarithms for each weight suffices because the survivor is chosen before these exclusions. [CB47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/28-cyclotomic-inverse-mass.md) supplies O(k log(2+k)) for the scalar and clearing exceptions. The band throughout this argument starts at four.
* The smaller summand is B since B/C≤2D/n. The [CB46](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/27-all-weight-real-rank.md) rank and volume estimate has an absolute implied constant. CB43's quotient calculation applies at each weight, with the witness bounds above replacing its finite discrepancy estimate. CB100 gives a uniform logarithmic norm correction O(k log(2+k+Y)) under its stated normalization. Since Y=O(1+h), these terms cost O_{C₀}(D log D). The argument retains the AP63/65 specialization inputs for Result, active nonvanishing and the common indexed ramification and duality assumptions of CB98. No uniform lower bound on a cyclotomic digit is needed.
* For any r selected weights the degree of the orthogonal direct sum with direct sum lattices is the sum of degrees. The error is O_{C₀}(rD log D), still negligible compared to r h^(4/5). For the entire band r=(C₀/2)h^(1/5)+O(1), so the replacement scale gives total degree ≤−h+O_{C₀}(h^(4/5)), while the normalized degree remains of the asserted sublinear scale in this upper estimate. No comparison with a coupled lattice or differently normalized metric follows.

A numerical check at ℓ=100003 for C₀=1/2,1,2,4 evaluated the progression's upper height envelope and the discarded proportion bound. The original normalized leading coefficients rounded to 2,1,1/2,1/4 and the replacement coefficients to 4,2,1,1/2. This checks the scaling algebra only.
