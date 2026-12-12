# A quantitative obstruction even when the allowed weights grow

## Consequence

Fix any real constant C₀>0. Under the same published reconstruction inputs as [Family](Family.md), including the uniform CB46, CB47 and CB100 estimates, there are primitive triples of unbounded height h on which, simultaneously for every even 4≤k≤C₀ h^(1/5), the prescribed CB98 boundary evaluation degree satisfies

    deg D_k^bdy ≤ −(2/C₀) h^(4/5) + O_{C₀}(h^(1/5) log(2+h)).

Here the error is uniform over this weight range along the constructed sequence. The same estimate holds for the best single degree and any convex mean, including the normalized determinant degree of the metrically orthogonal direct sum with direct sum finite lattices. Equivalently its total degree for r chosen summands is at most r times the displayed bound. This is an obstruction to a uniform lower bound with error o(h^(4/5)) for those choices. It is compatible with a sublinear error such as h^(9/10) or with an εh+C_ε estimate. Neither a linear obstruction for an unbounded menu nor a bound on the full compact-support dual follows.

## Uniform construction

Let ℓ run over increasing primes, D=ℓ−1. Put

    e=floor(D⁴/(C₀⁵ log ℓ))−12,   q=ℓ^(e+1),   M=450q,   J=e².

Work for sufficiently large ℓ, so e≥1. Choose r the least positive simultaneous solution to

    r≡1+ℓ^e mod q,       r≡5 mod 450.

Take n=r+Mi with J≤i<2J. For A=(n−2)^D, B=n^D−(n−2)^D and C=n^D the two bases are odd coprime integers. The even exponent gives a root at 1 of F(x)=x^D−(x−2)^D, with derivative 2D a unit at ℓ. Hence ord_ℓ B=e. The witnesses 3,ℓ,5 have depths D,e,D respectively. The integer e need not be a prime power.

Put U=2MJ. As in [Family](Family.md), discard candidates for which p^ceil(p/D) divides either base at a prime p>D other than ℓ. The number discarded is at most

    2J/D + 2D log₂ U.

Indeed each such p is coprime to M and ≤D log₂ U. Sum the two progression counts and bound Σ_{m>D}m⁻² by 1/D. Here log U=O(e log ℓ) and D log ℓ=o(e), so the excluded count is o(J). Choose a survivor. The leading size is independent of that choice:

    log n = e log ℓ + O(log D),     h = D log n = D⁵/C₀⁵ + O_{C₀}(D log D).

The cutoff needs a strict inequality. Indeed log n < D⁴/C₀⁵ − 11 log ℓ + 2 log e + log 900 ≤ D⁴/C₀⁵ − 3 log ℓ + O_{C₀}(1). Thus C₀ h^(1/5)<D for all sufficiently large ℓ. Throughout, h denotes log of the largest integer, and log₂ denotes base-two logarithm only in the counting bound.

## Uniform cost accounting

Put P=rad(n(n−2)). For each even k≤D−1 separately exclude the primes ≤D, the prime ℓ, the divisors of e, and the weight normalization exceptions of [CB47](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/28-cyclotomic-inverse-mass.md). The sum of their logarithms is O(D log D), using log e=O(log D). For that weight all other primes dividing P satisfy p>d≥D≥k+1. The [local order lemma](Result.md) applies and the witnesses have unit depths. By the argument of Family this proves

    log I_k ≥ log P − O(D log D).

The constants are uniform. There is no union over weights in this estimate, since the inequality holds separately on the *same* triple. Taking the union would also give an error O(D² log D) here. No assumption about the frequency of irregular primes is used.

For the indexed finite lattice the three witness tests of AP19–20 give a containment in (2De)⁻¹ times the standard lattice. The other inclusion uses the fixed weight denominator D_k, with log D_k=O(k log(2+k)) by CB47. Applying the f-row with denominator three and a unit cyclic lift bounds the summed absolute lattice discrepancy by O(D log D). This uses the witnesses directly, without bounding the lcm over all active depths. For the real term use [CB46](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/27-all-weight-real-rank.md) with B as smaller summand, CB43's quotient formula and the [CB100](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/95-real-deligne-compact-support-and-second-digit.md) comparison. The error is O(k log(2+k+h))=O(D log D). Indeed the elliptic period ratio is O(1+h). These statements use CB98's common indexed finite ramification hypotheses at each retained weight.

Finally R_*≤2P B/ℓ^(e−1) and B≤2D n^(D−1), so

    deg D_k^bdy ≤ log R_*−h−log I_k + O(D log D)
                ≤ −log n −(e−1)log ℓ + O(D log D)
                = −2h/D + O(D log D).

Since h^(1/5)/D = 1/C₀ + O_{C₀}((log D)/D⁴), this gives the claim. This uses the corrected scale from the [quantitative audit](growing-review.md), replacing the original draft whose leading coefficient was inverted. The construction can be made for any fixed multiplier in the permitted range by choosing the indicated scale. It does not bound the expense of changing coefficients or selecting a different finite lattice.

## Full determinant

For the whole band the number of even weights starting at four is r=(C₀/2)h^(1/5)+O(1). Under the specified direct sum lattices and orthogonal metric the total arithmetic degree is therefore at most

    −h + O_{C₀}(h^(4/5)).

The linear obstruction here is to an o(h) lower-bound error on the **total** determinant. For the average degree, or a comparison that allows error o(rh) on the total, the same calculation leaves the target open. One must specify the normalization before applying this result.
