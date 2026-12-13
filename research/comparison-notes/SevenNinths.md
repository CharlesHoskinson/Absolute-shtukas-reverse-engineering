# Counting triples with an interior lift

For the gaps $(1,512,513)$, the integer $57$ passes the Frey congruences. For $(1,16,17)$, no integer strictly between the endpoints passes. How often can a triple admit even one such integer?

Take positive coprime integers $L,R$ with $L+R=H\le X$ and suppose that the even member of the triple is divisible by $16$. Write $d(n)$ for the product of the distinct odd primes dividing $n$, multiplied on the even member by $4$ when exactly four factors of two divide it and by $8$ otherwise. An interior lift is an integer $0<u<H$ satisfying
$$
d(H)d(L)\mid u,\qquad d(H)d(R)\mid H-u.
$$
In the first example the two divisors are $57$ and $456$, and the lift splits $513$ into exactly those parts. In the second, the first divisor alone is $17$.

The [paper argument](rounds/185/Grid.md) proposes the following bound, pending independent review. It predicts at most
$$
X^{7/9}\exp\!\left(O\!\left(\frac{\log X}{\log\log X}\right)\right)
$$
ordered triples admitting an interior lift as $X$ grows. Each triple counts once, however many lifts it admits. By [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), every exterior lift has norm greater than one. If the proposed count holds, then it covers every triple in this family with full multiplicative extension size at most one, including exact splits.

## Where the exponent comes from

Group triples by the sizes of their gaps and the products of primes occurring to each multiplicity. Keep multiplicities one through four separate and put the rest together. For the direct count, specify the two gaps with the smallest radicals. For reconstruction, record the smallest effective divisor $d(n)$ and the quotient $n/d(n)$ for its gap. Also record the signed distance from each of $0,L,H$ to the lift, divided by the two effective divisors of the incident edges.

For the spacing count, try each gap in turn as the third gap. In the other two gaps leave the products for one matching multiplicity unspecified and fix all other factors. The ratio of the two products is a reduced fraction. Choose a modulus made of whole prime powers from the third gap. The gap equation fixes the residue of the fraction raised to the common multiplicity. The exponential factor in the proposed bound absorbs the number of roots modulo this modulus. Within each root class, the difference of the cross products of two distinct fractions is a nonzero multiple of the modulus. This gives a minimum spacing. When the third gap is small, the other two gaps are nearly equal, so the fractions also lie in a short real interval. Dividing its length by the spacing and adding one bounds the number of choices per class.

We can also combine squares and fourth powers. In each of the two gaps, multiply the product of primes of multiplicity two by the square of the product of primes of multiplicity four. The square of the result gives the variable part of that gap. Forming the ratio of the two results can enlarge both numerator and denominator. Once the spacing estimate accounts for this change, at least one of the proposed bounds in each group has exponent at most $7/9$.

## What Lean verifies

The [exponent lemma](formal/GridExponent.lean) proves this last choice among bounds. The [interval lemmas](formal/GridInterval.lean) bound the width and count spaced points, and [EdgeBlock](formal/EdgeBlock.lean) gives the cross product divisibility and separation. The steps still on paper include reconstruction, counting roots modulo prime powers, forming the ordered list of fractions, summing the groups and passing to the Hodge lattice.

The proposed count allows infinitely many exceptional triples. It gives no positive lower bound for the extension size of an individual exceptional triple.
