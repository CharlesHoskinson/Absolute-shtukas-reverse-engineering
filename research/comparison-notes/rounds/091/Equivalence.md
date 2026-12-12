# The reciprocal quadratic test contains rational abc

Local argument pending independent review. The following statements are equivalent, with constants allowed to depend on ε>0. The heights and reduced marks are as in [Reciprocal](Reciprocal.md). No Diophantine inequality is assumed in the reduction.

1. Rational abc in the form log C ≤ log rad(ABC)+ε log C+O_ε(1) for all coprime positive A+B=C.
2. The nonzero rational-order-linear IR65 maps on **all** reciprocal quadratic points can be chosen at signed cost ≤εh+O_ε(1), with the constant independent of the field. It suffices to ask for level and weight one. Equivalently one may prescribe any dyadic level at weight one or allow arbitrary positive levels and weights.
3. The same cost assertion restricted to the following imaginary quadratic points, one pair for each coprime positive A+B=C with A≠B,

       y = ((A−B)+2√(−AB))²/C².

For this last family one may equally ask for ordinary IR64 maps at level one, or at arbitrary levels with full primitive support. These claims concern existence with the stated cost, without extra functoriality. They do not resolve an independent comparison.

## From triples to points

Write x=((A−B)+2√(−AB))/C and y=x². The conjugate of x is x⁻¹ since (A−B)²+4AB=C². Because A≠B the point y is quadratic and generates Q(√(−AB)). Directly

    y+y⁻¹−2 = (x−x⁻¹)² = −16AB/C²,
    y+y⁻¹+2 = (x+x⁻¹)² = 4(A−B)²/C².

Set g=gcd(16,C²), a=−16AB/g, b=C²/g. These are primitive since gcd(AB,C)=1. Here g∈{1,4,16} and c=a+4b=4(A−B)²/g is a nonzero integral square. Both conjugates have modulus one, so h=½ log b=log C−½ log g. At each odd prime dividing ABC, exactly log p is charged by R+δ, and no other odd prime is charged. Indeed a prime of C is unramified and marked, while an odd prime dividing AB is marked and contributes the other half through ramification exactly when its exponent is odd. At 2 the total is between zero and (5/2) log 2. In particular

    h−R−δ = log C−log rad(ABC)+O(1).

The point A=B omitted above is one primitive triple. Every IR65 nonzero map costs at least h−R−δ by IR65 (15), regardless of level or weight. Hence (3) implies (1). For IR64 with full primitive support the same lower bound follows from IR64 (5).

## From rational abc back to the whole reciprocal locus

For general a,b put c=a+4b. Divide the three terms by their common gcd, at most four, and rearrange signs to apply rational abc. The largest magnitude is comparable to M. Since rad(|c|)≤√(|c| sf(c)),

    log M ≤ log rad(|ab|) + ½ log M + ½ log sf(c) + ε log M + O_ε(1).

Here 2 divides 4b and can be included at bounded cost. Using (1) of Reciprocal and starting with ε/2 gives h−R−δ≤εh+O_ε(1). The balanced map there proves (2), including the prescribed dyadic option. Restriction proves (3).

## Ordinary maps on the triple family

Write d=sf(AB), so F=Q(√(−d)). In the ideal P from Reciprocal, all odd ramified primes occur to the same orders as in (√(−d)) up to a rational factor, since c is a square. More directly, Γ agrees at all odd primes with

    (√(−d)) · (rad(ABC)/d).

Indeed each odd prime of d is ramified and the other odd primes of ABC are unramified. At 2 the orders differ by an absolutely bounded amount. Thus Γ* contains an element of absolute value O(exp(−R−δ)) at both embeddings, obtained by inverting this generator and √Δ and clearing the bounded discrepancy by a fixed power of two. Mapping to the resulting rational line in the ordinary extension costs at most h−R−δ+O(1) by Separation (1). This proves sufficiency of (1) for the ordinary version of (3).

Consequently any proposed uniform proof that a small signed comparison always exists already needs to overcome rational abc on an imaginary quadratic subfamily. This does not constrain comparisons with different field-dependent errors.
