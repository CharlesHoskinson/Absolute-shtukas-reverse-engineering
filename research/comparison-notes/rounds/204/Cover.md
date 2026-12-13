# Moving low dyadic triples to the rational grid

Local deduction for H-004 from AHE5, AHE14 and AHE34–35. Independent review pending.

The Pell parametrization in [the earlier comparison](../202/Pair.md) is unnecessary. Every low dyadic triple has a high dyadic image. A lower bound with exponent δ < 2/3 on just the strict conductor deficits of these images suffices for the low dyadic part of H-004. An arbitrary exponent below 2 on the images does **not** suffice by this estimate.

## Construction

Write the three signed terms as a+b=c with b positive even, a and c odd and gcd(b,c)=1. Allow negative a or c, so the even term can be the largest. Put H=max(|a|,b,|c|), k=v₂(b). Use the following identities, taking the three terms up to sign and reordering to give a positive sum.

| k | d | identity | extra product E | image valuation |
|---|---|---|---|---|
| 2 or 3 | 2 | a² + 4bc = (b+c)² | b+c | k+2 |
| 1 | 3 | c(3b−c)² + a²(4b−c) = 4b³ | (3b−c)(4b−c) | 5 |

All extra factors are odd and nonzero. In the first row a is prime to 4bc. In the second, c(3b−c)² is odd and equals c³ modulo b, hence is prime to 4b³. Thus there is no normalization loss. For R the odd radical of abc and R′ that of the image,

    R′ = R rad(|E|)/g,     g = gcd(R,rad(|E|)).

In degree two g=1 since (b+c)−a=2b. In degree three only 3 can overlap, from c and 3b−c or from a and 4b−c. The two new factors are coprime since their difference is b. For (1,2,3) the image is 27+5=32 and g=3.

## Height and size

Write H′ for the largest absolute image term. Then H′ ≍ H^d by homogeneity and compactness on max(|c−b|,|b|,|c|)=1. There is no common real zero there, as the cubic would force b=c=0 and the quadratic would force c=b and bc=0.

Put m=min(|a|,b,|c|), A=4K(t)K(1−t)/π for the two positive gaps with ratio t of one gap to H. Use primes for the image. AHE5 gives A ≍ 1+log(H/m) and exp(2h) ≍ H/A for Faltings height h, with the same comparison on the image. Define

    T = max(0, log(H^(d−1)/rad(|E|))).

Each new linear factor has magnitude at least a constant times H exp(−T), by bounding the other factors by O(H) and using |E| ≥ rad(|E|). Each original factor has magnitude at least m. Thus m′/H′ ≫ ((m/H) exp(−T))^d and A′/A ≪ 1+T. This accounts for a newly small gap even when the original ratio stays in the interior.

Use the full log minimum s in one of the bounded reference fields of AHE34. AHE35 gives s=log R−2h+O(1). On the image the conductor N′ is R′ or 2R′. Consequently

    log N′−2h′ = s−T+log(A′/A)+O(1).

Here |E| ≪ H^(d−1) makes the truncation error bounded. AHE14 gives exp(s′) ≤ 2A′N′/H′ by rounding to the nearest point of a progression of step 4N′. Define B=s′ if log N′<2h′ and B=0 otherwise. In both cases B ≤ log N′−2h′+O(1), so

    s ≥ B + T − log(1+T) − O(1).

This compares two separate minima. It gives no transport of splitting coefficients between the curves.

## What remains

Suppose s′ ≥ −δh′−O(1) uniformly on the strict image deficits, with δ nonnegative. Since h′ ≤ dh+O(log(2+log H)), for every ε>0 the source satisfies s ≥ −(dδ+ε)h−O_ε(1). Thus δ<1 suffices for k=2,3 and δ<2/3 for k=1. More generally T ≥ γ log H saves 2γ in the source exponent up to ε. The required image estimate remains open. In particular a bound on a density-one subset cannot be substituted here.

A direct test for future arguments is to isolate the old primes. In the cubic case, a bound N′ ≫ rad(|E|) H′^η for some η>0 is equivalent to R ≫ H^(3η). Simply dropping the extra factors from a proposed lower bound would assume the missing arithmetic result.

## Why degree two can fail

Restrict to rational maps of degree two for which the inverse image of {0,1,∞} has at most one geometric point outside the three source marks. Riemann–Hurwitz gives at least four distinct preimages, hence exactly four, including all three marks. The two ramification points lie above distinct marks. After permuting target marks and choosing a source coordinate putting the ramified points at zero and infinity and an unramified preimage at one, the map is squaring. These coordinates are rational since each ramified fiber is a singleton and the fourth point is rational.

If the omitted point is unramified, the terms up to signs and scaling are u², v², v²−u². If it is ramified, invert the coordinate if necessary and place the marked points at 1,−1,∞. The substitution (u−v)/(u+v) gives (u−v)², 4uv, (u+v)². Here u,v are two of a,b,−c, up to common scale and permutation.

For k=1 and v₂(a+c)=2, the first shape has valuation 2 for mixed parity and 3 for two odds. The second has valuation 3 for mixed parity and 2 for two odds after division by 4. Thus neither works on (1,2,3), or on that entire residue class. When a+c is nonzero and divisible by 8 the first shape with a,c works. At a+c=0 it degenerates and the cubic still works. This minimality assertion concerns only the specified class of maps.

[Lean](../../formal/DyadicCover.lean) checks the polynomial and parity identities. [Finite checks](check.py) cover signed inputs and the failure of the two quadratic shapes. The uniform comparison and classification above are paper arguments.
