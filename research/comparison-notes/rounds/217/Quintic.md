# Simple crossings in degree five

The quintic case in the [three-eighths estimate](../216/Pencil.md) admits no double contact at a transcendental parameter. Consequently the fixed-set count there holds for every **κ>3/8**. This is a proposed computational proof for H-004, pending independent review.

## Scope and consequence

Fix a proper algebraic subset of the shape and lift plane and K>0. Count triples (L,H,u) with H≤T on the primitive high-dyadic [AHE14 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), with (L/H,u/H) on the set and physical size ≤K H^(−κ). The count is O(1+log log T) for κ>3/8, with constants depending on the set, K and κ.

Use the reductions in [AHE40](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/4ec0a090953c76ad3f5e1b2ccc6c543ccd936b1c/research/arithmetic-hodge-extension/25-algebraic-curve-half-degree-contact.md) and [round 51](../051/Result.md). They discard bounded exceptions and reduce the unresolved case to a rational normalization over Q with one incompatible point. At an algebraic zero the order r satisfies r/d≤3/8 by the pencil argument, where d is the degree of the shape. At a transcendental zero [differential uniqueness](../051/Spacing.md) gives r≤2. Degrees one, two and four cannot support the required accumulation. The [cubic result](../148/Cubic.md) and the quintic argument below give r=1 for those two degrees at transcendental parameters. Hence r/d≤1/3 at all remaining transcendental zeros. Now dκ/r>1, as required for the denominator boxes of round 51. Its two-incompatible-point argument works for every positive exponent.

This also lowers the threshold in the [finite-image corollary](../149/Rigidity.md) under its hypotheses. A minimizing lift must belong to the selected set for this count to apply. The estimate permits sparse infinite exceptions. No conclusion at κ=3/8 is needed or asserted.

## What could still prevent the threshold one third?

For a fixed algebraic set, consider the claim that the same count holds for every κ>1/3 and every K>0. Under the preceding reductions and the [progression construction](../154/Realization.md), its failure is equivalent to the presence of a one-point component with all of the following properties.

* It has an admissible finite rational seed and a nonempty set of allowed denominator primes in the one-point chart of round 154.
* In the original real frame there is a finite rational parameter α with interior shape t and lift p=f(t), with t different from 1/2.
* Its order of contact r is greater than d/3.

Indeed, failure yields an unbounded sequence on some component and then a limiting zero by the compactness reduction. Two-point components and transcendental zeros satisfy the count for every κ>1/3 by the spacing argument above. At an irrational algebraic parameter the [conjugate estimate](../051/Result.md) gives r/d≤1/3. At the midpoint the same bound follows from the extra vertex vanishing. If r/d≤1/3, the denominator boxes apply. The necessary denominator condition and a point on the sequence give the first property. Conversely the seed and allowed primes give the progression in round 154. For 1/3<κ<r/d it supplies polynomially many triples in height near α, contradicting the count. This implication concerns specified lifts, which may fail to minimize.

In particular an obstruction would require **both t and f(t) rational away from the midpoint**. Rationality follows from the rational chart at α. There is no assertion here that such values exist, or that a rational value by itself gives an admissible seed.

## The rational charts

In the one-point polynomial chart write A+B=C, T=A/C, V=U/C with deg A=deg B=5 and 1≤deg C≤4. Write P,Q,R for the monic squarefree parts of A,B,C. The [chart identities](../051/Result.md) give

    PR | U,   QR | C−U,   PQ | U−A,   U=−CA B′/(A′B−AB′).

The leading ratio U/A at infinity is 5/(5−deg C). Thus all three multiples have degree five. The radical degrees have pairwise sums at most five. Their sum s is at least six by the derivative count. In increasing order they are

    (1,1,4), (1,2,3), (2,2,2), (2,2,3).

For any two signed gaps F,G the polynomial F′G−FG′ has at each gap root of multiplicity m precisely m−1 zeros counted with multiplicity. Its excess degree is s−6. If s=7 the single remaining zero is rational, away from the gaps. Both derivatives vanish there by the chart identities, and we put it at zero.

The [classifier](classify.py) orders two selected gaps so the first F is quintic. Change signs and use a common scaling to make the third gap F−λG, with λ≠0. We need only cover pairs up to real affine changes with algebraic coefficients. Such changes preserve transcendence of the parameter.

* For (1,1,4), take the two single-root gaps as x⁵ and (x−1)^c, with 1≤c≤5.
* For (1,2,3), take the first two radical degrees. A two-root quintic has rational roots since the multiplicities differ. If it is paired with a lower degree single-root gap use x^i(x−1)^(5−i) and (x−a)^c, i=1,2. Otherwise use x⁵ and (x−1)^i(x−a)^(c−i) for unequal multiplicities, with i the smaller. Equal multiplicities give a quadratic power. Scale the linear coefficient of the monic quadratic to one if nonzero. Otherwise use x²±1 by a real scaling. In this last case λ is still determined over Q by the remainder test below.
* For (2,2,2), use the two monic quintics x^i(x−1)^(5−i) and (x−a)^j(x−b)^(5−j), i,j=1,2.
* For (2,2,3), use the two radical-degree-two gaps. At least one is quintic. Its derivative vanishes at zero, so normalize it to (1+(5−i)x)^i(1−ix)^(5−i). For the second, of degree c, the same derivative condition gives (a+(c−j)x)^j(a−jx)^(c−j) for unequal multiplicities and (a+x²)^j for equal multiplicities. In the equal case the two roots can be conjugates.

All free root parameters in this list are rational. The first two cases with c=5 have λ fixed by leading coefficients. The code restores the degree-five pair A,B before computing U.

## Eliminating the parameters

When G has lower degree, remove the repeated parts of F,G from F′G−FG′ and the extra factor x when s=7. The monic remainder D is the repeated part of the third gap. Here deg D is one or two. Consequently F mod D equals λ times G mod D. The second remainder cannot vanish on a valid specialization, since G is coprime to the third gap. In degree two the determinant of the two coefficient vectors must vanish. The resulting nonzero polynomial gives a finite list of rational parameters. In degree one there is no free root parameter. In both cases a nonzero coefficient gives λ. The code checks that the monic D has polynomial coefficients in the parameters, so specializing the remainders introduces no poles for the prescribed root types.

For two quintics with one free parameter and third radical degree three, the leading terms cancel. Either the quartic coefficient of the difference is zero or the quartic has zero discriminant. Test all rational roots of the product.

For (2,2,2), let H₀ be the difference of the monic quintics. If its quartic coefficient vanishes, solve that linear equation for b. The cubic coefficient or the discriminant must now vanish. If the quartic coefficient is nonzero, remove the repeated parts of the two quintics from their derivative determinant. The remaining quadratic divides H₀. Set both coefficients of the pseudo-remainder to zero. Its divisor has nonzero leading coefficient in this case. Remove only factors supported on collisions of roots or vanishing of the quartic coefficient, eliminate b by the resultant and solve the specialized gcd in b. The program rejects an identically zero eliminant or a zero specialized gcd. It filters candidates by coprimality, radical degrees, polynomiality of U and all three grid divisibilities. Extra candidates would merely add tests.

## Real exclusion

Return the vertices and the lift to the same affine frame. Up to reflection use

    (t,p) = (A/C,U/C), (C/A,U/A), (−A/B,(U−A)/B).

At a transcendental parameter there is no pole or critical point of the nonconstant rational shape. The [period test](../148/Cubic.md) at a double crossing requires

    p=g(t)+w(t),    Y=2t(1−t)p′/t′−t(1−t)−(p−t)²=w(t)²,
    0<t,p<1,    (p−t)²<Y<min(p²,(1−p)²).

Here g=1−E/K and w=π/(4KK_c). Every rational function denominator used to test these signs is nonzero at a transcendental parameter. In particular p−t is not identically zero. Reducing the fractions before testing signs avoids artificial common zeros at collisions.

The [half-line replay](bernstein.py) uses x=±(L+(L+1)v)/(D−L+(D−L−1)v), v>0, for consecutive dyadic endpoints L/D and (L+1)/D. For each rational function it homogenizes numerator and denominator to the same degree. When all nonzero denominator coefficients have one sign and any zero coefficient has zero numerator coefficient, the quotient lies between the extreme coefficient ratios by a weighted average. The sign tests also work directly with the two lists of coefficients. For example Y>0 and p²/Y−1>0 are necessary. The program encloses both elliptic means and g by directed rational AGM iterations with the [gap tail](../214/Minimum.md). It discards boxes only by violated necessary signs or disjoint bounds. A depth limit raises an error.

The [second replay](check.py) instead covers ±x and ±1/x with 0<x<1. It uses polynomial sign tests on open intervals, translated power series bounds for rational functions and the truncated elliptic series of round 148. It tests Y(1−Y/p²)>0 and the corresponding complementary condition. The two replays share the classification and the differential identity. Omitted chart boundaries and subdivision points are rational. No interval result at an algebraic parameter is inferred.

## Reproduction and limits

Run with Python 3.12 and SymPy from the project root.

```sh
python3 -B rounds/217/classify.py
python3 -B rounds/217/controls.py
python3 -B rounds/217/bernstein.py
python3 -B rounds/217/check.py
bash rounds/217/verify.sh
```

The [controls](controls.py) include the symmetric crossing, pole rejection and the four degree patterns. [Lean](../../formal/QuinticChart.lean) checks the degree partition, derivative and remainder identities, determinant implication and final integer comparison for transcendental zeros. The classification as a whole, interval enclosures and counting argument are not formalized. Neither local replay is independent review.
