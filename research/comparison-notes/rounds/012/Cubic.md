# A rational nonvanishing lemma

For integers 0<L<H and u different from 0,L,H, put

    Z=H+L−3u,  C=H²−HL+L²,  D=(H+L)(2H−L)(H−2L)/2.
    P=5Z³−3ZC−2D.

**Lemma.** P is nonzero, even for rational inputs under the same exclusions.

## Reduction

Let a,b,c be u,u−L,u−H and σ_i their elementary symmetric functions. Direct expansion gives P=−18σ₁σ₂+27σ₃. Suppose P=0. Divide each of a,b,c by c and call the first two results A,B. With s=A+B and t=AB we get

    (2s−1)t=−2s(s+1).

Here t≠0, so s is neither 0, −1 nor 1/2. Set Y=(2s−1)(A−B). Then Y²=s(2s−1)(2s²+7s+8). With x=16−8/s and y=−8Y/s²,

    E: y²=x(x²−39x+384).

The three possible rational abscissas 0,16,24 proved below are all excluded by the formula for x and the restrictions on s.

## Elementary descent without a rank computation

For a curve y²=x(x²+ax+b) with integral a,b, b nonzero, write any nonzero rational abscissa as x=d r²/s² in lowest terms with signed squarefree d. Any negative prime valuation of x is even by the equation, and any positive valuation at a prime not dividing b is even as well. Hence d divides b. Substitution gives an integer square

    d r⁴ + a r²s² + (b/d)s⁴,

since this integer is a rational square. For E the quadratic factor is strictly positive, so only positive d occur. For E and its companion we have

| curve | a | b | classes excluded | modulus | remaining |
|---|---:|---:|---|---:|---|
| E | −39 | 384 | 2,3 | 9 | 1,6 |
| E' | 78 | −15 | −1,3,−3,5,−5,15 | 128 | 1,−15 |

[descent.py](descent.py) checks all pairs modulo the indicated modulus that are not both divisible by its prime. Replacing x by b/x exchanges the two remaining classes and preserves the equation with ordinate b y/x². Thus after possibly replacing the original x by 384/x we have a square abscissa X on E.

For clarity keep a=−39, b=384 and b'=a²−4b=−15. Solve

    X=(v−2a+b'/v)/4.

The quadratic discriminant is 16(X²+aX+b), a square since X is a nonzero square on E. Both roots are nonzero and lie on E' since v(v²−2av+b')=4Xv². They have product b', so one is a square by the class table. Use that v and solve

    v=z+a+b/z.

Its discriminant is v²−2av+b', again a square by E' and the square class of v. Either root z is a nonzero abscissa on E since z(z²+az+b)=vz². Substitution gives

    X=F(z)/G(z),    F=(z²−384)²,    G=4z(z²−39z+384).

## Height decrease and finite verification

Write h(z)=max(r,s) for z=r/s>0 reduced, reusing letters locally. The gcd of the degree-four homogenizations of F,G divides K=2949120. Indeed

    (4z²−104z+20)F + (−z³−13z²+640z+9984)G = K.

Clear denominators to degree seven. Any prime of s is prime to the homogenized F, so the gcd divides K itself. Before cancellation the maximum of the two forms is at least h(z)⁴/80000. For z≤1 use F≥1, for 1≤z≤32 use G≥15z and 15·80000>32⁴, and for z≥32 use F≥z⁴/4. Consequently

    h(z)⁴ ≤ 80000 K h(X) ≤ 80000 K · 384 h(x).

If h(x)>500000 then h(z)<h(x). At or below that cutoff the square class table leaves 366538 reduced candidates, checked exactly in [descent.txt source](descent.py) by testing whether the integer ordinate after denominator clearing is a square. Only 16 and 24 occur. Both map to 16 by F/G. Hence a counterexample of least height above the cutoff would descend to one of these two inputs, forcing the original x to be 16 or 24. This finishes the proof. The finite step requires no primality or floating point oracle.
