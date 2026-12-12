# Testing the proposed contact bound in small degrees

The request and returned suggestion are separate from the checked argument. The suggestion proposed root multiplicity counts and small-degree tests. Its opening formula needs correction. With W=A′B−AB′ one has z=1−A′B/W, without an extra C. For ρ=A′/B′ one has z=A/(A−ρB). Off the three vertices the tangent combination has order **at least** e+ℓ after subtracting its constant. Exact equality is not required. We do not assume rigidity or that there are just four branch values.

## Degree five

If 3ℓ>d=5 the strict bound of Round 51 forces ℓ=e=2 (use 2e≤d). The three radical degrees are at least two, have pairwise sums at most five, and sum to at least seven. Thus they are 2,2,3. The Wronskian count in [Result](Result.md) is exact, with the only interior contribution a simple zero at α. Translate α to zero.

Take the two gap polynomials F,G with radical degree two and scale each to value one at zero. One has degree five. All three gaps have nonzero quadratic coefficient off the vertices by the logarithmic identities. Their cubic to quadratic coefficient ratios coincide since their logarithmic derivatives are constant multiples of a common differential modulo terms of order three (the coefficients multiplying that differential are constant modulo x²). A degree i+j polynomial with exactly two roots and zero derivative at zero is

    (1+u x)^i (1+v x)^j,    iu+jv=0.

Factor the derivative as a constant times x(1+ux)^(i−1)(1+vx)^(j−1) and compare coefficients. Since (i−1)u+(j−1)v=−(u+v), the ratio is **−2(u+v)/3**. The degree-five member makes the sum nonzero. Scale x so u+v=−1, giving u=j/(i−j), v=−i/(i−j). Equal partitions now imply identical polynomials, excluded by coprimality. This leaves the five cases in [the exact calculation](quintic.py).

Remove from F′G−FG′ the factors gcd(F,F′), gcd(G,G′) and x. The monic remainder D is exactly the repeated part of the third gap by the Wronskian count. Thus D times its radical divides that third member of the pencil. When both degrees are five the leading terms must cancel, fixing the combination. In the other cases the two remainders modulo D rad(D) must be linearly dependent. The [transcript source](quintic.py) records the factors. The assertions exclude all five possibilities.

## Degrees seven and eight

For d=7, ℓ≥3 forces equality in 52ℓ+5≤23d. Then ℓ=3, s=1, c=6 and p+q+r=10. The counts for A must be p−2, p−3, p−2 with sum at most p. Hence p≤3 and likewise q≤3. This forces r≥4. But the C counts equal r−2 each with sum at most r, forcing r≤3. Contradiction.

### Degree eight on the actual grid

Suppose ℓ≥3. By [the general bound](Result.md) ℓ=3. The parameter α must be rational, since an irrational conjugate pair would force d≥2(2e−1)≥10 by [Round 51](../051/Result.md). Put α=0. The denominator test forces the exceptional pole order 8−c to be odd. Hence c is odd. This step uses the actual grid along an infinite sequence approaching the interior zero.

We have s≤2 and s is even. If s=0, p=q=r=4 by the pairwise degree bounds and sum. The A counts N₁,N₂,N₃ are bounded by 1,0,1, forcing degree at least ten. So s=2 and p+q+r=11, whence e=3 and the radical degrees are (3,3,5) or (3,4,4) in some order.

Normalize each of P,Q,R,I,J,K separately to value one at zero for Taylor comparisons. Since X,Y,Z are constant through order two, the three products PRI, QRJ, PQK are one modulo x³ after this scaling. Thus P/J, Q/I, R/K agree modulo x³. The degrees of J,I,K are p−3,q−3,r−3 respectively. Each logarithmic derivative of A,B,C is a nonzero constant times x² times the corresponding one of J/P,I/Q,K/R. This follows by removing the repeated factors of ABC from W, leaving just x², and using the identities in Round 51.

For a gap with cubic radical write that normalized radical as (1+u x)(1+v x)(1+w x)=1+h x+k x²+… . Its root multiplicities have zero weighted first and second power sums in u,v,w since the gap is constant modulo x³. They cannot all be distinct, since the three distinct multiplicities would force three real roots by conjugation and the second moment would be positive. With weights b,a,a in that order, put y=b/a. Then

    v+w=−yu,   vw=y(1+y)u²/2,   h=(1−y)u,   k=y(y−1)u²/2.

For y≠1 the ratio k/h²=y/(2(y−1)) determines y, then h determines u and the unordered remaining pair. For y=1 both coefficients vanish and the gap degree is divisible by three.

If there are two cubic radicals, at least one gap has degree eight, so y≠1 there. The radicals agree through order two by the normalized comparison. They would share all three roots, impossible.

Otherwise denote the unique cubic radical by D. Its corresponding residual factor is constant. The other two residuals are linear, and their normalized product is D^(−2) modulo x³ by the three product identities. Thus their product is exactly

    1 − 2h x + (3h²−2k)x².

It has degree two and splits over the reals. Hence h≠0, k≥h² and 2k≠3h². Among possible gap degrees 3,5,7,8 the only positive integers a,b with 2a+b equal to such a degree satisfying these tests are a=2,b=4. Indeed 1<y≤2 is necessary and y=3/2 is excluded. Therefore the cubic radical belongs to A or B. Both linear residuals equal 1−h x and k=h². The normalized radical R of C now agrees with (1−h x)D modulo x³. Write R=1+v₃ x³+v₄ x⁴.

At each root β of R, the residue of C′/C is a nonzero constant times

    (1−h β)/(3v₃+4v₄ β).

This follows from the logarithmic derivative formula above. If this fractional linear function is constant, all four multiplicities are equal, impossible since c is odd. Otherwise it is injective, so conjugate roots cannot have the same multiplicity. All four roots must be real, contradicting the vanishing weighted second moment of their inverse roots. This excludes degree eight.

Consequently d≥3ℓ holds through degree nine on the one-exception grid at algebraic contacts, using [the general inequality](Result.md) for d=6,9 and the exclusions for d=1,2,4. No claim about all degrees or transcendental contacts follows from this small-degree calculation.
