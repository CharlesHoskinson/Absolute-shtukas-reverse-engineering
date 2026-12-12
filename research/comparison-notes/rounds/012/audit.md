# Audit of the cubic obstruction

**Verdict.** [Cubic.md](Cubic.md) and [descent.py](descent.py) establish rational nonvanishing with the stated exclusions. Matching the horizontal splitting only modulo p^(4d) at every active p≥5 suffices for ineffective finiteness of primitive triples with a common interior integer u. The argument requires the rational nonvanishing step at this precision.

## Transformation and exceptions

For a=u, b=u−L, c=u−H, one has σ₁=−Z and 3σ₂=Z²−C. Expanding the remaining symmetric expression gives P=−18σ₁σ₂+27σ₃. With c≠0, s=(a+b)/c, t=ab/c², the vanishing equation becomes 2(s+1)(s+t)=3t. The cases s=0 and −1 force t=0, and s=1/2 contradicts the equation. For A=a/c, B=b/c, multiplying (A−B)²=s²−4t by (2s−1)² gives the stated quartic. Direct substitution uses

    (16s−8)((16s−8)²−39(16s−8)s+384s²)s
      = 64s(2s−1)(2s²+7s+8).

Thus x=16−8/s and y=−8Y/s² land on E. Abscissa 0 forces s=1/2, abscissa 24 forces s=−1 and abscissa 16 has no finite preimage. No inverse parametrization is needed.

For the excluded inputs u=0,H the symmetric expression is nonzero since only one of a,b,c vanishes and the other two have the same sign. At u=L it equals −18(2L−H)L(L−H). Thus the sole possible zero in the positive-gap setting is u=L=H/2, giving just (L,R,H,u)=(1,1,2,1) by primitivity. An interior AHE14 grid point cannot have u=L because d_H>1 divides u and is coprime to L.

## Descent and height

A negative valuation of x gives a unique lowest term x³. A positive valuation away from b gives a unique lowest term bx. Consequently the signed squarefree class divides b on each curve. Substitution gives the integral quartic in the note. Negative x on E is impossible since x²−39x+384=(x−39/2)²+15/4. The local exclusions leave precisely classes 1,6 on E and 1,−15 on E′. The map x ↦ b/x multiplies the square class by that of b and the proposed ordinate scales correctly.

After choosing X square, the equation for v has discriminant 16(X²+aX+b), a rational square since X is square and nonzero on E. The roots have product −15 and both give rational points on E′ by the identity in the note. Thus exactly one root is square. This makes v²−2av+b′ a square by the equation on E′. The roots z of the next quadratic have product 384, so neither is zero. They yield points on E by the same square criterion, hence are positive. Substituting v=z+a+b/z gives 4vX=(z−b/z)². This verifies the degree-four quotient including its factor 4. No tangent or exceptional torsion formula is required.

For reduced z=r/s>0 the homogenized F is prime to s since it reduces to r⁴ modulo s. Homogenizing the displayed Bézout identity to degree seven therefore bounds the common factor by K. The degree is at most six before clearing, so evaluation at eight distinct integers more than suffices. The three ranges give the stated lower bound on the maximum form. In particular z≥32 implies 384/z²≤3/8. The strict numerical inequality 384·80000·2949120 < 500000³ gives the required decrease for the original x, even if first replaced by 384/x. The only positive base abscissas 16 and 24 both give X=16, whose two possible originals are exactly 16 and 24. This closes minimal-height descent.

I reran descent.py and checked independently by generating squarefree divisors, testing pairs of square residues at the indicated prime powers and enumerating the quartic square condition directly. The latter enumerates by denominator s first with gcd(dr,s)=1 and d in {1,6}. It reproduced 366,538 candidates and just 16/1,24/1. The original integer ordinate check is equivalent because the reduced denominator of x is s² and that of the square on the right divides s⁶.

## Precision and finiteness

In [Round 4](../004/Result.md) use the three choices (n,M,U,σ) = (L,H,u,1), (R,H,H−u,−1), (H,L,u,1). Then T=4σZ/M, c=16C/M² and h=64σD/M³. The reflection changes both odd signs. For p≥5 dividing n, let d=v_p(n) and λ=−σMs_local/4, a unit by the Tate normalization. We have C=λ²E₄, D=λ³E₆ exactly. If the normalized affine splitting agrees with the flat one modulo p^(4d), then Z≡λE₂ at that precision because 12 and M are units.

The integral divisor sums yield

    5E₂³−3E₂E₄−2E₆ = 51840 q² + 414720 q³ + 1555200 q⁴ + O(q⁵).

Indeed the degree-two coefficients of E₂³, E₂E₄ and E₆ are 1512, −3672 and −16632. The leading coefficient factors as 2⁷·3⁴·5. Since v_p(q)=2d, the exact series valuation is 4d plus one at 5 and 4d otherwise. The higher terms have order at least 6d. Substitution therefore gives p^(4d) dividing P. At this matching precision one cannot conclude equality of valuations or carry over the extra factor at 5. For example, varying Z by p^(4d) changes P to first order by a unit times that increment, since 15Z²−3C reduces to 12λ².

Writing B for LRH stripped of 2 and 3, coprimality gives B⁴ | P, an integer since 2D is integral. For interior u, |Z|<2H, C≤H² and |2D|≤4H³. Apart from the single primitive exception already identified,

    B⁴ ≤ |P| ≤ 50 H³.

For H≥2500 this implies B≤H^(7/8), contradicting the eventual strict bound of [Round 1](../001/Result.md) with ε=1/8. This includes the B=1 case. Finitely many primitive triples remain, each with finitely many interior integers. This step is ineffective and does not exclude all exceptions. It gives no unconditional reason that a geometric comparison forces the required depth, or a height bound for u with unrestricted rational denominator.

Additional capped checks reproduced the series through degree four and the symmetric and orientation identities for 0<L<H<70 and 0≤u≤H. The identities and valuation bounds above are independent of these small tests.
