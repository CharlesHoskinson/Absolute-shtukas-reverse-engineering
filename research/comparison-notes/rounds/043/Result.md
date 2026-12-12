# Two binary evaluations on the AT-1 fiber

**Local conditional deduction.** On the weight-four fiber E at 96/215 and at coefficient prime two, assume the comparisons and signed arithmetic inputs of [Round 42](../042/Tests.md), [Round 34](../034/Local.md) and [IR18](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/9aa2d71736ddc84353f0d055f62663e39c1365e1/research/independent/20-precision-boundary.md). In the notation of Round 42 both short evaluations are one.

    w(z)/8 = Z′(z)/8 = 1 mod 2,      ε = 1 + τ mod 2.

Here z in F₇ has the **corrected** residual (−15,−15351) on e₁,e₃. The correction matters for individual rows. The value of ε is intrinsic. The remaining coefficient is τ=v/u with u odd, so τ mod 2 equals d/4 mod 2 on the integral kernel. These calculations do not decide that coefficient.

## The pairing test

Use T=Sym⁴T₂E(1), L its Tate dual, and F_n=H¹(G_S,L/2ⁿ) with S consisting of infinity and the six primes 2,3,5,7,17,43. Write m_j=x^(4−j)y^j in the marked frame with x top and y toric at two. CB93 gives z, and CB80 gives divisibility by eight on z for η,H′,Z′. By CB86 its localization at two through modulus 64 lifts integrally. This lift is 2h because z has zero residual there. By the pure evaluations in [Round 35](../035/Result.md), h on x⁴,y⁴,(x+y)⁴ modulo four gives respectively 2χ₁₀,0,0. The computation there used a different higher lift. In fact any two choices with this residual differ by inclusion from F₆. The pure evaluations on F₆ are divisible by four by CB79, so the difference on the undivided classes vanishes modulo eight.

For each row A construct a global primal P modulo 64, zero locally away from two and equal there to 8 times a proxy A₀ up to an odd unit. The proxy lifts to modulus 16 and A₀(h)=A(h) modulo eight. Thus P locally lifts to 128. Its global obstruction lies in the locally trivial part of H²(G_S,T/2), zero by duality since localization is injective on the residual S-unit squareclasses. Choose a global lift reducing pointwise to P by subtracting a lifted coboundary.

Only the two odd coordinates of the lift matter away from two. It suffices to give cochains lifting them modulo 128 and satisfying those two cocycle equations using the known remaining entries modulo 64. Indeed the action is trivial modulo two, so compared with any lift the two differences divided by 64 are global characters. Adding 64 times these characters in the indicated slots gives a genuine lift with the prescribed coordinates.

At each other place solve P(g)=(ρ(g)−1)V modulo 64. Subtract the lifted coboundary from the global lift and divide by 64 to obtain a binary local cocycle q. At an odd prime p the contribution of slot j with residual squareclass D is

    q_j(F) i + q_j(I) (f + floor(p/2) i) mod 2,

where f,i are the tame logarithms of D on Frobenius and inertia. This is the Hilbert formula in the same local uniformizer. At infinity add both odd signs. Changing V cannot affect the pairing since the change after coefficient inclusion is a coboundary and z exists modulo 128. At two the difference from the lifted proxy contributes zero by the residual of z. Global reciprocity now gives 8 times the row evaluation on z plus 64 times the sum of the other bits equal to zero modulo 128, with an irrelevant odd multiplier on the first term. This proves the test.

## Comparison with the actual dyadic marks

Write κ for Kummer modulo eight. Use

    Z₀ = y⁴ κ(2),
    w₀ = x⁴ κ(−1) + (x+y)⁴ κ(−5) − (x⁴+4x³y) κ(10).

Use the integral representatives of [CB76](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/55-actual-marked-evaluation-at-two.md), [A113](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ad742051d4e3005e7faf8f459f7cb9d446658b93/checkpoints/F0-5c-A22-all-prime-full-theta-transfer.md) and [IR17](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/8f6f5dc5fd1bfc4e36bb7bc3c8bb051b17fef6cd/research/independent/18-dyadic-next-digit.md). Integral torsion differences pair to zero with h. Pure fourth powers depend only on the residual vector modulo eight. Thus projection and transfer on each signed moment give the pure vector times the Kummer norm of the roots. For positive odd indices this vector is x⁴. For negative sign and odd index it is (x+y)⁴, and for negative sign and even index it is y⁴.

At t congruent to 1002 modulo 1024 the positive odd product of 1−t^l is −1 modulo 16, including l=3. Its ratio with −1 is a fourth power. The negative odd product of 1+t^l is −5 modulo eight, so the ratio with −5 is a square. The first difference vanishes against the even top evaluation of h and the second against the diagonal evaluation divisible by four. The negative term can change sign for the same reason. An overall sign on H′ is immaterial since H′(h) is divisible by four. The Z′ term in H′ has coefficient divisible by eight.

The η reference has coefficients 1,4,0,0,0 modulo eight before the powers of the translation of t. The second term only uses its parity. Since t/10 is 1 modulo 16, replacing t by 10 costs a fourth power. The extra ordinary moments have coefficient divisible by four and the toric contribution has even coefficient, so they vanish against h. For Z′ the bottom has residual κ₂(2). Its twist χ⁵ agrees with χ modulo eight. The difference is therefore twice a Kummer class by coefficient exactness and vanishes against h on y⁴. The even moment corrections on the bottom and diagonal vanish as well. On the top the only possible contribution after division by four is the Hilbert symbol (10,−1)₂, which is zero.

Finally Z₀ lifts directly since χ⁴ is 1 modulo 16. For w₀ choose the sign of the integral signed difference giving the positive top. The differences just enumerated from integral representatives modulo eight consist of even multiples of pure Kummer rows, including the change of sign on the negative term. Each lifts modulo 16 since twice a pure vector is invariant there before twisting. This proves the local lifting required by the test.

## Consequences at finite precision

The [two constructions](Cocycles.md) give respectively odd-place bits 11100 and 00001 in increasing order, with zero at infinity. Thus R=Z′−τw+(2aτ−2c)η gives the claimed ε. For n≥9 the unrestricted normalized two-zero image has order 16 for even τ and 8 for odd τ. The original orders are 8 and 4. The corresponding boundary torsion has order 4 or 2 by IR18. The local constraints of Round 42 still apply.

There is also an exact result independent of τ. Write X=w−2aη and Zc=Z′−2cη. At n=6,7,8 the η coordinate independently takes all multiples of four. The other two coordinates have these images modulo 2ⁿ.

| n | (X,Zc) |
|---|---|
| 6 | (8r,8s) for arbitrary r,s |
| 7 | (8r,8s) with r and s of equal parity |
| 8 | (16r,16s) with r and s of equal parity |

Indeed F₅ gives the product with steps 4,8,4 by CB80. By CB93 and coefficient exactness, in addition to integral reductions one needs z reduced at six, z at seven or 2z at eight, and respectively 2,4,8 times F₅ by inclusion. The integral basis gives the independent first coordinate and a pair (32u,32v). The two bits give odd units on both scaled coordinates of the extra generator. Adding the F₅ steps gives exactly the displayed groups, also checked in [images.py](images.py). With both normalized zeros the order is eight at each level. With the original zeros it is four after restoring the factors on H and Z. This is a fixed-fiber statement and supplies no global degree inequality.
