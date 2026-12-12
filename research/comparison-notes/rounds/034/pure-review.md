# Review of the pure values at precision 64

I confirm **R₅(Y)=R₄₃(Y)=32 modulo 64** for every pointwise normalized integral lift of the prescribed A244 reference, conditional on the signed local inputs and Round 33. Rank 26 by itself does not imply these values. The specific affine rows do. I give two row certificates below.

## Why the precision suffices

Let Π have rows for x⁴,y⁴,(x+y)⁴. Round 33 provides a pair (V,P) at precisions (32,64) with ΠV=P modulo 32 and

    P(gh)=P(g)+P(h)+Π(D_g−1)V(h) modulo 64.

Every row of Π(D_g−1) is divisible by eight. In the ordinary symmetric fourth power a change of vector by twice another gives binomial coefficients 8,24,32,16. Thus even V modulo eight suffices for this term. For the integral Y, the difference ΠY−P is additive modulo 64 since Y−V vanishes modulo eight. It vanishes modulo 32 by the forced A243 projections. Its quotient by 32 is therefore three global binary characters. The two odd differences divided by eight modulo two are also characters by the trivial residual action. This is exactly the 35-bit search. No extension of V to a five-coordinate cocycle modulo 64 is assumed.

The reference generator values in projected.py solve six times the middle coordinate modulo 64 by halving and multiplying by 11 modulo 32. The formula still works for a negative even numerator. For bits (a,b,c,d,e), the representative increment

    (32a,8d,16(c−a−b−d−e),8e,32b)

gives precisely the required three changes of 32 times a,b,c and the two odd changes of 8 times d,e. The remaining freedom on each generator is exactly multiples of 16 on the odd entries and 32 in the middle. Indeed after those odd changes the total row forces six times the middle change to vanish modulo 64. This explains the local columns, including the middle entry that would be lost by choosing a unique lift from V alone.

## Local test and real place

The saturated rows B are justified by [the linear audit](linear-review.md), now requiring N/d≥64, satisfied even at the largest pivot 16. The second diagonalization computes membership of the negative generator residual in the image of B applied to the remaining freedom. Each transformed constant and coefficient has order at most two modulo its pivot, as the script checks. Thus replacing nonzero residues by one gives the exact binary equations. A negative sign has no effect there.

At the real place the action is diagonal with positive even entries and negative odd entries. The integral cocycle equation kills the even coordinates exactly, leaving both odd coordinates free. In the order of the script the three augmented masks are 0x10204081, 0x1 and 0x80. Equivalently the first and second pure character sign bits vanish and the third equals the sum of the two odd sign bits. This is also immediate from the real pure projections and the two allowed tuples. The real constraints cannot simply be omitted.

## Direct witnesses in the projected elimination

I replayed projected.py in a separate process, obtaining projected.txt exactly. I recomputed B at 2^24, used the actual middle entry of V as a representative, and used +16 in place of −16 for the corresponding middle increments. The latter differences are absorbed by the free 32-column. The resulting ranks were 24 for finite places alone and 26 including infinity.

Number the rows after the second diagonalization from zero within each place, before binary elimination. The bit at position 35 is the right side and the seven-unit blocks start with −1. The following eight augmented rows give the first certificate.

    (3,3)    0x1780
    (5,0)    0x7efc00000
    (5,2)    0x7e0000000
    (5,3)    0xfefc03f7e
    (7,4)    0x3d0000800
    (17,1)   0x9c0000000
    (43,4)   0xdf0002000
    (∞,2)    0x80

Their XOR is 0x80000007e. Add (7,2)=0x10, (7,3)=0x2d and (17,3)=0x1c to obtain 0x80000005f. The low masks 0x7e and 0x5f are precisely the Frobenius evaluation rows of the first pure character at 5 and 43. The marked frame has first column the Tate top at both primes and the reference P₀ on Frobenius is zero modulo 64 at both. The two right sides are one. This proves both assertions without a frequency argument. The finite rows alone imply neither augmented target.

These are necessary conditions for integral lifts. The 512 formal solutions are not asserted to give 512 integral global lifts. The free values are unchanged by passing to cohomology since evaluation on the fixed top fourth power kills local coboundaries.
