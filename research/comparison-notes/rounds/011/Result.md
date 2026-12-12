# Round 11. A necessary loss for the global Hodge inequality

## Statement

Write h=log H and S for the full physical minimum on the primitive high-dyadic grid in [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). For an absolute c>0 there are arbitrarily large triples with

    S ≤ exp(−c √h / log h).

Thus no uniform lower bound of the form S≥C(1+h)^(−B) with fixed C>0 and finite B is possible. More generally a lower bound exp(−o(√h/log h)) fails. This is consistent with a bound exp(−δ h_F−O(1)) for every fixed δ>0. In particular a proof of the latter along this route must allow losses larger than a fixed multiple of log h in log-size. The argument is a smooth-number collision applied to the actual metric, with no novelty claim for the underlying radical constructions.

## Grid and metric

Put M=d_L d_R d_H. The progression of admissible u has step M. Nearest-point rounding gives S≤M/(2H w₀), including exterior points. Uniformly 1/w₀≤6+4h≤16(1+h). Indeed by reflection take x=min(L,R)/H≤1/2. Then K(x)≤π/√2. In K(1−x), measuring angle s from π/2, the squared denominator is x+(1−x)sin²s≥x+2s²/π². Integrate first to √x with integrand ≤1/√x and then to π/2 with integrand ≤π/(√2 s). Since x≥1/H, multiplying by 4K(x)/π gives the stated bound.

## A box of odd products

Take the first r odd primes, largest p and product P. Put N=4p and take the largest power Q of two at most N^r. The (N+1)^r products with exponents from 0 to N are distinct. Two agree modulo Q. Divide the smaller and larger by their common gcd to obtain L and H. The gcd is odd, so Q divides R=H−L. These are primitive and H>Q. For large r the effective dyadic modulus satisfies d_R≤8R/Q. Since d_L d_H≤P,

    M/H ≤ 8P/Q ≤ 16·4^(−r),      log Q < h ≤ Nr log p.

For completeness, p=O(r log r) follows by bounding the central binomial coefficient of order 2s below by 4^s/(2s+1). For each prime the floor formula for its valuation in that coefficient contributes at most one per prime power ≤2s. Hence each prime contributes a factor at most 2s, giving π(2s)≫s/log s. Take s a sufficiently large multiple of r log r. Thus h=O(r² log² r), while h≥r for large r. Absorbing the polynomial metric factor proves the statement. The height version follows from h_F=h/2+O(log(2+h)) on this family as used in [AHE24](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/13-growing-shadow-and-compact-cm-separation.md).

With r fixed instead and N tending to infinity, the same argument gives S≪_r h^(1−r), since h≤N log P. Thus even among families with LH supported on a fixed finite set, an inverse-log exponent independent of the size of that set cannot work. Here the set may depend on the proposed exponent. No cusp condition is imposed in this box argument.

## A polynomial cusp with just two primes in LH

There are infinitely many L=3^n and H=2^m with t=L/H≤H^(−1/3) and S≪1/h. To see this take the lattice Λ_k of pairs satisfying 3^n=2^m modulo 5^k, as in [Round 9](../009/Result.md). Its determinant is D_k=4·5^(k−1). Shortest vectors v_k have length at most √(2D_k) by pigeonholing a square of side floor(√D_k) in the integer lattice.

Infinitely many successive directions differ. Otherwise write the eventually common primitive integer direction as (a,b). The rational z=3^a/2^b is a 5-adic unit other than ±1. If z^s=1 modulo 5^k then k≤v₅(z⁴−1)+v₅(s), by the binomial lifting formula for (z⁴)^s. This forces |s|≫5^k and contradicts the shortest length estimate.

When directions differ, v_(k−1),v_k are both in Λ_(k−1), so their absolute determinant is at least D_(k−1). Their lengths are ordered by nesting. Bounding the determinant by the product of lengths gives |v_k|²≥D_k/5, so in particular |v_k|²≥D_k/50. Completing v_k to a basis and reducing parallel projection as in Round 9 gives a second vector of squared length ≤51D_k. Nearest-cell rounding therefore costs at most 5√D_k in Euclidean norm. Round (10√D_k,50√D_k) to get positive n,m of order √D_k with 3n≤m, hence 3^n≤H^(2/3). Since 5^k|R, rad(R)≤R/5^(k−1), and M=24 rad(R). The metric bound now gives S≪h/D_k≪1/h.

One can also strengthen [Round 10](../010/Result.md) along these good levels. Take even j within one of 3k/4, q=5^j and A=5^(k−1−j) comparable to q^(1/3). Round the same modified target as in Round 10, with n₀=q/7 and m₀=(n₀ log 3+(1+A^(−1/2))q/9−log 16)/log 2. Here the error is O(√D_k)=O(q^(2/3)). Thus t≤H^(−1/4) eventually, h comparable to q, and 9 log(16/t)/q−1 ∼ A^(−1/2). The admissible u=L+9R/q has S(u) comparable to h^(−1/6) by the Round 9 expansion. Meanwhile S≤O(h/D_k)=O(h^(−1/3)), so S/S(u)=O(h^(−1/6)). These estimates compare two sizes and do not assume positivity of the minimum.

## Verification boundary

[check.py](check.py) verifies the lattice arithmetic through k=100 using exact integers and tests the denominator construction in [the review](review.md) for 500 indices. The sample targets use floor(√D_k) in place of √D_k and check the cusp and size of the exponents directly. [Results source](check.py) include 69 direction changes. In the review's variant the assertion gcd(B,30)=1 holds once A≥5. When A=1 one has B=25. The asymptotic statement is unaffected. No use of this variant is made in the proofs above.

[SpacingBarrier.lean](../../formal/SpacingBarrier.lean) checks a finite collision lemma, rounding, mesh comparison and determinant divisibility implication. The analytic and asymptotic estimates are outside Lean. The first review concerns Round 10 and the paired-denominator variant. A [separate audit](audit.md) covers these new arguments.

[box.py](box.py) gives [explicit collisions source](box.py) for ranks two through four. The final row searches beyond the guaranteed modulus at rank four. The result there follows by direct verification of 2^27 dividing R. Using the sharper 6+4h metric bound and the exact power of two dividing R gives S≤0.022684. The script bounds h by the binary length of H. The finite examples do not establish the asymptotic claim.
