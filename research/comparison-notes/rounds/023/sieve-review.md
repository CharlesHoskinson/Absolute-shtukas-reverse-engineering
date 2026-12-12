# Audit of the varying progression

The h/3 loss in [prior](prior.md) follows with the same comparison hypotheses as [Obstruction](Obstruction.md). The sieve is uniform in the residue class. Its margin can be made explicit even at the first modulus.

## Lifting and counting

Write F(x)=x⁵−(x−2)⁵. Then F(5)=2882≡99 modulo 121 and F′(5)=2720≡3 modulo 11. If F(r) is divisible by Q=11^k, the lifted quotient F(r+lQ)/Q modulo 11 is F(r)/Q+3l, provided r≡5 modulo 11. Exactly ten lifts have valuation k. Choosing the odd representative modulo 2q for q=11Q preserves that valuation. The bases remain 5 and 3 modulo 11.

Put t=√q, an integer since k=11^j is odd. Thus N=10⁶t³ and y=100t exactly. In the half-open interval the candidate count is at least N/(4q)−1. For each prime p≤y outside 2,11 there are two distinct forbidden progressions modulo 2qp². Counting directly in the interval bounds the excluded count by 2N/(4qp²)+2. Summing and using Σ_{r≥3}r⁻²≤4/9 gives the asserted small-prime bound. The argument avoids an extra rounding error per prime from estimating the progression length first.

For a large square divisor p² of n−δ with δ=0 or 2 set m=(n−δ)/p². Then 1≤m≤N/y², and m is a unit modulo 11. For fixed m,δ the congruence p²≡(r_odd−δ)/m modulo q has at most two roots. Indeed the right side is a unit, and each nonzero root modulo 11 lifts uniquely since its derivative is a unit. Even counting composite positive integers in each root class and ignoring parity costs at most 2(1+√(N/m)/q) per pair. Summing over the two bases and using Σ_{m≤M}m^(−1/2)≤2√M gives 4N/y²+8N/(qy). Multiple counts of a candidate only weaken this upper bound.

The number left is therefore at least

    N/(36q)−1−6y−8y²/q = (10⁶/36−600)t−80001 > 0

for every t≥11. In particular the error with the same growth rate as the main term has a strictly smaller coefficient. A integer check lifted the root through 11^1332 and tested the ten choices, parity adjustment, interval count and margin for k=1,11,121,1331. The rounded-down survivor bounds for k=1 and 11 were 218954 and 48147011176 respectively.

## Transfer to the arithmetic degree

The witness depth k carries only the prime 11, so the good coefficient primes dividing the two squarefree bases see unit witness depths 5,k,5. No growing exceptional set is needed. Although the support of B may vary, its other primes need only the nonnegative index exponents from integral localization. Crucially the fixed prime 11 appears with multiplicity k in B and with multiplicity one in its radical. It never occurs in either base. The product of the bases remains squarefree, so deleting the fixed exceptional set there costs O(1) in log I.

Since n lies between N/2 and N, log n=(3/2)(k+1)log 11+O(1) uniformly. Thus (k−1)log 11=(2/3)log n+O(1). The bounds B≤10n⁴ and rad(B)≤B/11^(k−1) yield log R_*−log I≤(10/3)log n+O(1). Subtracting h=5 log n gives −h/3, before the O(log(2+h)) real and lattice errors checked in [global-review](global-review.md). The changing depth at 11 does not enter the real norm independently, since the smaller summand still has ratio B/C asymptotic to 10/n. These deductions require the same all-place and real inputs as the fixed progression. The sieve itself is elementary and supplies no optimality statement.
