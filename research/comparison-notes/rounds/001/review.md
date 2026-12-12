# Internal review of residual.py

**Verdict.** I found no completeness defect in this finite search. The result concerns only the simultaneous interpolation model of phase2/Report.md, with primitive positive ordered gaps L ≤ R, H = L+R, the even member divisible by 16, and an interior integer 0 < u < H in the original reduced grid. In particular, sorting gaps is an assumption of the search. No global geometric transport is inferred.

## Reduction to two powers

Write n* for n stripped of 2 and 3, B = L* R* H*. The midpoint conditions force B² to divide the derivative of U(U−L)(U−H) at u by translating the colliding pair to 0,n. Both translated factors are then multiples of n* and their sum vanishes modulo (n*)². I checked the Report's nonvanishing step. If the derivative vanished, H would divide u(3u−2L). At odd primes of H the second factor is a unit by the grid, and at 2 if H is even it has order one since 4 divides u. Thus H divides 2u and the sole interior possibility H/2 has derivative −H²/4. The endpoint and vertex bounds in the Report now give B < H.

Call a gap clean if it is prime to 6. For clean H the congruence H | 2u is already impossible by oddness. For clean R the positive even integer 2(H−u) is strictly below 4R and equals R modulo R². Here R ≥ H/2 ≥ 8, so R is the sole candidate and is odd. Thus R,H must each carry one of 2,3, necessarily different by coprimality. This includes exclusion of cases with 3 absent or both primes on one gap. L is clean. Write R = αb, H = βc with α,β the full powers of 2 and 3 in either order and b,c prime to 6 and coprime. Now 2u = L + kL² with k an odd integer ≥ 1 even for L=1. Hence L² < 2H, and the code's looser cut than L²+L < 2H is safe.

## Continued fractions

The residual bound Lbc < βc is exactly q|αq−βp| < β with (p,q)=(c,b) and the sign subsequently tested. Here is a direct completeness argument for nearby. Write θ = α/β in lowest terms. Nonzero error implies q < β. Choose the last convergent P/Q with Q ≤ q, with predecessor P'/Q' (initial predecessor 1/0) and next partial quotient t. The inclusive choice covers equal initial denominators. The next denominator is tQ+Q' > q. Euclidean division and the determinant ±1 recurrence give
\[
 \theta=(\xi P+P')/(\xi Q+Q'),\qquad t\le\xi<t+1,
 \quad |Q\theta-P|=1/(\xi Q+Q').
\]
The next quotient exists since the final denominator is β. In the integral unimodular basis write (p,q)=m(P,Q)+s(P',Q'). Then
\[
 |s|=|Qp-Pq|\le Q|p-q\theta|+q|Q\theta-P|<2 .
\]
If s=0, primitivity forces the convergent itself. If s=−1 then m≥1 and
\(q|q\theta-p|=q(m+\xi)/(\xi Q+Q')\ge1\),
impossible. For s=1, m=0 can only recover the predecessor. Otherwise 1 ≤ m < t. Put h=Q'/Q. The normalized error is
\[
 q|q\theta-p|=(m+h)(\xi-m)/(\xi+h).
\]
This is the product of two positive numbers divided by their sum. If m≥2 and t−m≥2 it is at least one. Thus even m=1,t−1 suffice. The code tests a superset, filters by the strict original inequality and includes all convergents. The initial integer quotient requires no intermediates. No duplicate survives since strictly intermediate fractions are distinct from either endpoint and successive intervals subdivide at the next convergent, with later fractions on its opposite side from the earlier intermediates. Equivalently denominators are strictly between successive convergent denominators except at the initial Q'=0,m=1, which gives a different numerator.

## CRT and checks

The three square moduli L²,b²,c² are pairwise coprime and odd. Their prescribed doubles are L,H+L,H. Modulus one is harmless. The large-prime grid follows by reduction. For ℓ=2,3 assigned to H the residue of u is zero, and for ℓ assigned to R it is H. The 2-modulus is 4 at valuation four and 8 thereafter, the 3-modulus is 3. The merge recurrence gives the least nonnegative representative and product modulus at every step. Replacing zero by the modulus finds the least positive solution, and integer division counts the full interior progression. The loops cover both orientations up to the inclusive cutoff.

The built-in brute-force test compares residual triples only. Its derivative assertion is reached only on a hit. I therefore ran additional independent checks in a capped Python scope without changing source.

* For coprime α,β each from 1 through 124, compare the sorted output to all denominators below β and the two adjacent integer numerators, enforcing reduction and the strict inequality. All matched.
* For every primitive ordered triple through H=2048 with the dyadic condition and B < H, iterate all 0 < u < H directly on the three squared congruences and original 2,3 grid (including absent 3 and clean R or H). No hits. The 37 residual triples with separated 2 and 3 on R,H matched scan exactly. Their complete brute-force solution lists matched interior before the small-L cut.
* I reran scan at bit cutoffs 22,64,128,256. Counts of oriented residual triples were 265, 5149, 35935, 269082. After the L cut they were 192, 3819, 26832, 201126. All four solution lists were empty, agreeing with search.txt. An empty search alone cannot validate a positive-hit counting branch. Its justification here is algebraic.

## Fixed places

I checked Evertse, Chapter 9, Theorem 9.2, supplement/evertse-subspace.pdf page 2 (printed 152), via library/research.sqlite. On (L,R) choose L,R at infinity, the two smallest of L,R,H. At each of 2 and 3 select the unique divisible form if present and one other, or any pair if absent. Any pair from L,R,L+R has determinant ±1. These are finitely many fixed systems, to which the theorem applies separately. The product is exactly
\[
 LR\,|LRH|_2 |LRH|_3=B/H .
\]
Thus B ≤ H^(1−ε) gives product at most H^(−ε) ≤ max(L,R)^(−ε). Each exceptional rational line contains at most one positive primitive pair. Hence for every fixed ε>0 eventually B > H^(1−ε), even without the dyadic restriction. This invocation provides no usable height cutoff, and the range H^(1−ε) < B < H remains open beyond the finite search.
