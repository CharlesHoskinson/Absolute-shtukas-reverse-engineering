# A seven-ninths count for small full Hodge extensions

Local deduction for review from [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and [AHE6–7](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/03-stable-frey-cosets-and-galois-dispersion.md). This uses the actual extension size and the three reduced congruences. It does not use the comparison conjecture, IR44, or a bound on approximation to an elliptic period.

**Statement.** For positive coprime L,R with L+R=H≤X, write E(X)=exp(O(log X/log log X)) for large X. The number of ordered triples with the even gap divisible by 16 admitting any interior integral AHE14 lift is at most
$$
 X^{7/9} E(X).
$$
In particular this bounds the number with full multiplicative extension size ≤1, including exact splitting. On any of the fixed Galois stable fields of AHE6–7 the same bound holds for size ≤1 including the low dyadic cases, with field-dependent constants. For the nonrational minimizing coefficients alone one can replace 7/9 by 2/3.

We count triples once regardless of how many lifts they have. This improves the [earlier multiplicity bound](../153/Count.md). It allows an infinite exceptional set and gives no pointwise lower bound on that set.

## The grid estimate

Use N/2<H≤N. All costs below are base-N log exponents, up to E(N). For any given integer of polynomial size, its prime support allows only E(N) positive integers ≤N. Indeed primes below √log N allow at most (1+log₂ N)^{√log N} choices. Above this cutoff the number of available primes and the sum of chosen exponents are both O(log N/log log N), so weak composition counting suffices.

For each gap G_i let b_{i,l} be the log of the product of its primes of exact multiplicity l for 1≤l≤4. The fifth variable b_{i,5} uses all primes of multiplicity at least five, once each. Write r_i=Σ_l b_{i,l}, so Σ_l l b_{i,l}≤1. Reorder so r₁≤r₂≤r₃. Dyadically box these products, gap sizes and the actual fifth power parts (the full contribution of primes with multiplicity ≥5). There are polylogarithmically many boxes. One may use logs at any actual representative in a nonempty box since all exponents below change by O(1/log N).

Specifying the two cheapest gaps costs r₁+r₂. Another cost is
$$
 3-r₁-2r₂-2r₃. \tag{1}
$$
Here is the [grid argument](../039/Result.md). Order the vertices 0,L,H so the opposite effective edge divisors are x,y,z in increasing radical order. Each divisor differs from the radical by a bounded factor. Write the three signed distances to the lift u as a yz, b zx, c xy respectively. These are integral by AHE14, and nonzero because u is interior and cannot equal L (the divisor of H divides u but is coprime to L). Put U=yc−zb, V=za−xc, W=xb−ya. The three oriented differences of vertices are xU,yV,zW in cyclic order. Thus U,V,W are supported on x,y,z respectively.

Choose x and U, then a,b,c. This costs r₁+3−2Σ r_i. If aU+xbc=yac−bV is nonzero its prime divisors contain the support of V. Each choice of V recovers z and y. Otherwise xbc−aU=cW+zab is nonzero and similarly recovers y and z via W. Vertex differences recover the ordered triple up to bounded choices. This proves (1).

## A modulus and a real interval in the same count

Fix any remaining gap k and call the others i,j. Start at cost B=r_i+r_j. Free the two blocks of common multiplicity l≤4 in gaps i,j. Their unknown products x,y have scales U,V and total free exponent s=b_{i,l}+b_{j,l}. All other factors in those two gaps are fixed. Specify a full prime-power divisor q of gap k made of whole blocks, spending exponent t for its radical. Write w=log_N q and h=log_N G_k.

The signed equation implies that (x/y)^l is fixed modulo q, since all fixed coefficients and x,y are units there. There are at most E(N) roots by the unit groups of prime powers, including at most 2l roots at a power of two. For q=1 take one class. In each class distinct reduced fractions differ by at least q/(4V²) by their cross determinant. Coprimality ensures a fraction determines x,y.

Moreover these fractions lie in an interval of length
$$
 O\left(\frac U V\frac{G_k}{N}\right).
$$
If G_k≥N/4 this follows from the boxes. Otherwise the two larger gaps differ by G_k and both are ≥N/4. With their fixed positive coefficients A,B' the ratio (A/B')(x/y)^l lies within O(G_k/N) of one and is bounded away from zero. Taking the l-th root proves the assertion with a uniform constant, using the box upper bound for G_k. Thus the cost is at most
$$
 B+t-s+\max(0,s-w-1+h)=\max(B+t-s,B-(w+1-h-t)). \tag{2}
$$
The following choices give pairs (t,g) with g≤w+1−h−t. Hence use max(B+t−s,B−g).

* Any single block u=2,3,4,5 gives (b_{k,u},(u−1)b_{k,u}).
* The fifth block gives also (b_{k,5},1−Σ_{v=1}^4 v b_{k,v}−b_{k,5}).
* All repeated blocks give (r_k−b_{k,1},1−r_k).

Empty blocks are allowed. The real interval matters especially when the remaining gap is small.

## Freeing squares and fourth powers together

In gaps i,j simultaneously free both blocks of multiplicities 2 and 4. Now x is the square-block product times the **square** of the fourth-power block product, and likewise for y. The variable parts of the gaps are x²,y². They determine the corresponding gaps directly. The cost freed is
$$
 s=b_{i,2}+b_{j,2}+b_{i,4}+b_{j,4}.
$$
However log_N(UV) is now s+e up to rounding, where e=b_{i,4}+b_{j,4}. Thus the spacing term must pay this extra e. Taking block u=2 or 3 of gap k as modulus and dropping the real saving yields the valid cost
$$
 \max(B+b_{k,u}-s, B-(u-1)b_{k,u}+e). \tag{3}
$$

## Finite exponent lemma and scope

The minimum of the two grid costs and (2)–(3) over the displayed choices is at most 7/9 under just nonnegativity, Σ_l l b_{i,l}≤1 and the ordering of r_i. This last rational linear case split is computer-assisted. [boxes.py](boxes.py) emits its negation in QF_LRA. It requires both grid costs to exceed 7/9, and for each maximum requires at least one argument to exceed 7/9. Z3 and cvc5 with proof checking both return unsat. Dropping the joint square calculation or dropping both extra real-interval choices gives sat in each case. These latter witnesses concern the relaxed exponent constraints only. The [replay](verify.sh) also tests actual arithmetic instances. Summing boxes and scales gives the stated grid bound.

By AHE14 the physical norm is strictly greater than one outside the interior. A rational minimizer over the fixed stable field in the high-dyadic case obeys precisely the rational congruences. Otherwise AHE7 gives a lower bound by a field constant times A_raw rad_odd(LRH), with A_raw≥π²/H. Thus size ≤1 forces Σ r_i≤1+O_K(1/log N). Choosing the two cheapest gaps then costs at most 2/3 up to field constants. This covers all low-dyadic cases by AHE6. No uniformity in growing fields or promotion of Milestone 2 follows.
