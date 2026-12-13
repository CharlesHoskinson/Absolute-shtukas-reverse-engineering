# What remains after removing prime powers at one order?

Local deduction for H-004, pending independent review. The new input relative to [the order construction](../208/Forcing.md) is the real form of Matveev's theorem in [Bugeaud, Mignotte and Siksek, Theorem 9.4, p. 16](https://arxiv.org/pdf/math/0403046#page=16). We use it for a product with a varying number of factors.

## Statement

Take either sign on the round 208 sequence. Write C=A^g−σ B^g, A=t 3^n, B=17·5^m, X=log H and L=log X. At each admissible order d, put

    N=Φ_d(A,B),   D=log(d L),    W_d=L D/log(30D).

Here d divides g for the difference and d/2 divides g with d even for the sum. For any fixed 0≤β<1, choose **any** subset E of primes of order d dividing N, with

    S=Σ_{p in E} log p ≤ β W_d.

Remove their full powers. The logarithmic contribution of the remaining primes of order d satisfies

    Σ_{ord_p(A/B)=d, p|N, p outside E} v_p(N) log p ≥ X^(1−β−o(1)).      (1)

The error is uniform in d and the selection. There is also a lower bound on the distinct primes from the same cost estimate,

    Σ_{ord_p(A/B)=d, p|N} log p ≥ (1−o(1)) W_d.                       (2)

No optimality for the actual radical is claimed. In particular the primes deliberately prescribed in round 208 have combined logarithmic weight o(L), even with multiplicities. Removing them leaves (1) with exponent 1−o(1), and leaves the leading lower bound in (2) unchanged.

## The near equality at infinity

We only need log g=o(L), log(2t)=X^o(1), n=O(X) and log(A/B)≥X^(1−o(1)). These follow directly from the size choice of round 208 and n>2m. With f=φ(d) the cyclotomic root product gives

    0 < |N/A^f − 1| ≤ (1+B/A)^f − 1 ≤ 2f B/A

for large X. The expression cannot vanish since N is prime to A and A>1. The logarithm of the reciprocal is therefore at least X^(1−o(1)).

Let k be the number of selected primes and R=N/∏_{p in E} p^v_p(N). Apply Theorem 9.4 over the rationals to the product

    R · ∏_{p in E} p^v_p(N) · t^(−f) · 3^(−nf).

The exponents are O(X), since f≤g, gn=O(X) on this sequence, and log N=O(X). More generally the weaker gn≤X^(1+o(1)) suffices. For integer bases take the modified heights log p, log(2R), log(2t), log 3. Omit a base equal to one. The real theorem, with k+3 as an upper bound on the number of factors, gives

    X^(1−o(1)) ≤ const · (k+3)^4.5 (1+L) log(2t) log(2R)
                           · ∏_{p in E} (30 log p).                    (3)

No prime support bound or independence condition enters this version of the theorem.

## A finite bound for the product cost

All selected primes are distinct and congruent to one modulo d. Thus S≥k log d + log(k!) ≥ k log d + k log k − k for k>0. Since k log(L/k)≤L−k, this gives kD≤S+L. Apply log x≤x−1 to x=(log p)/D. With z=log(30D)≥1 we obtain

    Σ log(30 log p) ≤ k(z−1)+S/D ≤ (S+L)z/D.                        (4)

This includes the empty set. [Lean](../../formal/PrimeCost.lean) checks the tangent inequality, the count estimate given the factorial bound, and the final combination.

If S≤W_d then k=O(L) and all factors outside log(2R) and the product in (3) cost exp(o(L)). Taking logarithms gives the more precise tradeoff

    log log(2R) ≥ L − S log(30D)/D − o(L).                           (5)

Indeed D≥log L tends uniformly to infinity, so the extra Lz/D is o(L). For (1) the logarithmic mass of the imprimitive part of R is at most log d for d>2 by [round 207](../207/Orders.md), and bounded for d=1,2 by the dyadic residues. Subtracting it is harmless. For (2) take all the primitive factors. Either S>W_d already or R has only the imprimitive part, so log log(2R)=o(L) and (5) gives the claim.

## Consequence for the full low dyadic minimum

Different orders use disjoint primes. The number of admissible orders is τ(g), the divisor count. The AHE35 band in the [bounded reference fields](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/20-ten-stable-fields-and-dyadic-cost.md) now yields

    2h_F+s_K ≥ (1−o(1)) Σ_d W_d
             ≥ (1−o(1)) τ(g) L log L / log(30 log L).

This applies despite having deliberately imposed deep repetitions at every order. The gain is sublinear in X. In particular (1) with exponent tending to one can still leave a vanishing fraction of the height and does not by itself control the multiplicities of the surviving primes. The required uniform positive power of H in the radical remains open.

[Finite checks](check.py) test the factorization, treatment of imprimitive primes and the product bound on all subsets in small cases. They do not certify the transcendence theorem or the asymptotic application.
