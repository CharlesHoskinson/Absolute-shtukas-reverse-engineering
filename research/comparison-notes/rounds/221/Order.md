# Extra depth at a minimizing Pell lift forces small residue order

The [one-copy estimate](../220/Charge.md) fails in conductor surplus. Here is a sufficient condition for it at a strict-deficit Pell cusp, including valuations beyond the depth of the colliding gap. This local deduction for H-004 awaits independent review.

## Statement

Write λ=1+√2, ε=λ², x+y√2=εⁿ for even positive n. Put

    H=x²,   R=H−1=2y²,   P=rad(xy),   Z=xy/P,   T=lcm(2n,Z).

Take L=1 and any actual minimizing lift u=H−4Pj on the [AHE36 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/21-pell-deficit-separation.md). Fix c≥100 and δ>0. Along any sequence with

    Z ≥ c n,                 T ≤ n^(3/2−δ),                         (1)

we have 1<u<H eventually and, for S the primes dividing xy,

    [lcm(u,u−1,H−u)]ₛ / P = H^o(1).                                 (2)

Brackets retain the full prime powers on S. Thus for W=RH lcm(u,u−1,H−u) and Δ=(u−1)(H−u), even [W]ₛ/(PΔ)=H^o(1). The two fixed primes 2 and 3 use an ineffective argument. For the remaining primes the log excess in (2) is O(T^(2/3) log⁴(2n)).

On n=105·2^i, i≥1, AHE36 proves eventual strict deficit and Z≥403n. Also 2^i divides Z since v₂(y)=1+i. Hence T≤210Z, and a bound Z≤n^(3/2−η) for any fixed η>0 would suffice. We do not know this bound on an infinite subsequence. This is a conditional regime, not an unconditional strict-deficit theorem. It is narrower than the shallow-deficit hypothesis for the physical estimate in AHE36.

## A real constraint on every extra prime

The real center is F=H f(1/H), where F/H is comparable to 1/n by the [cusp expansion](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/09-exceptional-shadow-separation.md). The integer j is nearest to (H−F)/(4P). Since x/y=√2+O(1/H),

    j = Z/√8 + O(Z/n + 1) = Z/√8 + O_c(Z/n).                         (3)

In fact F/H ∼ 1/(2n log ε) and 2P/H ≤ √2/Z. Therefore u is comparable to H/n and H−u to H.

Let p≥5 divide xy and E=lcm(u,u−1,H−u). At such a prime the collision depth e=v_p(RH) is at least two. Since H−u=4Pj, if p does not divide j then v_p(E)=1, using u=H−4Pj or u−1=R−4Pj at the collision. Thus it suffices to handle p|j.

Let d be the order of ε² modulo a prime of Q(√2) above p. Then d divides 2n since ε^(2n) reduces to 1 or −1. Also d divides p−s for s=1 or −1 according as p splits or is inert, by the norm-one property. Write j=pm, g=gcd(d,Z). The nonzero integer

    Z²−8(j−sm)²

is divisible by g². Equation (3), d≤2n and m≪Z/d bound its absolute value by O_c(Z²/d). Since d/g divides 2n/gcd(2n,Z), this proves

    d³ ≪_c T².                                                       (4)

The order estimate only needs the nearest-integer condition and Z≥cn. It uses the real value of the minimum to restrict a finite-field order.

## Uncapped valuations

Put U=Zx−4jy and V=Zy−2jx. Then Zu=xU and Z(u−1)=2yV. For p≥5 dividing xy the excess v_p(E)−1 equals max(v_p(j),v_p(U)) if p|x, and max(v_p(j),v_p(V)) if p|y. In particular one cannot just truncate at e as in the [residue test](../214/Minimum.md).

Write b=Z−2√2j and β=b'/b, where the prime denotes conjugation. We have

    b εⁿ = U+√2 V,    b' ε^(−n) = U−√2 V.

At a prime above p, ord(b) and ord(b') are O(log(2Z)/log p) by their nonzero integer norm. If either U or V has valuation larger than this bound then b and b' have equal valuations, β is a local unit, and the excess above ord(b) is bounded by

    ord(λ^(8n) β^(−2) − 1).

Indeed take the sum or difference in the display and multiply the corresponding quotient minus or plus one by the other factor. Neither U nor V vanishes by interiority.

Here are details for applying [Stewart, Lemma 5, p. 8](https://arxiv.org/pdf/1008.1274v1#page=8). They matter because the residue index in that lemma requires independent square classes. In K=Q(√2), write

    β=±λ^a γ^q

if β is not a global unit. Take q the largest power of two dividing every nonzero valuation of β. Then q≪log(2Z), by the norm bound on b. The fractional ideal with exponents divided by q is principal since the ring is norm Euclidean (round both coordinates to nearest integers). Choose a generator γ. Its valuation at some prime is odd. The quotient is a unit, hence ±λ^a, and adjusting γ by a unit permits 0≤a<q. The height identity for γ^q gives q h(γ)≪log(2Z). Here λ generates the units modulo sign, as follows by scaling a positive unit into [1,λ) and checking the two possible norms ±1.

The classes of −1,λ,γ are independent modulo squares by the odd valuation and the two real signs of λ. The two generators λ,γ are multiplicatively independent by the same valuation and are local units. Modulo the chosen prime λ has order dividing 4d. When the valuation under consideration is positive, β² reduces to λ^(8n). Thus γ^(2q) belongs to the subgroup generated by λ and −1. The group in Stewart's index has size at most 16dq. In particular p^f divided by that index is O(dq), also at inert primes of residue degree f=2.

Apply Lemma 5 with exponents 8n−2a and −2q. Its maximum involving p is O(dq+log p), and its exponent factor is O(log(2n)) since Z≤T. Using q h(γ)≪log(2Z) and log p≤log j=O(log(2n)) gives

    ord(λ^(8n) β^(−2) − 1) ≪ (d+log(2n)) log²(2n).

If β is a global unit, use just λ with exponent 8n−2a where β=±λ^a. Its height bounds |a|≪log(2Z), the exponent is nonzero, and −1,λ are independent square classes. The same estimate follows. Summing with weights log p over p|j and using (4) gives the asserted log excess for p≥5.

## What remains if Z is polynomially bounded

Keep Z≥100n and assume only Z≤n^B for fixed B. The preceding local proof and the fixed-prime proof below still apply. Write dₘₐₓ for the largest order at p≥5 dividing gcd(j,P), or one if empty. Before substituting (4) the log excess away from 2 and 3 is

    O_B((dₘₐₓ + log(2n)) log³(2n)).

Thus a failure of (2) along such a sequence requires on a subsequence some p|gcd(j,P) with d ≫ n/log³(2n) and T ≫ n^(3/2)/log^(9/2)(2n). More precisely the total log excess from primes with d≤n/log⁴(2n) is o(n). Every remaining prime is at least n/log⁴(2n)−1 since d divides p±1. Only O_B(1) can divide j, so at least one must individually contribute a positive fraction of log H. This conclusion concerns the depth estimate. Failure of a physical lower bound has not been shown to imply failure of (2).

## The two remaining primes

For p=2,3, the valuations of x,y are O(log n) by Pell lifting. It suffices to show v_p(U),v_p(V)=o(n). Use the [p-adic Subspace Theorem, Theorem 9.2](https://pub.math.leidenuniv.nl/~evertsejh/dio17-9.pdf#page=2) on

    (Zx,Zy,jx,jy).

At infinity use the two conjugate forms on each successive pair, with product in absolute value Z²j². At p complete the form U or V by coordinate forms to an independent system. A valuation ≥ηn for fixed η>0 forces the product below a negative power of the vector height. On an infinite subsequence a fixed rational relation would then hold,

    (aZ+bj)x+(cZ+dj)y=0.

Since x,y are coprime and exponentially large and the coefficients polynomially bounded, both coefficients vanish. This forces j/Z constant rational along the subsequence, contrary to (3). This finishes (2).

## Verification

The [Lean checks](../../formal/PellOrder.lean) cover the integer square and expansion identities. The [replay](check.py) tests the exact valuations and orders, including a nonminimal lift whose valuation exceeds the collision depth. Neither verifies the use of logarithmic forms or the Subspace Theorem.
