# Small Hodge lifts with no extra residue vanishing

On infinitely many strict-deficit Frey curves there are arbitrarily many distinct lifts of very small physical size that transport integrally to all three degree-two quotients. On all four curves every bad prime p≥5 has residue valuation exactly one for those lifts. The construction does not select a minimizer.

This is a local deduction for H-004, pending independent review. It combines the [smooth product construction](../011/Result.md), [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) and [AHE27](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/14-three-isogeny-dyadic-transport.md). See also the [actual minimizing example](../214/Minimum.md).

## The second smallest size measures the conductor

Take a primitive high-dyadic triple L+R=H with grid u₀+Mℤ, M=4N. Write X=log H, A=4K(L/H)K(R/H)/π and F=H f(L/H). A lift has physical size A|u−F|/H. Call it eligible here if all three transported lifts are integral and all four values of Z=c₆−Tc₄ have valuation one at every bad p≥5. The physical size is preserved by transport.

Let S₂ be the second smallest physical size over eligible lifts, counting distinct lifts even when sizes tie. There are absolute constants C and c with

    AM/H ≤ S₂ ≤ C(1+X)^c AM/H.                                    (1)

In particular log S₂=log N−2h_F+O(log(2+X)), since exp(2h_F)=H/(4πA) by the raw area and minimal differential scaling in [AHE5](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/02-full-size-obstructions-and-frey-bridge.md). Constants and powers of X here carry no uniform saving in the conductor exponent.

The lower estimate follows because transport to the kernel away from the even collision retains just one parity of the source grid. Eligible lifts are separated by at least 2M. For the upper bound we prove that every sufficiently long interval of this parity class contains many eligible lifts, uniformly in its location.

## Only one or three forbidden classes

At p≥5 translate the colliding roots to 0 and h, and write r for the third root and v for the translated lift coordinate. Then p divides h and v, and r is a unit. Put a=v/p and b=h/p. The four conditions for **extra** vanishing, modulo p, are

| Curve | Excluded equation |
|---|---|
| Source | 2a=b |
| Quotient by r | 2a=b |
| Quotient by 0 | a=8b |
| Quotient by h | a=−7b |

Indeed the source Z/96 is 2(h²−hr+r²)v−(h+r)hr. For a quotient by k with remaining roots i,j use the [quotient formula](../213/Quotient.md) with B=2k−i−j and T₀=2v−i−j. Then Z′/192=T₀(4B²−3(i−j)²)−B(i−j)². After dividing each expression by p and reducing, the four left sides minus right sides in the table have respective multipliers r², 16r², 2r², 2r². All frame changes at two are units here.

On the selected parity progression u=u₁+2Mk the slope of a in k is 2M/p, a unit. Thus there are exactly ρ_p=1 forbidden classes if p² divides the gap or p=5, and ρ_p=3 otherwise. In particular ρ_p/p≤3/7. Neither the other two dyadic kernels nor any good prime imposes another condition on k.

## An elementary interval sieve

We include the argument to keep the size of the interval independent of the factorization of LRH. For large X put z=X² and let I contain T consecutive integers k with T≥X^1050. For the bad primes from 5 through z put

    V = ∏(1−ρ_p/p).

We claim at least TV/2 integers in I avoid all forbidden classes, including those above z. The large exponent is for convenience.

Partition primes up to z into blocks z^(1/2^(i+1)) < p ≤ z^(1/2^i), starting with i=0. There are O(log log z) nonempty blocks. Each block has Σ ρ_p/p≤12. In fact, for upper endpoint y and m=floor(log₂ y), the dyadic bands (2^j,2^(j+1)] needed have max(2,floor(m/2))≤j≤m. The product of primes in such a band divides the central binomial coefficient of order 2^(j+1), so the sum of their reciprocals is at most 2/j. Summing gives at most 4. Since ρ_p/p≤3/7, each block product V_i is at least exp(−24). Thus V≥(log z)^(−O(1)).

For each k let n_i count its forbidden hits in block i, let E_i indicate n_i=0 and set

    K_i=128+2i,   U_i=Σ_{j=0}^{K_i} (−1)^j binom(n_i,j),
    W_i=binom(n_i,K_i+1).

The alternating binomial identity gives 0≤E_i≤U_i and U_i−E_i≤W_i. Telescoping the difference of the products gives

    ∏ E_i ≥ ∏ U_i − Σ_i W_i ∏_{j≠i} U_j.                          (2)

First average the right side over independent uniform residues. The mean of U_i lies between V_i and V_i+ε_i with ε_i=12^(K_i+1)/(K_i+1)!, since the mean of W_i is an elementary symmetric sum bounded by ε_i. We have exp(24)ε₀<1/1000 and ε_(i+1)/ε_i<1/2. Factoring out the product of the means of U_i gives a lower bound of (1−Σ ε_i/V_i)V>0.99V.

To pass to I expand (2) into products of hit indicators at distinct primes. In any term the product d of the primes is at most

    z^(Σ_{i≥0}(129+2i)/2^i) = z^262.

Each subset occurs at most once because the correction terms exceed the truncation in exactly one specified block. By CRT a term has ∏_{p|d}ρ_p≤d residue classes modulo d. Its count differs from T times its independent mean by at most d. Hence total error is O(z^524)=O(X^1048), which is o(TV). There are O(X) bad primes since LRH≤H³. Primes above z together remove O(X(T/z+1))=o(TV) further integers. This proves the claim.

Take an interval of ceil(X^1050) indices centered as closely as possible on (F−u₁)/(2M). Every lift there has size O(X^1050 AM/H), and at least two qualify for large X. For bounded heights, CRT gives infinitely many eligible lifts for each of finitely many curves. Enlarging the constant proves (1).

## What the estimate rules out

The smooth product construction in round 11 gives arbitrarily large heights with M/H≤exp(−c₀√X/log X) for some c₀>0. The AHE14 bound A=O(1+X) makes the conductor ratio πAM/H tend to zero. The interval above supplies a growing number of eligible lifts of size at most exp(−c₁√X/log X), for any fixed 0<c₁<c₀ and sufficiently large heights in this family. These are interior by exterior exclusion. Consequently no fixed positive size threshold forces even one extra vanishing digit for arbitrary lifts, even under strict deficit and integral transport to all three targets.

More sharply, on any sequence with H tending to infinity,

    log N=o(log H)   if and only if   S₂=H^(−1+o(1)).

Thus a uniform power saving S₂≥H^(−1+η) for some η>0 and all sufficiently large heights is equivalent, allowing a change of η, to N≥H^η on this high-dyadic family. It would already require a weak radical bound. This equivalence does not settle whether the nearest lift can lie exceptionally close to F. The sieve controls intervals much longer than a single grid step.

The [Lean identities](../../formal/JointDigits.lean) verify the polynomial expansions. The [finite replay](check.py) checks the classes against raw quotient coefficients, the product lower weight and numerical tail constants. Neither establishes the global sieve by formal verification.
