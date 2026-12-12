# Round 13. Effective cost of allowing different horizontal values at different primes

## Scope and conclusion

Keep the primitive positive L+R=H and the [three Legendre charts](../012/Result.md). Let B be LRH stripped of 2 and 3. For every p≥5 dividing B, assume a root of a common nonconstant polynomial G in Z[U] agrees with the regular horizontal line in the specified chart. The root may be chosen separately at each p, in an algebraic closure of Q_p. Write

    h=log H,  s=log B,  G(U)=a ∏(U−αᵢ),   T=|a| ∏ max(H,|αᵢ|),

where the last product uses complex roots counted with multiplicity. For s≥20000 we prove

    log T ≥ s² / (20000 (1+log s)).                                      (1)

The bound is effective in the actual gaps. It holds for exact matching or the explicit finite depth below. With h sufficiently large it gives effectively log T ≫ h²/(1+log h)³, or ineffectively log T ≫ h²/(1+log h) by the [fixed-place theorem](../001/Result.md). In particular no fixed number of algebraic choices of bounded degree and polynomial height suffices for arbitrarily large H. For a primitive minimal polynomial of degree n and root α its contribution to log T is at most n(h+h_abs(α)), where h_abs is the absolute logarithmic Weil height. At finite precision a single integer of unrestricted height can always match all the residues by CRT. For rational candidates uᵢ=aᵢ/vᵢ with max(Hvᵢ,|aᵢ|)≤H^A, vᵢ positive, take the product of vᵢU−aᵢ. Their number must be at least s²/(20000 A h (1+log s)).

The application is to the fixed regular horizontal complement. We do not assert that the global geometry must choose such lines, or that unconstrained adelic data are excluded. This is a lower bound for the complexity of representing local choices, not for the physical Hodge minimum.

## Local contact and elimination

Take any N≥1 and [the auxiliary polynomial F](Order.md) of weight w=6N, contact m≤r≤R, coefficient bound X and leading coefficient b with 1≤|b|≤J. Define

    P(U)=F(H+L−3U, H²−HL+L², (H+L)(2H−L)(H−2L)/2).

This is integral of degree ≤w. At p|B put d=v_p(B), with valuation normalized by v_p(p)=1. Require agreement with the flat chart through modulus p^((2R+2)d), R=w(w+1). By [Round 12](../012/Result.md) this means the first slot agrees with λE₂(q) to that depth, the others are λ²E₄(q), λ³E₆(q), λ a unit and v_p(q)=2d. The selected root is integral at this place because the affine change of variable has unit slope and integral translation.

Call p good if v_p(b)<2d. At a good prime the selected root β satisfies

    v_p(P(β))=2rd+v_p(b)<(2R+2)d,

since later series terms have valuation ≥2(r+1)d. In particular P(β) is nonzero. The product of p^d over the other tested primes is at most √J. This exception budget concerns one common polynomial F and is paid just once.

Factor G into primitive irreducibles over Q, omitting content. Retain only factors g containing a selected root for at least one good prime. None divides P. For each such factor of degree n and leading coefficient c, use the nonzero integer

    I_g=c^w ∏_(g(α)=0) P(α).

This is the usual resultant multiplied by the missing leading coefficient power if deg P<w. At any prime the negative valuations of the other factors cannot erase the contribution of a selected integral root. Indeed the minimum coefficient valuation of a product is the sum of the minima, by scaling each polynomial to have a unit coefficient and reducing. Applied to the split primitive g this gives v_p(c)+Σ min(0,v_p(α))=0. Each P(α) has valuation at least w min(0,v_p(α)), and the selected term adds at least 2rd to this estimate. The roots in this argument range over all roots of g in a local splitting field, without requiring the whole polynomial to split over Q_p.

At infinity put C_F=K X 5^w. Then |P(α)|≤C_F max(H,|α|)^w by the three slot bounds in Round 12. Multiplying the integers over retained factors once each gives, with D=deg G,

    2m(s−(log J)/2) ≤ w log T + D log C_F.                            (2)

If there are no good primes the left side is nonpositive and the empty product works. The argument also works for any selected subset of primes by replacing s by the sum of their d log p. In particular the fixed exceptional set need not be known to compute this local-budget inequality.

## Explicit optimization

From [the definitions](Order.md), m≥N²/2, K≤4N², m+1≤5N² and R+1≤43N². Thus

    log C_F ≤ log J ≤ log(32N⁴)+6N log(504²·(5·43)^7·N^28)
                      ≤ 400N(1+log N).

Choose N=floor(s/(1000(1+log s))). For s≥20000 the quotient is ≥1 and N≥s/(2000(1+log s)). Then log J≤0.4s, and s≤3h. Since D h≤log T, the right side of (2) is ≤8N log T. The left side is ≥0.8N²s. This proves (1). The depth condition above can be replaced by a power-orbit chain with at least (2R+2)d−1 steps at the same precision under the exact hypotheses of [Round 5](../005/Result.md).

## Effective conversion to H

Here B strips only 2 and 3. Swap L,R for this estimate alone to make L≤R. If B≥H/2 there is nothing to prove. Otherwise R and H each have a prime divisor from {2,3}. By coprimality they use opposite primes, and L is prime to 6. Thus L≤B and R/H=2^i 3^j b₁/c₁ with b₁,c₁ positive stripped parts at most B and |i|,|j|≤2h.

Use the real degree-one case of [Bugeaud, Mignotte and Siksek, Theorem 9.4, p.16](https://arxiv.org/pdf/math/0403046#page=16) on R/H−1=−L/H. Take the two prime bases and the single rational base b₁/c₁ if different from one. Use modified heights log 2, log 3 and log(2B) for the latter. With at most three bases the numerical coefficient including the two fixed heights is <10^12. This yields for h≥1 in both cases

    s+log 2 ≥ h / (1+10^12(1+log(2h))).                              (3)

Indeed h−log L≤10^12(1+log(2h)) log(2B). Thus (1) applies eventually with an effective threshold and gives the claimed rate. Unlike a conditional abc exponent, this uses a logarithmic loss and controls only the product stripped at two fixed primes. It gives no polynomial lower bound on the radical.

The [sharper order bound](Order.md) allows (R+2)d in the local congruence and (R+2)d−1 in the power chain with the same constants. Here R names the auxiliary order budget, independently of the right gap.

## A numerical cutoff and a test with nonintegral conjugates

For h≥10^40 put l=1+log(3h). From (3) we get s≥h/(4·10^12 l)≥20000. Since 1+log s≤l, inequality (1) gives

    (log T)/h ≥ h/(3.2·10^29 l³) > 30000.

Indeed l<100 at h=10^40 and h/l³ is increasing there and thereafter. In particular no collection of at most 30000 interior integers can supply all the required choices at such heights. The cutoff is a proof of effectivity and is far beyond a practical search. Together with the Round 1 finite exclusion this leaves a large interval of heights unclassified even for one integer. The depth here grows with s. This does not make the lower fixed-depth result of Round 12 effective.

[check.py](check.py) takes L=5, R=176 and H=181. It computes the flat Riccati series by recurrence, then uses the Chinese remainder theorem to prescribe an integral local root of one irreducible quadratic aU²+U+c with a=5·11·181 and c>0. The derivative is a unit at each tested prime, so the root lifts and the other root has valuation −1. For depths 6,9,15,24 it checks the [Round 12 cubic](../012/Result.md) at all three charts and computes its Sylvester determinant against that quadratic. The [resultant valuations source](check.py) are 6,4,4. These finite tests illustrate the valuation accounting, independently of the asymptotic constants.

[AlgebraicBudget.lean](../../formal/AlgebraicBudget.lean) verifies six algebraic steps. The analytic comparisons, polynomial existence argument, Gauss valuation identity and Matveev input remain outside Lean. [Order review](order-review.md) and [budget audit](audit.md) are internal readings. The numerical cutoff above was added after those readings.
