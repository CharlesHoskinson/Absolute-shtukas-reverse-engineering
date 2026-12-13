# How many orders must carry large repeated primes?

Local deduction for H-004, pending independent review. We use the [two valuation estimates](../206/Support.md) derived from [Stewart, Lemma 5](https://arxiv.org/pdf/1008.1274v1#page=8). The order calculation gives a lower bound on a radical under a sparsity hypothesis. It does not establish that hypothesis.

## The arithmetic statement

Let A>B≥1 be coprime, h=log A, and C=A^g±B^g. Allow the bases to vary. Take V=1. If A=a^u, B=b^v with a,b≥2, we can instead take

    V=max(1, h/(log a log b log(2 max(u,v)))).
    Y(z)=√z exp(log z/(208 log log z)),      P=Y(g²V).

Suppose g→∞ and, for some fixed ρ>0,

    Σ_{q prime, q|g, q≥√(log g)} 1/q ≥ ρ.                              (1)

This includes the products of all odd primes up to a growing bound. Indeed for that choice log g is asymptotic to the bound by the prime number theorem, and partial summation gives a limiting reciprocal sum of log 2.

Fix K≥0. Delete any set of at most (log g)^K multiplicative orders. Uniformly in these choices and both signs,

    Σ_{p|C, p>P, ord_p(A/B) not deleted} v_p(C) log p ≥ c(ρ,K) g h.     (2)

In particular, fix M≥1. If primes p>P with v_p(C)>M occupy at most (log g)^K distinct orders, then

    log rad(C) ≥ c(ρ,K) g h/M.                                         (3)

This permits arbitrarily high multiplicity at all primes of the deleted orders. To prove (3), delete precisely those orders in (2). There is no bound needed on the number of primes within one order.

For v₂(ABC) between one and three, H=max(A^g,B^g,C) and s the full log minimum over the low dyadic reference fields, (3) gives s≥−δ h_F−O(1) for some δ<2. Indeed log H=gh+O(1), the odd radical loses at most a factor two and [AHE35](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/20-ten-stable-fields-and-dyadic-cost.md) gives s=log rad_odd(ABC)−2h_F+O(1). Here 2h_F≤log H+O(1). Thus along any failure sequence in (1) with log rad(ABC)=o(gh), for **every** fixed M and K the count of orders above must eventually exceed (log g)^K. No such conclusion for prime g follows from (1).

## Uniform estimate at each order

For d→∞ the primitive part of the homogeneous cyclotomic value satisfies

    Σ_{ord_p(A/B)=d, p>Y(d²V)} v_p(Φ_d(A,B)) log p
        = (1+o(1)) φ(d) h.                                            (4)

The error is uniform in the bases. First,
log Φ_d(A,B)=φ(d)h+O(τ(d)h) by Möbius inversion, since
1/A ≤ 1−(B/A)^j ≤ 1 for j≥1. Here τ counts divisors, τ(d)≤2√d and d/φ(d)≤1+log₂ d by bounding the i-th distinct prime below by i+1 and telescoping.

For an odd prime of order e, the excess valuation in A^(et)−B^(et) over its value at e equals v_p(t). Möbius inversion therefore puts the initial valuation in Φ_e and one further copy in each Φ_{e p^i}, i≥1, with no other contributions. At two, for odd A,B the same calculation from the two-adic lifting formula gives one copy at d=2^i for i≥2 and none at other d>2. Thus the nonprimitive part for d>2 divides d. See also [Stewart, section 6](https://arxiv.org/pdf/1008.1274v1#page=16).

For primes of order d we have p≡1 mod d. Write G(p)=p exp(−log p/(52 log log p)). By round 206,

    v_p(A^d−B^d) ≪ (h/V) log(2d) G(p).

Use its first estimate when V=1 and the second at exponents du,dv otherwise. We may replace 52 by any fixed c strictly between 7e² and 52 for large p, as shown there. Put Z=d²V and Y=Y(Z). At most Y/d primes qualify below Y. By eventual monotonicity their total logarithmic contribution divided by φ(d)h is at most a constant times

    (d/φ(d)) log(2d) log Y · (Y²/Z) exp(−log Y/(c log log Y)).

With z=log Z the logarithm of this expression is at most
(1/104−1/(2c)+o(1)) z/log z, tending to minus infinity. This proves (4).

## Passing to a common cutoff

Use N=g for the difference and N=2g for the sum. In the first case take all d|N. In the second take just d|N with d not dividing g. These are exactly the cyclotomic factors of C. The weights φ(d)/g sum to one in either case. With t=N/d, each odd prime power q^i dividing g has probability q^(−i) of dividing t, and divisibility by distinct odd primes is independent. Indeed the weights are the order distribution of a uniform residue in the additive group modulo N, conditioned in the sum case on the residue being odd. The event q^i|t says the residue is divisible by q^i.

As in [round 190](../190/Moving.md), the expectation of log t is O(log log g). The two-part costs at most log 2 in expectation, and the odd contribution is bounded by Σ_{q|g} log q/(q−1). Split at log g and use the prime number theorem below the split and Σ_{q|g} log q≤log g above. Hence t≤exp((log log g)²) except for o(1) of the weight. On these retained orders, d≥g exp(−(log log g)²). In (4) we can use P in place of Y(d²V). Indeed for z=log(g²V) the factor P²/(d²V) introduces at most 2(log log g)² extra in the logarithmic bound, absorbed by the strict negative coefficient of z/log z. In particular without (1) the total mass at p≤P is already o(gh), since the retained primitive contributions sum to (1−o(1))gh and log C≤gh+log 2.

## Surviving the deletion

Choose an integer k>2K. For large g partition a subset of the primes in (1) into k disjoint groups each of reciprocal sum at least ρ/(2k). Greedy selection works since the largest summand tends to zero. The probability that t contains a prime from each group is at least

    λ=(1−exp(−ρ/(2k)))^k > 0

by independence. On this event t≥(log g)^(k/2), so each individual weight is at most 2/(log g)^(k/2). Removing the exceptional large t and the deleted orders leaves at least λ−o(1) weight. On each surviving order the primitive logarithmic mass above P is at least φ(d)h/2 for large g by (4) with the common cutoff. Distinct orders use disjoint primes. This proves (2), for instance with c(ρ,K)=λ/4.

## An improvement for the moving cubic

In [round 190](../190/Moving.md) take t a multiple of four, n=t(4t−1), m=t(2t−1), D=3^n, j=5^m. For 4AB=3^(2n)−5^(2m) take g=2t. For 4C/3=3^(2n−1)+5^(2m) take g=2t−1, since 2n−1=(2t−1)(4t+1). In each expression the two bases after extracting g have original exponents comparable to t. Thus V≍t/log t. The common-cutoff calculation, which needs no hypothesis (1), removes the full prime powers up to n^(3/4) from ABC at cost o(n). Indeed g²V≍n^(3/2)/log n and the exponential factor in Y eventually absorbs the logarithmic loss. The earlier separate cutoffs were n^(1/2+o(1)). This concerns the conductor factors only, and does not prove the coefficient-one comparison.

[Lean](../../formal/OrderMass.lean) checks the finite weighted deletion inequality. [Integer checks](check.py) cover the two order measures, independence, exceptional primes and both factorizations. The analytic estimates and their Hodge application are paper arguments.
