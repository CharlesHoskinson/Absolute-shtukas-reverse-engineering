# Fixed weights beyond four

This is a deduction from the same upstream arithmetic inputs as [Obstruction](Obstruction.md). Fix a retained even k≥4 and put r=k+1. Use CB28, CB39, AP65, AP70 and CB98 at that weight. For the real conclusion assume the comparison

    log covol(M_k) = log R_* − h + O_k(log(2+h))

and a boundary evaluation metric within O_k(log(2+h)) in log norm of the CB98 benchmark. This includes weight four via CB41 and, on their stated domains, each fixed k with k/2+1≥2³² via [CB43](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/24-growing-weight-real-rank.md) with the CB100 correction. For clarity the sign on the norm difference does not matter in this bound. On the family below the three valuation witnesses give the required two-sided finite comparison with bounded denominators except for the varying witness depth K, costing at most log K=O_k(log(2+h)) by AP20. No intermediate-weight real-rank claim is needed.

Then along an infinite sequence depending on k,

    log I ≥ 2h/r − O_k(1),
    deg D ≤ −5h/(3r) + O_k(log(2+h)).

The prime-index argument remains entirely finite if no real hypothesis is made.

## Finding a fixed prime for the progression

Let l be any prime divisor of the odd integer r. Choose a prime P dividing 1+r+...+r^(l−1). This sum is odd, and is 1 modulo every divisor of r. Hence P is odd and P does not divide r. Also r cannot be 1 modulo P, since this would imply P divides l. Thus the order of r modulo P is l. Taking n₀=2r/(r−1) in the residue field gives a root of

    F(n)=n^r−(n−2)^r

with neither base zero. Its derivative is nonzero since the ratio r has order l dividing r but not r−1. For K=P^j, let q=P^(K+1) and choose a lift with ord_P F(n)=K. Such a residue modulo q exists by successive simple-root lifting to modulus P^K and then avoiding the single root lift. Require n odd.

## The loss

Apply the [varying progression sieve](prior.md) with P in place of 11. Its proof only uses an odd prime power and invertibility of the two bases modulo that prime. Thus we may take n in (N/2,N] with both n and n−2 squarefree, where N=10⁶ q^(3/2). Here K is odd and N is integral. The sieve for the shifted base only needs n−2≤N. In particular K log P=(2/3)log n+O_k(1).

Use A=(n−2)^r, B=F(n), C=n^r. The three witness depths r,K,r are units at all coefficient primes outside a fixed set containing divisors of r and P. Exclude also the small primes and the fixed weight denominators of the local results. Then at every remaining prime dividing n(n−2) the matching depth is exactly k+1. The critical reduction of X is nonzero on the bottom, Z has only bottom reduction, and the bottom cohomology modulo p has dimension one for p>k+2. The [same argument](Obstruction.md) forces a_p=0 and t_p≥1 on these primes. The excluded part of n(n−2) is bounded. Hence log I≥log(n(n−2))−O_k(1).

Finally B≤2r n^(r−1) and its radical is at most B/P^(K−1). The active radical is at most twice n(n−2) times this last bound. CB98 therefore gives

    deg D ≤ (r−1)log n − (K−1)log P − r log n + O_k(log(2+h)),

which proves the assertion. A theorem requiring a sublinear lower bound at *every fixed weight* is obstructed. The quantifiers do not exclude choosing weights adaptively or combining several weights with a controlled aggregate error.
