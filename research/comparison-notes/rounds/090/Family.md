# A bounded comparison that the diagonal cannot supply

Local proof pending independent review, using [Pairs](Pairs.md), [Quadratic](Quadratic.md) and the indicated IR65 inputs in [Lift](Lift.md). This gives an unconditional arithmetic family with an explicit map. It uses no estimate for Wieferich primes.

For every n≥1 put A=2^n and Y=64 A². There are at least Y/16 integers m in [Y,2Y) such that m is odd and squarefree and the squarefree part D of (Am)²+1 is at least A². For each of them use u=Am and x=(u+√(u²+1))² as in Quadratic. The point field is real quadratic and its discriminant grows without bound. Write h for the sup height. Then

    h=3 log A+O(1),   Γ=(2m),   R=log(2m),   δ≥log A.
    h−R=log A+O(1),   h−R−δ≤O(1).

In fact the last difference is ≤log((1+√(1+1/u²))/2). The reduced ideal formula holds because D is odd and coprime to u. Each prime dividing 2u gives contact at every place above it, and no other primes occur. These are tests on the three-marked projective line with no omissions.

Thus the explicit two-coordinate map of Quadratic, replacing 2 by 2m in the denominator, costs at most ½ log 2+O(1/u²). At N=1 the best diagonal map costs log A+O(1). At arbitrary N with primitive support fraction ≥exp(−o(h)), any diagonal map still costs at least h/3−o(h). For the IR65 rational-order comparison at weight one, the map of Lift using the same replacement costs at most log 2+O(1/u²) at **every dyadic level**. These bounds concern signed log norms, which can be negative. The construction supplies no uniform small map outside the certified family.

## Counting without a squarefree-values conjecture

There are Y/2 odd candidates. Those divisible by an odd square greater than one number at most

    Y Σ_{j≥1} (2j+1)^(−2) + √(2Y)
        ≤ (1/9+1/6)Y + √(2Y),

by comparison with the integral from 1 to infinity. For each fixed squarefree D≥2 there is at most one u in [AY,2AY) with u²+1=D b². Indeed for two solutions u₂>u₁ the quotient

    (u₂+b₂√D)/(u₁+b₁√D)

is a unit in Z[√D] of norm one, strictly between one and two since (u+√(u²+1))/u decreases. Its trace is an integer strictly between two and 5/2, impossible. Thus fewer than A² candidates can have D<A². Since Y≥256, subtracting both exclusions leaves more than Y/16. No distribution hypothesis on D enters.

## A certificate requiring no full factorization of the radicand

For a chosen odd squarefree m it suffices to exhibit a product of distinct primes ≥A² in total, each occurring to odd valuation in u²+1. This forces D≥A². The point and balanced frame use only the radicand, and the fractional ideal generator for the comparison uses its squarefree part. The finite checker uses full trial division only on small cases.
