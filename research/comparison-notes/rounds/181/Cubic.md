# Radical growth along cubic chains

Local deduction for review, using the [Mordell coordinates](../180/Mordell.md). Start with primitive signed a+b=c, a odd, b positive and either b or c of dyadic valuation 1, 2 or 3. Iterate on reduced fractions t_n=a_n/b_n, b_n>0, starting at a/b, by
$$
 f(t)=-\frac{(t+4)^3}{27t^2},\qquad t_{n+1}=f(t_n),\qquad c_n=a_n+b_n .
$$
Write rad for the product of distinct prime divisors of the absolute value. Uniformly in the starting triple,
$$
 \log\operatorname{rad}(b_N)\ge \tfrac14(\log 3)N^2-O(N),\qquad
 \log\operatorname{rad}(c_N)\ge \tfrac14(\log 3)N^2-O(N).
$$
The two supports are disjoint. This gives a bound on the length of a rational descent inside the family from the radical of the terminal triple. It does not control the height of a starting triple.

## The exact map

Suppress the index n. Put U=a+4b, V=a−8b and g=27 if 3 divides c, otherwise 1. Then
$$
 (a',b',c')=\frac1g(-U^3,27a^2b,-cV^2).
$$
Indeed U³−27a²b=cV². A prime common to U and 27a²b divides 6, and U is odd. If 3 divides U then a,b are units at 3, so exactly 27 cancels. Both U and V are odd, so the individual dyadic valuations of b and c are preserved. This covers both denominator choices in round 180. Also b'≥a²b, and when |a|=1 we have |a'|≥5³/27>1. Here b=1 and a=−1 is excluded by c≠0. Thus b_{n+2}≥9b_n and b_n≥9^{floor(n/2)}.

For p>3 a divisor of U or V is absent from abc and cannot divide both. A divisor of U goes to a' with triple multiplicity and then to b'' with sixfold multiplicity, which persists forever. A divisor of V goes to c' with double multiplicity and persists there. In particular primes contributed by these two factors at distinct times never overlap. Divisibility of b_N by p⁶ need not imply p divides the denominator q of round 180, since that normalization can absorb the entire sixth power.

## Size of a new prime

Work modulo such a prime p at time n. All earlier t_i including t_n are finite and outside {0,−1}, by persistence. Let s=t_0 modulo p, D=s²(s+1)³ and
$$
 E:y²=x³+D,\qquad P=(s(s+1),s(s+1)^2).
$$
This curve is smooth and T(P)=s for T=x³/D with T(O)=∞. On the curve T([3]P)=f(f(T(P))). To check this, the tangent formula gives x₂=9x⁴/(4y²)−2x, and the chord to the double gives
$$
 x_3=\left(\frac{3x²}{2y}-\frac{2y}{x_2-x}\right)^2-x-x_2.
$$
Substitution yields the identity (the checker takes x=1 by scaling, replacing y² by y²/x³). It is an identity of rational maps and hence holds also at exceptional points by extension on the smooth curve. The expressions after clearing denominators give the same identity in every characteristic p>3.

At the even time 2 floor(n/2) the point [3^{floor(n/2)}]P is neither O nor of order two. At the next even time the following holds. For V the orbit has reached −1 and stays there, so the point has order two. For U the orbit has reached 0 or ∞, so the point has order three or is O. Indeed f(0)=∞, f(∞)=∞ and at x=0 the horizontal tangent has triple contact. Consequently
$$
 3^{\lfloor n/2\rfloor+1}\mid \#E(\mathbf F_p)\le 2p+1.
$$
In particular log p≥(n/2) log 3−O(1). This step only uses the ordinary group law and the count of at most two ordinates per abscissa.

## Ensuring both contributions

A factor could be supported entirely at 3. We bound the total weight of these exceptions.

If v₃(U)≥3 then v₃(t')>0. The following valuation is negative and subsequently decreases by three each step. If v₃(V)≥3 then v₃(c)=2, v₃(U)=1 and v₃(c')≥5. Once v₃(c)≥3 the valuations of U,V are 1,2 and v₃(c')=v₃(c)+1. Thus at most one index has either valuation at least three.

Every other failure requires |U|≤9 or |V|≤9. On the real projective line take angular distance. The smooth map f has some absolute Lipschitz constant M≥2 by compactness. The forward images at positive times of S={−4,8} lie in {0,∞,−1}, separated from S by a fixed distance d>0. At a small-factor index n the distance of t_n from S is ≤9/b_n. For two such indices n<m sufficiently large,
$$
 d≤9M^{m-n}/b_n+9/b_m.
$$
Hence m−n≥κn for some absolute κ>0 and all sufficiently large n by the lower bound for b_n. The sum of small-factor indices below N is O(N) by geometric spacing, uniformly in the seed.

At each remaining n≤N−2 choose a prime >3 from each factor. Summing their separate log bounds proves the two assertions.

## Limit of the descent

Every image has a signed cube numerator since g is a cube. For example 3+2=5 has possible numerators 3 and −5 when the denominator is 2. Neither admits such a predecessor. The obstruction persists for an infinite family, taking a=m³+1 for positive even m, b=2. Both a and a+2 lie strictly between consecutive cubes. The remaining leg 2 is not a cube either. No permutation and sign choice admits a predecessor under this map. This leaves other maps open.

Conversely, a long chain alone cannot give the required polynomial radical estimate by the displayed bound. For instance start at t=1/2. Here 3|c, but v₃(c)=1. Direct iteration gives t₁=−27/2, after which v₃(t₂)<0. Once 3 divides b, the recurrence gives b'≥27b. More generally the projective cubic map has log height growth by a factor three up to bounded additive error, since the two homogeneous forms have no common real projective zero and g≤27. Together with b_n→∞ this gives log max(|a_n|,b_n) of order 3^n for a fixed seed. The quadratic lower bound in depth is far below that scale. A uniform estimate still needs information on multiplicities at first occurrence or another independent input.
