# Round 3 — How sparse are inexpensive interior lifts?

Use the ordered high-dyadic [AHE14 grid](../../Grid.md) throughout, with B and the point price J from [Round 2](../002/Result.md). The constraints defining J belong to the fixed-frame comparison experiment. No implication from an absolute shtuka to those constraints is known here.

## A bound at arbitrary height

Fix 0≤η<1 and C≥1. Among all primitive ordered triples of height H≤X, the number admitting an interior grid lift with J≤C H^η is

    O_{C,η}(X^(η/2) (1+log X)^3).

This counts triples, with no real-size cutoff. For η<1/2 the same estimate counts lifts. For every η<1 the lift count is O_{C,η,ε}(X^(η/2+ε)) for every ε>0. Thus for bounded J even the number of lifts grows at most as a power of the logarithm. Sparsity does not exclude an infinite exceptional sequence.

**Reduction.** At each stripped gap n*, its square divides J times the corresponding midpoint difference from the [three-chart table](../../phase2/Report.md). This follows prime by prime from the truncated valuation identity. If H is prime to 6 then 2u−H is odd and nonzero, forcing H<J. If R is prime to 6 then 2u−H−L cannot vanish since d(H)>1 divides H and u but is coprime to L. Thus H²/4≤R²<2HJ. Both cases give H<(8C)^(1/(1−η)). Otherwise R=A b and H=D c where A,D are in either order positive powers of 2 and 3, bc is prime to 6 and L is prime to 6. Since B²<JH² and B=Lbc,

    0 < c/b − A/D = L/(Db) < T/b²,    T=√C X^(η/2).

For each of O((1+log X)²) power pairs and each block Q≤b<2Q with Q a power of two, these reduced fractions lie in an interval of length T/Q². Distinct fractions are separated by at least 1/(4Q²) by the integer determinant. Each fraction fixes one triple. Summing over the blocks gives the stated triple count by elementary means.

**Multiplicity.** For fixed J the three midpoint conditions determine u modulo B²/J by coprimality and oddness. For different prices J₁,J₂ the difference of lifts is divisible by B²/lcm(J₁,J₂). By [Round 1](../001/Result.md), B>H^(1−δ) eventually for every fixed δ>0. Hence for η<1/2 choose 2δ<1−2η to obtain uniqueness even across prices. For η<1 choose 2δ<1−η to obtain uniqueness per price. There are at most τ(B²) prices since J divides B². For any θ>0 the elementary bound τ(N)≤constant(θ) N^θ follows from e+1≤2^e≤p^(θe) for sufficiently large primes and bounded (e+1)/p^(θe) at each smaller prime. Use B²≤H^6 and absorb the logarithms. The multiplicity argument has an ineffective threshold.

## Exact classification for J≤5 and H≤2^256

There is exactly one ordered interior lift in this range,

    (L,R,H,u)=(1,80,81,21),   j/D_grid=7/27,   J=5.

Here B=5 and F′(21)=−2040, divisible by 5 but not 25. The [certified grid](../../hodge-grid-4194304.tsv) puts its real size strictly between 0.82352370 and 0.82352371. It is therefore a genuine subunit example. The zero-cost case J=1 is absent as in Round 1.

[Exact search](census.py) · Run record. The direct grid check through 2,048 also covers all omitted heights H<40. In the power-pair case take T=√5. Write p/q=c/b, so the positive error h=Dp−Aq obeys qh<TD. If q≥D then h is 1 or 2 and q is fixed modulo D. Otherwise use the [continued fraction basis](../001/Result.md) with last convergent P/Q satisfying Q≤q and successor denominator aQ+Q₀>q. With the notation there, |l|<T+1 gives |l|≤3. Set v=m+lρ=q/Q and W=t+ρ. Then 1≤v<a+ρ≤W and

    q |q A/D − p| = v |l − v/W| < √5.

For l=0 primitivity forces m=1. For l<0 or l≥2 one has v<√5, so at most the first two integers m starting at ceil(1−lρ) need testing. For l=1 one has v(W−v)/W<√5, giving min(v,W−v)<2√5. Consequently 0≤m≤4 or a−4≤m<a. The program filters these supersets by the exact squared inequality and checks coprimality. A separate direct fraction enumeration checks every coprime A,D with 1≤A≤67 and 2≤D≤54.

Since J is prime to 6, J≤5 is equivalent to J dividing 5. For each stripped gap n use the midpoint modulus n²/gcd(n,5). These moduli still include every prime in n. The reduced conditions at 2 and 3 are unchanged. The resulting progression enumerates all eligible u. At the largest cap 608,459 oriented triples reached this step. No independent review of this extension has yet been recorded.

## What this narrows

Within the finite range, any other interior lift requires J≥7. Beyond the cap the counting theorem limits the frequency of cheap lifts. Neither result controls the smallest real size on the remaining sparse set. A proof of a uniform global inequality still needs a geometric reason to charge J, a consistent real norm, and control of every exception.
