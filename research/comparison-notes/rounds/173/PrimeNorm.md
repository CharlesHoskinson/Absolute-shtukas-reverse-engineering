# An additive square-root error for the minimum prime norm

Local proof for review. All weights here use [Pasten's norm](https://arxiv.org/pdf/2106.16165v3#page=2). The weighted norm in [the preceding calculation](../172/Differentials.md) is smaller.

Let a+b=c be coprime and positive, c>2. Exclude triples containing both 1 and a prime, as in Pasten's Conjecture 1.2. Put R=rad(abc). Assign integers w_p at the primes of abc, zero elsewhere, and put
$$
 D(n)=n\sum_{p\mid n}v_p(n)w_p/p,\quad W=aD(b)-bD(a).
$$
Require D(a)+D(b)=D(c). Write T for the minimum of max |w_p| with W nonzero. Write Δ for the positive generator of the integral Wronskians. With S(n)=sum of v_p(n)/p, put
$$
 \sigma=\min\{S(ab),(c/b)S(ac),(c/a)S(bc)\},\qquad L=\Delta/(ab\sigma).
$$

**Claim.** Uniformly on the stated domain,
$$
 L\le T\le L+c^{1/2+o(1)}.
$$
In particular the existence of a power saving in Pasten's norm is equivalent to a fixed positive power lower bound on Rσ. On the subfamily a,b>1 this is equivalent to a polynomial radical bound with *any* finite exponent. The proof gives no such bound on arbitrary triples.

## The two inputs and their normalization

[Laniewski and Müller, Lemma 4.1](https://arxiv.org/pdf/2610.26490v1#page=3) give the integral image, and [Proposition 4.4](https://arxiv.org/pdf/2610.26490v1#page=5) gives the real operator norm. For clarity, if g(n)=gcd of n v_p(n)/p over p dividing n, with g(1)=0, the three D values range independently in g(n) times the integers before imposing additivity. The gcd of the two-row minors for additivity and W, divided by the gcd of the first row, gives Δ. In particular abc/R divides Δ by divisibility of W at each prime using the three pairs.

For W=Δ the three rates D(n)/n have fixed differences of magnitudes Δ/(ab), Δ/(ac), Δ/(bc) respectively. They vary by a common translation. A real bound t on each weight allows each rate independently in [−t S(n),t S(n)]. The intervals for the common translation intersect exactly when each pair intersects, giving the minimum L. This proves the lower bound and real attainment. At a unit the interval is a point.

For n>1 put r=rad(n), h(n)=g(n)r/n and let G be the lcm of these h(n) over the nonunit entries. Then G is subpower uniformly. Indeed h(n) divides
$$
 v_{p_0}(n)\prod_{p\mid n,\ p\mid v_p(n)}p
$$
for any prime divisor p₀, by testing the gcd at p₀ and at each other prime. For fixed B, the factors p>B contribute log at most (log n)/B. The rest cost a constant depending only on B, apart from the initial exponent ≤ log₂ n. Let B grow after taking the limsup.

Also Δ ≤ G abc/R. Choose u divisible by rad(a)rad(c) with c−u divisible by rad(b)rad(c) by CRT. The rates (c−u,−u,a−u)/R satisfy additivity after weighting by a,b,c, have denominators dividing the respective radicals and give W=−abc/R. If an entry is 1, subtract its integral rate from all three. Multiplying by G realizes all rates by integer weights by Bézout. Thus
$$
 c/(R\sigma)\le L\le Gc/(R\sigma).
$$

## Rounding when the largest prime P is moderate

Start with integral weights giving W=Δ. If every entry exceeds one, adding G to all rates preserves integral realizability since each g(n) divides nG. Choose a multiple of this shift so the rates are within G/2 of the real minimizer. If an entry is 1 the rates agree already. For each n>1 add a common real number to its optimal weights to match its selected integral rate exactly. This costs at most G/(2S(n)) ≤ GP/2 in norm.

For each prime choose its integral weight congruent to the selected integral solution modulo p and within p/2 of the adjusted real weight. The missing rate N is now integral, has magnitude at most log₂ c /2 and belongs to the integer span of the exponents e_p=v_p(n). Fix one exponent e₀. Modulo e₀ reach N by adding the others at most e₀−1 times, since the reachable residues form a subgroup and a shortest path has no repetition. The remaining multiple of e₀ needs coefficient of magnitude at most |N|/e₀+log₂ c. Correcting weights by p times these coefficients restores the rates exactly. The total norm is at most
$$
 L+P(G/2+1/2+2\log_2 c).
$$
This proof preserves the primitive Wronskian and works even on the excluded unit triples.

## Large prime

Take Q=ceil(3 sqrt(c log₂ c)). If P≤Q the preceding bound suffices. Otherwise P occurs to exponent one. When all three entries exceed one choose one prime from each, including P. With a unit, the entry containing P is composite by the exclusion, so choose P and another prime from it and one prime from the other nonunit entry.

Restrict the additivity form to these three weights. Each coefficient has magnitude ≤ c log₂ c. On the cube of integers from 0 through Q it takes at most 1+3Qc log₂ c values, fewer than the number of points. A collision gives a nonzero relation with sup norm ≤Q.

If W vanished, all rates would be equal. With three nonunits their common value is integral by coprimality of the chosen prime denominators. Its value w_P/P forces zero, and then every chosen weight vanishes. With a unit the common rate is zero directly. Reducing the two-prime equation at P forces P to divide w_P, again impossible unless all weights vanish. This proves the claim. This branch need not attain Δ.

## Consequences and scope

For a,b>1 each pair i,j has S(ij) ≥ 2/sqrt(R), by choosing a prime in each entry. Thus T ≤ c^{o(1)}(sqrt(c)+c/sqrt(R)). Conversely σ ≤ S(ab) ≤ log₂ c. This proves the asserted equivalence on this subfamily.

On Pasten's full domain, if c is bounded by a constant times R^m with 1<m<2, then every pair has S(ij) at least 1/sqrt(c). For a unit this uses compositeness of both other entries. Hence every exponent η>3/2−1/m works for T, improving the sufficient threshold 1−(2−m)/(4m) in [Pasten, Theorem 4.5](https://arxiv.org/pdf/2106.16165v3#page=11) under the same hypothesis. This compares the displayed implications only. No priority claim is intended.

The residual unit case for an arbitrary polynomial radical hypothesis is precise. Order it as 1+b=c. If neither b nor c is a prime power, each has a prime ≤ sqrt(R), so the nonunit estimate still holds. If one is p^e, then R S(p^e)=e rad(other). Under c ≪ R^m, exponents e≥2m give rad(other) ≫ c^{1/(2m)}. Thus the remaining tests are polynomial growth of rad(p^e ± 1) for the finitely many integers 2≤e<2m on the eligible triples. For even e and minus sign the hypothesis applied to (p^{e/2}−1)+2=p^{e/2}+1 after dividing by the gcd gives this growth directly. No assertion for all other signs follows here.

The estimate controls the arithmetic differential. It does not establish a lower bound for the real Hodge functional, identify a marked operation or supply independent P0 review.

## Why a rounding argument is needed

For 8+9=17 the Wronskian generator is 12 by the minors formula. Use the values S(8)=3/2 and S(9)=2/3 and S(17)=1/17. The three candidates are 13/6, 53/18 and 37/24. Thus σ=37/24 and L=4/37. Additivity is 12w₂+6w₃=w₁₇. With weights of absolute value at most one the right side must vanish, forcing both remaining weights to vanish. The choice (1,−2,0) gives T=2. Thus even the ceiling of L can underestimate T.
