# Integral transport and a basis at depths k < d < p

Let k≥4 be even, p prime and d an integer with k<d<p. Then p>k+2 by parity. Use the ordinary symmetric coefficient T_q=Sym^k H_q(1), q=t², ord_p(t)=d, and its actual integral-image lattice L in the zero-projected-valuation subspace. Assume [CB25](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/15-cyclotomic-boundary-integral-lattices.md) for the graded lattices and [AP63.4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/37-monodromy-vertical-specialization.md) for rational positive moments, with its [AP67 audit](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/40-ap63-audit.md). For the final application impose the fixed good normalization of [CB39](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/22-marked-rank-two-arithmetic-quotient.md), including that α is a unit. The transport and basis themselves can use raw moments without α.

## Realization of the auxiliary classes

Write t=p^d ω v with ω in μ_(p−1) and v in 1+pℤ_p. Set t₀=p exp(log(v)/d), so t=ω t₀^d. Put q₀=t₀² and q_i=q₀^i. Choose a compatible tower of roots of q₀. Its i-th powers give the tower for q_i, and its d-th powers times ω² give the tower for q, since raising to p fixes ω². Thus the Kummer cocycles are exactly i and d times the same cocycle. In particular the maps from H_(q₀) fixing the top and multiplying the bottom by i or d are integral Galois isomorphisms. Compose the inverse of the first with the second. The resulting map H_(q_i)→H_q has bottom multiplier d/i, without choosing a fractional power in the geometric Tate uniformization. It induces an isomorphism on integral cohomology preserving top valuation. The compatible root choice also covers i=d if the two parameters differ by tame torsion. The even symmetric power removes a possible nonsplit quadratic sign.

On the rational Hodge-adapted frames the map is diagonal with multipliers (d/i)^j in grade j, 0≤j≤k. The filtered top lift is the unique Fil⁰ lift of the top generator in the rank-two Kummer module, hence maps to the corresponding lift. The bottom and final twist give the claimed multiplier. Equivalently both the Kummer period and its logarithm scale as in CB25. There is no further binomial translation when both source and target use Hodge frames.

One need not realize t₀^i as the parameter of a rational global triple. For each positive-depth h in ℚ_p use the odd signed sum of [AP34a–b](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/17-full-tate-moment-comparison.md) with half-nome h. Explicitly take

    X(h) = −α/(2k!) Σ_{l>0 odd} (P_l^+(h)−P_l^−(h)),

where the pushed multiplicative moments use top 2l and bottom 4. The map exists integrally since (±h^l)^4=(h²)^(2l). These finite traces are integral, their top norms are units, and the tail bound gives a convergent cohomology sum. Dropping the unit α is harmless. AP63.4 applies to each ±h^l, including arbitrary local auxiliary points. Its graded multiplier after pushing is (2l)^(k−j)4^j. Subtracting the signs leaves twice the odd polylogarithm terms. Grouping n=lm gives exactly

    X(h)_j = u Γ_j Σ_{n odd} σ_(k+1)(n) h^n / n^(j+1),
    u=2^k α/k!,      Γ_j=(−2)^j(k)_j.

This is [AP65.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/39-faithful-marked-quotient.md) for the moving difference. The identification with the actual normalized Eisenstein difference is needed only at the original point. Tame torsion was removed for the module comparison only. The target series must still use t itself.

## Exact lattice and the residual direction

Let B_i be the transported X(t₀^i) for 1≤i≤k. Adjoin B_(k+1)=p^(k+1)e_k, the bottom-axis generator in the Hodge coordinates by CB25. Put G_i=p^(−i)B_i as parameter vectors and G=(G_1,…,G_(k+1)). Each G_i has integral coordinates in the parameter cube. Modulo p the first k columns are

    u (t₀/p)^i (Γ_j (d/i)^j)_(0≤j≤k),

and the last column is e_k. Indeed (n−1)i>(j+1)ord_p(n) for n≥2 since p−1>k+1. The upper k rows form a Vandermonde matrix up to unit factors, because d/i are distinct nonzero residues. Hence G is unimodular on the parameter cube. The original columns B_i have determinant order Σ i=(k+1)(k+2)/2. By CB25 this equals the determinant order of L in those same coordinates. Inclusion and equal determinant prove that the B_i are a basis of L. The G_i individually need not belong to L.

The parameter vector p^(−d)X(t) reduces to a unit times (Γ_j) at node 1. None of d/i equals 1 modulo p. The coefficient on e_k after eliminating the first k rows is a unit, since apart from the unit factors it is the interpolation remainder ∏_{i=1}^k(1−d/i). The first k coefficients are units as well, by the Lagrange formula at 1. Consequently in the L-basis the coordinates of X(t) have orders exactly d−i, for 1≤i≤k+1. This gives

    ord_L X(t)=d−k−1,

and its primitive reduction lies on the bottom line. The penultimate coordinate after primitive division has order exactly one.

In CB39 write Z=C+A. The bottom C is an integral multiple of B_(k+1), possibly zero. The analytic A has all Hodge coordinates in p^(2d)ℤ_p by AP65.1 and the same strict estimate. Its order in L is at least 2d−k−1. Therefore H=X−rZ with ord_p(r)=d has the same order and primitive reduction as X. In the quotient by the saturated line of H, Z has order at least one. If C is primitive the order is exactly one, since eliminating the last coordinate of Z against the primitive H leaves the penultimate coordinate of order one and the analytic contribution there has order at least 2d−k. No primitivity assumption on C is needed for the lower bound. AP65.3 ensures nonvanishing. The image in the actual AP70 mixed lattice preserves divisibility, and here the valuation of η is the unit d so projection along the integral η also proves equality of the pure and mixed quotient orders.

The hypothesis p>d is used both in the isomorphisms and in separating node 1 from d/i. This proof makes no claim for collisions of those residues or a depth divisible by p. It compares local coefficient lattices and computes a primitive direction. It does not identify the auxiliary moving classes with global classes of the original triple.
