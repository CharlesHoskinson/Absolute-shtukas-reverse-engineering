# Round 7. Opposite Tate isogenies and the real unit boundary

There are two distinct results. At a split multiplicative prime we count exactly how often the unique transported line is admissible on cyclic quotients. At a real algebraic curve we exclude exact physical size one and obtain a terminating subunit count. The latter does not exclude zero. These statements do not identify a p-adic splitting with a complex one.

## 1. A correspondence with both orientations

Take a split Tate curve E(q) over a finite extension of Q_p, p≥5, with v(p)=1 and v(q)>0. Work over finite extensions containing the torsion needed at each level. Write b for the normalized flat class of [AKS37](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/103-marked-pencil-and-tate-hodge-interface.md) with periods (0,1) in the complex Tate presentation, and ω for the invariant differential. By the actual regular-model criterion, b+μω is a primitive reduced lift exactly when v(μ)>0. This remains the condition after extension, since the node correction in b is divisible by q and the reduced lattice uses the maximal ideal of the new field. We normalize the coefficient of b to one.

For degree p the two sorts of cyclic quotients are z↦z^p to E(q^p) and z↦z to E(q') for each (q')^p=q. See [Dokchitser and Dokchitser, Theorem A.1, page 19](https://arxiv.org/abs/1208.5519). The two cusp charts have pairs of Tate parameters (T,T^p) and (T^p,T). After reduction they exhibit the forward and reverse power relations. Both projections cannot be assigned the same orientation on these charts. No integral assertion about the intersections of global modular components is needed.

More generally, a cyclic subgroup of order p^n meets the roots of unity in order p^a. Put b₀=n−a. First quotient by that intersection via z↦z^(p^a). The remaining subgroup projects injectively to the rational period exponents modulo integers, with order p^b₀. Its generator with exponent 1/p^b₀ gives a target parameter q' satisfying (q')^(p^b₀)=q^(p^a). This also follows by composing the prime degree maps. In the normalized frames the actual pullbacks satisfy

    ω' ↦ p^a ω,         b' ↦ p^b₀ b.

For the second identity, in complex uniformization take the source cycles from 2πi and log q. Their images represent p^a times the first target cycle and p^b₀ times the second plus an integral multiple of the first. Pairing with the periods of b' gives the claimed identity. To use this on the Tate disk, one can work one prime step at a time. For the power map use parameters (T,T^p) and for its dual (T^p,T). The power map over the Laurent series field is the quotient by the roots of unity. The quotient and pullback in the algebraic Weierstrass bases are obtained by finite algebraic operations over the Tate expansions, for instance by the finite kernel quotient and normalization of its differential. The identities of their convergent complex germs therefore hold coefficientwise in characteristic zero. The dual follows also by composing to multiplication by p. Equivalently for the power map the kernel coordinates come from the convergent Tate parametrization at the nontrivial pth roots of unity. The same Tate formulas converge at the nonarchimedean point. This argument uses the standard Tate uniformization and de Rham comparison as inputs. The line identities are unchanged by a simultaneous change of sign on the target frame.

Since a line has a unique inverse image under the rational pullback, the required target coefficient is

    μ' = p^(n−2a) μ.                                        (7.1)

The maps have nonzero logarithmic variation and are horizontal in the pure frames. For example dlog q' = p^(2a−n) dlog q. The identity p^b₀ dlog q' = p^a dlog q checks horizontality on the ω column. These particular maps are isogenies. They do not replace Brox's two specified Legendre substitutions or provide the requested higher marked cups.

## 2. Exact failure count and the limits of density

For n≥1 the cyclic subgroups are the primitive vectors (i,j) of (Z/p^n)² modulo multiplication by units, in the basis of a root of unity and a root of q. The p-part of the order of their period projection is p^(n−a) where a=min(n,v_p(j)). The representatives (i,1) give p^n groups with a=0. The others are (1,j) with p dividing j. There are p^(n−a)−p^(n−a−1) with each 0<a<n and exactly one with a=n.

Fix a reduced source with finite v=v(μ)>0. From (7.1) the bad indices are a≥A=ceil((n+v)/2). Telescoping gives

    bad(n,v) = 0 if v>n, and p^floor((n−v)/2) if v≤n,
    total(n) = p^n+p^(n−1).

For μ=0 no group fails. These counts are over geometric cyclic subgroups and test the endpoint only. They do not impose admissibility on every intermediate quotient. The bad fraction decays at least as fast as p^(−n/2), yet the bad count tends to infinity for every fixed nonzero reduced coefficient. In particular density-one admissibility at growing level cannot pick out the flat line. Admissibility for every subgroup at an unbounded sequence of levels does force it. At a fixed level testing the unique multiplicative subgroup suffices for the universal endpoint requirement.

For an unramified source with v integral the universal test is exactly μ∈p^(n+1)O. Thus for x of depth d in [Round 4](../004/Result.md), testing all degree p^(2d−1) cyclic quotients forces the midpoint congruence. Here μ=(T−T_flat)/(12s_L) with s_L a unit. On the [ordered grid](../../phase2/Report.md) the required cusp normalizations at p≥5 use only units and at most an unramified constant extension. A rational lift satisfying this universal test for each active prime would have J=1 and is excluded through H=2^256 by [Round 1](../001/Result.md). This consequence does not require independently postulating compatible choices through a chain. It does require the universal endpoint test, which the reduced lattice alone does not supply.

The [finite check](branches.py) enumerates 653,528 subgroup representatives across 20 prime-power levels and compares the formula for 1,100 valuation choices including ramified denominators. [Record source](branches.py).

## 3. The real transport is an isometry

For an actual complex isogeny the area of a differential under pullback is multiplied by the degree, by integrating over the covering. Pullback respects the holomorphic and antiholomorphic summands. The ratio of their norms in any transported line therefore stays unchanged. This is the physical norm of [AHE2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md) for a specified lift. In the Tate coordinates the target area is p^(2a−n) times the source area, compensating for the coefficient factor in (7.1). This agrees with the existing isogeny comparison in AKS37 §2. Complex transport gives no increase of the physical norm by iterating a compatible isogeny. Independent minimization in a changed integral progression is a different operation.

## 4. The unit boundary is unattainable for a real algebraic lift

Let E be a real Weierstrass curve over the real algebraic numbers, with its real algebraic differential ω, v₂=xω, and real algebraic shift m. In the notation of AHE2 write

    v₂+mω = zω − c conjugate(ω),     z=α+m real,    c=π/area(ω)>0.

Its physical size is |z|/c. The real period lattice is invariant under conjugation, so contains a nonzero real period and a nonzero imaginary period, by sums and differences of periods and their conjugates. If z=c the first period of the shifted class vanishes on a real cycle. If z=−c it vanishes on an imaginary cycle. Either would imply for a nonzero period Ω

    η(Ω)/Ω = m − b₂/12,

using the AHE2 convention x=℘−b₂/12. This is impossible. The refinement immediately **after** Theorem 29 in [Waldschmidt, Elliptic Functions and Transcendence, PDF page 24](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/SurveyTrdceEllipt2006.pdf) gives algebraic independence of Ω/π and η(Ω)/Ω for algebraic invariants. The weaker statement in the numbered theorem by itself is insufficient. Thus every such lift has size strictly different from one. In particular this holds for the minimum over a discrete real progression, which is attained.

This also separates the complex flat choice of [AHE17](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/08-actual-fw-residue-and-tate-curvature-tests.md), which has size one, from any such algebraic real lift. One cannot transfer this conclusion to a single p-adic equality by choosing a complex embedding. The argument does not exclude z=0. That would require information about the two cycles together, as explained in [AHE19](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/09-exceptional-shadow-separation.md).

## 5. Terminating comparison and exact progression count

In the [AHE14](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) coordinates take t=L/H, 0<t<1, and y=j/D. The physical size is the distance of y from the midpoint of g(t) and h(t)=1−g(1−t), divided by half their gap. Here g=1−E/K. Hence size below one is equivalent to g(t)<y<h(t). Both endpoints correspond to unit size, so neither is rational for rational t by §4 applied to the Legendre curve with rational shifted abscissa. This holds even outside the admissible grid. The same argument excludes real algebraic endpoints when t is real algebraic.

For a full progression j=j₀+Mk, M,D positive integers, set

    a=floor((Dg(t)−j₀)/M),   c=floor((Dg(1−t)−(D−j₀))/M).

Then precisely a<k<−c works, giving max(0,−c−a−1) subunit lifts without enumerating the progression. Both floors can be certified by converging interval bounds since their arguments are nonintegral. There is no uniform bit bound here.

The [adaptive implementation](decide.py) uses the [AGM gap identity](../../Grid.md) with B binary places and floor(B/4) steps. Each gap at least halves, so the infinite tail is bounded by twice its first term. To see that rounding errors vanish, for fixed t put b₀=√(1−t)>0. Exact iterates stay in [b₀,1]. Both mean updates are monotone and homogeneous. Therefore relative error before each rounding is bounded by the previous maximum relative error. Each outward rounding adds at most 2^(−B)/b₀ to it. The error of the weighted sum is O_t(B 2^(B/4−B)) and the exact tail tends to zero. Doubling B therefore terminates, including for grid points arbitrarily close to a threshold. This decides **subunit membership**, independent of whether the physical size is zero.

Run record. The comparison agreed with all 2,442 archived intervals and recovered the subunit counts on all 1,814 progressions. There were 621 subunit lifts. A pair straddling g(1/3) at 100 binary places took 128-bit enclosures. [Lean source](../../formal/UnitThreshold.lean) and build record check the strict interval criterion, the elementary boundary implication given the two nonzero ratios, the integer cutoffs, and the multiplicative chain divisibility. The transcendence theorem, Tate maps, branch count, interval convergence and geometric identifications remain outside Lean.
