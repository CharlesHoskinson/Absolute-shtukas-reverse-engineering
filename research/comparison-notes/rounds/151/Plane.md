# Counting small lifts from the defining equation

Write $[X:Y:Z]=[L:u:H]$ with $0<L,u<H$ and $\gcd(L,H)=1$. We count distinct triples on the [high-dyadic Frey grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md). Put $O=[0:1:0]$. The three collision vertices are
$$
 V_L=[0:0:1],\qquad V_R=[1:1:1],\qquad V_H=[1:0:0].
$$

**Proposed estimate.** Fix $n$ and $K>0$. Let $2\le B\le M$. Allow a different geometrically irreducible plane equation $F$ over $\mathbf Q$ for every triple, of degree $d\le n$ and primitive integral coefficient size at most $B$. Assume at least one of these conditions.

* The curve has geometric genus zero.
* It passes through $O$.
* It misses at least two collision vertices.

Among triples with $H\le M$ and $S_{\rm lift}\le K H^{-23/52}$ on the union of these curves the count is at most
$$
 O_{n,K}\left(1+\log\log(3M)+B^{O_n(1)}
 \exp\left(O_n\left(\frac{\log(3M)}{\log\log(3M)}\right)\right)\right).
$$
Thus coefficient size $M^{o(1)}$ suffices for a subpower count. This replaces the height of a [supplied parametrization](../150/Moving.md) by the height of the equation itself. Only the one-incompatible-point case below uses the size threshold. There are at most $O_n(B^{\binom{n+2}2})$ equations, so polynomial losses in $B$ are harmless here.

## Through the projection center, in any genus

In this case **every** such interior point has $H\le B^{O_n(1)}$. We give an elementary construction. Write $R=\mathbf Q[X,Y,Z]/(F)$, $g=(d-1)(d-2)/2$, and take $k=\max(d,g+1)$. Coordinate lines $X=0,Z=0$ give no interior point. Consider
$$
 R_k\oplus R_k\longrightarrow R_{2k},\qquad
 (U,V)\longmapsto Z^k U-X^k V .
$$
The cokernel has dimension at least $k$. Indeed dehomogenize at $Y=1$ and truncate modulo $(X,Z)^k$. The target surjects onto this truncated ring modulo $F(X,1,Z)$, while the image goes to zero. The unquotiented dimension is $k(k+1)/2$. Since the equation has zero constant term, its multiples in the truncated ring span at most $k(k-1)/2$ dimensions.

Counting homogeneous monomials gives $\dim R_j=dj+1-g$ for $j\ge d$. The kernel therefore has dimension at least $1-g+k\ge2$. Choose a pair outside the constant line spanned by $(X^k,Z^k)$. Integral representatives of size $B^{O_n(1)}$ suffice. Solve $Z^kU-X^kV=FW$ by minors in bounded dimension and choose a spanning vector outside that line modulo $F$.

At an actual point, $Z^k\mid V$ by coprimality, so $c=V/H^k$ is an integer bounded by the coefficient sum of $V$. Each such point lies on $F=V-cZ^k=0$, without a common component by the choice of the pair. The affine resultant in $Y$ at $Z=1$ is nonzero and has coefficients of size $B^{O_n(1)}$. Its rational root $L/H$ gives the asserted bound by the rational root theorem. Here $F$ depends on $Y$ unless the curve is a line of constant shape, when the height bound follows directly from its equation. This argument uses no radical estimate.

## Two missed collision vertices, in any genus

Modulo a prime of a gap, the triple reduces to the corresponding vertex by the grid and primitivity. If $F(V_i)\ne0$, the gap is supported on the primes dividing this nonzero integer of size $O_n(B)$. The [prime support count](../039/Result.md) gives at most the displayed exponential factor for each such gap. Two gaps fix the third. For fixed shape there are at most $d$ possible lifts unless the equation is the line of that shape. A constant-shape line has $H\le B$, which already suffices.

## Genus zero away from the center

Discard the bounded number of singular points per curve, using intersection with a nonzero partial derivative. Projection to $[X:Z]$ is everywhere defined and has degree $d$ on the normalization. Over $\overline{\mathbf Q}$ write the normalization as
$$
 [s:t]\longmapsto[A:C:D]
$$
with forms of degree $d$ and $A,D$ coprime. The shape and lift are $A/D,C/D$. There is at least one incompatible point by [AHE37 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/22-algebraic-menu-boundary-obstruction.md), whose connection argument works over the algebraic numbers. For one such point [image rigidity](../149/Rigidity.md) and the [fixed-set estimate](../053/Result.md) give the logarithmic term simultaneously for the whole union.

Suppose there are at least two incompatible points. Put two of them at zero and infinity. Their shapes lie in $\{0,1,\infty\}$. Put a preimage of a third shape from this set, different from both their values, at parameter one. In this coordinate we can take all coefficients in a number field of degree $O_n(1)$ and of multiplicative heights $B^{O_n(1)}$.

Here are details of that height assertion. Impose the coefficient equations $F(A,C,D)=0$, nonvanishing of the homogeneous resultant of $A,D$, the three chosen shape values, and normalize one nonzero coefficient to one. Encode nonvanishing by an inverse variable. This is a bounded polynomial system over the integers of coefficient size $B^{O_n(1)}$. It has only finitely many solutions. Every solution maps onto the curve and has degree one onto its normalization since the two shape degrees are both $d$. Two such parametrizations differ by a projective automorphism, fixed once the three preimages are specified. Each fiber is finite.

For clarity, bounded elimination here needs no height estimate for a rational point. A lexicographic Gröbner basis eliminates to a nonzero polynomial for each coordinate. In fixed numbers of variables and fixed input degrees the number of rational operations needed by a fixed Buchberger procedure is bounded independently of the coefficients. Indeed after a bounded number of additions of remainders the supports have only finitely many possibilities. Each individual division has a finitely branching tree of supports with strictly descending leading monomials, so is uniformly finite for fixed starting supports. An infinite branch of additions would strictly enlarge the leading monomial ideal indefinitely. With a deterministic queue of pairs this proves uniform finiteness by the same finite branching argument. Thus the eliminants have bounded degrees and polynomial coefficient sizes after clearing denominators. Root bounds and adjoining boundedly many coordinates give the assertion.

### Counting the parameters without descending the line

Clear denominators so all coefficients are algebraic integers with conjugates bounded by $B^{O_n(1)}$. At each of zero and infinity record the nonzero test value $C$ over shape zero or infinity and $D-C$ over shape one. Exclude primes dividing the rational norm of the product of these two values and the resultant of $A,D$. This nonzero norm is $B^{O_n(1)}$ in absolute value.

Every smooth rational point has its unique preimage over this same field, by Galois invariance. Neither chosen endpoint can give an admissible interior point. At every remaining finite place use locally primitive parameter coordinates. The resultant makes $A,D$ locally primitive as well. Thus the image is a unit multiple of $(L,u,H)$ in root, mark and denominator coordinates. Reduction to either chosen endpoint would contradict the corresponding grid congruence. Hence the affine parameter is a unit away from the excluded primes.

Its multiplicative height is $M^{O_n(1)}$ by the equation $HA-LD=0$ in the affine parameter. Indeed the norm polynomial is nonzero, has bounded degree and has integral coefficients polynomial in $M$. Both numerator and denominator ideals therefore have norms at most $M^{O_n(1)}$. Each norm has the stated subpower number of possibilities by prime support. For each norm $N$ at most $\tau(N)^{O_n(1)}$ ideals occur. For each pair of ideals the generators differ by units, and the [logarithmic box argument](../150/Moving.md#several-incompatible-points-with-a-shared-denominator) gives only $O_n((1+\log M)^{O_n(1)})$ possibilities. All constants are uniform in the bounded-degree field. This completes the proposed estimate.

[Lean](../../formal/PlaneLift.lean) and [Natural Lean](../../natural/Reading/PlaneLift.lean) check the kernel dimension implication, divisibility and size step. [Exact controls](check.py) include a smooth cubic through the center and a counterexample to the kernel dimension conclusion away from it. The rest is a written argument awaiting review.

For unbounded point heights relative to equation height, the untreated curves have positive genus, avoid the center and contain at least two collision vertices. The estimate also leaves open whether minimizing lifts have any bounded-degree equation of subpower coefficient size.
