# Moving plane equations in every genus

Fix $n$ and $K>0$. Consider the [high-dyadic Frey grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) with $0<L,u<H$, $\gcd(L,H)=1$. Let $2\le B\le M$. Allow a different **nonzero** integral homogeneous polynomial $F(X,Y,Z)$ of degree at most $n$ and maximum coefficient at most $B$ in absolute value for every triple. Require $F(L,u,H)=0$.

**Proposed bound.** The number of distinct such triples with $H\le M$ and physical size $S_{\rm lift}\le K H^{-23/52}$ is
$$
 \ll_{n,K} B^{O_n(1)}
 \exp\left(O_n\left(\frac{\log(3M)}{\log\log(3M)}\right)\right).
$$
In particular a bound $B=M^{o(1)}$ gives a subpower count with no hypothesis on the genus. Dehomogenizing at $Z=1$ gives the same result for polynomial relations between shape $L/H$ and lift $u/H$.

The [plane argument](../151/Plane.md) handles geometric genus zero and curves through the projection center $[0:1:0]$. We show that the remaining positive-genus components contribute at most $B^{O_n(1)}$ interior triples, **without using the size condition or the cutoff $M$**. All bounds below may depend on $n$.

Factor over $\mathbf Q$. Primitive factors have coefficients $O_n(B)$ by the fixed-degree factor bound, for example by substituting distinct powers of one variable with exponents encoded in base $n+1$ and applying the univariate factor bound. A rational point on a rationally irreducible but geometrically reducible curve lies on two distinct conjugate components, giving only boundedly many points by Bézout. Singular images also contribute boundedly many per curve. Every remaining point lifts uniquely to a rational point of the smooth projective normalization. The primitive triple is determined by its image. There are only polynomially many equations, so it suffices to treat one geometrically irreducible curve at a time.

## A bounded ramification estimate

Let $S$ be a finite set of rational primes including 2 and 3 with $\prod_{p\in S}p\le B^{O_n(1)}$. Call a field allowed here if it has bounded degree over $\mathbf Q$ and is unramified outside $S$. All degree bounds in the argument are constants depending only on $n$.

There are $B^{O_n(1)}$ such fields inside a fixed algebraic closure. In fixed degree the discriminant exponent at each prime is bounded. Indeed the local different exponent for ramification index $e$ is at most $e-1+e v_p(e)$, by differentiating an Eisenstein polynomial over the maximal unramified part. The derivative terms have distinct valuations modulo $e$ when nonzero. Thus the absolute discriminant is $B^{O_n(1)}$. Minkowski's second theorem gives a rational basis of algebraic integers with all conjugates bounded by $B^{O_n(1)}$, since the first minimum in the conjugate sup norm is at least one. A bounded integral combination separates all embeddings by avoiding the finitely many pairwise equality hyperplanes on a grid larger than their number. Its monic minimal polynomial has polynomially bounded coefficients, proving the field count.

Let $J$ be an abelian variety of bounded dimension over an allowed field $k$, with good reduction outside $S$. Then
$$
 2^{\mathrm{rank}\,J(k)}\le |J(k)/2J(k)|\le B^{O_n(1)}.
$$
For a representative $P$ take $2Q=P$ and record the action on $J[2]$ and the function $\sigma\mapsto\sigma Q-Q$. Identical functions for two representatives imply that the two halves differ by a rational point, hence give the same class. These data factor through the splitting field over $k$ of the torsion and the fiber of $[2]$ above $P$. The degree is bounded by the permutation action on the two finite sets. Outside $S$, properness extends $P$ locally and multiplication by two on the abelian scheme is finite étale, so the splitting field is allowed. For each field there are boundedly many functions on its Galois group with values in $J[2]$. This proves the bound by Mordell–Weil.

By [Dimitrov, Gao and Habegger, Theorem 1.1, pp. 1–2](https://arxiv.org/pdf/2001.10276v3#page=1), a smooth geometrically irreducible projective curve of genus $g\ge2$ over a number field of degree at most $D$ has at most $c(g,D)^{1+\rho}$ rational points, with $\rho$ its Jacobian rank. Thus for bounded genus at least two, good reduction outside $S$ over an allowed field gives $B^{O_n(1)}$ points. We use no effective value for $c$.

## Controlling the bad primes as the equation varies

Here is the uniformity argument behind the application. Work on the finite-type parameter space over $\mathbf Q$ of degree $d\le n$ geometrically integral plane curves avoiding the center. Use affine coefficient charts by setting a nonzero coefficient to one. On each irreducible piece take the smooth projective normalization of the generic fiber and its map to the plane. After shrinking to a nonempty open, these spread out to a smooth proper family with geometrically connected fibers and a finite birational map on each fiber. Indeed spread out the finite map and its inverse on a dense open, shrinking so the inverse open meets every fiber. Smoothness, geometric connectedness and the required identities persist after shrinking. Thus these fibers are the normalizations. Their genus is bounded by the plane arithmetic genus. The relative Jacobian has good reduction on this open.

In genus one we include the following finite additional data at the generic point. Write $t=X/Z,z=Y/Z$. There is an incompatible point on the normalization. Otherwise $z\,d\log(t/(1-t))$ has poles only above $t=1$, of total residue $-\deg t$, impossible by the residue theorem. Here compatibility means $z=0$ over zero, $z=1$ over one and $z/t=0$ over infinity. Away from the center $z$ has no worse poles than $t$. This is the argument in [IR32 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/bf461c2862c62f6dc6a759f29eac7e67b190a13c/research/independent/34-sharp-algebraic-approach.md#L67-L80).

After a finite separable extension choose this point as origin and write the elliptic curve as
$$
 E:\quad y^2=x(x-a)(x-b).
$$
Indeed split the cubic and translate a root to zero. Spread the extension out as a finite étale cover of a smaller open. Spread out the origin, its incompatible value, the isomorphism and the Weierstrass equation there, inverting $6ab(a-b)$ and retaining the nonvanishing condition expressing incompatibility. The images of the excluded closed subsets of the finite cover can be removed downstairs. All these choices concern the generic family, before specializing any one equation.

Repeat on the closed complements by Noetherian induction. This gives finitely many locally closed pieces and finite covers of bounded degree. Spread the finite list over the integers with finitely many fixed primes inverted, refining into affine principal opens as needed. At an integral coefficient vector of size $B$, exclude the fixed primes and those dividing the chosen nonzero coordinate or the nonzero numerator values of the finitely many open conditions on its piece. Closed equations continue to hold. Each evaluation is bounded by a fixed polynomial in $B$ after clearing the coordinate denominators. Hence the excluded set $S$ has the required prime product. The normalization has good reduction away from $S$. A field factor of the specialized finite étale cover is allowed and carries the indicated elliptic data with good reduction there. This proves the required uniformity without assuming that the original plane model is smooth.

The genus at least two case now follows from the bounded ramification estimate.

## A cover for genus one

Fix the allowed field $k$ from the preceding construction. An admissible point $P$ on the normalization avoids the chosen origin on reduction at **every** place outside $S$. Indeed a reduction above $0,1,\infty$ must land at the respective plane vertex $[0:0:1],[1:1:1],[1:0:0]$ by primitivity and the grid congruences. The origin specializes to a different point in its fiber.

Choose $Q$ with $2Q=P$. Its field is allowed by the finite étale argument. On reduction $Q$ avoids all two-torsion points, since otherwise $P$ would reduce to the origin. In particular $x(Q)$ is a unit at every place outside $S$, since its zero and pole on this model are two-torsion points. Adjoin $v$ satisfying $v^3=x(Q)$. This extension too is unramified there, since $3v^2$ is a unit. Its degree over the half-point field is at most three.

Now $(v,w)=(v,y(Q)/v)$ lies on
$$
 W:\quad w^2=v(v^3-a)(v^3-b).
$$
The degree-seven polynomial has discriminant $729a^4b^4(a-b)^6$. The smooth projective model has genus three and good reduction outside $S$, including the simple branch at infinity. From each point so obtained recover $Q=(v^3,vw)$ and then $P=2Q$. The order of the two operations matters. Taking a cube root directly at $P$ could introduce ramification where $P$ reduces to the nonidentity point $(0,0)$.

The allowed extension may depend on $P$. There are only polynomially many such fields and over each the genus-three estimate gives polynomially many points. This finishes the deduction.

[Lean](../../formal/HalvingCover.lean) and [Natural Lean](../../natural/Reading/HalvingCover.lean) check both affine substitutions and the implication from equal descent functions. [Exact tests](check.py) check the discriminant, finite-field fibers and branching at zero. The arithmetic and geometric proof awaits independent review. The full count also inherits the review obligations of the earlier genus-zero argument. No theorem here supplies a bounded-degree, low-height relation for every minimizing lift.
