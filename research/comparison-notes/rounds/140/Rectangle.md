# A two-root obstruction after evaluation

[CP-S06 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/e8d5d6a32f8ae0aed9c1ef8b5510dffeb25a84c5/checkpoints/CP-S06-post-IR79-research-routes.md#L48-L55) asks whether triangular additive lattices can start with integer masks and grow to full field masks using simple-root interpolation with old-list offsets. Under the conditional matching rules below this is impossible, even with arbitrary intermediate lists and offsets in the field. The obstruction holds after evaluation. It needs no degree cap or independence of formal coefficients.

Write $G=\mathrm{UT}_3(F)$ for a field extension $F/K$. Use coordinates $(x,y,z)$ in positions $12,23,13$, with central product coordinate $z+z'+xy'$. Write $X(t)=(t,0,0)$ and $Y(t)=(0,t,0)$. Define
$$
 S=G(K)X(F)\cup G(K)Y(F)
 =\{y,z\in K\}\cup\{x,z-xy\in K\}.
$$

**Claim.** Start with a finite nonempty uniform list in $G(K)$ and take any finite path of the following steps. Then at least $7/8$ of the terminal list lies in a single two-sided translate of $S$. In particular one cannot reach a box with an independent central digit uniform on two or more distinct cosets of $K$. For example take $K=\mathbf Q$, a number field $F$ of degree greater than one and an integral basis box with a free nonrational central direction.

## Matching rules

Lists may have repeated values. A match by a translation is a partial injection of indices realizing it exactly. Its loss is the fraction of indices outside the domain.

* **Forward from A to B.** For each destination $h$ choose a word for $h$ in right simple-root moves, with prefix $P$ before the move. For each nonzero move require a match on A by right multiplication by $P X(a)P^{-1}$ or $P Y(b)P^{-1}$ respectively, with nonzero offset $a$ or $b$. The offset may depend on the destination and occurrence, independently of the shift, but is fixed across A. The expected sum of losses for uniform $h$ is at most $1/320$.
* **Reverse from B to A.** For each $g$ in A match on B by left multiplication by $g$. Average over uniform $g$. Sum these averages over any consecutive reverse run to at most $1/16$.

These are the insertion and endpoint matches in the [IR77-U common-list construction](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md#L182-L204), with explicit sufficient small-loss hypotheses. In the forward rule we discard all other requirements. For averaged node losses one can select the best nonzero offset per occurrence at cost at most the reciprocal of the nonzero node mass. Repetitions, permutations and fixed two-sided translations of an entire list preserve the concentration conclusion.

## The rectangle

For fixed $x,y$ all allowable central entries in $S$ differ by elements of $K$. If $y\in K$ one must have $z\in K$, and if $x\in K$ one must have $z-xy\in K$.

Take $R=(a,0,-av)$ and $T=(0,b,ub)$, with $a,b\ne0$. Suppose
$$
 w,\quad wR,\quad wT,\quad wRT,\quad wTR\quad\text{all lie in }S.
$$
The last two have central difference $ab$, so $ab\in K$. Among the four simple-coordinate pairs in $\{x,x+a\}\times\{y,y+b\}$, each has a coordinate in $K$. Hence at least one of $a,b$ lies in $K$, and the product forces both.

Now **a single matched edge** in $S$ with $a\in K^\times$ implies $y+v\in K$. When $y\in K$ subtract the central entries to get $av\in K$. Otherwise subtract the values of $z-xy$ to get $a(y+v)\in K$ up to sign. Likewise a $T$ edge with $b\in K^\times$ forces $x+u\in K$, by subtracting central entries when $x\notin K$ and subtracting $z-xy$ otherwise.

## Propagation

Suppose $w=L g D$ lies in $S$ except on a fraction $\delta\le1/8$ of A, with $L,D$ fixed. In these coordinates the offset conjugator is $D^{-1}P$. Its second simple coordinate gives $v$ for an X move and its first gives $u$ for a Y move.

Call a word good if every required match loses at most $1/20$. At most $1/16$ of B is bad by the expected budget. If only one root occurs across all good words, those destinations already lie in $S$.

Otherwise pair **any** X occurrence with **any** Y occurrence among good words, even from different destinations. On the same original list, the fraction where at least one rectangle point is undefined or outside $S$ is at most
$$
 5\delta+3(\rho_R+\rho_T)\le 5/8+6/20<1 .
$$
Indeed the composed partial injections lose at most the sum of the two losses, and each defined image hits the exceptional indices on at most a fraction $\delta$ of all indices. A rectangle exists, so every offset of every good word belongs to $K^\times$.

For each X occurrence the set of starting indices with $w\in S$ and $y(w)+v\in K$ now has mass at least $1-2\delta-1/20>1/2$, by the single-edge test. Thus all these $v$ are equal modulo $K$ by pairwise intersection. The same holds for all $u$. Pick one $w_0$ in the intersection for one occurrence of each type. This **one** point works for every good word, regardless of length.

The point $w_0$ lies in $S$, but the word starts at $w_0D^{-1}$. We must therefore check the start separately. The first move has prefix $1$. If it is X, the second coordinate of $w_0D^{-1}$ is in $K$. If it is Y, its first coordinate is in $K$. Choose a common central translation $Z$ putting $Z w_0D^{-1}$ in $S$, by setting the central coordinate to zero in the first case or to the product of the simple coordinates in the second. If both cases occur, both simple coordinates are in $K$ and either choice works.

Follow each good word from that same point. Just before X the current second coordinate is $y(w_0)+v\in K$, so any X shift preserves $S$. Just before Y the first coordinate is $x(w_0)+u\in K$, so any Y shift preserves $z-xy$ and membership in $S$. Hence $Z w_0D^{-1} h\in S$ for every good destination. This resets the exceptional fraction to at most $1/16$.

For a reverse step, if $L h D\in S$ off a fraction $\delta$ of B then $L g h D\in S$ off at most $\delta+\rho$ of the independent pairs, by the matching. Fixing a suitable $h$ gives a two-sided translate for A. The reverse budget thus keeps the fraction at most $1/8$ until the next reset. Finally a fixed two-sided translation preserves differences within every central fibre, proving the box exclusion.

## The full-ring step

One need not assume a product basis box. Under the conclusion any partial match by a fixed central shift outside $K$ has matched fraction at most $1/4$. Every matched edge has an exceptional endpoint by the central difference test, and each exceptional index can be used once as a source and once as a target.

For the [IR77-U full-ring box](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md#L255-L264) over a number field take $K=\mathbf Q$ and an integral nonrational $t$. Central translation by $t$ matches at least the fraction of the central house ball of radius $R$ lying in the ball of radius $R-|t|_\square$. At fixed field this tends to one by lattice volume comparison. Explicitly, for a fundamental cell of radius $C$, the fraction is at least
$$
 \left(\frac{R-|t|_\square-C}{R+C}\right)^{[F:\mathbf Q]}
 \qquad(R>|t|_\square+C).
$$
Cover the smaller ball shrunk by $C$ with cells and enclose the larger union in the ball enlarged by $C$. This excludes that step from an integer start as soon as the displayed fraction exceeds $1/4$. The actual outside profile of IR77-U permits variable central coefficients and is outside the integer-start hypothesis.

The same test applies to any consecutive three-by-three principal block in a larger upper unitriangular group. Projection is a homomorphism and preserves the index matches with repetitions. Moves on other roots project to the identity and can be discarded.

## Scope and checks

[Lean](../../formal/RootRectangle.lean) and [Natural Lean](../../natural/Reading/RootRectangle.lean) verify the central difference and rectangle implications. The averaging and propagation are written arguments. [Exact tests](check.py) over the four-element field include a failure when only one multiplication order is retained.

This excludes the small-loss simple-root matching route from integer masks. It does not exclude [IR60's horizontal curves](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L98), arbitrary packet operators, or a construction starting with nonrational central masks. [Small packet leakage](../138/Leakage.md) alone does not imply the assumed matches. No lower bound on the true height error follows.
