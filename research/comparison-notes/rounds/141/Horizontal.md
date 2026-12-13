# How much field degree can a horizontal corner change carry?

The [two-root obstruction](../140/Rectangle.md) leaves open interpolation on horizontal curves, as in [IR60 §§3–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L98-L139). Here is a limitation on that alternative in the [CP-S06.2 test](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/e8d5d6a32f8ae0aed9c1ef8b5510dffeb25a84c5/checkpoints/CP-S06-post-IR79-research-routes.md#L48-L55). It concerns the polynomial degree required for an exact corner identity. A height lower bound would require a further argument.

Let $K$ be a number field. Use coordinates $(x,y,z)$ in positions $12,23,13$ of the upper unitriangular group. A polynomial mask is horizontal when
$$
 dz=x\,dy .
$$
This says that the central entry of the right increment has no linear term. Take two such maps over $K$ from affine spaces of any finite dimensions. Suppose every coordinate has total degree at most $D\ge2$. Allow **different** algebraic parameter values for the two maps. Whenever both simple coordinates agree, the two masks differ by a central translation $c=z_1-z_2$.

**Theorem.** Across all such pairs of parameters for these two fixed maps there are at most $(D-1)^2$ distinct values of $c$. Hence $[K(c):K]\le(D-1)^2$. For two graphs $(Q'(t),t,Q(t))$ the corresponding bound is $D-1$. Both bounds are sharp.

## Why extra parameters do not help

Work over an algebraic closure. Differentiating gives $dx\wedge dy=0$. Thus the three coordinate differentials span a space of dimension at most one over the rational function field. In characteristic zero this bounds the transcendence degree of the coordinate algebra by one. Indeed differentials of an algebraically independent set remain independent by extending to a transcendence basis and then taking a separable algebraic extension.

For a nonconstant map restrict to a line joining two points with different images. The image of this line is closed. Its coordinate algebra contains a nonconstant polynomial in the line parameter, so the parameter is integral over that algebra and the map is finite onto its image closure. The closed image is a curve inside the irreducible image closure of dimension one, so it gives the entire image. The line can be taken over $K$ since $K$ is infinite.

On a line with both simple coordinates nonconstant, $z'=xy'$ gives
$$
 \deg z=\deg x+\deg y.
$$
Both simple coordinates then have degree at most $m=D-1$. If one is constant, the image is a line or point. For constant $y$ the coordinate $z$ is constant, and for constant $x$ the difference $z-xy$ is constant. Reparametrize these images linearly or constantly. We have reduced to two univariate maps with simple degrees at most $m$.

## Counting translations, including shared components

In the parameter plane impose
$$
 x_1(t)-x_2(s)=0,\qquad y_1(t)-y_2(s)=0.
$$
On each irreducible component of this locus, $d(z_1-z_2)=0$ in its function field by horizontality and the two equalities. Therefore the difference is constant there, including on positive-dimensional components. This uses characteristic zero again.

If both equations vanish identically there is one component. If just one does, there are at most $m$ components. Otherwise a greatest common divisor of degree $e$ contributes at most $e$ components and the residual coprime pair contributes at most $(m-e)^2$ points by plane Bézout. Nonzero constant residual equations contribute none. The sum is at most $m^2$. The set of differences is Galois stable, giving the claimed degree bound.

For the graph case the simple coordinates force $t=s$ and $(Q_1-Q_2)'(t)=0$. If the difference is constant there is just one possible value. Otherwise there are at most $D-1$ roots. This applies also to [IR60 (7)](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L100-L112) at step two with scale $a\ne0$ in $K$, by using $y=at$ and replacing $Q$ by $aQ(y/a)$.

## Sharp integral examples

For graphs take $Q_1=t^D-2Dt$ and $Q_2=0$. At $t^{D-1}=2$ the difference is $-2(D-1)t$, of degree $D-1$ by Eisenstein.

For two general maps take $m\ge2$ and
$$
 (2(m+1)t,\ t^m,\ 2m t^{m+1}),\qquad
 ((m+1)(s^m-2),\ s,\ s^{m+1}-2(m+1)s).
$$
Both satisfy the differential equation. Set $s=t^m$ with $t$ the positive root of $t^{m^2}=2t+2$. The simple coordinates agree and
$$
 c=2t^m((m-1)t+m).
$$
The defining polynomial is Eisenstein at two. Every other root $u$ has $|u|<t$, since $|u|^{m^2}\le2|u|+2$, with equality only for positive real $u$, and $r^{m^2}/(r+1)$ is strictly increasing for $r>0$. Thus no other root gives the same $c$ by the triangle inequality. Every embedding of $\mathbf Q(t)$ fixing $c$ fixes $t$, so $c$ has degree $m^2$. At $m=1$ the bound one is attained by constant maps.

## Consequence for an interpolation schedule

Suppose a schedule uses exact central differences of this kind, allowing arbitrarily many pairs and field arithmetic on their outputs. It may even construct new maps over the fields already obtained. At each adjoining step the relative degree is at most $m^2$. Thus no prime larger than $m^2$ divides the degree of any resulting element over the initial field. This follows by the tower formula, without linear disjointness. Auxiliary extensions with only small prime divisors, such as the power-of-two cyclotomic extensions used in [IR60 §4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#L188-L208), preserve this restriction.

In particular suppose the requested shifts include $\lambda$ and $\lambda v$ with one nonzero common multiplier, where $v$ has prime degree $p$ over the initial field. Their quotient recovers $v$. Some step must have $D\ge1+\lceil\sqrt p\rceil$, or $D\ge p+1$ for graphs only, unless another input already introduces a degree factor $p$. A common scaling cannot evade this test. Separate, unconstrained multipliers need not recover the quotient.

**A composite-degree test.** Put $B=m^2$ (or $B=m$ for graphs alone), allowing additional tower steps of degree at most $B$. For $d\ge5$ and $d>B$, the resulting field cannot contain a degree-$d$ element with normal closure group $S_d$ or $A_d$ over the initial field. Indeed at each tower step, over the preceding normal closure, split every conjugate of the generator's minimal polynomial. The new relative group embeds in a product of symmetric groups of degrees at most $B$, by its action on the root sets. Filtering by successive coordinate kernels gives a subnormal series for the final Galois group with factors of order at most $B!$. Intersecting with a subgroup and passing to a quotient preserve this property. Containing the proposed element would give the simple group $A_d$ as a section, impossible since $d!/2>B!$. Power-of-two cyclotomic fields can be added by quadratic steps when $B\ge2$.

The coefficient hypothesis matters. It follows for degree-$D$ maps whose values on a full grid of $D+1$ distinct base-field nodes per variable are in the old field, by interpolation in each variable. It need not follow for arbitrary sampled offsets. With free new-field coefficients even constant maps can encode any shift. The bound does not cover general low-leakage operators, and does not turn the sufficient node budget of IR60 into a necessary height cost.

[Lean](../../formal/HorizontalDegree.lean) and [Natural Lean](../../natural/Reading/HorizontalDegree.lean) check the univariate degree sum, the stationary equation and the example's central value. The image reduction, component count and primitivity arguments above await independent review. The [exact tests](check.py) verify both examples by modular rank witnesses in the corresponding integral quotient rings.
