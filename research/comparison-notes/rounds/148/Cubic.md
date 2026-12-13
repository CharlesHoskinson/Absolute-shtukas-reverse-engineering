# A direct check of cubic transversality in the parameter coordinate

This gives a second calculation of [the cubic exclusion](../052/Result.md) using rational intervals in the parameter. For the stronger count at exponent 23/52 on fixed proper algebraic sets, see [the multiplicity argument](../053/Result.md). Both arguments await independent review.

**Claim.** For any fixed rational shape and lift functions $T,P$ in [AHE37](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/22-algebraic-menu-boundary-obstruction.md) and any $\beta>1/2$, the number of distinct admissible high-dyadic parameters with
$$
 H\le X,\qquad S_{\rm lift}\le H^{-\beta}
$$
is $O_{T,P,\beta}(1+\log\log(3X))$. In degree three with one incompatible point, $\beta>1/3$ suffices.

By [the real-target count](../146/Real.md) and [the half-degree bound](../147/Half.md) it remains to treat a cubic with one incompatible point. Its algebraic interior zeros approached by admissible parameters are simple. We exclude transcendental double zeros below. The resulting count allows isolated exceptions and the constant depends on the family. It gives no uniform control of the unrestricted minimum.

## Reduction to three forms

Assume an accumulating sequence at a transcendental interior zero. Send the incompatible point to infinity. Use the [common denominator](../145/Contact.md#why-full-contact-is-impossible), which only needs regularity and accumulation. We have three polynomial root coordinates and one marked coordinate of degrees at most three. Initially they are $0,A,D$ and $C$, with $T=A/D$ and $P=C/D$. At a finite collision of two roots the mark equals their common value. At infinity exactly two leading coefficients coincide, since incompatibility requires a collision there and the gap forms have no common zero.

Permute the roots so the colliding pair comes first and last, then translate all coordinates to put the first at zero. Continue to write the roots as $0,A,D$, the mark as $C$ and $R=D-A$. Thus $A,R$ are cubics with opposite leading coefficients and $\deg D<3$. The mark cannot identically equal a root. In the original order $P=0,1$ are excluded and $P=T$ violates $d_H\mid u$ and coprimality. The [connection identity](../147/Half.md#the-connection-in-the-affine-chart) applies in this new order because its proof uses only finite compatibility and the degree bounds. In particular
$$
 W=A'R-AR'=A'D-AD',\qquad D'AR=(A-C)W,\qquad C=-DAR'/W .
$$
A constant $D$ would force $C=A$.

Neither cubic is squarefree. Otherwise $C=kA$ or $D-C=kR$ by the finite collisions, and evaluating at a root of the other cubic gives $k=1$. If either cubic has two distinct roots, $D$ has only one distinct root, since $C$ vanishes at all roots of $A,D$ and $D-C$ at all roots of $R,D$.

Suppose both cubics have two distinct roots. Put $m=\deg D\in\{1,2\}$. Then $W$ has degree $m+2$ by its leading term. At the roots of $A,R,D$ the orders of $W$ equal the corresponding multiplicities minus one by coprimality. These account for $1+1+(m-1)=m+1$ zeros. Another zero forces $D'=0$ away from $D=0$, impossible for a linear polynomial or the square of a linear polynomial up to scale.

Thus a cubic is a cube up to scale. Interchange the outer roots if needed. By an affine change and a common scaling write
$$
 A=x^3,\qquad R=-(x-1)^2(x-b),\qquad D=(b+2)x^2-(2b+1)x+b .
$$
The repeated roots used in the change are rational since each is unique in its cubic. If $b\ne1$, then $D$ is linear or has discriminant zero. This leaves $b=1,-2,1/4$ in all. It suffices to test these forms even if some fail additional grid conditions.

## Checking the real order

Restore the actual ordering. Up to simultaneous reflection $(t,p)\mapsto(1-t,1-p)$ the possible shape and lift pairs are
$$
 (A/D,C/D),\qquad (D/A,C/A),\qquad (-A/R,(C-A)/R).
$$
Reflection preserves the test by symmetry of $f$. At a transcendental parameter the rational functions have no poles and $t'\ne0$. At double contact the [AHE14 identities](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) require
$$
 p=f(t)=g(t)+w(t),\qquad
 Y=2t(1-t)p'/t'-t(1-t)-(p-t)^2=w(t)^2 .
$$
Since $0<g=p-w<t<p+w<1$, we must have
$$
 0<t,p<1,\qquad (p-t)^2<Y<\min(p^2,(1-p)^2).
$$

[The exact checker](check.py) excludes simultaneous equality for each form. Run `python3 -B check.py` here with SymPy installed. It raises an exception if any interval is undecided. The following details specify the certificate.

1. Substitute $x=u,-u,1/u,-1/u$ for $0<u<1$. Every subdivision endpoint is rational. For each necessary positive rational expression, multiply its numerator by its denominator. On an open interval $(l,h)$ substitute $u=(l+hv)/(1+v)$ and clear the positive denominator. If every coefficient is nonpositive then positivity fails throughout.
2. For boxes left over, enclose each polynomial by expanding at $l$ in powers of $(u-l)/(h-l)$ and adding negative and positive coefficients separately. Divide only when the denominator interval avoids zero. Use reflection to put the midpoint of the enclosed $t$ interval at most $1/2$.
3. Bound $w$ by the product of the arithmetic-geometric means of $(1,\sqrt t)$ and $(1,\sqrt{1-t})$ divided by $\pi$, as in [the earlier enclosure](../010/Result.md). Use monotonicity in each argument, four iterations, square roots rounded outward at scale $10^{16}$ and $3.141592<\pi<3.141593$. The smaller and larger iterates bound the common limit.
4. For $g=1-E/K$, the normalized $K$ series has coefficients $c_i=\binom{2i}i^2/16^i$ and the normalized $E$ series has coefficients $-c_i/(2i-1)$ for $i\ge1$, both with constant one. Truncate before index 24 and bound each absolute tail by $t^{24}/(1-t)$. When the lower estimate for $E$ is negative, the resulting upper bound on $g$ exceeds one and is still valid.
5. Discard a box if the enclosures of $Y,w^2$ or of $p,g+w$ are disjoint. Otherwise subdivide. Only rational endpoints are omitted, so this computation makes no assertion about double contact at algebraic points.

[Lean](../../formal/CubicGap.lean) and [Natural Lean](../../natural/Reading/CubicGap.lean) check the repeated-root identity and the necessary inequalities. The classification and interval computation are separate arguments for review.
