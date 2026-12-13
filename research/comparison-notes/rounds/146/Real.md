# Sparse small lifts without assuming algebraic targets

Use the fixed rational functions $T,P$ and boundary set $B$ of [AHE37](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/22-algebraic-menu-boundary-obstruction.md). Count distinct rational parameters giving actual [high-dyadic grid lifts](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md), with $T=L/H$ reduced, $P=u/H$ and $0<u<H$. Write $d=\deg T>0$. The size is
$$
 S_{\rm lift}=|f(T)-P|/w(T),\qquad w(t)=\pi/(4K(t)K(1-t)).
$$

**Claim.** For $H\le X$ and $S_{\rm lift}\le H^{-\beta}$ the count is $O(1+\log\log(3X))$ in the following ranges, with constants depending on the fixed functions and exponent.

* One incompatible point and $d\ge3$, for $\beta>(d-1)/d$.
* Two incompatible points, for every $\beta>0$.

With one incompatible point and $d\le2$ there are only finitely many such parameters for any $\beta>0$. AHE37 treats three or more by finiteness and rules out zero incompatible points. The argument below permits arbitrary real zeros. It gives no pointwise irrationality measure for a transcendental zero.

## A transcendental zero has order at most two

Put $F=f\circ T-P$. At a transcendental interior zero $a$, $T'(a)\ne0$. Write $\partial=(T')^{-1}d/dz$ and define
$$
 Y=2T(1-T)\partial P-T(1-T)-(P-T)^2 .
$$
If the order were at least three, the value and first two $T$-derivatives of $P$ would agree there with those of $f$. By the derivative identities of AHE14,
$$
 Y(a)=w(T(a))^2,\qquad
 [T(1-T)\partial Y-2(P-T)Y](a)=0 .
$$
The bracket is rational over $\mathbf Q$, hence vanishes identically. Thus $(P,Y)$ and $(f\circ T,w(T)^2)$ solve the same first-order system
$$
 2T(1-T)\partial P=T(1-T)+(P-T)^2+Y,\qquad
 T(1-T)\partial Y=2(P-T)Y
$$
with identical initial values. Local uniqueness gives $F=0$ on an interval. This contradicts AHE37 §3, since $f(t)\sim1/\log(16/t)$ at zero precludes an algebraic relation. This step uses transcendence of the parameter only to pass from one vanishing value to the rational identity.

For one incompatible point and $d\ge3$, this and the [algebraic contact argument](../145/Contact.md) give $r=\operatorname{ord}_a F\le d-1$ at every interior zero approached by admissible parameters.

## Why degrees one and two drop out

Assume one incompatible point and an accumulating admissible sequence at an interior zero. Send the incompatible point to infinity by a rational change of parameter. By the [common denominator argument](../145/Contact.md#why-full-contact-is-impossible), which only uses regularity and accumulation, write
$$
 T=A/D,\qquad 1-T=R/D,\qquad P=C/D,\qquad A+R=D
$$
in degree $d$ homogeneous forms, now viewed in the affine chart. At finite roots of $A,R,D$ respectively, compatibility forces $C=0,C=D,C=0$ respectively. The three root sets are disjoint. At infinity $P$ cannot have a pole unless $D$ vanishes there as a form. Thus the exceptional point lies above $0,1$ or $\infty$.

If $T(\infty)=\infty$, then $A,R$ have degree $d$ with opposite leading coefficients. If $A$ is squarefree, $C=kA$ and evaluation at a root of $R$ gives $k=1$. This violates $d_H\mid u$ since $u=L$. If $R$ is squarefree apply the same reasoning to $D-C$. The only remaining possibility for $d\le2$ is two real quadratics with double roots and opposite leading signs. Then $A/R$ cannot be positive.

By interchanging $L,R$ and replacing $P$ by $1-P$, the other cases reduce to $T(\infty)=0$. Now $D,R$ have degree $d$ and equal leading coefficient. If $D$ is squarefree then $C=kD$ and a root of $R$ gives $k=1$. If $R$ is squarefree then $D-C=kR$ and a root of $D$ gives $k=0$. Both force $P=1$. Otherwise
$$
 D=c(z-b)^2,\qquad R=c(z-e)^2,\qquad b\ne e.
$$
The polynomial $D-C$ vanishes at $b,e$. At the midpoint, a finite root of $A$, it equals $D$. Hence $D-C=-c(z-b)(z-e)$ and $(1-P)^2=1-T$.

After reflection this is $P^2=T$. Write $P=a/b$ in lowest terms with $0<a<b$. Then $L=a^2,H=b^2,u=ab$. Every odd prime dividing $b+a$ must divide $H-u=b(b-a)$ by the grid at $R=b^2-a^2$. Coprimality excludes this, so $b+a$ is a power of two at least four and both integers are odd. Now $R$ is even, so the high-dyadic condition requires $4\mid b(b-a)$. This contradicts $4\mid b+a$ and odd $b$. The dyadic restriction is essential to this last step.

## Counting the exceptions

A sequence with size tending to zero cannot approach a cusp. At $T\to0$, $f\sim w\sim1/\log(16/T)$, while a rational $P$ tending to zero decays by a positive power of the local parameter. Otherwise $|P|$ stays away from zero. Reflect at $T\to1$. Thus only a compact interior range matters. There are finitely many relevant zeros by analyticity, since poles of $P$ are excluded and $F$ cannot vanish identically. None is incompatible. Near a zero $a$ of order $r$ the size is comparable to local distance to the power $r$. Discard isolated admissible parameters at the zeros. Write $Q$ for the multiplicative parameter height, so $H\asymp Q^d$.

**One point.** In the chart used above the parameter $m/n$ is an S-integer by AHE37 §1, $n>0$ and $Q\asymp n$ near each zero. Thus
$$
 |m/n-a|\ll n^{-1-\eta}
$$
for some fixed $\eta>0$ since $d\beta/r>1$. In a band $Y\le\log n<2Y$, partition each coordinate $v_p(n)\log p$ for the fixed denominator primes into intervals of length $\eta Y/(2\max(1,|S|))$. There are boundedly many cells independent of $Y$. Two denominators $n\le n'$ in one cell have $\operatorname{lcm}(n,n')\le n\exp(\eta Y/2)$. Distinct fractions are therefore separated by at least $n^{-1}\exp(-\eta Y/2)$, contradicting the displayed approximation for large $Y$. Sum over doubling bands in $\log n$.

**Two points.** In AHE37's S-unit coordinate $x$, two distinct parameters with $Y\le\log Q<2Y$ approaching the same zero give $|x_1/x_2-1|\ll\exp(-d\beta Y/r)$. The target cancels. The quotient is a nontrivial S-unit with exponents $O(Y)$ in fixed generators, so the same fixed-logarithm bound used in AHE37 §3 gives $|x_1/x_2-1|\gg (1+Y)^{-C}$. Thus at most one occurs per zero per sufficiently large band.

These conclusions concern specified lifts on a fixed family. A bound for the unrestricted minimum would require control of which families contain the minimizing lifts and of the constants as those families change.

[Lean](../../formal/RealContact.lean) and [Natural Lean](../../natural/Reading/RealContact.lean) check the elimination identity and final parity contradiction. [Exact controls](check.py) include a square-root lift admitted by the odd tests alone. The analytic and counting arguments await independent review.
