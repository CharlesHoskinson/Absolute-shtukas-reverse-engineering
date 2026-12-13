# Simple zeros on cyclic shape maps in every degree

The [conductor test](../154/Realization.md) suggests looking for a double zero of the physical discrepancy when the three affine gap radicals have total degree $d+1$. Here is a proposed exclusion for the cyclic case, pending independent review.

Suppose the shape map of degree $d\ge2$ on the one-point chart has two totally ramified fibers over two of $0,1,\infty$. Assume the denominator prime set of round 154 is nonempty. **Every interior zero of the physical discrepancy is simple.** This includes transcendental parameters. The proof uses two strict convexity inequalities for the same period function.

## Two slopes of the period function

Use the original shape $0<t<1$ and the [period equations](../051/Spacing.md). Write
$$
 g=1-E(t)/K(t),\quad f=g+w,\quad w=\pi/(4K(t)K(1-t)).
$$
On $0<t<1/2$ we have $t/2<g<t<f<1/2$. Indeed $g/t$ is the mean of $\sin^2\theta$ on the first quadrant with weight $(1-t\sin^2\theta)^{-1/2}$. Pairing complementary angles shows it exceeds the unweighted mean. Also $f$ increases and $f(1-t)=1-f(t)$. Wherever $f=t$ on the left half including the midpoint, $w=t-g<t/2$, so $f'=1/2+w^2/(2t(1-t))<1$. Hence the midpoint crossing cannot be preceded by another.

Put $D=t(1-t)$, $B=f(1-f)$, $u=f-t$, $a=1-2f$, $W=w^2$, $M=D+u^2+W$. A dot denotes $D\,d/dt$. Then $2\dot f=M$, $\dot W=2uW$ and $\dot M=Da+u(M+2W)$. Consider
$$
 J=\frac{d\log(f/(1-f))}{d\log(t/(1-t))}=\frac{M}{2B},
 \qquad P=\frac{d\log f}{d\log t}=\frac{M}{2f(1-t)}.
$$
Both slopes increase strictly on the left half. In fact
$$
 4B^2\dot J=2Bu(M+2W)+a(2BD-M^2),
$$
$$
 4f^2(1-t)\dot P=2f(Da+u(M+2W)+tM)-M^2.
$$
Set $v=t-g$ and $j=2g-t$. Now $a,j,u,v$ are positive, $t=j+2v$, $W=(u+v)^2$, $B=f(a+f)$ and $D=t(a+t+2u)$. Both right sides expand into polynomials with positive nonzero coefficients. [Lean](../../formal/PeriodSlope.lean) checks the two strict signs. The [symbolic check](check.py) differentiates the slopes using the period equations.

## Which graphs can occur?

Put the incompatible parameter at infinity. It lies over the third boundary value because a totally ramified point there would give $m=d$ and no allowed denominator primes. Permute the vertices to put that value at infinity and the two totally ramified values at zero and one. In the transformed coordinates $(T,Z)$ an affine parameter change and a common scaling give
$$
 A=x^d,\quad B_0=-(x-1)^d,\quad C=A+B_0,\quad T=A/C.
$$
Indeed each of the two finite fibers consists of one point, and the leading terms cancel. The [logarithmic identity](../051/Result.md) gives $Z=-AB_0'/(A'B_0-AB_0')=x$. Thus
$$
 \frac{T}{1-T}=(-1)^{d+1}\left(\frac{Z}{1-Z}\right)^d.
$$
## Returning to the physical coordinates

**Correction.** The earlier version substituted $z$ for $t$ in a fractional-linear shape transformation. For a permutation $(a,b,c)$ of $(0,t,1)$ the actual pair is
$$
 T=(b-a)/(c-a),\qquad Z=(z-a)/(c-a).
$$
This is the [common affine frame](../052/Result.md). Complementing both transformed coordinates preserves the odds equation. Reflecting the physical pair preserves the crossing order. Thus the [six permutations](../158/check.py) reduce to two cases. There is no interior ramification by the two totally ramified fibers.

For $T=t,Z=z$ we must have odd $d$. In $y=\log(t/(1-t))$ the function $\log(f/(1-f))-y/d$ is strictly convex for $y<0$ by the first slope. It vanishes at zero with derivative $f'(1/2)-1/d>0$. As $y\to-\infty$ it tends to positive infinity since $f(t)\asymp1/\log(1/t)$ by [the cusp estimate](../051/Spacing.md). Hence it has exactly one negative zero and that crossing is simple. Reflection gives the positive one.

For $T=t/(t-1), Z=(z-t)/(1-t)$ the test becomes
$$
 -t=(-1)^{d+1} A^d,\qquad A=(f-t)/(1-f).
$$
If $f\le t$ then $|A|<t$, which is impossible. Otherwise $t<1/2$ and $d$ is even. On $[1/32,1/2]$ the [interval check](../158/check.py) gives $f<\sqrt t$, equivalently $A<\sqrt t$. A crossing requires $A=t^{1/d}\ge\sqrt t$.

For $t<1/32$ write $s=-\log t>3$. As in the [integral estimate](../156/Exterior.md), $K(1-t)>\log(4/\sqrt t)$. Hence
$$
 f<t+1/(s+2.7)<1/(s+1).
$$
Indeed $e^{-s}(s+1)(s+2.7)$ decreases from less than $1.7$ at three. Thus $A<f/(1-f)<1/s<1/e$. At a crossing $1/d=-\log(A)/s>1/s$. But
$$
 \frac{tA'}{A}=\frac{f^2+w^2-t}{2(f-t)(1-f)}
 <\frac f{1-f}<\frac1s
$$
by $w<f$ and $2f<1$. This gives transversality. The odds equation has nonzero derivative in the lift coordinate at every crossing, so it preserves the zero order.
