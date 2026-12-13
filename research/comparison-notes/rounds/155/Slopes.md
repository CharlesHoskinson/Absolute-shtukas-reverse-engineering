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
The same vertex permutation acts on shape and lift. Up to reciprocals, the transformed odds are $t/(1-t),-t,-(1-t)$ and likewise for the original lift $z$. On the interior this leaves exactly the following possible equations.

* $t/(1-t)=(z/(1-z))^d$ for odd $d$.
* $t=z^d$ or $1-t=(1-z)^d$ in either parity.

There is no interior ramification since the two totally ramified fibers exhaust the ramification budget.

## Counting the crossings

For the first equation put $y=\log(t/(1-t))$. The function $\log(f/(1-f))-y/d$ is strictly convex for $y<0$ by the first slope. It vanishes at zero with derivative $f'(1/2)-1/d>0$. As $y\to-\infty$ it tends to positive infinity since $f(t)\asymp1/\log(1/t)$ by [the cusp estimate](../051/Spacing.md). Hence it has exactly one negative zero and that crossing is simple. Reflection gives the positive one.

For $t=z^d$ use $\log f-(\log t)/d$, strictly convex in $\log t$ on the left half by the second slope. It tends to positive infinity at zero shape and is negative at the midpoint. It has exactly one crossing, necessarily simple. On the right half $f<t<t^{1/d}$. Reflection treats the last equation.

The logarithms have nonzero derivative in the lift coordinate at every crossing. Thus these tests preserve the order of the physical discrepancy. They exclude a double zero in this class and do not decide whether the conductor has the required radical growth even at a simple zero.
