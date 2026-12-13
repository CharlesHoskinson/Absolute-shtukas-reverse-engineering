# Simple crossings on rationally marked Chebyshev charts

**Correction and proposed theorem, pending independent review.** For the [Chebyshev charts](../156/Exterior.md) with $d\ge3$, $F(b)=1$ and rational $b$, every real interior zero of the physical discrepancy is simple. There is no upper cutoff on $d$.

The previous phase test changed $t$ to $1/t$ and $z$ to $1/z$. In fact the three vertices and the lift must use the **same affine frame**, giving $(1/t,z/t)$ by [the original permutation formula](../052/Result.md). The old phase certificate is withdrawn. The [cyclic](../155/Slopes.md) and [exterior](../156/Exterior.md) arguments have also been corrected. The latter handles $|y|>1$, and $y=\pm1$ gives boundary shapes.

## An interior tangency would force small degree

Write $y=\cos\theta$ with $0<\theta<\pi$ and $x=d\theta/2$ plus zero or $\pi/2$ so that $F=\cos^2 x$. Up to reflecting the physical shape, $t=1-F=\sin^2 x$. Since $T=1/t$ and $Z=z/t$, the Chebyshev lift formula gives
$$
 z=t+\sin x\cos x\,\frac{\sin\theta}{b-\cos\theta}.
$$
In particular $z\ne t$ at every interior shape. Thus the midpoint cannot give a crossing. For all interior shapes, $b\ne y$ and $\sin x\cos x\ne0$. Put
$$
 G(x)=\frac{f(t)-t}{\sin x\cos x},\qquad
 D=t(1-t),\quad B=f(t)(1-f(t)),\quad W=w(t)^2.
$$
At a crossing $G=\sin\theta/(b-y)$. By the [period identities](../155/Slopes.md),
$$
 G'=2(f'-1)-\frac{(f-t)(1-2t)}{D}=\frac{W-B}{D}.
$$
As $w<\min(f,1-f)$ this is negative. Differentiating the two sides at a putative tangency yields
$$
 d=\frac{2D}{B-W}\frac{1-by}{(b-y)^2}.
$$

Set $r=G^2$, $Q=\sqrt{1+(1-b^2)r}$ and $U=(D+(f-t)^2)/(B-W)$. From $r(b-y)^2=1-y^2$ we obtain
$$
 y=\frac{rb+\sigma Q}{1+r},\qquad
 d=2U\frac Q{Q-\sigma b},\quad \sigma\in\{-1,1\}.
$$
Indeed $1-by=Q(Q-\sigma b)/(1+r)$ and $b-y=(b-\sigma Q)/(1+r)$. A zero denominator would mean $b=y$, already excluded.

## Only a cubic needs testing

We have $U<7/5$. By symmetry consider $0<t\le1/2$. For $t\le1/128$, $f(t)\le f(1/128)<0.18$ by the endpoint certificate and $t/f<\pi/\sqrt{127}<0.28$ since $f>w\ge\sqrt D/\pi$. Hence
$$
 U<\frac{t/f+f}{1-2f}<3/4.
$$
On $[1/128,1/2]$ use the interval test below.

As $2b$ is a rational algebraic integer, $|b|$ is zero, one half or one. At zero we have $d=2U<3$. At one only the sign giving $d=U$ is possible. At one half we have $3\mid d$ since $T_d(b)=\pm1$, while $Q\ge1$ gives $d\le4U<6$. Thus only $d=3$ remains, and the small-end estimate already rules out both tails.

Reflect $y,b$ together to take $b=1/2$. The minus sign gives $d<2U<3$. With the plus sign $F(b)=1$ requires $F=(1-T_3)/2$. Therefore
$$
 3=2UQ/(Q-1/2),\qquad t=(1+4y^3-3y)/2.
$$
The [Arb certificate](check.py) excludes simultaneous equality. On dyadic subintervals of $[1/128,1/2]$ enclose $f,K,K(1-t)$ by monotone endpoint ranges. The quantities $r,Q,U$ are unchanged by $t\mapsto1-t$, so the test checks both the displayed shape and its complement. It bisects whenever the strict bounds or exclusions are undecided. It also checks $f<\sqrt t$ from $1/32$ to $1/2$ for the cyclic argument and verifies all six vertex permutations symbolically.

Run `uv run --with python-flint --with sympy python check.py` with assertions enabled. [Lean](../../formal/VertexFrame.lean) checks algebraic identities used in the coordinate and derivative calculations. These checks do not establish the full analytic argument or [the conductor bound](../154/Realization.md).
