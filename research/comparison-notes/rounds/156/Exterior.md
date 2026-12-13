# Exterior crossings on Chebyshev charts

The [double-zero test](../154/Realization.md) leaves open maps with only one totally ramified boundary fiber. Consider the following family in degree $d\ge3$. Let $T_d$ be the Chebyshev polynomial and put
$$
 F(y)=(1\pm T_d(y))/2,\qquad F(b)=1,\quad b\in\mathbf Q,
 \qquad T=1/(1-F),\quad Z=1-\frac{dF}{(y-b)F'}.
$$
Here $dF$ in the numerator means $d$ times $F(y)$. This is the one-point formula with parameter $1/(y-b)$, first gap $(y-b)^{-d}$ and second gap $-F(y)(y-b)^{-d}$, by the [logarithmic identity](../051/Result.md). All finite critical values of $F$ are in $\{0,1\}$. Thus the three gap radicals have total affine degree $d+1$ by counting distinct points over the boundary and removing the marked point.

**Proposed exclusion.** On both exterior intervals $|y|>1$ every interior zero of the physical discrepancy is simple. This concerns rational marks in the displayed Chebyshev coordinate. It leaves the oscillating interval and other forms of the map open.

## An inequality independent of degree

Use the [period notation and equations](../155/Slopes.md). For $x>0$ define
$$
 h=\tanh x,\quad q=h^2,\quad p=f(q),\quad C(x)=h/p,\quad w=w(q).
$$
Differentiating gives $p^2 C'=(p-q)(1-p)-w^2$. We will use
$$
 C>h,\qquad C'>0\quad\text{or}\quad C+xC'>1. \tag{1}
$$
The first inequality is immediate. For $x\le1/10$ we have $q\le1/100$ and
$$
 3q<\sqrt{q(1-q)}/\pi\le w\le1/\pi,\qquad 3q<p<1/3
$$
by the elementary bounds for the complete integral $K$ and $0<g(q)<q$. Hence $p^2 C'>p(1-2p)-q>0$.

For $x\ge5$ put $t=1-q=\operatorname{sech}^2 x$. Substitution $\tan\theta=\sinh s$ gives
$$
 K(q)=\int_0^\infty (1+t\sinh^2s)^{-1/2}\,ds,
 \qquad x+2/3<K(q)<x+2.
$$
Replacing $\sinh s$ by $e^s/2$ gives the lower bound $\operatorname{arsinh}(2/\sqrt t)>\log(4\cosh x)$. For the upper bound split at $x$ and use $\sinh s>e^s/3$ on the tail. Thus $1/(8x)<w<1/(2(x+2/3))$ using $\pi/2\le K(t)\le\pi/(2h)$. By symmetry $p=1-w-g(t)$, so $h-p\ge w-t$ and $p-q\ge-w$. Consequently
$$
 p^2(C+xC'-1)\ge (1-w-t)(w-t)-x(2w^2+tw)
 \ge w(1-(1+2x)w)-3t/2
 > \frac1{48x(x+1)}-6e^{-2x}>0.
$$
The last comparison holds at five and $x(x+1)e^{-2x}$ decreases thereafter.

On $[1/10,5]$ the [Arb certificate](check.py) encloses $p,h,q,K(q),K(1-q)$ by their monotone endpoint ranges, then checks (1) on each closed subinterval. It also certifies a short comparison used below. Run `uv run --with python-flint python check.py` in this directory. [Lean](../../formal/ExteriorSlope.lean) checks the derivative simplification and two algebraic sign steps.

## Exterior intervals

Reflect the coordinate and mark together if needed so $y=\cosh v$, $v>0$. Put $x=dv/2$. Then $F=-\sinh^2 x$ or $F=\cosh^2 x$. The original shape can be taken as $t=1-q$ in both cases, since reflecting the ordered gaps preserves the zero order by $f(1-t)=1-f(t)$. All changes below have nonzero derivatives or multiply the discrepancy by nonvanishing factors at a crossing.

When $F<0$, $T=t$ and the crossing $Z=f(t)$ is equivalent to
$$
 b=\cosh v-\sinh v\,C(x).
$$
The right side decreases strictly with nonzero derivative. Indeed the negative derivative divided by $\cosh v$ equals $C-\tanh v+(x/v)\tanh v\,C'$. Use $C>h\ge\tanh v$ for positive $C'$ and $(x/v)\tanh v<x$ with (1) otherwise.

When $F>1$, $T=t/(t-1)$ and the crossing $Z=f(t)/(f(t)-1)$ becomes
$$
 C(x)=R_b(v)=\frac{\sinh v}{\cosh v-b}.
$$
Since $F(b)=1$, $b$ is the cosine of an integral multiple of $\pi/d$. Thus $2b$ is a rational algebraic integer and $b$ belongs to $\{-1,-1/2,0,1/2,1\}$. Nonpositive marks give $R_b\le\tanh v<C$. For $b=1$, $R_1=\coth(v/2)$ satisfies $R_1+vR_1'<1$ since $1-e^{-v}<v$. A tangency would contradict (1).

For $b=1/2$, write $R=R_b$. Here $3\mid d$. Split the range as follows.

* For $v\le\log 2$, $R\le1$. If $q\le1/2$ then $C\ge2h>R$ since $2\tanh v>R$. Otherwise $p<q$, so $C'<0$ and (1) gives $C>1$.
* For $\log 2\le v\le\operatorname{arcosh}2$, $R$ is nondecreasing and $C'<0$ since $x\ge(3/2)\log2$ implies $q>1/2$.
* On $[13/10,2]$ the certificate proves $C(3v/2)>R(v)>C(3v)$. Since $C$ decreases there and for larger arguments, this separates degree three from all remaining multiples of three. This interval overlaps the preceding one.
* For $v\ge2$, $R+vR'<1$. Indeed $R'=(1-\cosh v/2)/(\cosh v-1/2)^2$ and $2(\cosh v/2-1)>(1/2-e^{-v})(\cosh v-1/2)$ since $\cosh v>7/2$. Again (1) precludes tangency.

This proves the exterior exclusion subject to independent review. A simple zero still requires the conductor estimate in round 154.
