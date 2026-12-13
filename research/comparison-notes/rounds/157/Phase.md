# Double crossings are sparse in the degree

Consider the [Chebyshev charts](../156/Exterior.md) on the remaining interval $-1<y<1$. The following deductions await independent review.

* For each fixed real mark $b\in[-1,1]$, at most $O_b(1)$ integer degrees in $[N,2N]$ can have a double crossing. Thus at most $O_b(\log X)$ degrees up to $X$ can do so.
* For marks with $b^2$ rational, the [interval certificate](check.py) excludes every degree $3\le d\le 2^{64}$ on this interval. In particular for rational marks, combining the two intervals of round 156 with this result gives simple interior zeros throughout the real chart in that degree range. The points $y=\pm1$ have boundary shape.

The all-degree assertion still permits infinitely many exceptional degrees. Neither assertion bounds the radical loss at simple zeros.

## Eliminate the oscillations

Write $y=\cos\theta$ with $0<\theta<\pi$. Take $x=d\theta/2$ for the plus sign and add $\pi/2$ for the minus sign. Then $F=\cos^2 x$, and after reflecting the original shape if necessary we have $t=1-F=\sin^2 x$ and $Z=1/f(t)$ at a crossing. Using $F'=d\sin x\cos x/\sin\theta$ in the lift formula gives
$$
 H(x)=\cot x\,\frac{f(t)}{1-f(t)}=R_b(\theta)=\frac{b-\cos\theta}{\sin\theta}.
$$
All changes preserve zero order away from the boundary. Reduce $x$ modulo $\pi$. For the second quadrant reflect $x\mapsto\pi-x$, $\theta\mapsto\pi-\theta$, $b\mapsto-b$. We only need the first quadrant and the necessary phase condition $d\theta-2x\in\pi\mathbf Z$. This relaxation drops the parity restriction.

Now $H>0$, excluding $b=-1$. For $-1<b\le1$, $R_b$ has positive derivative and takes every positive value. Put
$$
 Q=\sqrt{1+H^2-b^2},\qquad
 \Theta(x)=2\arctan\frac{H+Q}{1+b}.
$$
Solving for the half angle gives $R_b(\Theta)=H$ and $1/R_b'(\Theta)=(1+bH/Q)/(1+H^2)$. A double crossing requires
$$
 \Theta'(x)=2/d,\qquad d\Theta(x)-2x\in\pi\mathbf Z. \tag{1}
$$

## Curvature in the degree

With $D=t(1-t)$ and the [logarithmic odds slope](../155/Slopes.md) $J$, differentiation gives $H'=H(2J-1)/\sqrt D$. The derivative of $J$ is strictly positive on the left half and strictly negative on the right by symmetry. At the midpoint $J>1/2$, while $J(1/16)<1/2$ by the certificate. Thus $\Theta'$ is positive on just one interval and has simple zeros at both ends.

For large real $d$, the first equation of (1) has just two solutions, one near each end. Indeed outside those neighborhoods the positive part between them is bounded away from zero. Along either branch $x(d)$ put
$$
 P(d)=\frac{d\Theta(x(d))-2x(d)}{\pi}.
$$
The stationary equation cancels the terms involving $x'$ in the first derivative. Hence
$$
 P'=\Theta/\pi,\qquad P''=-4/(\pi d^3\Theta''(x(d))).
$$
On $[N,2N]$ the second derivative has constant nonzero sign and magnitude at most $C_b/N^3$. Divide this interval into pieces of length at most $\delta N$. On each piece subtract the tangent line at its left end. The ordinates now have absolute value at most $C_b\delta^2/(2N)$. The three-point determinant with columns $1,d,P$ is unchanged and has magnitude at most $2C_b\delta^3$. Choose $\delta$ so this is less than one. Three distinct integer points would have integral determinant, necessarily nonzero by strict curvature. Thus each piece contains at most two. This proves the asserted bound for both branches and both reflected marks.

## Certifying the finite range

Since $F(b)=1$, $2b$ is a sum of a root of unity and its inverse. If $b^2$ is rational then $4b^2$ is an integer from zero to four. The checker covers both signs, omitting only the impossible negative unit after reflection.

Run `uv run --with python-flint python check.py` in this directory with assertions enabled. The checker bisects the shape variable $t$ on $[1/16,15/16]$, splitting at the midpoint. Endpoint ranges suffice for $t,f,2J-1$ and $\tau=2\arcsin(\sqrt t)/\pi$ by monotonicity on each half. Arb encloses
$$
 I=\frac{H(2J-1)}{2\sqrt D\,R_b'(\Theta)},\qquad
 \frac{d(\Theta/\pi)}{dt}=\frac{I}{\pi\sqrt D}.
$$
At a candidate $I=1/d$. Its enclosure restricts the integer degree interval. Integrating the derivative enclosure from the left endpoint bounds $\Theta/\pi$ even near a stationary point.

Suppose $\Theta/\pi$ lies in $[a/M,b_1/M]$ and $\tau$ in $[c/M,e/M]$, rounded outwards. For each positive candidate degree the number of integers in the resulting closed phase interval is
$$
 \left\lfloor\frac{b_1d-c}{M}\right\rfloor-
 \left\lfloor\frac{ad-e-1}{M}\right\rfloor .
$$
The subtraction of one retains equality at the lower endpoint. A zero sum over the degree interval discards the whole tile. Otherwise subdivide. [Lean](../../formal/PhaseStrip.lean) checks the closed interval criterion and invariance of the determinant under subtracting a line.

The floor sums use Euclidean division. After removing quotient contributions one sums $\lfloor(ai+b)/m\rfloor$ over $0\le i<n$ with $0\le a,b<m$. Write $an+b=qm+r$. For $a>0$ count the same pairs by positive levels $j=1,\ldots,q$. The number at level $j$ is $\lfloor((q-j)m+r)/a\rfloor$ by counting $1\le n-i\le ((q-j)m+r)/a$. This gives the recursive step. If $q=0$ the residual sum is zero, including when $a=0$.
