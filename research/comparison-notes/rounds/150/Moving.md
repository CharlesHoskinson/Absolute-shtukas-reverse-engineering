# Small lifts on moving rational charts

A rational chart consists of two rational functions over $\mathbf Q$ evaluated at a rational parameter $[a:b]$. Write
$$
 T=A/D=L/H,\qquad P=U/V=u/H
$$
in coprime homogeneous pairs of degrees $1\le d\le n$ and $0\le m\le n$, respectively. Use primitive integral coefficient vectors for the pairs and let $B\ge2$ bound the absolute values of all coefficients. Take $\gcd(a,b)=1$ and $Q=\max(|a|,|b|)$. Use the [actual high-dyadic grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) with $0<u<H$, $0<L<H$ and $\gcd(L,H)=1$.

**Proposed estimate.** Fix $n$ and $K>0$. For $2\le B\le X$ count distinct triples $(L,H,u)$ with $H\le X$ and physical size $S_{\rm lift}\le K H^{-23/52}$ represented on **any** such chart. Both functions and the parameter may change for every triple. The count is at most
$$
 O_{n,K}\left((1+\log\log(3X))+
 B^{4n+4}\mathcal E_n(X)+B^{5n+6}\mathcal E_n(B)\right),
 \qquad \mathcal E_n(Y)=\exp\left(O_n\left(\frac{\log(3Y)}{\log\log(3Y)}\right)\right).
$$
In particular $B=X^{o(1)}$ gives a subpower count. For $B=X^\theta$ the bound improves on the [full-grid exponent](../039/Result.md) when $(5n+6)\theta<6/7$. It need not exclude the last exceptional point. Outside the finite union in [image rigidity](../149/Rigidity.md), the two terms involving $B$ bound all represented interior triples without any size condition.

## A single parameter can force a shared denominator

Cancel the common primitive factor of $D,V$ and write $DP=C/E$ with integral forms $C,E$ of degrees $d+e,e$ coprime over $\mathbf Q$. Here $C=(D/G)U$ and $E=V/G$ for that factor $G$. Their coefficient bounds are $O_n(B^2)$ and $O_n(B)$ by the fixed-degree factor bound. For example, dehomogenize, use multiplicativity of Mahler measure and the lower bound one for a nonzero integral factor, then recover the powers of the homogenizing variable.

Suppose $e>0$. Then even for one admissible parameter
$$
 Q^e\ll_n B^{d+3e-1},\qquad Q\ll_n B^{d+2},\qquad H\ll_n B^{(d+1)^2}.
$$
Indeed $Z=D(a,b)P(a,b)$ is integral because $H\mid D(a,b)$, with $|Z|\le |D(a,b)|$. Put $k=d+2e-1$. The homogeneous Sylvester matrix for $(C,E)$ sends forms of degrees $e-1,d+e-1$ to their combination of degree $k$. Its determinant $r$ is nonzero. The adjugate gives, for either coordinate $q$,
$$
 r q^k=M C+N E .
$$
Deleting a column from the first or second block of the matrix gives the respective coefficient bounds
$$
 \|M\|_\infty\ll_n B^{2(e-1)+d+e},\qquad
 \|N\|_\infty\ll_n B^{2e+d+e-1}.
$$
At the primitive pair, $E(a,b)$ divides both $ra^k$ and $rb^k$, hence divides $r$. Choose the larger coordinate and cancel the denominator value. Since $r/E(a,b)$ is a nonzero integer, evaluation gives
$$
 Q^k\le |M(a,b)Z+N(a,b)|\ll_n B^{d+3e-1} Q^{d+e-1}.
$$
Now $(d+2)e-(d+3e-1)=(d-1)(e-1)\ge0$, and $H\le |D(a,b)|\ll_n BQ^d$. In particular coefficient size $H^{o(1)}$ forces $e=0$ at large height. This needs no accumulation hypothesis.

For a fixed chart with $e>0$, the nonzero value $E(a,b)$ is a signed divisor of $r$, of which there are at most $\mathcal E_n(B)$ since $|r|\ll_n B^{d+3e}$. For each value, fix one coordinate and solve for the other in which $E$ has positive degree. If the specialized polynomial becomes constant, this happens at only boundedly many first coordinates, each admitting at most $O_n(B^{d+2})$ choices. Thus the chart contributes at most $B^{d+2}\mathcal E_n(B)$ points up to a degree-dependent factor.

## Several incompatible points with a shared denominator

Now $E$ is constant and $P=C/(ED)$. By [AHE37](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/22-algebraic-menu-boundary-obstruction.md) there is at least one incompatible point. The case of exactly one contributes the first term by [image rigidity](../149/Rigidity.md), simultaneously for all charts. We show that **each** chart with at least two contributes at most $\mathcal E_n(X)$ even without the size restriction.

The same adjugate argument applied to $A,D$ gives $Q^d\ll_n B^{2d-1}H$. Indeed their evaluated gcd divides their resultant, and dividing the evaluated identity by the gcd leaves $L,H$ up to a common sign. Thus $Q$ is polynomially bounded in $X$.

Take the primitive irreducible factors $F$ over $\mathbf Q$ cutting out the incompatible points. They are exactly the factors in the following table, where the factor divides the first form and does not divide the second.

| Gap | Test form |
|---|---|
| $A$ | $C$ |
| $D-A$ | $ED-C$ |
| $D$ | $C$ |

Every prime dividing $F(a,b)$ divides the resultant of $A,D$ or the nonzero resultant of $F$ and its test form. In fact, away from the first resultant write $(A,D)(a,b)=g(L,H)$ with $g$ a local unit. Then $C(a,b)=Eg u$. The grid forces $u$ to vanish modulo primes of $L$ or $H$, and $H-u$ modulo primes of $H-L$. Thus the test form also vanishes on reduction, proving the assertion. All these resultants have product of absolute size $O_n(B^{O_n(1)})$. None of the gap values is zero.

By the [prime support count](../039/Result.md), each $F(a,b)$ has at most $\mathcal E_n(X)$ possible signed values. Two distinct linear forms determine the pair from their values. Otherwise choose an irreducible form of degree $j\ge2$, let $c=F(1,0)\ne0$ and let $\alpha$ be a root of $F(x,1)$. The algebraic integer
$$
 \gamma=c(a-\alpha b)
$$
determines $(a,b)$ and has norm $c^{j-1}F(a,b)$. Its conjugates have absolute values at most $X^{O_n(1)}$ by the root bound, and at least $X^{-O_n(1)}$ by the nonzero integral norm.

For each norm $N$ there are at most $\tau(|N|)^j$ possible ideals $(\gamma)$ by prime ideal factorization, where $\tau$ counts divisors. For each ideal divide the logarithms of the conjugate absolute values into unit boxes. There are $O_n((1+\log X)^j)$ boxes. In any one box ratios to a fixed representative are algebraic units of degree at most $j$ with every conjugate bounded by $\exp(1)$. Their monic integral minimal polynomials have bounded coefficients, so only boundedly many ratios occur, uniformly in the field. This proves the per-chart estimate without a field-dependent regulator bound.

There are $O_n(B^{4n+4})$ choices for the two coefficient vectors. Summing only the last two cases over charts proves the stated count.

## Scope and checks

The sporadic case occurs. At $[3:128]$ take $T=x/y$ and $P=x/(y-40x)$. Then $u=48$ passes the grid with gap moduli $3,5,8$ but the denominator is not shared. Dropping integrality admits parameters $[1:b]$ of unbounded height on the same chart with both values interior.

[Lean](../../formal/MovingDenominator.lean) and [Natural Lean](../../natural/Reading/MovingDenominator.lean) check primitive divisibility, cancellation and the exponent inequality. [Exact tests](check.py) include the actual grid point and a repeated denominator. The uniform estimate is a written deduction pending review. It covers a minimum only if a minimizing lift has the stated rational representation. No such low-complexity representation is assumed for the unrestricted grid.
