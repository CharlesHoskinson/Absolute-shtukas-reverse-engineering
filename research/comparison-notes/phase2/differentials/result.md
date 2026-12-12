# Full relative jets in the common Legendre frame

**Result.** The two full-depth cosets have a quadratic difference modulo the smaller depth. A single change of relative parameter makes that difference affine-linear. The obstruction generated in order $m$ has $m+1$ invariant factors of order $p^{d+1}$. The least uniform reduction in the modulus exponent is still $d+1$. An integral invertible change common to both splitting coordinates cannot improve this exponent.

## Inputs and conventions

Use the framed formulas of [Brox, RA194 §§1–2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/7e6ff83ca03c718f100e364259b7736fd7bf13e4/research/relative-addition-geometry/82-hodge-residue-and-frobenius-jet-cost.md) for the splitting centre, discriminant and endpoint maps. RA194 establishes the scalar and first relative coefficient results. We impose its **full discriminant-depth** condition on all coefficients of one common relative jet. This is an extra comparison problem. The actual ordinary reduced congruence only asks for depth one. As in [AHE23 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/12-reduced-endpoint-comparison.md), use the integral relative parameter, without inverting the change to an unscaled ordinary displacement.

Let $p\ge5$, $0\ne x\in p\mathbf Z_p$, $d=v_p(x)$, $h=d+1$ and $A=\mathbf Z_p[s]/(s^{m+1})$ for $m\ge0$. Write
$$
X=x(1+s),\quad y=X^p,\quad z=1-(1-X)^p,\quad
R(t)=4+\frac{2t(2t^2-5t-1)}{1-t+t^2},\quad
D(t)=27648t^2(1-t)^2.
$$
Units in $A$ are detected by their constant coefficients. Thus $y=p^{pd}$ times a unit, and $z=p^h$ times a unit since every term after $pX$ lies in $p^{h+1}A$. Consequently $(D(y))=p^{2pd}A$ and $(D(z))=p^{2h}A$. A common jet means the **same element** $T\in A$ in both congruences $T\equiv R(t)\pmod{D(t)}$ at $t=y,z$. Evaluating one function separately at two arguments is a different question.

## Entire obstruction polynomial

For $G=R(z)-R(y)$ one has
$$
G\equiv -2px(1+s)+p(p-1)x^2(1+s)^2\pmod{p^{2h}A}. \tag{1}
$$
Indeed $R(t)=4-2t+t^2 U(t)$ with $U$ integral at zero. Both squares vanish at this precision, and $pd\ge 2h$ makes $y$ vanish too. For $3\le j<p$ the $j$th term of $z$ has valuation at least $1+jd\ge2h$, while the final term has valuation $pd$. This leaves $pX-\binom p2X^2$, proving (1) uniformly in $m$.

With $a=-2px$, $b=p(p-1)x^2$, the three coefficients are $a+b,a+2b,b$, of orders $h,h,2h-1$ whenever present. Higher coefficients vanish **at the comparison precision**. In the displayed parameter the losses from depth $2h$ considered one coefficient at a time are $h,h,1,0,\ldots$. These are attained by taking $T=R(y)$ and relaxing the second condition separately. Such coordinatewise allowances are generally not ideals.

## Invariant cost and coordinate changes

The difference map from $A^2$ to $A/p^{2h}A$ is onto, with kernel the diagonal plus $p^{2pd}A\oplus p^{2h}A$. Indeed when the difference lies in $p^{2h}A$ one can subtract the first entry diagonally. The obstruction is the class of $G$. Since $G/p^h$ has unit constant coefficient,
$$
A\bar G=p^h A/p^{2h}A\simeq A/p^h A.
$$
Equivalently multiplication by $G$ is $p^h$ times an invertible triangular matrix over $\mathbf Z_p$. The generated module has length $(m+1)h$ and cardinality $p^{(m+1)h}$. This is the minimum length of an **$A$-submodule** one must allow in the difference quotient to absorb the class. Allowing only its additive $\mathbf Z_p$-span costs length $h$. For uniform exponent reductions $r_0,r_1$ the exact criterion is $\min(2pd-r_0,2h-r_1)\le h$, so the minimum sum is $h$, attained at $(0,h)$. These measures must not be added together. At fixed $p$ this last loss grows linearly in $d$.

* **Reparametrizing the source.** An augmented automorphism $s\mapsto u s+O(s^2)$ with $u$ a unit preserves the constant coefficient and scales the first coefficient by $u$. For $m\ge1$ put $g_i=[s^i]G$ and $t=(G-g_0)/g_1$. This is integral since $v_p(g_1)=h$ and $G\in p^h A$. Its linear coefficient is one, so recursively solving for $s$ gives an integral inverse. In this one common coordinate the exact difference is $g_0+g_1 t$. In particular the quadratic layer in (1) is removable. Modulo $p^h$ the inverse is $s=t+(p-1)xt^2/2$, by (1) and $2d\ge h$.
* **Changing the splitting frame.** A common map $T\mapsto U(s)T+V(s)$ with $U\in A^\times$ multiplies the gap by a unit and transports both ideals unchanged. Even a common integral power-series coordinate at $4$ with unit linear coefficient has this property by factoring the difference, since both arguments reduce to $4$. If the frame can depend on $s$, $U=g_0/G$ (divide both by $p^h$ first) makes the gap constant. Thus even the first coefficient alone is not invariant under this larger group. The generated module and the scalar exponent loss survive. These are algebraic coordinate tests, without a claim that all such frames preserve a geometric connection.
* **Changing endpoint origins separately.** Subtracting $R(y)$ and $R(z)$ respectively makes both centres zero. Even if written as the single rule $T\mapsto T-R(t)$, it sends the original diagonal to pairs differing by $-G$ in second-minus-first order. Keeping the original diagonal after that operation changes the problem. Multiplying by a nonunit likewise changes the lattice.

## Exact examples and limits

The first input is RA194's AT-1 chart. The second is $L/H$ from [Grid.md](../../Grid.md). Entries are least nonnegative residues of the coefficients in (1).

| $p=5$, $x$ | $d$ | full exponents | $g_0,g_1,g_2$ modulo $5^{2h}$ | least exponent loss | generated length |
|---|---:|---|---|---:|---|
| $215/96$ | 1 | 10, 4 | 350, 475, 125 | 2 | $2(m+1)$ |
| $80000/533871$ | 4 | 40, 10 | 6450000, 8403125, 1953125 | 5 | $5(m+1)$ |

[check.py](check.py) computes the rational centres via truncated modular inversion, tests the discriminant ideals, (1), the unit and the simultaneous reparametrization for these examples through order 12 and 72 additional inputs at four primes through order $2p+1$. Run with `python3 -B check.py`.

The [AHE14 grid](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/3185b14c88e6aaf33e7a283df496f46a78d64ef6/research/arithmetic-hodge-extension/07-frey-shadow-grid-and-certified-density.md) uses reduced odd conditions and an independent real metric. Both centres here are already $4$ modulo $p$. The calculation supplies no extra charge on that grid in the absence of a map forcing full-depth equality. It constructs no transport of the global Hodge lattice or bound on its real size.
