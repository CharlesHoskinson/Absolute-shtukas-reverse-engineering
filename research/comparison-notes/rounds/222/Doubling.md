# A growth gap on the Pell doubling sequence

A new repeated prime forces a jump large enough to restrict how often the depth estimate can fail.

Use the notation of [the order estimate](../221/Order.md). Put $n_i=105\cdot 2^i$ for $i\ge1$, let $x_i+y_i\sqrt2=(3+2\sqrt2)^{n_i}$, and put $Z_i=x_i y_i/\operatorname{rad}(x_i y_i)$. These indices eventually give strict conductor deficit by [AHE36](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/64cf0ca844a184b471d5ada12ae038b2b882880a/research/arithmetic-hodge-extension/21-pell-deficit-separation.md).

**Proposed deduction.** Suppose that for some fixed $0<\eta<1/2$ and all sufficiently large $i$,
$$
 Z_i\le n_i^{5/2-\eta}.
$$
Then the set of indices satisfying $Z_i\le n_i^{3/2-\eta/2}$ has lower natural density at least $\eta/10$ in the index $i$. Along this set the [full excess at every minimum](../221/Order.md) is $H^{o(1)}$. The hypothesis concerns the whole tail. We have no proof of it, and the depth estimate alone gives no uniform physical lower bound.

## The cost of a jump

Let $Q(m)=m/\operatorname{rad}(m)$. Doubling gives $y_i=2x_{i-1}y_{i-1}$ and $x_i=2x_{i-1}^2-1$. Since $y_{i-1}$ is even and consecutive factors $x_{i-1},y_{i-1}$ are coprime, for $i\ge2$ we have
$$
 Z_i=2Z_{i-1}Q(x_i).
$$
For each prime $p$ dividing the odd number $x_i$, the unit $\epsilon=3+2\sqrt2$ satisfies $\epsilon^{2n_i}=-1$ in the residue field above $p$. Its order divides $p-1$ or $p+1$ according as $p$ splits or is inert. That order divides $4n_i$ and does not divide $2n_i$, so $2^{i+2}$ divides the order. In particular $p\ge2^{i+2}-1$.

Put $b_i=\log_2(Z_i/n_i)$. These numbers are nondecreasing. Each strict increase at $i$ costs at least $i$, since $Q(x_i)$ then contains one of the primes just considered. Thus the stronger hypothesis $Z_i=o(n_i^2)$ would force $b_i$ eventually constant, equivalently eventual squarefreeness of $x_i$.

## The intervals before and after a jump

Call an index good if it satisfies the smaller bound in the statement. Put $a=(1-\eta)/2$. It suffices that $b_i\le ai$. Consider a large cutoff $N$. If there are only finitely many jumps, all sufficiently large indices are good. Otherwise let $k\le N$ be the last jump. As $N$ tends to infinity, so does $k$. The hypothesis and the jump give
$$
 b_k\le(3/2-\eta)k+O(1),\qquad
 b_{k-1}\le(1/2-\eta)k+O(1).
$$
Every integer from $(1-\eta/2)k$ up to $k-1$ is good for large $k$, since $a(1-\eta/2)>1/2-\eta$. If $N\le5k$, this supplies at least $\eta N/10-O(1)$ good indices. If $N>5k$, every integer from $4k$ to $N$ is good since $4a>3/2-\eta$ and $b_i=b_k$ throughout. This gives at least $N/5-O(1)$ good indices.

Finally $Z_i\ge403n_i$ and $\operatorname{lcm}(2n_i,Z_i)\le210 Z_i$ by AHE36 and the dyadic valuation of $y_i$. On the good indices the constant 210 is absorbed by reducing the saving from $\eta/2$ to $\eta/4$ in the order estimate. The [finite checks](check.py) test doubling and the order divisibility. The density proof awaits independent review.
