# What a counterexample on the moving midpoint family would imply

This is a proposed local deduction for review. It tests individual triples in [the moving midpoint family](../159/Shifts.md). No density estimate enters.

Fix a nonempty finite set of odd primes with product $k$. Let $D$ be supported on those primes and $j$ be coprime to $D$, with $D,j$ both 1 modulo 16 and $0<j\le D/2$. Put
$$
 A=(D-j)/2,\quad B=(D+j)/2,\quad C=(B^k+A^k)/D,
 \quad T=B^k-A^k,\quad Q(n)=n/\operatorname{rad}(n).
$$
Consider the primitive equation
$$
 A^{2k}+DCT=B^{2k}.
$$
Let $R$ be the radical of the product of its three terms. Then
$$
 \frac{1}{k}\frac{Q(ABC)}{j}Q(T)
 \le \frac{B^{2k}}{R}
 \le 4\frac{Q(ABC)}{j}Q(T).
$$

Indeed $A,B$ are coprime of opposite parity. A prime dividing $D$ divides $k$, and the alternating sum $C$ reduces to $kB^{k-1}$ at that prime. Thus $\operatorname{rad}(D)$ divides $C$. The odd numbers $B^k+A^k$ and $T$ are coprime, as are $AB$ and $T$. Hence $R=\operatorname{rad}(ABC)\operatorname{rad}(T)$. Dividing the middle expression by $Q(ABC)Q(T)/j$ gives
$$
 \frac{D}{A}\frac{B^k}{B^k+A^k}
 \frac{jB^{k-1}}{B^k-A^k}.
$$
The first factor lies in $[2,4]$, the second in $[1/2,1]$ and the third in $[1/k,1]$ by the geometric sum.

For fixed $0<\delta<1$ and $j\le D^{1-\delta}$, the proposed reduction in round 159 requires $Q(ABC)/j\le D^{o(1)}$. A violation by $D^\eta$ along an infinite sequence with fixed $\eta>0$ would give primitive abc triples with $B^{2k}/R\ge D^\eta/k$. Since $B\le D$ and $k$ is fixed, this would contradict abc. Equivalently, abc restricted to the displayed equations suffices for this family's comparison. This implication supplies no independent degree inequality.

The reverse inference loses a genuine power. Take $k=3$, $D=81^{2m}$ and $j=49^m$ for positive integers $m$. These satisfy the congruences and $j<D^{1/2}$. Since $j$ divides $T$, we have $Q(T)\ge 49^m/7$. Thus replacing the two ratios by one another up to a subpower factor fails. This does not decide whether their upper bounds are logically equivalent by some other argument.

For an independent approach the exact target on this family is to bound $B^{2k}/(R Q(T))$ by every positive power of $D$ up to a constant. Insisting on the same estimate without the divisor asks for the full abc bound on the squared equations. The [arithmetic replay](check.py) also tests what happens if a prime of $D$ is omitted from $k$.
