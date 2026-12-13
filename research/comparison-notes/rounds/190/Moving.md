# A growing prime cutoff for the cubic midpoint test

Proposed deduction for review. The arithmetic input is [Stewart, Theorem 2, equation (9)](https://arxiv.org/pdf/1008.1274v1#page=4). It replaces the conditional multiplicity estimate in the [earlier order argument](../126/Window.md) when the bases have bounded prime support. The set of primes in the bases may vary.

## The estimate

Let $a>b\ge1$ be coprime with at most $r$ distinct primes dividing $ab$. Write $L=\log N$, $\ell=\log L$ and
$$
 E=\exp(L/(104\ell)),\qquad Y=NE.
$$
For a prime $p\mid a^N-b^N$ put $d=\operatorname{ord}_p(a/b)$ and $i=(p-1)/d$. As $N$ tends to infinity, uniformly in these bases,
$$
 \sum_{\substack{p\mid a^N-b^N\\
 p\le Y\ \text{or}\ i\le E\ \text{or}\ N/d>\exp(\ell^2)}}
 v_p(a^N-b^N)\log p
 \ll_r N\log(a)/\ell. \tag{1}
$$
The sum includes the first copy of each prime. Since $d\le N$, the index condition adds at most a boundary prime to the size condition.

**Small orders.** For odd $p$ the excess over $v_p(a^d-b^d)$ is $v_p(N/d)$ by lifting the exponent, so these excesses cost at most $\log N$ in all. At 2 the entire cost is $O(\log a+\log N)$ by the same formula for odd exponents and the two-adic formula for even exponents. For each $d$, all initial powers divide the homogeneous cyclotomic value $\Phi_d(a,b)$ as none divides a factor for a proper divisor. Its logarithm is at most $\varphi(d)\log(2a)$ by the root product.

Under the weights $\varphi(d)/N$ on divisors of $N$, the probability of $q^u\mid N/d$ is $q^{-u}$ for $q^u\mid N$. Thus the expectation of $\log(N/d)$ is bounded by $\sum_{q\mid N}\log(q)/(q-1)=O(\ell)$ over primes. For $q>L$ use $\sum_{q\mid N}\log q\le L$. On each dyadic interval $(m,2m]$ up to $L$, the prime product divides the central binomial coefficient, giving a bounded contribution. Markov's inequality gives the desired cost for $N/d>\exp(\ell^2)$.

**Large orders.** All remaining primes exceed $N\exp(-\ell^2)$, hence eventually exceed Stewart's threshold depending only on $r$. Since $d\mid p-1$, his bound at exponent $d$ gives
$$
 v_p(a^d-b^d)<p\exp\left(-\frac{\log p}{52\log\log p}\right)\log a.
$$
The right side increases for large $p$. For each remaining $d$ there are at most $(Y+1)/d$ primes up to $Y+1$ since $p=1+id$. Also
$$
 \sum_{d\mid N,\ N/d\le\exp(\ell^2)}1/d
 \le \exp(2\ell^2)/N
$$
by summing $t/N$ over integers $t=N/d$ in that range. Write $z=\log(Y+1)$. Dividing the total initial cost by $N\log a$ now gives at most
$$
 z\exp\left(2\ell^2+2(z-L)-\frac{z}{52\log z}\right).
$$
At the stated cutoff the leading terms cancel. In fact
$$
 \frac{z}{52\log z}=\frac{L}{52\ell}
 +\frac{L}{52\cdot104\ell^2}+O(L/\ell^3).
$$
The second term dominates $2\ell^2+\log z$. This proves (1). Using $N$ instead of $Y$ inside the exponential saving would lose this endpoint.

## Consequence for individual triples

For the [base-three family](../122/Radical.md), take $D=3^n$, $4\mid n$, $j=1$. The two terms $4AB$ and $4C/3$ equal $3^{2n}-1$ and $3^{2n-1}+1$. The latter divides $3^{4n-2}-1$. Define $Y(x)=x\exp(\log x/(104\log\log x))$. Applying (1) twice gives
$$
 \log Q(ABC)=
 \sum_{p>Y(2n),\ p\mid ABC}(v_p(ABC)-1)\log p
 +O(n/\log\log n),\qquad Q(m)=m/\operatorname{rad}(m).
$$
In particular only the displayed sum needs to be $o(n)$ for the proposed comparison on this family. This is unconditional arithmetic. The interpretation uses the normalization and grid argument of round 122.

**Moving numerator.** Suppose $D=3^n$, $j=5^m$, $4\mid n,m$ and $j\le D^{1-\delta}$ for fixed $\delta>0$. Put $g=\gcd(n,m)$ and $h=\gcd(2n-1,2m)$. If both tend to infinity, then
$$
 \sum_{p\le Y(2\min(g,h)),\ p\mid ABC} v_p(ABC)\log p=o(n).
$$
Indeed $4AB=(3^{n/g})^{2g}-(5^{m/g})^{2g}$ and $4C/3=3^{2n-1}+5^{2m}$ divides
$(3^{(2n-1)/h})^{2h}-(5^{2m/h})^{2h}$. The bases are ordered as required for large $n$, and the two values of $N\log a$ are $O(n)$. The extra factor 3 costs a constant. For example take $t$ a positive multiple of four, $c=2t-1$, $n=t(2c+1)$ and $m=tc$. Then $g=t$ and $c\mid 2n-1$, so $h\ge c$. Also $\log j/\log D$ tends to $\log 5/(2\log 3)<1$.

This removes small and moderately growing primes on these families. It supplies no control over the remaining repeated factors. The [sharpness sequence](../189/Places.md) has no such common exponent hypothesis. No uniform Hodge bound follows.
