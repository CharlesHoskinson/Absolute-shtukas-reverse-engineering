# Odd multiplicities at many orders in the base-three test

Proposed deduction pending review. Write $b(N)=\prod_{v_q(N)\text{ odd}}q$ for the squarefree part, so $N/b(N)$ is a square. Let $R(n)$ be the product of the distinct prime divisors of $n$, $\omega(n)$ their number and $\tau(n)$ the number of positive divisors.

For an odd squarefree integer $M$ set $n=16M^3$. We obtain
$$
 \log b(3^n-1)\ge
 \frac{4^{\omega(M)}}{2}\log(16M^{3/2})
 - (3\omega(M)+1)\log n. \tag{1}
$$
In particular this grows faster than any constant times $\log n$ when $\omega(M)$ tends to infinity. With $M$ the product of the first $k$ odd primes, the prime number theorem gives
$$
 \log b(3^n-1)\ge
 \exp\left(\left(\frac{\log 4}{3}+o(1)\right)
 \frac{\log n}{\log\log n}\right).
$$
Thus the [field discriminant](../195/Blocks.md) at $m=n/2$ grows faster than any fixed power of $m$ even though $v_2(m)=3$. The [cubic test](../191/Unit.md) needs $\log b(3^n-1)\sim n\log3$ over all even $n$.

## A nonsquare criterion

[Granville, Theorem 1](https://arxiv.org/pdf/1212.6306v1#page=2) treats odd multiplicity for pairs with product divisible by 2 but not 4. The pair $(3,1)$ is outside that hypothesis. We adapt the square-root expansion in [rodrigo's Mersenne argument](https://mathoverflow.net/a/150228) to general squarefree cyclotomic indices. The exact denominator of the last retained coefficient prevents cancellation.

Let $d\ge3$, $r=R(d)\ge3$, $u=d/r$ and $2h=\varphi(r)$. If $u\ge3h+2$, then $\Phi_d(3)$ is not a square. Indeed $\Phi_d(3)=\Phi_r(3^u)$ by the cyclotomic product formula. Write
$$
 \sqrt{\Phi_r(t)}=\sum_{j\ge0}c_j t^j,\qquad c_0=1.
$$
The branch exists on the open unit disc since all roots have modulus one. The coefficient of $t$ in $\Phi_r(t)$ is $-\mu(r)=\pm1$. Consequently
$$
 v_2(c_j)=-j-v_2(j!)\quad(j\ge1).
$$
In the binomial expansion in $\Phi_r(t)-1$ the term of index $j$ contributes $\binom{1/2}{j}(\pm1)^j$, and all earlier terms have strictly larger 2-adic valuation. The coefficients are dyadic rationals by equating coefficients after squaring. Hence for integer $X$ the polynomial $P(X)=\sum_{j=0}^h c_j X^{h-j}$ has exact denominator $2^{h+v_2(h!)}$. Its distance from every integer is at least $4^{-h}$.

On $|t|=1/2$ the square root has modulus at most $(3/2)^h$ by the root product. Cauchy's bound gives $|c_j|\le2^j(3/2)^h$. By reciprocity, for $X=3^u\ge4$,
$$
 |\sqrt{\Phi_r(X)}-P(X)|\le 4\cdot3^h/X<4^{-h}
$$
under the stated condition. This proves the criterion. In particular $d\ge4R(d)^2$ suffices. If $r=2$ and $d\ge4$, then $\Phi_d(3)=3^{d/2}+1$ has exactly one factor of 2, and its odd part is 2 modulo 3, hence nonsquare.

## Keeping distinct orders after powering

For any $n$, collect the divisors $d\mid n$ with $d\ge4R(d)^2$. Discard $d$ if there is an odd prime $q\ne3$ dividing $d$ with
$$
 d=q^{v_q(d)}\operatorname{ord}_q(3). \tag{2}
$$
Call the remaining set $S$. Then
$$
 \log b(3^n-1)\ge\sum_{d\in S}\log d-\log R(n). \tag{3}
$$
Indeed a prime $q\mid\Phi_d(3)$ cannot be 3. If $q\nmid d$, reduction of $X^d-1$ modulo $q$ is separable and the order is $d$. If $q\mid d$, writing $d=q^e f$ with $q\nmid f$ gives $\Phi_d\equiv\Phi_f^{\varphi(q^e)}\pmod q$ by the quotient formula. Thus the order is $f$. For $q=2$ this is possible only at a power of two, where we use the odd part above.

For each retained divisor choose an odd prime $q_d$ of odd multiplicity in $\Phi_d(3)$. These primes have distinct orders $d$, so are distinct and exceed $d$. Their valuations in $3^d-1$ are unchanged from the cyclotomic factor. Lifting to $3^n-1$ adds $v_{q_d}(n/d)$. A parity change therefore costs a prime dividing $n$, and the product of all lost primes divides $R(n)$. This explains the single subtraction in (3). It is needed, for example, when order three at 13 is lifted to exponent 39.

## Two ways to use the criterion

For (1), take $d=16\prod_{q\mid M}q^{e_q}$ with $0\le e_q\le3$. Then
$$
 \log\frac{d}{4R(d)^2}=\sum_{q\mid M}w(e_q)\log q,
 \qquad (w(0),w(1),w(2),w(3))=(0,-1,0,1).
$$
Interchange 1 and 3 simultaneously at all primes, fixing 0 and 2. This involution reverses the sign of the sum. Moreover the nonnegative side has at least as large a $\log d$ as its partner since their difference is twice that sum. Thus the acceptable divisors carry at least half the total logarithmic weight, which before selection is $4^{\omega(M)}\log(16M^{3/2})$. Each prime of $M$ excludes at most three choices of the entire divisor by (2), one per possible exponent. Now apply (3).

More generally, whenever $n\ge16R(n)^4$,
$$
 \log b(3^n-1)\ge
 (\tau(n)/16-\omega(n)/8-1)\log n. \tag{4}
$$
At least half the divisors are at least $\sqrt n$, hence pass the size condition. If (2) discards one, assign it to $q^e$ where $e=v_q(d)$. This assignment is injective because $q$ is the largest prime of $d$ and $q^e$ determines $d$. Also $q^e>\sqrt d\ge n^{1/4}\ge2R(n)$, so $e\ge2$. Dropping assignments with $e=2$ costs at most $\omega(n)$ choices. For $e\ge3$ we have $q\ge5$ and $q^e\ge4q^2$, so the assigned prime power passes the size test and cannot fail (2). Each surviving order is used at most twice, once directly and once by assignment. At least $\tau(n)/4-\omega(n)/2$ distinct orders remain, all at least $n^{1/4}$. Equation (3) proves (4).

[Finite controls](check.py) check coefficient denominators, rational error enclosures, the divisor assignment, an imprimitive divisor at order 55 and a parity change at 13. A lower bound on the radical alone cannot replace the odd multiplicity condition. In particular [N and Rout, Theorem 2.1](https://arxiv.org/pdf/2602.06667v2#page=5) concerns prime ideals and radicals under its specialization hypotheses. Neither paper is assumed to settle the base-three case.
