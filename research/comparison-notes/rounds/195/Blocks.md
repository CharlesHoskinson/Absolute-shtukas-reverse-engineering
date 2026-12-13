# A discriminant lower bound from signed factors

Proposed deduction pending review. Fix a prime $p$. Write $b(N)$ for the squarefree part of a positive integer, so $N/b(N)$ is a square. Let $D_m$ be the discriminant of $\mathbb Q(\sqrt{p^{2m}-1})$. For $m=2^a r$ with $r$ odd, we obtain
$$
 D_m\gg_p (m/\log(2m))^4, \tag{1}
$$
and the more detailed bound
$$
 \log D_m\ge (2a+4)\log m-(a^2+3a)\log 2
 -O_p((a+2)\log\log(3m)). \tag{2}
$$
In particular when $m$ is a power of two, the leading lower bound on $\log D_m$ is $(\log m)^2/\log 2$. The [cubic comparison at 3](../191/Unit.md) requires $\log D_m=(2\log 3-o(1))m$. The gap is substantial.

## The two signed factors

Take $X=p^n$ with $n\ge1$ and $s\in\{1,-1\}$. For $s=-1$ require $n$ odd. We claim
$$
 b(X+s)\gg_p (n/\log(2n))^2. \tag{3}
$$
Consider the totally positive unit
$$
 U=2X+s+2\sqrt{X(X+s)}.
$$
The radicand lies strictly between consecutive squares, and $U$ has norm one. The field discriminant $D'$ satisfies $D'\le4p\,b(X+s)$ since $X$ contributes at most one factor of $p$ to the squarefree part. We show that $U$ generates the totally positive units for all sufficiently large $n$.

If it does not, write $U=v^q$ for a prime $q$ and a totally positive unit $v>1$ of integral trace $t\ge3$. For $q=2$ we would have $t^2=4X+2s+2$. For the minus sign $X$ is not a square. For the plus sign, $X+1=z^2$ implies $(z-1)(z+1)=p^n$. For odd $p$ these are coprime odd factors, giving $X=3$. For $p=2$ the two factors are powers of two differing by two, giving $X=8$.

For odd $q$ put $A=t-2s$ and
$$
 F=v^{-(q-1)/2}\frac{v^q-s}{v-s},\qquad
 4p^n=A F^2. \tag{4}
$$
The identity follows by squaring and using $v^q+v^{-q}=4X+2s$. The geometric sum defining $F$ is symmetric in $v,v^{-1}$, hence an integer polynomial in $t$. At $q=3$ it is $t+s$ and at $q=5$ it is $t^2+st-1$. It increases with odd $q$ since the next value minus the current one is $v^{-(q+1)/2}(v^{q+1}+s)(v-1)/(v-s)>0$. In particular $F\ge t-1\ge2$.

If $p$ does not divide $F$, then $F\le2$ by (4), forcing $q=3,t=3,s=-1$ and $p^n=5$. Otherwise reduce at a prime over $p$. In the residue field, $v^q=s$ by (4) and the geometric sum. If $v=s$ there, the sum gives $q=p$. Otherwise $v/s$ has order $q$ in a field of size $p$ or $p^2$, so $q\le p+1$.

We also have $A\le4p^2$. Indeed, if $A>4p^2$, (4) gives $p^3\mid A$. Hence $v=s$ in the residue field and $q=p$ is odd. Evaluating the polynomial $F$ at $t=2s$, or equivalently $v=s$, gives $\pm p$. Therefore $F\equiv\pm p\pmod{p^2}$ and $F\le2p$ by (4), contradicting $F\ge t-1$. Now
$$
 p^n<U=v^q<(4p^2+2)^{p+1}\le p^{5(p+1)}.
$$
This excludes every proper power once $n\ge5(p+1)$.

For $p=3$ the only exceptional pairs $(n,s)$ are $(1,+1),(3,+1),(5,-1)$. Indeed the odd prime $q$ must be 3 since no odd prime divides 8. Then $F=t+s$ differs from $A$ by three. The [integer lemma](../../formal/TraceBlocks.lean) leaves $(A,F,n)=(3,6,3),(9,6,4),(12,9,5)$. The middle case would use the excluded even minus exponent. The three exceptions actually occur by squaring a unit of trace 4 or cubing units of traces 5 and 10 respectively, using the larger root of $Z^2-tZ+1$.

## From the real regulator to the field discriminant

The totally positive generator has logarithm at most twice the ordinary real regulator $R$. Thus for large $n$,
$$
 n\log p\le \log U\le2R\ll\sqrt{D'}\log(2D').
$$
For the last inequality use the real quadratic class number formula and the harmonic sum up to the conductor for the quadratic character, bounding the tail by partial summation and periodicity. See also [Gras, Remark 2.2](https://arxiv.org/pdf/1801.04214v3#page=6). If $D'\ge n^2$ the required bound is immediate. Otherwise $\log(2D')\ll\log(2n)$. This proves (3) after reducing the constant to include the finitely many small inputs.

## Keeping the contributions separate

Factor exactly
$$
 p^{2m}-1=(p^r-1)\prod_{j=0}^a(p^{m/2^j}+1).
$$
No odd prime divides two factors. Raising a residue of $-1$ to an even power gives 1, and a divisor of $p^r-1$ gives 1 at every multiple of $r$. Thus the odd squarefree parts multiply without cancellation. Each factor loses at most a factor of two on discarding its even part.

For (1), keep the first two plus factors if $a\ge1$, and both signs at $m$ otherwise. Apply (3) and $D_m\ge b(p^{2m}-1)$. For (2), keep all factors. The sum of the logarithms of their exponents is
$$
 \log r+\sum_{j=0}^a\log(m/2^j)
 =(a+2)\log m-\tfrac12(a^2+3a)\log2.
$$
This gives (2) by (3). In the notation of the [finite ray test](../193/Ray.md), (1) implies $\log |A_m|\ll D_m^{1/4}\log(2D_m)$ at 3. The required inequality would have only logarithmic growth in $D_m$ on the right.

[PARI and Python](check.py) check the signed traces and the dyadic loss on finite inputs. The [Lean replay](verify.sh) covers the integer cube classification only, with [Natural Lean companions](../../natural/Reading/TraceBlocks.lean).
