# Which primes can defeat the midpoint comparison?

Local deduction pending review. Use the [moving midpoint family](../159/Shifts.md) and its [squared equation](../188/Square.md). Write $[n]_P$ for the largest divisor of a positive integer $n$ supported on a fixed finite set of primes $P$.

Let $S$ be a nonempty finite set of odd primes, $k$ their product, and $D$ supported on $S$. Take $0<j<D$ coprime to $D$, both 1 modulo 16. Put
$$
 A=(D-j)/2,\quad B=(D+j)/2,\quad
 C=(B^k+A^k)/D,\quad U=(B^k-A^k)/j.
$$

**Fixed primes.** For every $\epsilon>0$,
$$
 [jABCU]_P\ll_{P,k,\epsilon} jD^\epsilon. \tag{1}
$$
Thus the same allowance pays simultaneously for the primes in the numerator, the three conductor factors and the extra geometric sum in the squared equation. The constant is ineffective.

**Proof.** Enlarge $P$ to contain $S$. Regard $F=XYABCU$ as a binary form in $X=D,Y=j$. It equals
$$
 AB(B^{2k}-A^{2k}).
$$
The linear change to $A,B$ is invertible over the rationals. In those coordinates the roots are zero, infinity and all the distinct $2k$th roots of unity. Hence the projective zeros are simple, including at $X=0$ and $Y=0$.

For each $p\in P$ there is a finite list of pairs of independent linear forms with algebraic coefficients in $\mathbb Q_p$. At every primitive pair $(x,y)$ one pair on that list satisfies
$$
 |L_1(x,y)L_2(x,y)|_p\ll_{p,k}|F(x,y)|_p.
$$
Indeed on the chart $|y|_p=1$ use $z=x/y$ in $\mathbb Z_p$. Near a root $a$ in that chart take $X-aY,Y$. The quotient of $F(z,1)$ by $z-a$ is nonzero at $a$, so its absolute value is bounded below nearby. On the compact complement of these neighborhoods the polynomial itself is bounded away from zero and $X,Y$ suffice. Interchange coordinates for the other chart. This argument permits bad reduction, including at 2.

Take $X,Y$ at infinity. The product in [Evertse, Theorem 9.2, printed p. 152](https://pub.math.leidenuniv.nl/~evertsejh/dio17-9.pdf#page=2) is at most a constant times
$$
 Dj/[F(D,j)]_P=j/[jABCU]_P,
$$
since $[D]_P=D$. For each of the finitely many choices of forms, a product at most $D^{-\epsilon}$ forces $(D,j)$ onto finitely many rational lines. Each line contains at most one primitive positive pair. Absorb these exceptions in the constant. This proves (1).

**Pointwise consequence.** Write $Q(n)=n/\operatorname{rad}(n)$ and $M=Q(ABC)/[Q(ABC)]_P$. Then
$$
 \frac{Q(ABC)}{j}\ll_{P,k,\epsilon}
 D^\epsilon\frac{M}{[jU]_P}. \tag{2}
$$
This follows by multiplicativity of the operation $[\cdot]_P$ on all products and $Q(ABC)\mid ABC$. For $j\le D^{1-\delta}$ with fixed $\delta>0$, the round 159 argument therefore gives the coefficient-one comparison whenever $M\le [jU]_P D^{o(1)}$. In particular it holds if all primes occurring at least twice in $ABC$ belong to a fixed set, with arbitrary exponents. This says nothing about how often that condition holds.

Conversely, along any sequence with $Q(ABC)/j\ge D^\eta$ for fixed $\eta>0$, every fixed $P$ eventually satisfies
$$
 \sum_{p\notin P,\ p\mid ABC}(v_p(ABC)-1)\log p
 \ge \log [jU]_P + (\eta-o(1))\log D.
$$
A search confined to high powers of fixed primes cannot produce such a sequence. There is no uniformity here for a growing set $P$.

**Sharpness.** Even the conductor factors alone need the power one of $j$. Take $D=81^m$, $q=5^m$. Choose the least positive $r\equiv D\pmod q$ with $r\equiv1\pmod{16}$, so $r\le16q$. For $j$ take $r+16q$ or $r+32q$, avoiding divisibility by 3. This is possible since the step is a unit at 3. Then $16q<j\le48q$, $j<D^{1/2}$ eventually, and $q\mid A$. Thus
$$
 [Q(ABC)]_{\{5\}}\ge q/5\ge j/240.
$$
No exponent below one on $j$ with an arbitrarily small power loss in $D$ works uniformly. The [replay](check.py) checks the factorization, the local charts on finite residue rings and this construction. It does not verify the Subspace Theorem or supply the missing estimate for moving primes.

## A single sequence with no remaining numerator allowance

In the construction choose the smaller admissible $j$ and set $a=A/q$. Then
$$
 \frac{Q(ABC)}{j}=\frac{q}{j}\,
 \frac{Q(aBC)}{\operatorname{rad}(5aBC)/\operatorname{rad}(aBC)}.
$$
The last denominator is 1 or 5. Thus the coefficient-one comparison on this explicit sequence is equivalent, by round 159, to
$$
 \log\operatorname{rad}(aBC)=m\log(81^4/5)+o(m).
$$
Indeed $aBC\asymp D^4/q$ and $q/j$ is bounded above and below by positive constants. For every fixed $P$, (1) already gives $[aBC]_P=D^{o(1)}$ by adjoining 5 and dividing out $q$. This holds for the full prime powers. Proving the displayed radical formula still requires controlling the repeated part at varying primes.

There is a direct way to generate the test inputs without searching for triples. Since $j=D-2qa$ and $j\equiv D\equiv1\pmod{16}$, $a$ is a multiple of 8. The construction takes $a=8(\lfloor (81/5)^m/16\rfloor-i)$ with $i=1$ unless this makes $3\mid a$, in which case $i=2$. Thus even the single factor $a$ would need $\log\operatorname{rad}(a)=m\log(81/5)+o(m)$. This is a necessary consequence, not a proof of that estimate.
