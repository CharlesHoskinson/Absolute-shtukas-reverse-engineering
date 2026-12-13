# Moving the numerator at a genuine midpoint crossing

Use the [coefficient-one comparison and normalization](../123/Odd.md). Fix a nonempty finite set of odd primes, let $k$ be their product and take positive $D$ supported on that set. Let $j$ be positive and coprime to $D$, with $D\equiv j\equiv1\pmod{16}$ and $j\le D^{1-\delta}$ for fixed $0<\delta<1$. Put
$$
 A=(D-j)/2,\quad B=(D+j)/2,\quad L=B^k,\quad R=A^k,\quad H=L+R=DC.
$$
Write $Q(n)=n/\operatorname{rad}(n)$. The coefficient-one comparison on this family is equivalent to
$$
 Q(ABC)\le jD^{o(1)}
$$
uniformly as $D$ grows. This is a proposed reduction, pending independent review.

Indeed $A,B$ are coprime by the odd coprime inputs. The proof in round 123 applies directly. We have $8\mid A$, $B\equiv1\pmod8$, $C$ coprime to $AB$ and $C\equiv kB^{k-1}\pmod D$ by alternating expansion. Thus $\operatorname{rad}(D)\mid C$, $N=\operatorname{rad}(ABC)$ and the numerator $u=BC$ satisfies the full grid since $H-u=AC$. In particular the dyadic collision uses $8\mid AC$.

With $v=j/D$, the lift is $(1+v)/2$ and the shape is $1/2+kv/2+O_k(v^3)$. Since $kf'(1/2)>1$, its physical size is comparable to $v$. Also $2h_F=k\log D+O_k(1)$ and $ABC\asymp_k D^{k+1}$. Thus
$$
 s\le\log(j/D)+O_k(1),\qquad
 \log N-2h_F=\log D-\log Q(ABC)+O_k(1).
$$
The first term is at most $-\delta\log D+O_k(1)$, so coefficient one forces the asserted bound. Conversely that bound gives $N/H\ge D^{\delta-o(1)}$. The grid step $4N$ then makes the displayed lift the unique minimizer. The corrected log size equals $\log j-\log Q(ABC)+O_k(1)$.

In particular take $D=x^4$, $j=y^4$ for odd coprime positive integers $x,y$, with $x$ supported on the fixed set and $y=x^{o(1)}$. The full-family comparison would imply
$$
 \log\operatorname{rad}(x^2-y^2)=(2+o(1))\log x.
$$
Indeed $x^2-y^2$ divides $AB=(x^8-y^8)/4$ because the quotient $(x^2+y^2)(x^4+y^4)/4$ is integral. This allows growing odd shifts, even with prime support varying in $y$. No corresponding assertion for even shifts is proved here.
