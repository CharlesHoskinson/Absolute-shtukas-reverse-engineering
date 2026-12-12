# Internal audit of the AP181 exterior cone

**Verdict.** [Result.md](Result.md) gives the correct two ideals and the correct cost after forgetting ambient linearity. The same separation persists at finite precision, with the two exponents capped separately. An elementary splitting over the root DVR gives a second proof of the base cost.

## Differential and homotopy audit

Use the notation of Result.md and the free presentation of [AP181 §§2,4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/114-total-cartier-log-support-correction.md). The sign of the coefficient of the logged form is negative. After multiplying the first relation by $V^{1-M}$ and using the new form basis one obtains $x=Me-f l$ and $y=b e+M w$. The second-root cross term is positive. The total first column is $r^D x$, and the exterior comparison scales a divided-power monomial by $r^{jD}$. All these comparisons are termwise injections before reduction. The cofiber therefore uses the quotient in the strict degrees, without a further shift.

In the left-wedge convention write $d=d_x+d_y$. The two cross compositions cancel by exterior anticommutativity and use the same reduction of coefficients, including at $j=1$ where both vanish. Each square vanishes separately. Lowering a divided power contributes no factor of its index. Changing from right to left wedge, if needed, is achieved by rescaling form degree $h$ by $(-1)^{h(h-1)/2}$.

For $H=r^D\iota_u$ raising $j$ by one, well-definedness follows from $r^D r^{jD}=r^{(j+1)D}$. The $y$ part of $dH+Hd$ is $r^D u(y)$ with $i$ lowered and $j$ raised when $i>0$, zero when $i=0$. The $x$ part is $r^D u(x)$ on the original summand. At $j=1$ the missing route through $j=0$ contributes nothing, since the other route and the claimed scalar both vanish modulo $r^D$. At form degrees zero and three the exterior identity still applies, with one composite zero. For $u=-l^*$ the sign gives $+f$, and for $u=(M e^*-b w^*)/r^{\min(v,N)}$ the two evaluations are $u(y)=0$, $u(x)=r^L$. This proves the upper bounds including the endpoints of the complex.

## Detection before and after restriction

Let $e=E(q)$ and $a=D$ if $q=1$, $a=E(q-1)$ otherwise. The bottom cycle supported at $j=q$ with coefficient $r^{(q-1)D}$ has annihilator exactly $(r^D)$. On restriction to $S=A/(f)$, the ordinary quotient complex computes derived restriction since each term is $f$-regular. In the proposed cycle $z$ the first surviving equation for $v<N$ is $M z_q+b z_{q-1}=0$. Both the remaining $w$ coefficient and any next $e$ coefficient are multiples of $M z_{q-1}$, of order $qD-e+2N-v\ge(q-1)D$. For $v\ge N$ the sole test has order $qD-e+N\ge(q-1)D$. There are no incoming boundaries. Thus the restricted cycle has annihilator exactly $(r^e)$ over $S$. This works also at $q=1$ by using just $z_1=1$.

For ordinary cohomology at $q\ge2$ the bottom $l$ equations force the $j$th coefficient into $(r^{(j-1)D})$ by regularity of $f$. Wedging the lifted restricted cycle at index $q-1$ with $l$ kills the additional $-f l$ term. Modulo $f$ no boundary in this degree has an $l$ component. Its highest coordinate detects every scalar outside $(r^a,f)$. In both arguments intersection with $(r^D)$ gives the asserted ideal since $f$ is regular modulo $r^D$. Contraction uses faithful freeness of $S$ over the base. This proves the simultaneous cohomology ideal independently of the individual higher-degree calculations.

The proposed base-linear homotopy is valid. In the next degree only the $x$ arrow from the $j=q$ summand can enter the selected $l$ coordinate. The injection $-f$ modulo $r^D$ splits over the base because its quotient is free there. The return map lands in the $r^{(q-1)D}$ part of that summand, killed by the outgoing reduction. Thus it creates no unwanted next-degree term. The exact difference of the derived exponents occurs when $q\ge2$ and $(q-1)D<D+L$. This compares root exponents. In this strict range the lower exponent is a multiple of $M$, so rounding to integer powers of $p$ still detects the difference.

## Derived reduction at every precision

Let $m\ge1$, $t=Mm$, $A_t=A/(r^t)$, $B_t=B/(r^t)$ and
$$
C_t=C_q\otimes_A^{\mathbf L}A_t,\qquad e_t=\min(e,t),\qquad a_t=\min(a,t).
$$
Then the exact ideals are
$$
\begin{aligned}
\operatorname{Ann}_{D(A_t)}(C_t)&=(r^{e_t}, f r^D),\\
\operatorname{Ann}_{A_t}H^*(C_t)&=(r^{a_t}, f r^D),\\
\operatorname{Ann}_{D(B_t)}(C_t)&=(r^{a_t}).
\end{aligned}
$$
Here the last line is for the underlying base complex. The corresponding least powers of $p$ have exponents $\min(m,\lceil e/M\rceil)$ and $\min(m,\lceil a/M\rceil)$. These formulas include the zero scalar at precision $p^m$.

**Upper bounds.** The derived ambient annihilators survive derived tensor. The same holds over the base for the base-linear bound, since $A$ is flat over the DVR, giving the same underlying derived reduction. Thus $r^{a_t}$ acts by zero on cohomology, as does $f r^D$ by the ambient homotopy.

**Lower bounds.** For any of the integral complexes $K$ used here, its derived reduction fits into
$$
0\to H^i(K)/r^t\to H^i(K\otimes^{\mathbf L}_B B_t)\to H^{i+1}(K)[r^t]\to0.
$$
In particular a cycle of order $r^u$ supplies a test via its multiple $r^{\max(u-t,0)}$ in the right term, regardless of divisibility in the larger cohomology module. The bottom cycle before restriction forces membership in $(r^{\min(D,t)})$. For the ambient derived bound, further restrict $C_t$ by derived tensor to $S/(r^t)$. Associativity and regularity of $r$ on $S$ give the derived reduction of the original strict restriction. The restricted bottom cycle now forces membership in $(r^{e_t},f)$. For the cohomology bound, apply the right-term test directly to the $l$ cycle above, scaled by $r^{\max(a-t,0)}$. Its top $l$ coefficient modulo $f$ forces membership in $(r^{a_t},f)$. Intersections with the first constraint give the stated ideals, including when $t\le D$ where the bottom test alone forces the zero ideal in $A_t$. Contraction yields the base lower bound.

**Independent DVR splitting check.** Over the root DVR every module has a free resolution of length at most one, since a submodule of a free module over a PID is free. No finite generation of the ambient Laurent module is needed. Hence the bounded underlying complex splits noncanonically as the direct sum of its shifted cohomology modules. Indeed the connecting maps of successive truncation triangles have only Ext groups of degree at least two after splitting the lower truncation. This recovers the integral base cost $a$. Tensor that splitting with $B_t$ in the derived sense. Each summand is killed by $r^{a_t}$, and the torsion test above detects order $r^{a_t}$. Splitting over $B_t$ itself would be unjustified. For example the derived reduction of $B/(r^D)$ for $0<D<t$ is the two-term free complex with differential $r^D$. Its two cohomology modules are each isomorphic to $B_t/(r^D)$, of infinite projective dimension by the periodic resolution alternating $r^D,r^{t-D}$. A split sum of those modules could not be perfect.

## Finite sign check

A in-memory test computed $d^2$ and both anticommutators on every exterior basis state for $1\le q\le8$, $(M,n)=(3,1),(5,1),(25,2)$ and $v=1,2,5,Mn,Mn+1$. For this formal sign and modulus test the scalar $r$ was evaluated at 2, the scalar $M$ in the columns at $2^N$, and $f$ at 3. All 5940 homotopy checks passed. This tests the combinatorics of the normalized presentation only. It does not simulate a root DVR or certify a higher supported comparison.
