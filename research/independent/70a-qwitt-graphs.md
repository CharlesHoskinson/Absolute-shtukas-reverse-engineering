# IR68a — Graph intersections, Artin conductors and the cost of ordinary conormals

**F0.7, F0.7a, BN-02.** We use the notation and ideal sequences of the [conormal calculation](70-qwitt-conormal.md), the actual finite q-Witt orders of [HQ1](../../manuscript/47-higher-ramified-qwitt.md), [QL1](../../manuscript/54-qwitt-refinement-and-limit.md), [CF3](../../manuscript/56-frobenius-cofiber-realization.md) and [IR56](58-qwitt-trace.md). The conductor recovered below is the classical Artin conductor of a given finite-monodromy representation. The construction recovers the individual lower ramification numbers by integral q-Witt graph intersections after closing under Verschiebung. We also compute the discrepancy of taking ordinary intersections in a tame range, and the full discrepancy for the conormal of the free disc. Independent review is pending.

## 1. Graph intersections at every stage

Let $L/\mathbf Q_p$ be finite Galois, with group $G$, inertia $I$, integer ring $C$, maximal ideal $\mathfrak m$, ramification index $e$, residue degree $f$ and unramified integer subring $U$. Let $M_j=W_j(C)$, $R_j=\mathbf Z_p[q]/(q^{p^j}-1)$, $O_r=\mathbf Z_p[q]/\Phi_{p^r}(q)$. For $g\in G$, $g\ne1$, the ordinary graph intersection ideal is

$$
B_j(g)=\big((g-1)x:x\in M_j\big)\subset M_j .
$$

Indeed $M_j/B_j(g)$ is the ordinary intersection ring of the identity and $g$ graphs in the relative square over $R_j$, by mapping the differences from the two tensor factors. Define $A_j(g)$ to be the smallest family of ideals containing $B_j(g)$ in each stage and carried into one another by $V$. Put

$$
i(g)=\min_{x\in C}v_L(gx-x),
 \qquad \Delta_j(g)=p^{-j}\ell_{\mathbf Z_p}\big(M_j/A_j(g)\big).
$$

Here $v_L$ is integral. Outside inertia $i(g)=0$. On inertia $i(g)=v_L(g\pi-\pi)$ for any uniformizer $\pi$, since $C=U[\pi]$ and $g$ fixes $U$.

**Theorem 1.** At every $j$,

$$
A_j(g)=J_j(\mathfrak m^{i(g)}),\qquad
  \Delta_j(g)=f i(g).
                                                                    \tag{1}
$$

This family is also stable under Frobenius. The ordinary discrepancy satisfies

$$
0\le \ell_{\mathbf Z_p}\big(A_j(g)/B_j(g)\big)
           \le f(e-1)\frac{p^j-1}{p-1}.                          \tag{2}
$$

It is zero outside inertia. For $g\in I$ of order $t>1$ and $e\le p-1$ it is exactly

$$
f\frac et\frac{p^j-1}{p-1}.                      \tag{3}
$$

In particular omitting the $V$-closure changes even a tame local conductor calculated from ordinary lengths.

**Proof of (1)–(2).** For $x\in C$, each Witt subtraction polynomial for $\tau_r(gx)-\tau_r(x)$ is divisible by $gx-x$. Thus the differences of all generators of $M_j$ lie in $J_j(\mathfrak m^{i(g)})$. This is an $F,V$-stable system of ideals by §2 of the conormal calculation. At the top the differences generate the full ideal $\mathfrak m^{i(g)}\otimes O_j$. Induction by the strict sequences (9) there and $V$ gives equality in (1). The length follows by comparing those sequences for $C$ and $\mathfrak m^{i(g)}$. If $g\notin I$ choose $u\in U$ with $gu-u$ a unit. The difference $\tau_j(gu)-\tau_j(u)$ belongs to $W_j(U)$ and is a unit there. In fact all its ghosts are units, giving a unit determinant for multiplication on the integral order. This proves the ordinary assertion outside inertia.

For $g\in I$, filter by support in layers $0,\ldots,r$. The $r$-th graded lattice of $A_j(g)$ is $p^{j-r}\mathfrak m^{i(g)}\otimes O_r$ in ghosts. In $B_j(g)$ use the difference

$$
V^{j-r}(\tau_r(g\pi)-\tau_r(\pi))
$$

and multiply by $M_j$. Its top within that support acquires all multipliers in $(U+p^{j-r}C)\otimes O_r$, since $F^{j-r}M_j$ contains $W_r(U)+p^{j-r}M_r$ by QL1 and $F^{j-r}V^{j-r}=p^{j-r}$. This costs at most $f(e-1)(j-r)\varphi(p^r)$ in that graded lattice. Sum the lengths using

$$
\sum_{r=0}^j(j-r)\varphi(p^r)=\frac{p^j-1}{p-1}.
$$

This proves (2). $\square$

## 2. A tame formula for the actual ordinary intersection

The following description works for any $g\in I$ of order $t>1$ prime to $p$, even if the whole extension is wildly ramified. Set $H=\langle g\rangle$, $D=C^H$, $e_0=e/t$. Choose a uniformizer with $g\pi=\zeta\pi$ for a primitive $t$-th root $\zeta\in U$. To see this, the reduction of $g\pi_0/\pi_0$ has order $t$ by tame inertia, since the kernel of this character is the first ramification group, a $p$-group. Lift the reduction to $\zeta$ and take $t^{-1}\sum_{a=0}^{t-1}\zeta^{-a}g^a\pi_0$, still a uniformizer by reduction in $\mathfrak m/\mathfrak m^2$. Then $T=\pi^t$ is a uniformizer of $D$, and $C=\bigoplus_{r=0}^{t-1}D\pi^r$.

Averaging over $H$ gives an integral projection $P_H$ on $M_j$ with image $W_j(D)$ by CF3. Its kernel is $(g-1)M_j$ additively, since $1-P_H$ is a multiple of $g-1$ in $\mathbf Z_p[H]$. Hence

$$
M_j/B_j(g)=W_j(D)/P_H B_j(g)
$$

as additive groups, also as rings by the map from the fixed subring. For $d\ge0$ put $m_d=\lceil p^d/t\rceil$. There is an exact formula

$$
P_H B_j(g)=
     \sum_{0\le a\le b\le j}
        p^a V^b\big(\tau_{j-b}(T^{m_{b-a}}) W_{j-b}(D)\big).
                                                                    \tag{4}
$$

Here on the right $V$ is evaluated before adding the submodules.

Indeed the lifts $V^a\tau_{j-a}(y\pi^r)$, $y\in D$, $0\le r<t$, and their $q$-multiples generate $M_j$ by top lifting. Those with $r=0$ are fixed. The others have zero average because on every nonzero ghost their coefficients transform by a nontrivial $t$-th root of unity. Thus the ideal $B_j(g)$ is generated by the latter elements. Multiply two such lifts, allowing also the second factor to be fixed, and order them by $a\le b$. A product with exactly one nonfixed exponent averages to zero. With both exponents $1\le r,s<t$ the average is nonzero only if $t\mid r p^{b-a}+s$. In this case the product itself is invariant, equal to

$$
p^a V^b\tau_{j-b}
                  \big(y^{p^{b-a}} z T^{(r p^{b-a}+s)/t}\big)
$$

for $y,z\in D$. The smallest resulting exponent is $m_{b-a}$, attained with $r=1$ and the appropriate $s$, and then $y=1$ allows arbitrary $z$. This proves inclusion from left to right and gives the $q$-multiples of all top generators on the right. To get the full principal submodules there, multiply inside the parentheses by $V^l\tau_{j-b-l}(z)$. The resulting exponent at $b+l$ is $p^l m_{b-a}\ge m_{b+l-a}$, already available by the preceding products. This proves (4).

Suppose now $e\le p-1$. Then $p\ge3$, $t e_0\le p-1$ and

$$
m_d\ge1+d e_0,\qquad p^h\ge1+2h e_0
                          \quad(d,h\ge0).
$$

For the first inequality use $p^d\ge1+d(p-1)$ and the ceiling. At layer $j-k$ of a product above with $k\ge b$, its least possible $D$-valuation in the coefficient factor is bounded below by

$$
e_0(a+b)+p^{k-b}m_{b-a}\ge 1+2ke_0 .
$$

The valuation statement means membership in the indicated ideal tensored with $O_{j-k}$. Equality in the bound is supplied at each such layer by taking $a=b=k$ and the least exponent $m_0=1$, with arbitrary coefficient $z\in D$. These elements vanish in all higher layers. Solving from the highest layer down now gives the exact product lattice

$$
P_H B_j(g)=
                     \prod_{k=0}^j p^{2k}\mathfrak m_D\otimes O_{j-k}.
$$

The ambient ghost index of $W_j(D)$ has length $fe_0\sum_k k\varphi(p^{j-k})$ by HQ1. Subtract this from the index of the last product to get

$$
\ell(M_j/B_j(g))=f p^j+f e_0\frac{p^j-1}{p-1}.
$$

Since $i(g)=1$ this gives (3). For instance already a tame quadratic involution at $p=3$ with $e=2$, $f=1$, $j=1$ has ordinary length $4$ and $V$-closed length $3$.

## 3. Conductors and the refinement law

Set $a_j(g)=-\Delta_j(g)$ for $g\ne1$ and choose $a_j(1)$ so that $\sum_{g\in G} a_j(g)=0$. Define $s_j$ similarly using $(\Delta_j(g)-f)_+$ in place of $\Delta_j(g)$. Then $a_j,s_j$ are the Artin and Swan class functions with the usual normalization for $L/\mathbf Q_p$. In particular for every characteristic-zero finite-dimensional representation $V$ of $G$, with character $\chi$,

$$
\begin{split}
 \frac1{|G|}\sum_g a_j(g)\chi(g^{-1})
      &=\sum_{n\ge0}\frac{|G_n|}{|I|}
                   \operatorname{codim} V^{G_n},\\
 \frac1{|G|}\sum_g s_j(g)\chi(g^{-1})
      &=\sum_{n\ge1}\frac{|G_n|}{|I|}
                   \operatorname{codim} V^{G_n},
 \end{split}                                                       \tag{5}
$$

where $G_n=\{1\}\cup\{g\ne1:i(g)\ge n+1\}$ are the lower ramification groups. Indeed each $i(g)$ for $g\ne1$ is the sum of membership indicators in the first list, and $(i(g)-1)_+$ uses the second. Use (1), $|G|=ef$ and the characteristic-zero averaging formula on each subgroup. Thus (5) uses the graph intersections for each individual $g$, even when a character has nontrivial wild restriction. For the regular representation, $a_j(1)=f d_C$ by the different formula. Equivalently

$$
\sum_{g\ne1}\ell(M_j/A_j(g))=\ell(S_j(0))
$$

for the actual trace-dual quotient of IR56. This follows also by factoring the derivative of the minimal polynomial of $\pi$ over $U$ as $\prod_{g\in I,\ g\ne1}(\pi-g\pi)$ and applying IR56 (1).

The normalization has the exact refinement law. For $H\triangleleft G$ and $\bar g\in G/H$ one has

$$
a_j^{L^H}(\bar g)=|H|^{-1}\sum_{h\in H}a_j^L(gh),
       \qquad
       s_j^{L^H}(\bar g)=|H|^{-1}\sum_{h\in H}s_j^L(gh).
                                                                    \tag{6}
$$

We include a direct proof. If $\bar g\ne1$ is in inertia we may choose $g\in I$, and the inertia lifts of $\bar g$ are exactly $gH_0$, $H_0=H\cap I$. This uses the surjection of inertia groups, also seen by residue degrees since $|H_0|$ is the relative ramification index. Put $K=L^{H_0}$, unramified over $L^H$. A uniformizer of $L^H$ is one of $K$, so the lower number of $g$ on $K$ equals that of $\bar g$ on $L^H$. On $L/K$, totally ramified, take

$$
P(X)=\prod_{h\in H_0}(X-h\pi)\in\mathcal O_K[X].
$$

Its constant coefficient is a uniformizer of $K$. In $(gP-P)(\pi)$ the constant term has $L$-valuation $|H_0|i(\bar g)$ and every other term has strictly greater valuation by definition of the lower number. Here $g$ acts on $K$ since $H_0$ is normal. Factoring $(gP)(\pi)$ instead gives

$$
|H_0|i(\bar g)=\sum_{h\in H_0} i(gh).
$$

The residue degree of $L^H$ is $f|H_0|/|H|$, giving (6) on nonidentity inertia elements, including the subtraction of one for Swan. Outside inertia all these terms vanish. The value at the identity follows from the zero sums over the groups. This proves (6) for the actual lengths of the $V$-closed intersections and hence invariance of (5) under inflation. No assertion of exact integral averaging on arbitrary Galois lattices is involved.

Together with the unramified Frobenius and degree-zero invariant factor of CF3, these calculations recover the classical local polynomial and conductor data of a given finite representation at every ramified prime. They do not identify the graph rings with continuous inertia cohomology. The distinction in [WI4–5](../../manuscript/21-integral-inertia.md) remains essential. Nor do these class functions supply the geometric global trace or spectral positivity required for unrestricted Artin or GRH applications.

## 4. The wild action on the positive filtration

For $a\ge1$, (10) of the conormal calculation gives

$$
J_j(\mathfrak m^a)/J_j(\mathfrak m^{a+1})
       \simeq\bigoplus_{r=0}^j(\mathfrak m^a/\mathfrak m^{a+1})
                     \otimes O_r.                                \tag{7}
$$

This uses $2a\ge a+1$. Suppose $g$ is nontrivial in wild inertia. Write $s=i(g)-1\ge1$ and $\delta=g\pi/\pi-1$ of valuation $s$. Then $g-1$ carries $J_j(\mathfrak m^a)$ into $J_j(\mathfrak m^{a+s})$, and on the corresponding graded pieces (7) it is multiplication by $a\delta$ on every component. In fact for $y=\pi^a u$,

$$
gy-y\equiv a\delta y \pmod{\mathfrak m^{a+s+1}}
$$

because $gu-u\in\mathfrak m^{s+1}$. In $\tau_r(gy)-\tau_r(y)$ the positive-index subtraction polynomials contain the factor $gy-y$ and have degree at least $p$ in $y,gy$. They lie in $\mathfrak m^{a+s+1}$, proving the assertion. Thus if $p\nmid a$ the first nonzero shifted action is an isomorphism of these additive graded pieces, of $\mathbf F_p$-dimension $fp^j$. The action on a single graded piece without its shift would have missed it.

For $x=\pi^n u\in L^\times$, $u\in C^\times$, a related calculation gives

$$
\tau_j(gx/x)-1\quad\longmapsto\quad (n\delta)_{0\le r\le j}
          \quad\text{in }J_j(\mathfrak m^s)/J_j(\mathfrak m^{s+1}).
                                                                    \tag{8}
$$

Indeed $gx/x\equiv1+n\delta\bmod\mathfrak m^{s+1}$. At a unit equal to one modulo the ideal the subtraction polynomials at **every** index have first-order coefficient one, by the calculation in (10) of the conormal note. Therefore a combination $\sum_b\tau_j(c_b)(\tau_j(gx_b/x_b)-1)$ in this quotient has at layer $r$ the coefficient

$$
\left(\sum_b n_b\bar c_b\right)^{p^{j-r}}\delta.
$$

This is the actual residue functional of IR58, twisted by residue Frobenius on the coefficient of each layer. Differences of ordinary coordinates contribute zero at this order since $i(g)=s+1$. The [finite flat construction](70b-qwitt-boundary.md) treats all traits and also specifies the higher quotient that survives arbitrary ramified extension.

## 5. Exact discrepancy of the two conormals on the free disc

In this section $C$ may be the integer ring of any finite extension of $\mathbf Q_p$. Put $B=C[X]$, $I=(X)$. In the ordinary conormal $J_j(I)/J_j(I)^2$ the kernel of the projection to (10) of the conormal calculation is

$$
K_j=J_j(I^2)/J_j(I)^2.
$$

It is precisely the torsion subgroup, with the following elementary divisors. Use $r(w)=\lfloor\log_p(w-1)\rfloor$ for $w\ge2$ and $l(w)=\min(v_p w,r(w))$. Then

$$
K_j\simeq\bigoplus_{2\le w\le p^j}
              W_{l(w)}(C)/p^{j-r(w)}W_{l(w)}(C)
                                                                    \tag{9}
$$

as additive groups, also with the natural group-ring actions. In particular

$$
\frac{\ell_{\mathbf Z_p}(K_j)}{efp^j}
        =j-\frac{1-p^{-j}}{p-1}.                                  \tag{10}
$$

Thus the ordinary conormal would have an unbounded normalized length of extra torsion, already on this polynomial chart.

**Proof.** Use the one-variable monomial decomposition of [the plane note](67-qwitt-planes.md), (6) and §7. Explicitly at positive weight $w$ the weight piece of $J_j(I)$ is

$$
V^{j-l}\big(W_l(C)\,\tau_l(X^{w/p^l})\big),
                 \qquad l=\min(j,v_p w).
$$

For $J_j(I^2)$ use instead $l'=\min(j,v_p w,\lfloor\log_p(w/2)\rfloor)$ and require $w\ge2$, since the monomial lifts must have exponent at least two. To see the direct sum assertion for either ideal, lift a polynomial at the top by the separate monomials of admissible exponent, then use (9) of the conormal note. The supports are disjoint monomials at every layer on which two different weights occur. For $w\ge2$ one has $l'=\min(j,l(w))$. Indeed a divisor $p^u$ of $w$ is at most $w-1$ precisely when it is at most $w/2$.

Now fix a split $w=u+v$ with $u,v>0$. Write $a=\min(j,v_p u)$ and $b=\min(j,v_p v)$ and exchange the two terms so $a\le b$. Then $a\le l'$. In the displayed $W_{l'}(C)$ coordinates of $J_j(I^2)$ the subgroup generated by products for this split is exactly

$$
p^{j-b} V^{l'-a}W_a(C).                      \tag{11}
$$

In fact the two ghosts on the common layers carry multipliers $p^{j-a}$ and $p^{j-b}$, and the receiving monomial carries $p^{j-l'}$. On the coefficient at the shorter support $a$ we get the full $W_a(C)$ by using one as the coefficient at $b$.

Set $R=\min(j,r(w))$. In every split $b\le R$. Taking $u=p^R$ and $v=w-p^R$ gives $b=R$ and $a=l'$ after sorting. To check the latter, if $v_p w<R$ then $v_p(w-p^R)=v_p w$. Otherwise both terms are divisible by $p^R$. Thus (11) for this split gives the full $p^{j-R}W_{l'}(C)$, containing all other contributions. This proves (9), since $R=j$ for $w>p^j$. The split conormal for $I$ in (10) of the conormal note is torsion-free here, so the kernel is the full torsion.

For the length, write $j-r(w)$ as a sum of ones indexed by $b$ with $r(w)<b\le j$. For $b\ge1$,

$$
\sum_{2\le w\le p^b}p^{l(w)}
          =\sum_{a=0}^{b-1}\varphi(p^a)(p^{b-a}-1)
          =b\varphi(p^b).
$$

The first equality counts multiples of $p^a$ strictly larger than $p^a$, and the second is a geometric sum. Since $W_l(C)$ has rank $ef p^l$, the length of (9) is $ef\sum_{b=1}^j b\varphi(p^b)$. Summation by parts gives (10). $\square$

The computation concerns the chosen q-Witt ideal conormals. It does not equate $K_j$ with the higher terms of a derived tensor product. In particular (9) and the periodic Tor groups of QL3 have different origins.

## 6. Exact checks

Run `python3 -B computations/CP-IR68/check_graphs.py` at the repository root. [The verifier](../../computations/CP-IR68/check_graphs.py) uses the code of [IR55](../../computations/CP-IR55/check_qwitt.py), [IR65](../../computations/CP-IR65/check_planes.py) and [IR62](../../computations/CP-IR62/check_slopes.py). The program builds all $q$-translates of products $x(gy-y)$ in the $V$-lifted monomial basis, first at the receiving stage and then including every $V$-translate from lower stages. It computes the indices in the ghost product by modular elimination and subtracts the HQ1 ambient index. Two consecutive precisions give identical lengths, excluding any omitted higher elementary divisors.

For $\pi^e=p$, $p\in\{3,5,7,11,13\}$, $1<e\mid p-1$ and every $1<t\mid e$, use the automorphism multiplying $\pi$ by a primitive $t$-th root and stages $0\le j\le3$, $ep^j\le80$. All 47 pairs of ordinary and $V$-closed indices agree with (1) and (3). For $\mathbf Q_p(\zeta_{p^a})$ use $(p,a)=(2,2),(2,3),(2,4),(3,2)$ and all nonidentity automorphisms $g_b$ of exponent $b$, $0\le j\le3$, $ep^j\le50$. There $i(g_b)=p^{v_p(b-1)}$ by the valuation of $\zeta_{p^a}^{b-1}-1$. The 47 further pairs all meet (1) and (2). For $\mathbf Q_2(\zeta_8)$ at $j=2$ the ordinary and closed lengths were $11,8$ for $g_3$ and $22,16$ for $g_5$.

For the free-disc calculation take $\pi^e=p$, $p\in\{2,3,5,7\}$, $1\le e\le3$, $0\le j\le3$, $ep^j\le45$ and weights $2\le w\le p^j+8$. The program constructs products from every split into positive weights and every pair of supported Teichmüller monomials, and tests the index of the span on the appropriate support. All 423 matrices agreed with (9) in length and the totals with (10). The tests concern these finite examples. The group formulas and refinement law are proved above.

[Checkpoint and tests](../../checkpoints/CP-IR68-qwitt-conormal.md)
