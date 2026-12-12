# IR71 — The absolute index of a q-Witt plane

**F0.7, F0.7a, BN-01, BN-02, BN-09.** Keep the same plane on every ghost in a fixed frame as in [IR70](72-qwitt-filtered-planes.md). Over a fixed number field the extra index of a nonrational plane grows logarithmically with the prime cutoff. We compute its minimum over all finite scalar extensions. It is uniformly bounded in both the field and the level. A single radical extension of degree the level always suffices and this degree can be necessary.

The proof works with the actual q-Witt Frobenius and Verschiebung. A sequence of square matrices of size the ambient dimension computes the answer over the original local ring. In dimension two the result is a piecewise linear function of the distance to the prime field. The minimum optimizes the **extra index alone**. We also give the price in discriminant, including a lower bound that applies to *any* minimizing extension. No height conjecture or tensor comparison enters. Independent review is pending.

## 1. Statement

Let $F$ be any number field of degree $d$ and $W\subset F^n$ a plane of rank $r$. Write $m=n-r$. For $v\mid p$ write $K=F_v$, $C=\mathcal O_K$, with absolute ramification index $e=e_v$, residue degree $f=f_v$ and normalized valuation $v_p(p)=1$. Let $O_i=\mathbf Z_p[q]/\Phi_{p^i}(q)$ of rank $\varphi_i=\varphi(p^i)$, including $O_0=\mathbf Z_p$. A tensor with $O_i$ is over $\mathbf Z_p$. We use [HQ1](../../manuscript/47-higher-ramified-qwitt.md) and the notation of IR70. Thus $M_j(C)$ is the actual q-Witt order on the ghost layers $0,\ldots,j$ and

$$
 \begin{split}
 L&=W_K\cap C^n,\qquad P_j=\prod_{i=0}^j L\otimes O_i,\qquad
 T_j=P_j\cap M_j(C)^n,\\
 E_j(K)&=\ell_{\mathbf Z_p}(P_j/T_j)-efr\,\frac{p^j-1}{p-1},\\
 \mathcal E_N(W/F)&=\sum_{p^j\parallel N}\frac{\log p}{p^j}
                        \sum_{v\mid p}\frac{E_j(F_v)}{d}.
 \end{split}                                                     \tag{1}
$$

The normalized degree over $\mathbf Q$ of the global intersection in its Parseval metric is $-h_2(W)-r\delta_F/2-\mathcal E_N(W/F)$ by [IR70a](72a-qwitt-prime-slopes.md). Here $\delta_F=d^{-1}\log|\operatorname{disc} F|$.

**Recursion.** Choose any quotient matrix $\Pi:C^n\to C^m$ with kernel $L$ and image $C^m$. Set $B_0(h)=I_n$ for $h\ge0$. At stage $a$ put

$$
      Q_a=\Pi B_a(0)C^n,\qquad
      G_a\in\mathrm{GL}_n(C),\qquad
      \Pi B_a(0)G_a=[0\ \ R_a],
$$

where the last $m$ columns give a basis of $Q_a$. With $[u]$ on a matrix denoting entrywise $u$-th power, set

$$
    B_{a+1}(h)=B_a(h+1)G_a^{[p^{h+1}]}
                       \begin{pmatrix} I_r&0\\0&pI_m\end{pmatrix}.
                                                                    \tag{2}
$$

Every $B_a(h)$ is invertible over $K$, since the entrywise powers preserve invertibility modulo the maximal ideal. In particular these choices exist by freeness over a DVR. Only $a+h\le j$ is needed for stage $j$.

**Theorem 1.** One has $Q_0=C^m$, $pQ_{a-1}\subseteq Q_a$, and

$$
     d_a(W,v)=\frac{1}{e}\ell_C(Q_a/p Q_{a-1})\in[0,m]
     \quad (a\ge1)
$$

is independent of the choices and unchanged on scalar extension. The local normalized index never increases on finite extension. Its minimum is

$$
 \boxed{\displaystyle
 \min_{K'/K}\frac{E_j(K')}{e_{K'}f_{K'}p^j}
              =\sum_{a=1}^j\frac{d_a(W,v)}{p^{2a}} .}              \tag{3}
$$

The minimum is attained over $K(\pi^{1/p^j})$ for **any** uniformizer $\pi$ of $C$. Consequently

$$
 \boxed{\displaystyle
 \min_{F'/F}\mathcal E_N(W/F')
   =\sum_{p^j\parallel N}\log p
             \sum_{v\mid p}\frac{e_vf_v}{d}\sum_{a=1}^j\frac{d_a(W,v)}{p^{2a}}
   \ \le\ m\sum_p\frac{\log p}{p^2-1}.}                            \tag{4}
$$

For $N>1$ take $F'=F(b^{1/N})$ with $v_p(b)=1/e_v$ at all $v\mid N$. This extension has degree $N$ and solvable normal closure over $F$. One may arrange

$$
       \delta_{F'}-\delta_F\le
           3\log N+2\log(2d)+2\delta_F.                            \tag{5}
$$

There are rank-one examples requiring $[F':F]$ divisible by $N$ for **any** prescribed $N$. For squarefree $N$ it suffices to take $n=2$. Over each unramified base the last digit $d_j$ detects a divisibility condition (§5).

## 2. A filtration with two different scalar actions

We give the local proof. For a finite local extension use its own integral modules. Top projections are modules over the whole top ring by surjectivity $M_j(C)\to C\otimes O_j$. Equation (7) of IR70 is

$$
 E_j(K)=\sum_{i=1}^j \ell_{\mathbf Z_p}
            \big((L\otimes O_i)/\operatorname{top} T_i\big).
                                                                    \tag{6}
$$

Each top lattice extends into the corresponding one over a larger field. A finite length $C$-module has $\mathbf Z_p$-length $f$ times its $C$-length. On extension the latter multiplies by the relative ramification index. Thus the left side in (3) is nonincreasing under further extension.

Use the valuation ring $S$ of the algebraic closure, taking the union of the finite ghost orders, without completion. Finite tuples and relations can always be taken over a finite extension. Write $M_j$ for $M_j(S)$. The exact sequence with top projection and kernel $V M_{j-1}$ persists. Moreover $F:M_j\to M_{j-1}$ is now onto. Indeed the additive generators are $V^c q^b\tau_{j-c}(z)$, with $\tau_l(z)$ having $i$-th ghost $z^{p^{l-i}}$. Use top surjectivity and induction with $V$ for generation. A $p$-th root of $z$ lifts each generator by $F$ since $F$ forgets the highest conductor and $V$ multiplies lower ones by $p$.

In $M_j^n$ define $U_{j,a}$ by requiring the highest $a$ ghosts to belong to the plane. Thus $U_{j,0}=M_j^n$, $U_{j,j+1}=T_j(S)$. For $0\le a\le j$ make a matrix $\mathbf B_{j,a}$ on layers $0,\ldots,j-a$ with $i$-th ghost $B_a(j-a-i)$.

**Lemma 2.** Its entries belong to $M_{j-a}(C)$ and

$$
       F^a U_{j,a}=\mathbf B_{j,a}M_{j-a}^n.                        \tag{7}
$$

In particular the image at conductor $p^{j-a}$ of $U_{j,a}$ under $\Pi$ is $(Q_a\otimes_C S)\otimes O_{j-a}$.

**Proof.** Start with the identity. Write $\tau_l(G)$ for the matrix of Teichmüller entries. This is invertible over $M_l(C)$ for $G\in\mathrm{GL}_n(C)$. Its determinant on each ghost is a unit, so multiplication by the determinant has unit determinant on the full $\mathbf Z_p$-lattice $M_l(C)$ by rational comparison with the ghost product. This supplies the inverse. The same holds after extending to $S$.

Suppose (7) holds and $a<j$. Put $l=j-a$. Change the coefficient vector by $\tau_l(G_a)$. Imposing the next plane condition says exactly that its last $m$ new coefficients have zero top. Indeed $R_a$ is injective after the flat extension, including the free cyclotomic factor. These coefficients run through $V M_{l-1}$. On applying $F$ they give $p M_{l-1}$, and the first $r$ coefficients give all of $M_{l-1}$. The matrix becomes $F(\mathbf B_{j,a}\tau_l(G_a))\operatorname{diag}(I_r,pI_m)$, which is exactly (2) on every remaining ghost. This proves the lemma. $\square$

For $1\le a\le j$ put $A_{j,a}=\operatorname{top} U_{j,a}$, and also $A_{j,j+1}=\operatorname{top} T_j(S)$. Project a lift of a top vector to the quotient by the plane on layer $j-a$. Two lifts differ by an element of $V U_{j-1,a-1}$, contributing exactly $p Q_{a-1}$ on that layer after extension and tensoring, by Lemma 2. This gives $pQ_{a-1}\subset Q_a$ by faithful flatness and an additive isomorphism

$$
     A_{j,a}/A_{j,a+1}\simeq
           \big((Q_a/pQ_{a-1})\otimes_C S\big)\otimes O_{j-a}.
                                                                    \tag{8}
$$

Indeed vanishing modulo this ambiguity allows subtraction of a lift with zero top to impose the next condition. The $Q_a$ are intrinsic in the given quotient coordinates by (7) and faithful flatness. A changed quotient basis induces the corresponding isomorphism. The same $G_a$ work over any finite extension, proving invariance of $d_a$.

The target of (8) is killed by $p$. To see this use the element $\Phi_{p^j}(q)$ of $M_j$. Its top vanishes, and at every strictly lower layer it acts by $p$. Hence it kills the right side. Equivalently $Q_a\subseteq Q_{a-1}$. This proves $0\le d_a\le m$.

The crucial scalar calculation is that $s\in S$ on the left acts by $s^{p^a}$ on the right, by using $\tau_j(s)$ as lift. This is compatible with addition since $p$ kills the quotient. In particular, if a Smith factor over $C$ is $C/(\pi^b)$ with $0\le b\le e$, its scalar extension on the right with this **twisted** action is cyclic over $S$ with annihilator $(\pi^{b/p^a})$. Indeed $s\mapsto s^{p^a}\bmod\pi^b$ is surjective and has the displayed kernel.

For a finite sum of modules $S/(x)$ assign length $\sum v_p(x)$. This agrees with length divided by absolute ramification index at finite levels and is additive on the finite presentations here. For example diagonalize finite matrices by minimum valuation pivots, or descend the matrices and exactness to a finite ring of integers by faithful flatness. Every $A_{j,a}$ is finitely generated. Start with $A_{j,1}=(L\otimes_C S)\otimes O_j$ and take successive kernels of maps to the finitely presented modules in (8), using the same elimination. We get

$$
       \operatorname{length}_S(A_{j,a}/A_{j,a+1})
                      =\varphi_{j-a}p^{-a}d_a.                     \tag{9}
$$

A finite set of generators of $A_{j,j+1}$ and their lifts descends to a finite extension. There the top lattice after tensoring to $S$ is exactly $A_{j,j+1}$. Summing (9) in (6) and using $\sum_{i=a}^j\varphi_{i-a}=p^{j-a}$ proves (3). We now give a small, explicit extension where no further improvement is possible.


## 3. Exact attainment in a uniformizer tower

Choose compatible $\pi_b=\pi^{1/p^b}$ and set $C_b=C[\pi_b]$. This is the full integer ring by Eisenstein, with $C_0=C$. The following two elementary lifting properties will keep track of the amount of ramification used.

1. For $b,l\ge1$ the image of $F:M_l(C_b)\to M_{l-1}(C_b)$ contains $M_{l-1}(C_{b-1})$. To see this, take a residue basis lifted by Teichmüller units in the maximal unramified subring. Their products with $\pi_{b-1}^t$ for $0\le t<ep^{b-1}$ are a $\mathbf Z_p$-basis of $C_{b-1}$, consisting of $p$-th powers in $C_b$. Their Teichmüller lifts with $q$-powers and Verschiebungen generate additively over $\mathbf Z_p$ by the top sequence. Lift each generator as in §2.
2. For $a\le j$ and $s\in C_a$ there is an $x\in M_j(C_a)$ with top $s$ and $F^a x\in M_{j-a}(C)$. Expand $s$ additively on the basis of $C_a$ just used. Lift the basis terms separately by $\tau_j$. Their $p^a$-th powers already belong to $C$. Also every element of $C$ is a $p^a$-th power modulo $p$ in $C_a$, by the same basis argument in characteristic $p$.

First we claim, for $b\ge a$,

$$
    F^a U_{j,a}(C_b)\supseteq
                     \mathbf B_{j,a} M_{j-a}(C_{b-a})^n.           \tag{10}
$$

The induction in Lemma 2 works for this inclusion using property 1. In passing to $a+1$, assume $b\ge a+1$, choose the first $r$ new coefficients with prescribed Frobenius image over $C_{b-a-1}$ and take the other coefficients by $V$ from there. This constructs all the indicated vectors over the asserted fields.

We prove by induction on $a$, for $0\le a\le j$, that $A_{j,a+1}$ has $S$-module generators lifted by vectors $w\in U_{j,a+1}(C_a)$ satisfying

$$
                         F^a w\in M_{j-a}(C)^n.                    \tag{11}
$$

For $a=0$ lift a basis of $L\otimes O_j$. For the step from $a-1$ write $w_i$ for the previous lifts. Their projections at $j-a$ lie in $Q_a\otimes O_{j-a}$ **over $C$** by (11) at $a-1$ and Lemma 2. In (8) take Smith coordinates and expand on a $\mathbf Z_p$-basis of $O_{j-a}$. The tuples of coefficients $(s_i)$ giving a top vector in the next kernel are defined by finitely many congruences

$$
         \sum_i s_i^{p^a} c_i\equiv0\pmod{\pi^k},\qquad
                   c_i\in C,\quad 0\le k\le e.
$$

Choose $p^a$-th roots $b_i$ of the $c_i$ modulo $p$ in $C_a$. These are exactly the linear conditions $\sum_i s_i b_i\equiv0\bmod\pi_a^k$. Thus the kernel on coefficients over $S$ is generated over $C_a$ after extension, by flatness.

For each such generating tuple lift $s_i$ by property 2 and form $w'=\sum_i x_i w_i$. Its image by $F^a$ has coefficients over $C$, and the residual projection at layer $j-a$ belongs to $p Q_{a-1}\otimes O_{j-a}$ over $C$. Divide this projection by $p$. By (10) with indices $j-1,a-1,b=a-1$, it is the top projection under $\Pi$ of $F^{a-1}y$ for a $y\in U_{j-1,a-1}(C_{a-1})$ with **all** entries of $F^{a-1}y$ over $C$. Indeed use a preimage under $\Pi B_{a-1}(0)$ and lift its coefficients to $M_{j-a}(C)$. Now $w=w'-Vy$ has the required plane conditions, unchanged top and (11), since $F^a V y=pF^{a-1}y$. This proves the induction. In particular $C_j$ already attains the minimum simultaneously through depth $j$.

For the global statement take any $b\in\mathcal O_F$ congruent to a local uniformizer modulo $\mathfrak p_v^2$ for all $v\mid N$. The Chinese remainder theorem applies and adding an element of $N^2\mathcal O_F$ preserves the conditions. Using the $d$ independent integral vectors of house at most $d\exp(2\delta_F)$ from [IR52 §2](54-field-interpolation.md), round the coefficients of $b/N^2$ in this real basis of the Minkowski space. Thus we can take

$$
                       \log\max_\sigma|\sigma b|
                          \le 2\log N+2\log(2d)+2\delta_F .
$$

At every $v\mid N$, the polynomial $X^N-b$ is Eisenstein, and the extension contains $K(b^{1/p^j})$ for $p^j\parallel N$. This proves (4). The splitting field over $F$ becomes cyclic over $F(\mu_N)$, which is abelian over $F$. The relative discriminant divides the order discriminant $(N^N b^{N-1})$, giving (5) by the tower law. No ramification at any other prime is required for the local calculation, though the chosen global field may have such ramification.

## 4. Explicit formulas, including all binary lines

For an integral chart $L=\operatorname{im}\binom{I_r}{A}$ with $\Pi=[-A\ \ I_m]$, equation (2) gives

$$
        Q_1=(A^{[p]}-A)C^r+pC^m.                                  \tag{12}
$$

At an unramified place the entire calculation simplifies. Write $\phi$ for arithmetic Frobenius on $C$. Let $\Lambda_0=C^n$ and $\Lambda_{a+1}=\phi(\Lambda_a+p^{-1}(\Lambda_a\cap W_K))$. Then

$$
        Q_a=p^a\Pi\Lambda_a,\qquad
        d_a=\ell_C(\Pi\Lambda_a/\Pi\Lambda_{a-1}).                  \tag{13}
$$

Here is a way to justify this without identifying ordinary powers in $C$ with $\phi$. Replace the Teichmüller lift of a coefficient $x\in C$ in Lemma 2 by the lift having ghost $\phi^{l-i}(x)$ at level $i$ of $M_l$. This is an actual element by expanding $x$ on a Teichmüller $\mathbf Z_p$-basis and lifting additively. The argument is unchanged with entrywise $\phi^{h+1}$ in (2), and the $Q_a$ are unchanged by (7). Now $B_a(h)=\phi^h B_a(0)$ and $p^{-a}B_a(0)C^n=\Lambda_a$ by induction, proving (13). In particular $d_1=r-\dim(\overline W\cap\phi\overline W)$ with residual planes. For a line, in the notation $K(t)$ of [IR70 Theorem 3](72-qwitt-filtered-planes.md#1-statement), the local minimum (3) becomes

$$
          \frac{1-p^{-2j}}{p^2-1}
                     -\sum_{\substack{t\ge1\\K(t)\le j}}p^{-2K(t)}.
                                                                    \tag{14}
$$

We next give a formula with **no** unramified assumption. Take $n=2,r=1$ and $W_K=\langle(1,y)\rangle$ in a unit chart. Write

$$
  t=\max_{z\in\mathbf Z_p} v_p(y-z),\qquad
  D_j(k)=\sum_{\substack{k<a\le j\\a-k\ {\rm odd}}}p^{-2a}.
$$

If $t$ is infinite the minimum is zero. Otherwise set $k=\lfloor t\rfloor$ and $\theta=t-k$. Then (3) is exactly

$$
                    (1-\theta)D_j(k)+\theta D_j(k+1).              \tag{15}
$$

**Proof.** By an integral prime-base change of frame subtract a best $z$, so $v_p(y)=t$. This preserves the problem, since constant $\mathbf Z_p$ coefficients act on every order. If $\theta=0$ the residue of $u=p^{-k}y$ is outside $\mathbf F_p$ by maximality.

Track only the row $\Pi B_a(h)=(x_h,z_h)$, starting with $(-y,1)$. Whenever the second component at $h=0$ is a minimum-valuation pivot, a permissible change in (2) gives the next rows

$$
     \left(x_{h+1}+z_{h+1}(-x_0/z_0)^{p^{h+1}},\quad pz_{h+1}\right).
                                                                    \tag{16}
$$

The same rule applies after interchanging columns before a step. Write $q_a=v_p(Q_a)$, meaning the valuation of a generator. Then $d_a=1+q_{a-1}-q_a$. Through the first $k$ steps we have $z_h=p^a$ and $x_h\equiv-y$ modulo terms of valuation strictly greater than $t$ for every $h$. Indeed while $a<t$ the correction in (16) has valuation at least $a+p(t-a)>t$. Thus $q_a=a$ through $k$.

If $0<\theta<1$, at $a=k$ the valuations are $k+\theta,k$. Whenever all rows have the same two valuations $b+c,b$ with $0<c<1$, (16) makes them $b+c,b+1$, since the correction has larger valuation. Interchange the columns, which replaces $c$ by $1-c$. The digits after $k$ are therefore $1-\theta,\theta,1-\theta,\theta,\ldots$.

If $\theta=0$, divide the rows at $k$ by their common power $p^k$. At this stage the second component is a unit at every $h$ and the residual ratios $\lambda_h=x_h/z_h\bmod\mathfrak m_C$ are all $-\overline u$. We use the following two-step identity whenever the second components are units. For any residual ratios $\lambda_h$, the first new component in (16), divided by the old pivot at $h+1$, has reduction

$$
                          \nu_h=\lambda_{h+1}-\lambda_0^{p^{h+1}}.
$$

If $\nu_0\ne0$, even if some other $\nu_h$ vanish, the next change uses the first column as pivot. The first new component on the second step, divided by $p$, is a unit for **every** $h$, because the correction before division contains a $p^{p^{h+1}}$ factor. The other new component divided by $p$ has ratio $\nu_{h+1}$ to this unit modulo the maximal ideal. Arrange the unit as second component and repeat. Starting with $\lambda_h=-\overline u$, one gets $\nu_h=\overline u^{p^{h+1}}-\overline u$, and after the two steps $\lambda_h=\overline u^{p^{h+2}}-\overline u$. This latter sequence gives exactly the same $\nu_h$. In particular $\nu_0\ne0$ throughout. Each two steps increase $q_a$ by zero and then one. This proves (15). $\square$


## 5. What the different pays

Two separate restrictions apply. The first concerns exact attainment of (4). The second concerns every possible improvement, including those that fall short of the optimum.

**Divisibility and wild ramification.** At a place unramified in $F$, the $d_a$ are integers. If $d_j\not\equiv0\bmod p$, attainment in (3) implies $p^j\mid e_{K'}$. Indeed multiplying (3) by $p^j$ gives a rational of exact denominator $p^j$, whereas $E_j(K')/f_{K'}$ is an integer by (6). In the global minimum, every completion at this place has to attain the local minimum by positivity of the weights. Thus $p^j$ divides $[F':F]$ by summing the local degrees and the extension at every such completion is wild. The relative different exponent is at least the relative ramification index. Its contribution to $\delta_{F'}-\delta_F$ over this $v$ is at least $(f_v/d)\log p$.

For any $N>1$ take $g>\max_{p^j\parallel N}j$. By the Chinese remainder theorem take a monic polynomial of degree $g$ irreducible modulo every $p\mid N$, and let $F=\mathbf Q(\alpha)$ for a root. Each such $p$ is inert and unramified since the finite-field polynomial is separable. The line on $(1,\alpha,\ldots,\alpha^{g-1})$ has $K(t)=gt$ at these places. Thus $d_a=1$ throughout $1\le a\le j$ by (13) and IR70. The minimum forces both $N\mid [F':F]$ and $\delta_{F'}-\delta_F\ge\sum_{p\mid N}\log p$. For squarefree $N$ one may take $g=2$.

At depth one over an unramified base the exact value at an arbitrary extension, with $t_1=d_1$ from (13), is

$$
        \frac{E_1(K')}{e_{K'} f_{K'}}=
                       t_1\frac{\lceil e_{K'}/p\rceil}{e_{K'}}.      \tag{17}
$$

In fact the constraint on the top coefficients of a chart vector at $q=1$ modulo $p$ is that $(A^{[p]}-A)$ annihilate their entrywise Frobenius, by HQ1. Its residual rank is $t_1$ and the reducing matrices are over the perfect original residue field. After this change each constrained coordinate is required to have $p$-th power zero, giving the indicated length. This proves (17).

**Theorem 3 (trace bound).** For any finite extension $K'/K$, let $\mathfrak D_{K'/K}$ be its relative different, $v_p(\mathfrak D_{K'/K})$ measured on a generator with $v_p(p)=1$. Then

$$
 0\le \frac{1}{p^j}\left(
          \frac{E_j(K)}{ef}-\frac{E_j(K')}{e_{K'}f_{K'}}\right)
 \le r\,\frac{1-p^{-j}}{p-1}\,v_p(\mathfrak D_{K'/K}).              \tag{18}
$$

Consequently **the full degree cannot increase** under any scalar extension if $4\nmid N$. For arbitrary $N$ the possible increase is at most $(r/2)\log 2$, uniformly in both fields and in $N$. In particular the coefficient $\beta(W)$ of $\log Y$ in the fixed-plane degree loss of IR70a persists on optimizing the full normalized degree even over extensions varying arbitrarily with $Y$.

**Proof.** Write $C'$ for the upper integer ring. Denote the two top lattices at a stage $i\ge1$ by $A\subseteq L\otimes O_i$ and $A'\subseteq (L\otimes_C C')\otimes O_i$. We claim

$$
       A\otimes_C C'\subseteq A'\subseteq
                         \mathfrak D_{K'/K}^{-1}(A\otimes_C C').
                                                                    \tag{19}
$$

For the second inclusion lift a member of $A'$ to $T_i(C')$, multiply by $\tau_i(c)$ for arbitrary $c\in C'$ and take the coefficient trace on every ghost. This gives a member of $T_i(C)$. To justify the order assertion, sum the conjugates in a common normal closure. The order there intersects the original integral ghost product in $M_i(C)$. Indeed lift the top over $C$, subtract this lift and divide the remaining lower coordinates by $p$ using the kernel $V$. They are integral over the larger field and defined over the smaller one, so induction applies. Plane membership survives trace. Thus traces against every $c$ land in $A$. Take coordinates in a $C$-basis of $A$ to obtain (19).

The naive rank of $A$ in (19) is $r\varphi_i$. For the sharper bound, both lattices contain the full top multiplied by $\theta_i=q^{p^{i-1}}-1$. Lift any ambient top and multiply by $\theta_i$, killing every lower ghost. The quotient by this common sublattice before extension is

$$
        L\otimes (O_i/\theta_i)
           \simeq (C/pC)^{\,r p^{i-1}}
$$

using a basis of $L$ and the polynomial basis modulo $q^{p^{i-1}}-1$. Take the preimages of the two reduced top lattices in free modules of rank $r p^{i-1}$ over $C,C'$. These preimages still satisfy (19). Indeed trace commutes with reduction and the polynomial coordinates, and each preimage contains the module multiplied by $p$. The length of the upper preimage modulo the lower extended one is therefore at most $r p^{i-1}$ times the different exponent. This is precisely the gain at this top stage in $C'$-length. Divide by $e_{K'}$ and sum using (6) to prove (18).

Average locally with the upper field weights, multiply by $\log p$ and use the different tower law. At odd $p$ and also at $p=2,j=1$ the factor $(1-p^{-j})/(p-1)$ is at most $1/2$. Thus the gain is paid by the term $r(\delta_{F'}-\delta_F)/2$ in the degree formula. For higher dyadic powers, (18) still pays at least half the gain from the dyadic different, and the gain itself is at most $r\log 2$ by IR70 Theorem 1. This proves all assertions. $\square$

For example, take an unramified quadratic dyadic base, a binary line with nonrational reduction and any totally tamely ramified extension of odd degree $b>1$. At depth one (17) gives gain $(b-1)/(4b)$ after division by $p=2$, while the different has valuation $(b-1)/b$. The extra index decreases but the total cost increases.

The two optimizations should be kept separate. The order at fixed rank can have bounded extra index after extension by (4), while the absolute degree in its given metric can still have an unbounded loss by (18). These statements do not prove a global upper height inequality for moving points and they impose no such restriction on a construction that varies its ghost planes.

[Checkpoint and tests](../../checkpoints/CP-IR71-absolute-planes.md)
