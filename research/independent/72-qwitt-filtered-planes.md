# IR70 — Fixed-rank q-Witt planes, filtered Frobenius and wild ramification

**F0.7, F0.7a, BN-01, BN-02, BN-09.** The [polynomial lift](67-qwitt-planes.md) was functorial in an arithmetic plane and used symmetric powers on lower ghosts. Here the ambient frame is fixed and **the same plane occurs on all ghosts**, without any increase in its rank. We prove an exact descent criterion, a lattice recursion computing its full extra index, and a rational Harder–Narasimhan law for the growth of the recursion. All local number fields and all cyclotomic stages are included. In rank one over an unramified field we give a closed formula. The [global calculation](72a-qwitt-prime-slopes.md) measures the resulting arithmetic degree over a primorial. The only q-Witt inputs used are [HQ1](../../manuscript/47-higher-ramified-qwitt.md), [QL1](../../manuscript/54-qwitt-refinement-and-limit.md) and [IR55 Lemma 2](57-qwitt-euler.md). Independent review is pending.

## 1. Statement

Let $C$ be the integer ring of a finite extension $K/\mathbf Q_p$, with uniformizer $\pi$, absolute ramification index $e$, residue degree $f$ and maximal unramified subring $U$. Write $K_0=U[1/p]$ and $\phi$ for its arithmetic Frobenius. Use

$$
          M_j=W_j(C),\qquad O_i=\mathbf Z_p[q]/\Phi_{p^i}(q),
          \qquad \varphi_i=\operatorname{rank}_{\mathbf Z_p} O_i
                         =\varphi(p^i).
$$

All unmarked tensors with $O_i$ are over $\mathbf Z_p$. Ghost numbers are the conductors $p^i$, $0\le i\le j$. Fix $W\subseteq K^n$ of dimension $r$ and put

$$
     L=W\cap C^n,\qquad
     P_j(W)=\prod_{i=0}^j L\otimes O_i,\qquad
     T_j(W)=M_j^n\cap P_j(W).
$$

The intersection is in the framed rational ghost product. This is the saturated sublattice for the indicated plane. It is an $M_j$-module, with genuine restriction by $F$ and $V$ in the two directions. It can depend strongly on the frame. Let

$$
     c_j=\sum_{a=0}^j a\varphi_{j-a}=\frac{p^j-1}{p-1},
     \qquad
     E_j(W)=\ell_{\mathbf Z_p}(P_j(W)/T_j(W))-efr c_j .
$$

**Theorem 1.** One has

$$
              0\le E_j(W)\le ef\min(r,n-r)c_j .                   \tag{1}
$$

The following are equivalent.

1. $E_j(W)=0$.
2. The projection of $T_j(W)$ to $L\otimes O_j$ is onto.
3. In an integral Grassmann chart $L$ is given by the columns of $\binom{1_r}{A}$ up to a row permutation, with $A$ having entries in $\mathbf Z_p+p^j C$.

Thus equality means that the plane modulo $p^j$ descends to the prime base in the given frame. In this case $T_j(W)$ is a free copy of $M_j^r$, via the same chart. For $r=0,n$ all assertions have the evident meanings.

**Theorem 2.** There is an explicit sequence of nonnegative integers $\delta_a$, $\delta_0=0$, with

$$
                       E_j(W)=\sum_{a=0}^j\varphi_{j-a}\delta_a.    \tag{2}
$$

The lattice recursion of §3 computes them in a vector space of dimension depending only on the local field and $n$. Define on rational subspaces $V\subseteq\mathbf Q_p^n$

$$
    W_0=W\cap K_0^n,\qquad
    w(V)=\dim_{K_0}\big(W_0\cap (K_0\otimes_{\mathbf Q_p}V)\big).
$$

Let $P$ be the upper concave envelope of the points $(\dim V,w(V))$, with successive slopes $\alpha_i$ and horizontal lengths $n_i$. In particular $0\le\alpha_i\le1$. Then

$$
       \delta_a=fa\sum_i n_i\alpha_i(1-\alpha_i)+b_a ,             \tag{3}
$$

where $b_a$ is bounded and eventually periodic. The error may depend on the field and the plane. Thus the series $\sum_{j\ge0} E_j(W)z^j$ is a rational function. The sequence $\delta_a$ is bounded exactly when $W_0$ is defined over $\mathbf Q_p$, including $W_0=0$.

For an unramified field the recursion is particularly simple. Take $B_0=U^n$ and use the expanding filtered lattice operation

$$
                   B_{a+1}=\phi\big(B_a+p^{-1}(B_a\cap W_0)\big).
                                                                    \tag{4}
$$

Then $\delta_a$ is the $\mathbf Z_p$-length of the expansion from the projection of $U^n$ to that of $B_a$ in $K_0^n/W_0$. The ramified case uses exactly this operation on the unramified part, with finitely many extra coefficient positions and the same asymptotic slopes.

**Theorem 3.** Suppose $C=U$ and $W$ is a line with primitive column $x=(x_1,\ldots,x_n)$. Let

$$
       K(t)=\log_p\#\left(
             \frac{\sum_i\mathbf Z_p x_i+p^t U}{p^t U}\right),
             \qquad t\ge0 .
$$

Then

$$
       \frac{E_j(W)}{fp^j}=
                \frac{1-p^{-j}}{p-1}
                     -\sum_{\substack{t\ge1\\ K(t)\le j}}p^{-K(t)}.
                                                                    \tag{5}
$$

For $n=2$ let $t_0$ be the largest depth of descent of the line to $\mathbf Z_p$, possibly infinity. Then

$$
             E_j(W)= f\sum_{\substack{t_0<h\le j\\h-t_0\text{ odd}}}
                                    p^{j-h}                         \tag{6}
$$

with an empty sum for $t_0=\infty$. These formulas retain all $p$-adic depths, including those missed by the reduction of the plane alone.

## 2. The strict top test

We first check a scalar fact. A **constant** tuple with all ghosts equal to $x\in C$ belongs to $M_j$ if and only if $x\in\mathbf Z_p+p^j C$. Sufficiency follows from the scalar base and QL1. At $j=1$ the graph of HQ1 forces $x^p=x$ modulo $pC$. The fixed elements of this Frobenius are exactly $\mathbf F_p$ since the nilpotent ideal dies under iteration and the residue field is finite. For $j\ge2$ apply induction after projection to $j-1$ and subtract a rational $p$-adic integer, so we may assume $x\in p^{j-1} C$. In the graph of HQ1 the lower tuple differs from $\tau_{j-1}(x^p)$ by an element of $pM_{j-1}$. The latter Teichmüller element is already in $pM_{j-1}$ by IR55 Lemma 2, since $v_p(x^p)\ge p(j-1)\ge1+\sum_{i=1}^{j-1}p^{-i}$. Thus the constant tuple for $x/p$ is in $M_{j-1}$. Apply induction again to obtain necessity.

Since $L$ is saturated over a DVR it admits a unit minor, so a chart as in assertion 3 always exists without the rational congruence. If the projection in assertion 2 is onto, lift its normalized frame to $r$ columns in $T_j(W)$. The square block on the chosen rows has determinant a unit of $M_j$. Indeed its top is one and all lower ghosts have unit reduction at the joint maximal ideal by the Teichmüller description of HQ1. Each $C\otimes O_i$ is local, as seen by reduction modulo $p$ with nilpotents and residue field $\kappa_C$. Thus multiplication has unit determinant on the rational ghost product with any full stable lattice, in particular on $M_j$. This gives the asserted inverse. Normalizing the lifted frame by that square block gives the identity block on every ghost, so the remaining block must be the same $A$ on every ghost. The scalar fact proves 3. Conversely under 3 the constant matrix belongs to $M_j$ and its columns identify the whole intersection with $M_j^r$ by reading the chosen rows. This proves 2 and also 1 by the ambient index of HQ1.

For every plane the kernel of top projection on $T_j(W)$ is exactly $VT_{j-1}(W)$ since the same statement holds on functions and $W$ is a vector space. Thus

$$
      E_j(W)=\sum_{i=1}^j \ell_{\mathbf Z_p}
            \big((L\otimes O_i)/\operatorname{top} T_i(W)\big).
                                                                    \tag{7}
$$

Indeed at the step from $i-1$ to $i$ the lower coordinates carry the multiplier $p$, of index length $efr p^{i-1}$, and their sum gives the subtracted term in $E_j$. Formula (7) proves nonnegativity and $1\Rightarrow2$. Each top projection contains $(q^{p^{i-1}}-1)(L\otimes O_i)$ because this factor kills every lower ghost of an arbitrary ambient top lift. This bounds (7) by $efr c_j$. The complementary bound in (1) follows immediately by projecting all ghosts to $C^n/L$. In fact $\ell((\prod_i C^n\otimes O_i)/M_j^n)=efn c_j$ by HQ1, and its subgroup $P_j(W)/T_j(W)$ has no larger length. This proves Theorem 1.

## 3. Exact descending elimination, including the wild coefficients

Write $\Pi:K^n\to K^n/W$ and $D=\Pi(C^n)$. At depth $a$ define the lattice $Y_a$ by the **actual** bottom projection with all strictly higher ghosts constrained:

$$
 Y_a=\{p^{-a}x_0:x\in M_a^n,\ x_i\in W\otimes O_i[1/p]
                                      \ (1\le i\le a)\}.
                                                                    \tag{8}
$$

In this notation tensoring the rational space with $O_i[1/p]$ is over $\mathbf Q_p$. One has $C^n\subseteq Y_a\subseteq p^{-a} C^n$ by $V^a$ and ghost integrality. Put

$$
                 \delta_a=\ell_{\mathbf Z_p}(\Pi Y_a/D).
$$

We give a recursion in a fixed-dimensional space, simultaneously proving that the same $Y_a$ applies at every retained conductor. Choose $c\ge1$ with

$$
                              p^c/e\ge c+1/(p-1).
$$

Let $N=U^{n(e-1)c}$ with vector coordinates $x_{l,b}\in U^n$ for $0\le l<c$, $1\le b<e$. The space is zero when $e=1$. Work in

$$
         \mathcal X=K_0^n\oplus N[1/p],\qquad
         A=U^n\oplus\{x\in N:x_{l,b}=0\text{ for }l>0\}.
$$

For $h\ge0$ define the $\mathbf Q_p$-linear maps

$$
      g_h(u,x)=p^{-h}\phi^h(u)+
        \sum_{l,b}p^{-l-h}\pi^{b p^{l+h}}\phi^{l+h}(x_{l,b}),
      \qquad Z=\{z:g_0(z)\in W\}.
$$

Let $S$ act by $p^{-1}\phi$ on $u$ and shift each $x_{l,b}$ to position $l+1,b$, dropping the oldest position and setting the new $0,b$ coordinates to zero. Starting with $\Lambda_0=A$, iterate

$$
           \Lambda_{a+1}= A+S\big((\Lambda_a\cap Z)+p\Lambda_a\big).
                                                                    \tag{9}
$$

**Lemma 4.** For every $a$, $Y_a=g_0(\Lambda_a)$. More generally in $M_j^n$ require the constraints $x_s\in W\otimes O_s[1/p]$ for $s>i$ only. The resulting $i$-th projection is $p^{j-i}Y_{j-i}\otimes O_i$. In particular (2) holds.

**Proof.** Divide each ghost $x_r$ by $p^{j-r}$ for the duration of this elimination. In a product of layers through $i$ let $\mathcal M_i$ be the full normalized function lattice from $M_i^n$ using its own normalization $p^{r-i}$. For a $\mathbf Z_p$-submodule $\Lambda\subseteq K_0^n\oplus N$ let $G_i(\Lambda)$ be the span under polynomials in $q$ of the tuples

$$
                          (g_{i-r}(z))_{0\le r\le i},
                                      \qquad z\in\Lambda .
$$

The normalized function lattice satisfies

$$
                 \mathcal M_i=G_i(A)+\mathcal M_{i-1}
$$

where the last term is extended by zero and is omitted when $i=0$. To see this use a basis of $U$ consisting of Teichmüller lifts of a residue basis and the powers $1,\pi,\ldots,\pi^{e-1}$. On those Teichmüller coefficients the powers agree with $\phi^h$. Thus $G_i(A)$ consists of actual additive lifts generating the entire top. The normalized kernel is the lower lattice because $V$ supplies the factor $p$ removed by the normalization.

On projecting $G_i(\Lambda)$ to levels through $i-1$, replacing the tail by $G_{i-1}(S\Lambda)$ changes each generator by a member of $\mathcal M_{i-1}$. The only omitted terms come from the oldest position $l=c-1$. On a basis term with coefficient a Teichmüller unit $u_0$ this omitted sequence is the normalized ghost of

$$
                p^{-c}\tau_{i-1}\big((u_0\pi^b)^{p^c}\big).
$$

It belongs to $M_{i-1}$ before ghost normalization, by IR55 Lemma 2 and the choice of $c$. This applies to every integral $x_{l,b}$ by additivity in the chosen basis. In particular there is no truncation error accumulating with the number of stages.

Start with $i=j$ and descend. After imposing the constraints strictly above $i$ the normalized projection to layers through $i$ is

$$
                    G_i(\Lambda_{j-i})+\mathcal M_{i-1}.
$$

It holds first by the top lifting formula. To impose the next constraint on $G_i(\Lambda)$ write its representative as a polynomial with coefficients in $\Lambda$. The top lies in $W$ exactly when the coefficients of the remainder modulo $\Phi_{p^i}$ lie in $\Lambda\cap Z$, by the free basis of the cyclotomic component. Thus the allowed polynomial lifts are precisely

$$
              (\Lambda\cap Z)[q]+\Phi_{p^i}(q)\Lambda[q].
$$

On every lower layer the multiplier $\Phi_{p^i}$ is $p$. Use the projection rule just proved and the independent lower $\mathcal M_{i-1}$ to obtain (9) at the next stage. This proves the claimed formula for the projection at $i$, and setting $i=0$ proves the equality in (8).

Finally project the full $M_j^n$ to the product with coefficient lattice $D$. Compute its index by the descending constraints, since vanishing of the projected coordinate is exactly membership in $W$ there. At layer $i$ of depth $a=j-i$ the index contribution is

$$
               \varphi_i\big(ef(n-r)a-\delta_a\big),
$$

by the preceding calculation and $\Pi Y_a\supseteq D$. Subtract the sum of these from the full ambient index $efn c_j$ to obtain $\ell(P_j(W)/T_j(W))$. This gives (2). $\square$

When $e=1$ the space $N$ disappears, and (9) becomes (4) since the term $U^n$ is already contained in $\phi B_a$. This inclusion follows inductively from (4). In general $\Lambda_a$ are increasing by (9), as $\Lambda_0=A\subseteq\Lambda_1$.

## 4. An elementary filtered Frobenius estimate

We prove the required slope statement for the lattice iteration (4) on $K_0^n$, with $W_0$ any fixed $K_0$-subspace. All lattice lengths in this section are over $U$. The function $w$ in Theorem 2 is supermodular:

$$
         w(V)+w(V')\le w(V\cap V')+w(V+V').
$$

This follows by taking the sum and intersection of the subspaces cut by $W_0$. The finite set of possible dimension and weight pairs gives the polygon $P$. The rational subspaces attaining its vertices form a unique nested flag

$$
          0=V_0\subset V_1\subset\cdots\subset V_s=\mathbf Q_p^n,
          \qquad \dim V_i-\dim V_{i-1}=n_i .
$$

Indeed at a vertex choose a supporting slope $b$ strictly between the two neighboring slopes. All maximizers of $w(V)-b\dim V$ have that vertex dimension, and their sum and intersection maximize by supermodularity. This forces uniqueness. Maximizers at successively smaller slopes are nested, by comparing the first with the intersection and the second with the sum and using the strict difference of slopes. The bounds $0\le\alpha_i\le1$ follow from inclusions along the flag. Choose a $\mathbf Z_p$-basis of $\mathbf Z_p^n$ adapted to this rational flag by taking its saturated intersections. Write $D_a$ for multiplication by $p^{\lfloor a\alpha_i\rfloor}$ on each such block.

**Lemma 5.** The lattices $D_a B_a$ lie between $p^c U^n$ and $p^{-c}U^n$ for a constant $c$ depending on $W_0$ and the local field. For the expansion exponents $b_1(a)\ge\cdots\ge b_n(a)$ defined by a basis $u_1,\ldots,u_n$ of $U^n$ with $B_a=\bigoplus_i U p^{-b_i(a)}u_i$, one has

$$
           aP(m)\le S_m(a):=\sum_{i\le m} b_i(a)
                                \le aP(m)+O(1)\quad(0\le m\le n).
                                                                    \tag{10}
$$

**Proof.** By (4) one has $B_a\subseteq B_{a+1}\subseteq p^{-1}B_a$, starting at $a=0$ and using order preservation and commutation with rescaling. Also $\ell_U(B_{a+1}/U^n)-\ell_U(B_a/U^n)=\dim W_0$. Indeed $B_a\cap W_0$ is saturated in $B_a$ and $\phi$ preserves the reference lattice and lengths. Likewise on each rational subspace $V$ the iteration with $W_0\cap V_{K_0}$ starting at $U^n\cap V_{K_0}$ gives expansion length $a w(V)$. Here $V_{K_0}=K_0\otimes_{\mathbf Q_p} V$. This iteration is contained in $B_a\cap V_{K_0}$. Its length is at most $S_{\dim V}(a)$ by elementary divisors or exterior minors. The lower bound in (10) follows by concavity in $m$.

For the upper bound we check a large-gap property. For each $0<m<n$ there is $N_m$ such that

$$
 b_m(a)-b_{m+1}(a)\ge N_m
       \quad\Longrightarrow\quad S_m(a+1)-S_m(a)\le P(m).         \tag{11}
$$

Write $b_i=b_i(a)$ and $g=b_m-b_{m+1}>0$. In the basis $p^{-b_i}u_i$ of $B_a$, let $d$ be the rank of the projection of $(B_a\cap W_0)\bmod pB_a$ to the first $m$ coordinates. We claim the increase of $S_m$ equals $d$. Before the action of $\phi$, the next lattice is obtained by adjoining $p^{-1}$ times lifts of that reduced subspace. By a shear from the first $m$ coordinates to the last $n-m$ one can arrange that the reduced subspace is the direct sum of its first projection and its kernel there. Indeed subtract a lift of the linear map giving the last coordinates of a section of the first projection. This shear in the basis of $B_a$ is integral invertible also in the basis $u_i$ because its off-diagonal entries acquire factors $p^{b_i-b_l}$ for $i\le m<l$. It preserves $U^n$. In the resulting direct sum the first block gains length $d$ and the last exponents increase by at most one. Since the old gap was at least one, the sum of the $m$ largest new exponents is exactly the first block length. Applying $\phi$ preserves it, proving the claim.

If (11) fails on a sequence of gaps tending to infinity, pass to a subsequence with the same $d>P(m)$ and a convergent sequence of bases $u_i$, by compactness of $\mathrm{GL}_n(U)$. The limiting span of the first $m$ vectors is $\phi$-stable. Indeed $\phi B_a\subseteq B_{a+1}\subseteq p^{-1}B_a$, so the last coordinates of $\phi u_i$ for $i\le m$ are divisible by $p^{g-1}$. This stable subspace is $V_{K_0}$ for a rational $m$-plane $V$, for example by uniqueness of a reduced echelon matrix and $K_0^\phi=\mathbf Q_p$.

Choose $d$ lifts in $B_a\cap W_0$ whose first projections are independent modulo $p$ in the scaled basis. Every vector of their span has last-coordinate maximum norm at most $p^{-g}$ times the first-coordinate maximum norm in the unscaled basis. In fact rescale its coefficients on these lifts to be integral with some unit. The first projection then has norm at least $p^{b_m}$ by independence, whereas the last has norm at most $p^{b_{m+1}}$. The Grassmannian of $d$-planes is compact over the local field, so a further limit gives a $d$-plane in $W_0\cap V_{K_0}$. This contradicts $d>P(m)$. This proves (11).

Now put $D_m(a)=S_m(a)-aP(m)$. These quantities are zero at $m=0,n$. For $C_*>0$ sufficiently large the bound

$$
                       D_m(a)\le C_* m(n-m)
$$

persists by induction on $a$. In fact if it were first exceeded at $a+1$ and index $m$, the increase bound $S_m(a+1)-S_m(a)\le m$ gives $D_m(a)> C_*m(n-m)-m$. The old bounds at $m\pm1$ and concavity of $P$ would then imply

$$
        b_m(a)-b_{m+1}(a)
           =2S_m(a)-S_{m-1}(a)-S_{m+1}(a)>2C_*-2m.
$$

Choosing $2C_*-2n\ge\max_m N_m$ invokes (11), so $D_m$ cannot increase. This proves (10).

For the lattice assertion take $m=\dim V_{i-1}$. The volume expansion of $B_a\cap V_{i-1,K_0}$ in its reference lattice is at least $aP(m)$. Wedge a basis of this intersection with any $x\in B_a$. Each coordinate of $x$ beyond the first $m$ in the adapted basis has absolute value at most

$$
                p^{S_{m+1}(a)-aP(m)}\le p^{a\alpha_i+O(1)} ,
$$

since the corresponding minor is bounded by the maximum exterior expansion. This proves the upper lattice inclusion for $D_a B_a$. Its determinant valuation is bounded, because $S_n(a)=aP(n)$ and the sum of the rounded slopes differs by at most $n$. Thus the other inclusion follows by elementary divisors. $\square$

## 5. Bounded ramified positions and eventual periodicity

Extend $D_a$ by the identity on the space $N[1/p]$ of §3. We first prove that the normalized $D_a\Lambda_a$ lie in a **finite** set of full $\mathbf Z_p$-lattices for $a\ge c$, with $c$ as in §3. The unspecified bound in Lemma 5 may be larger.

The lower bound follows from

$$
               B_a\oplus p^c N\subseteq\Lambda_a\qquad(a\ge c).
                                                                    \tag{12}
$$

Indeed the pure unramified subspace with constraint $W_0$ follows (4), hence is included by induction in (9). The fresh positions at $l=0$ may be shifted $l$ times using the summand $p\Lambda_a$, giving $p^l$ times each position after $l$ steps. Monotonicity then gives (12).

For an upper bound all ramified coordinates remain integral. Whenever $(u,x)\in\Lambda_a\cap Z$, the image of $u$ in $K^n/W$ lies in a fixed bounded set by the definition of $g_0$ and the finite list of positions. The induced $\mathbf Q_p$-linear injection $K_0^n/W_0\to K^n/W$ has a continuous inverse on its image. Consequently

$$
                 u\in W_0+p^{-b}U^n
$$

for a fixed integer $b\ge0$. We claim

$$
                 \Lambda_a\subseteq p^{-b-1}B_a\oplus N .           \tag{13}
$$

It holds at $a=0$. Under this bound any such $u$ can be written as $w+v$ with $w\in p^{-b-1} B_a\cap W_0$, $v\in p^{-b}U^n$. Its shift $p^{-1}\phi u$ belongs to $p^{-b-1} B_{a+1}$ by (4), since $p^{-1}\phi v$ is absorbed by the copy of $p^{-b-1}U^n$. The unconstrained summand $S(p\Lambda_a)$ and the fresh $A$ in (9) also satisfy the bound. This proves (13). By Lemma 5 the two bounds after scaling enclose a finite set of lattices between two powers of $p$ in a fixed lattice.

Write $L_a'=D_a\Lambda_a$ and $D_a'=D_{a+1}D_a^{-1}$, the latter periodic since the slopes are rational. By (9),

$$
 L_{a+1}'=D_{a+1} A+
       S D_a'\big((L_a'\cap D_a Z)+pL_a'\big).
                                                                    \tag{14}
$$

Here $D_a$ commutes with the shift because the adapted basis is rational. We show (14) is eventually a periodic rule on the finite set of normalized lattices.

First, the spaces $D_a Z$ converge to a subspace. In coordinates ordered by decreasing slope, with the positions of $N$ of slope zero, choose a basis for $Z$ adapted to its intersections with the successive initial blocks of equal slope. For a basis vector first belonging to one such initial segment, multiply its transform by the inverse of the scalar on its last block. Its earlier blocks tend to zero and the last block remains unchanged. The limiting vectors are independent by the adapted choice. This proves the convergence over $\mathbf Q_p$. For any fixed full lattice $L'$, the reduction of $(L'\cap D_a Z)$ in $L'/pL'$ therefore stabilizes. Indeed in a chart with a unit minor of a saturated frame of the limit subspace, normalized matrices converge entrywise and have the same reduction eventually. This holds simultaneously for the finitely many $L'$ in use. The sum with $pL'$ in (14) thus stabilizes as a function of $L'$.

Second, in $D_{a+1} A$ the positive-slope unramified blocks shrink into the second summand of (14). That summand contains a fixed power of $p$ times the pure unramified lattice by the lower bound on $L_a'$, the summand $pL_a'$ and the finitely many $D_a'$. The zero-slope blocks and the fresh positions in $A$ are unchanged. This proves the periodic rule. Adjoining the residue class of $a$ modulo its period to the finite set of lattices shows that $L_a'$ itself is eventually periodic.

For completeness we compute the expansion length in the quotient, including its eventual remainder. Consider the surjection

$$
           B=\Pi g_0:\mathcal X\longrightarrow K^n/W
$$

of rational $p$-adic vector spaces. It is onto since $g_0(A)=C^n$ and $C^n$ spans $K^n$ over $\mathbf Q_p$. By (8)–(9),

$$
                 \delta_a=\ell_{\mathbf Z_p}
                       \big(B D_a^{-1}L_a'/D\big).                  \tag{15}
$$

Fix an eventual residue class on which $L_a'$ is constant and $a\alpha_i-\lfloor a\alpha_i\rfloor$ are constant. The maximum absolute value of the full target minors in a basis of $D$ gives $p^{\delta_a}$, by elementary divisors. The coefficient of $a$ in this logarithm to base $p$ is the greatest sum of the slopes on any independent set of columns of $B$ of full target rank, in the coordinates on which $D_a$ is diagonal. To verify the assertion, take the top exterior map of $B$. Each coordinate is rescaled by the corresponding product of powers of $p$ from $D_a^{-1}$. After extracting the largest growth factor, the coordinates of strictly smaller weight tend to zero and the others give a fixed nonzero row on the chosen residue class. Multiplication by the fixed invertible exterior basis matrix of $L_a'$ preserves the nonzero limit, so the remaining norm is constant for all sufficiently large $a$. One can extract the factor using the integer part of the linear growth exponent.

By selecting columns in decreasing order of slope the largest sum is the sum of each slope times the increase in rank on its block. On a rational initial segment $V_i$ the pure unramified image has rational dimension $f(\dim V_i-w(V_i))$. All the extra positions have slope zero. Thus the growth coefficient equals

$$
                  f\sum_i\alpha_i(n_i-n_i\alpha_i).
$$

This proves (3) and eventual periodicity with the stated remainder. Formula (2) and $\sum_{i\ge0}\varphi_i z^i=(1-z)/(1-pz)$ give rationality of the generating series. Finally all slopes belong to $[0,1]$, so the linear term vanishes precisely when they are all zero or one. Equivalently a rational space of dimension $\dim W_0$ has full weight that dimension, which is exactly rational descent of $W_0$. This completes Theorem 2.

## 6. Closed formula for an unramified line

Let $C=U$, $W=K_0 x$ as in Theorem 3 and put

$$
      R=\sum_{a\ge0} U\phi^a x\subseteq U^n,
      \qquad C_t=U^n+p^{-t}R \quad(t\ge0).
$$

The inclusion of $R$ in $U^n$ has precisely the nonzero elementary factors of the inclusion of the $\mathbf Z_p$-span of the coordinates $x_i$ in $U$, extended to $U$. Indeed write the coordinates of $x$ in a $\mathbf Z_p$-basis $u_1,\ldots,u_f$ of $U$. The matrix of $x,\phi x,\ldots,\phi^{f-1}x$ is the resulting rectangular coefficient matrix times $(\phi^a u_i)_{i,a}$. The latter has unit determinant by the unramified discriminant identity, or by reducing it to the matrix of all residue embeddings. Transposition does not change elementary divisors. Consequently

$$
             \ell_U(C_t/U^n)=K(t).
$$

In particular $K(0)=0$ and $K(t)$ is strictly increasing, since at least one coordinate of $x$ is a unit.

**Claim.** In (4) one has $B_{K(t)}=C_t$. For $K(t)\le a<K(t+1)$ the intersection $B_a\cap W$ equals $p^{-t}Ux$.

To prove this start with $C_0=B_0$. The quotient $C_{t+1}/C_t$ is a residue vector space of dimension $d_t=K(t+1)-K(t)$, stable under $\phi$ and spanned by the orbit of $v=p^{-t-1}x\bmod C_t$. Its first $d_t$ consecutive orbit vectors $v,\phi v,\ldots,\phi^{d_t-1}v$ are a basis. An earlier dependence would make that shorter initial span stable under the invertible semilinear $\phi$, contrary to generation. Also $C_t\cap W=p^{-t} Ux$ by primitivity. Thus at $0\le l<d_t$ the subsequent iterate starting at $C_t$ is

$$
             C_t+\sum_{b=1}^{l} U p^{-t-1}\phi^b x .
$$

Indeed it still misses $v$, so its line intersection remains exactly $p^{-t}Ux$, and (4) supplies the next displayed sum. At $l=d_t$ the orbit vectors from $\phi v$ through $\phi^{d_t}v$ give the entire quotient, proving the claim by induction.

For a line $B_a$ has total expansion length $a$ over $U$. Its projected expansion therefore gives

$$
             \delta_a/f=a-\max\{t:K(t)\le a\}.
$$

The increments of the subtracted term occur precisely at $a=K(t)$ for $t>0$. Use $\sum_{i=0}^b\varphi_i=p^b$ in (2) to get (5). In two coordinates normalize one unit to one and call the other $y$. The coordinate module then has one unit factor and a second of exponent $t_0=\sup\{t:y\in\mathbf Z_p+p^t U\}$, omitted if infinite. Hence $K(t)=t+(t-t_0)_+$, and (5) gives (6). This proves Theorem 3. $\square$

As an example, if the reductions of the coordinates span a $d$-space over $\mathbf F_p$ and their rational $p$-adic span has the same dimension, then $K(t)=dt$. Thus $E_j/(fp^j)$ tends to $1/(p-1)-1/(p^d-1)$. The formulas detect both the rational span and the elementary divisors before this eventual range.

## 7. Scope of the fixed-rank construction

Theorem 1 is a test of a framed hypothesis, namely full top projection with the identical plane on every primitive component. It does not forbid lifts varying that plane or using symmetric powers as in the polynomial construction. The filtered operation (4) arises from eliminating actual higher q-Witt ghosts. Its rational filtration is internal to this lattice problem. We do not assume or conclude weak admissibility of a Galois representation.

The finite-dimensional recursion (9) computes a chosen finite interval using only lattice sums, intersections, projections and field operations. The large-gap proof of (10) is qualitative. In particular eventual periodicity does not by itself specify an effective bound on the preperiod uniform in the plane. No global moving-point height inequality is used here.

## 8. Exact checks

At the repository root run `python3 -B computations/CP-IR70/check_filtered.py`. [The verifier](../../computations/CP-IR70/check_filtered.py) uses the code of [IR55](../../computations/CP-IR55/check_qwitt.py), [IR65](../../computations/CP-IR65/check_planes.py) and [IR62](../../computations/CP-IR62/check_slopes.py). The program uses Python 3.12.14 with no external packages. The unramified rings have the form $\mathbf Z_p[\zeta_{l^h}]$ with $p$ primitive modulo $l^h$, or $\mathbf Z_p$. The triples $(p,l,h)$ are

$$
     (2,2,0),(3,2,0),(5,2,0),(2,3,1),
     (3,2,2),(5,3,1),(2,5,1),(3,5,1).
$$

Over them take $\pi^e=p(1+u\pi)$, $1\le e\le4$, $u=0,1$ with $u=0$ at $e=1$. The charts are randomly generated with seed 20261212 for $(n,r)=(2,1),(3,1),(3,2),(4,2)$, $1\le j\le4$, $ef(n-r)p^j\le70$, including matrices with the nonrational coordinates scaled by $p$ and $p^2$.

One calculation forms every projected $V$-lifted Teichmüller basis vector on the original ghosts in the quotient by the plane. It computes the projected image modulo $p^j$, sufficient by QL1. The other iterates (9) after rescaling the lattice by $p^a$ and evaluating by the integral matrix $p^c\Pi g_0$. At stage $a$ the image contains $p^{a+c}$ times the entire target by the fresh coordinates. Hence the condition for the restricted summand $(\Lambda_a\cap Z)+p\Lambda_a$ can be tested by asking whether the image belongs to $p$ times the image modulo $p^{a+c+1}$. Simultaneous elimination on generators and images gives this summand. All subsequent operations on the scaled lattices are integral because $pS$ is integral. The verifier retains precision $p^{j+c+3}$.

All 1,296 pairs of indices agreed, including 1,032 ramified and 516 wild examples. The descent threshold agreed in all cases. For the 132 unramified lines it also checked the formula from the coordinate span. Two additional tests at $p=2$ used $U=\mathbf Z_2[\zeta_3]$, $e=2$, $u=0,1$ and the plane in four coordinates with chart matrix $\operatorname{diag}(\zeta_3,\pi)$. The values of $\delta_a$ began $0,4,4,8,8,10,10,12,12$ in both tests, with $\delta_{a+2}-\delta_a=2$ from $a=6$ through the tested range ending at level 24. A line with coordinates $(1,\zeta_5,4\zeta_5^2,32\zeta_5^3)$ over the unramified quartic at two gave $\delta_{a+4}-\delta_a=12$ from $a=16$ through the range ending at level 40. These calculations are finite checks. The eventual law is proved by the lattice argument.

[Checkpoint and tests](../../checkpoints/CP-IR70-qwitt-filtered-planes.md)
