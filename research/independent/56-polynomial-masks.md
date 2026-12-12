# IR54 — A subpower degree bound for logarithmic cotangent determinants

We obtain an inequality over **all number fields** with a single exceptional set. For general fields the error still has an arbitrarily small positive power of the degree. For several classes of fields, including cyclotomic fields and pure radical fields of unbounded degree, the error is polynomial in the logarithm of the degree. The coefficient of the truncated count is one in all cases.

**Status.** These are conditional deductions from the external inputs in [IR53](55-uniform-obstruction.md), [[W] §§5–7](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L1863-L3110) on polarization, normal forms, packets and Hermite interpolation, and the comparison in [[V] §§4–5](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L1505-L2788). The arguments in this note change the coefficient ring and the sizes of the lists in that comparison. All references to the December manuscripts use the [IR51 pin](../../checkpoints/CP-IR51-december-audit.md). No Diophantine conjecture is used as an input. An independent audit of those papers and of this argument remains necessary.

## 1. Statement

Let $X/k$ be smooth proper and integral, $D$ a reduced normal crossings divisor, $A$ big. Use absolute logarithmic heights, $d=[F:\mathbf Q]$, $\delta_F=d^{-1}\log|\operatorname{disc} F|$ and

$$
\mathcal L_F=1+\delta_F+\log(2d),\qquad l_d=1+\log(2d).
$$

**Theorem IR54.1.** Subject to the inputs above, for every $\epsilon,\eta>0$ there is a proper closed $Z\subset X$ over $k$ such that for every finite $F/k$ and $P\in(X\setminus Z)(F)$,

$$
h_{K_X+D}(P)
 \le N^{(1)}_S(D,P;F)+\epsilon h_A(P)
                 +O_{\epsilon,\eta}(d^\eta(1+\delta_F)).              \tag{A}
$$

The implied constant can depend on the pair, base, big line, omitted places and heights. The statement concerns the qualitative inequalities, without algorithms for the locus or constants. The locus precedes the choice of omitted places and height representatives. It includes the boundary. Equivalently, the specialized minus line of [IR47](49-logarithmic-lines.md) has arithmetic degree at most the right side after subtracting the count and one $\delta_F$.

A more precise bound uses an intermediate subfield $K\subset F$, with no containment condition between $K$ and $k$. Fix an integer $a\ge 1$ and a nonnegative integer $t$. Allow $K$ to vary. Suppose integers $\alpha_1,\ldots,\alpha_t$ of $K$ and integer bounds $m_i\ge1$ give monomials $\alpha^I$ for $0\le I_i\le m_i$ spanning $K$ over $\mathbf Q$. Take $K=\mathbf Q$ for an empty list. Define

$$
h=[F:K],\quad B_K=\sum_i m_i h_\square(\alpha_i),\quad
 L=1+\log(2d)+\sum_i\log(1+m_i),
$$

where $h_\square$ is the logarithmic house, truncated below at zero. Then in place of the last term in (A) one may take

$$
O_{a,t}\left(\big(B_K+h^{1/a}\mathcal L_F+L^2\big)L^2\right).          \tag{B}
$$

The locus and constant are uniform in the indicated data for fixed $a,t$ and $\epsilon$, with the same geometric dependencies as in (A). The choices $t=0$ and $1/a<\eta$ imply (A), by absorbing fixed powers of $\log(2d)$ into $d^{\eta-1/a}$.

**Consequences.** If $[F:K]$ is bounded, $L\ll l_d$ and $B_K\ll\mathcal L_F$, (B) gives $O((1+\delta_F)l_d^4)$. Here are two instances.

* For a cyclotomic $K=\mathbf Q(\zeta_m)$ take $m_1=m$ and $\alpha_1=\zeta_m$. Then $B_K=0$ and $m\le 2\varphi(m)^2\le2d^2$, by multiplication of the prime power estimates for $m/\varphi(m)^2$. More precisely the error for $F=K$ is $O(l_d^4)$, since $\delta_K\le\log m$ by the cyclotomic discriminant formula.
* For $K=\mathbf Q(\alpha)$, $\alpha^m=u$ with $u$ a squarefree integer of absolute value at least two and $m\ge2$, take $m_1=m$. Eisenstein at each prime dividing $u$ gives degree $m$ and total ramification at each such prime. The local different exponent is at least $m-1$. Hence $B_K=\log|u|\le 2\delta_K\le 2\delta_F$ by transitivity of the different. This also handles a compositum of a fixed number of such fields and cyclotomic fields by using products of their spanning lists.

In particular the field discriminant may grow arbitrarily fast in the second example. The bound is linear in $\delta_F$ for each fixed $d$. In both examples larger relative degrees up to a fixed power of $l_d$ can be admitted at the cost of changing the exponent on $l_d$.

The proof has two arithmetic parts. We first construct masks for any fixed number of formal variables. Their degrees grow independently of the two symbol sets used in the tensor comparison. We then choose the variables using the integral interpolation argument of [IR52](54-field-interpolation.md). Keeping the polynomial ring free throughout avoids any reduction by a defining equation with large coefficients.

## 2. Arithmetic input and transport statement

Fix a positive integer $u$ of variables and the Witt length $s\ge2$. Use the polynomial ring $A=\mathbf Z[X_1,\ldots,X_u]$, an evaluation $\phi:A\to\mathcal O_F$ at a tuple $\xi$ of algebraic integers, and a vector $\boldsymbol m$ of positive degree bounds. All polynomial degree bounds below are **separate in each variable**. Write $|P|_c$ for the maximum absolute coefficient, $|y|_\square$ for the house and

$$
V_{\boldsymbol m}=\prod_{\ell=1}^u(1+m_\ell),\qquad
 M_0=\lceil 32s\rceil,\qquad m_\ell\ge M_0 .
$$

Suppose there is a nonzero $\tau\in\mathcal O_F$ and an additive map $C:\mathcal O_F\to A$ such that

$$
\deg C(y)\le\boldsymbol m,\qquad
 |C(y)|_c\le e^{K_0}|y|_\square,\qquad \phi(C(y))=\tau y ,
$$

with $K_0\ge1$. We require neither a ring section nor an integral power basis. Put

$$
W=1+\log V_{\boldsymbol m},\quad
 K_1=K_0+\mathcal L_F+W+\sum_\ell m_\ell h_\square(\xi_\ell),\quad
 \mathfrak C=(K_1+W^2)W^2.
$$

Thus every polynomial used in a first superdiagonal move, of degrees $\le\boldsymbol m$, satisfies $|\phi(P)|_\square\le e^{K_1}|P|_c$.

**Proposition IR54.2.** For fixed $u$, the matrix hypotheses of [IR53 §9](55-uniform-obstruction.md#9-tensor-comparison-for-the-enlarged-range-of-fields-and-degrees) hold for the data of its §2 along any putative sequence with $H/\mathfrak C\to\infty$ and $T\ge H V_{\boldsymbol m}$. Here $B,k,Q,n$ are chosen in the order of IR53, with the constants in the two alphabet bounds and rank bounds adjusted as specified below. In particular the obstruction of IR53 holds at cost $\mathfrak C$ under the stated external hypotheses.

We use $X_0=nB$ for the numerical $X$ of [V]. All constants denoted by $O_s$ or $C_s$ may depend on $u$ and the earlier fixed parameters $s,C_*,\rho,\zeta$. A subscript $B$ also permits dependence on $B$ and earlier constants. They never depend on $k,Q,n,F,\boldsymbol m,H,T$ or on a certificate prime unless indicated. The symbol $b$ below counts interpolation nodes. Write $b_{\rm pkt}$ for the packet dimension denoted by $b$ in IR53.

## 3. Packets along an algebraic line

Write $P=p^{s-1}$ at a certificate prime $p$. As in [V] (4.1), let $c=10^{-4}$,

$$
\gamma=\min(1,c/(4C_*)),\quad q=\lfloor T/(\gamma n)\rfloor,\quad
 a_0=\tfrac14\min(1,\rho\gamma),\quad L_0=4s^2,\quad
 W_0=\binom{s+2}{3},\quad \beta=a_0/L_0 .
$$

For all large $H$, $\gamma nq\le T\le 2\gamma nq$. Use the sign matrix $(a_{j\nu})$ and polarization of [W] §5. They apply after reduction at a degree-one unramified place to $W_s(\mathbf F_p)$ since $C_*TP\le cnqP$. Define

$$
y_{ij}=\sum_\nu a_{j\nu} z_{i,\nu},\qquad
 \tau_{ij}=\iota(C(y_{ij}))\in\mathrm{UT}_{s+1}(A).
$$

Here $\iota$ inserts into the central entry. We recall how the polynomial ring is used at the certificate place. Evaluate each formal mask by $\phi$ and reduce modulo $p^s$. Pass to the right coset normal forms of [W] §6, retaining the first $w$ slots of an entry on superdiagonal $w$. The slot of index $a$ there has Carnot weight $wp^a$ and increment weight $p^a$. The dual $V$ of the polynomials of Carnot degree at most $L_0qP$ contains the packet $\mathcal B_g$ of coefficient functionals at the translated normal form $N(g\Delta)$ through increment weight $a_0qP$. Testing on all normal form monomials through that same increment weight identifies each packet with $\mathbf F_p^{b_{\rm pkt}}$ by [W] Lemma 6.2. Denote the common projection by $\pi$ and its inverse section at a packet by $F_g$. Then $\dim V/b_{\rm pkt}\le C_{\rm dim}=(2L_0/a_0)^{W_0}$ and $\dim V$ is polynomially bounded in $p$ for fixed data.

Use $F^-_\alpha=F_{\phi(\alpha)}$ and $F^+_{ij,\delta}=F_{\phi(\tau_{ij}\delta)}$. The decoder of [[V] §4](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L1664-L1749) now reads the central entry of $N(\phi(\delta)^{-1}L_j)$ divided by the Witt unit $\tau$, omitting the finitely many primes dividing $N_{F/\mathbf Q}\tau$. At the desired center it reads $y_{ij}+\tau^{-1}\Delta_{j,\rm cen}$. Multiplication by a Witt scalar is separately homogeneous of weight $p^a$ in slot $a$ of the product as a polynomial of the other operand, by the ghost identities. Thus both the maximum degree and the minimum order in the increment alone are preserved in the required directions. The decoder tests the polarized certificate times each monomial test. Their Carnot degree in a channel is at most $(s^2+sa_0)qP$, and allowing $\beta n$ arbitrary functionals costs total increment weight at most $(a_0+\beta L_0)nqP<\rho TP$. This gives the two decoder identities of IR53 with the same scalar $\tau$ for all labels.

For two lists of masks of equal length $D$ the leakage of a matrix $R$ is the rank of the discrepancy in IR53 divided by $Db_{\rm pkt}$. Equivalently it is one minus the intersection dimension of the transported direct sum of input packets with the output sum, divided by $Db_{\rm pkt}$. Indeed $\pi$ forces the output coordinates. Consequently common left translations, repetition and inversion preserve leakage, composition is subadditive and a permutation costs at most the mismatched fraction. Coincident evaluations of distinct formal labels cause no problem.

For a first-step direction $e_i(t)=I+tE_{i,i+1}$, the packet at $g e_i(t)$ depends only on the base of $t$. The ordinary Hermite matrix $R_t$ of [V] §4.3 is defined over $F$ for algebraic integer shifts. In Taylor coordinates at integer nodes $0,\ldots,b-1$ of multiplicity $\nu$ it is ordinary translation on polynomials of degree $<b\nu$. The common finite denominators divide $(b!)^{2\nu}$. It reduces at large certificate primes and is integral at all places over any $\ell>b$.

More generally if a move has parameter $t v$ and node offsets $jv$, use $R_t$. The packet at $g e_i(v x)$ as $x$ varies has the same interpolation bound as the ordinary line. At each certificate place substitute $\phi(v)x$ into the polynomial of [W] Lemma 7.2. Taylor coefficients of order $a$ acquire just the factor $\phi(v)^a$, so the packet enlargement is unaltered. This also follows by mapping the line parameter by an invertible linear change when $\phi(v)$ is a unit. If $\phi(v)=0$, the masks have identical packet on that line and the leakage is zero. In particular shifts $tX^j$ with offsets $j'X^j$ can be effected by a rational matrix $R_t$ whenever $t\in\mathbf Z$. This keeps the height small in the initial expansion even when $\max_\ell|\xi_\ell|_\square$ is large.

Use $q=\lfloor T/(\gamma n)\rfloor$ and the other packet constants of [V] (4.1). For a leakage parameter $\sigma$ with $W_0/q\le\sigma\le1/4$ and $2W_0\sigma/a_0\le1$, choose $\nu=\lfloor\sigma q\rfloor$, $b=\lceil L_0 q/(\sigma\nu)\rceil$. We use the resulting bounds

$$
b\ll_s \sigma^{-2},\quad b\nu\ll_s q/\sigma,\quad
 \mathrm{leakage}\le C_a\sigma,\quad
 h_{\rm row}\ll_s(q/\sigma)\log(2+b+\max |t|_\square).
$$

Here $C_a=2+8W_0/a_0$. For the leakage, [W] Lemma 7.2 supplies interpolating sections of degree at most $L_0q$ with Taylor coefficients through order $\nu-1$ in the aperture enlarged by $\sigma$. Reserving $\lceil L_0q/\nu\rceil$ nodes and applying the packet dimension estimate at the two ends gives the displayed bound by [W] §7.3. These bounds hold for a full layer with different starting masks and shifts by the common denominator and row-sum argument. A transport from a finite uniform list to another list may be repeated, permuted, composed or inverted, with the subadditive leakage bounds of [V] §4.3. All counting in the proof is on formal lists. Different masks may evaluate to the same point.

In the scaled example, $X^j$ may be a monomial in several variables. The height $h_{\rm row}$ uses maximum row sums at infinity and maximum entry norms at finite places, taking a maximum over the layer before summing the positive logarithms with local-degree weights. It is subadditive under composition and bounds the height in IR53.

## 4. A bounded word for a polynomial entry

Let $\boldsymbol M\ge M_0$ coordinatewise and $L\ge1$. Any polynomial with degree vector at most $w\boldsymbol M$ and coefficient norm at most $e^{wL}$, $1\le w\le s$, is a sum of $O_s(1)$ products of $w$ polynomials of degrees at most $\boldsymbol M$ and coefficient norm at most $2e^L$. To see this, split the indices in variable $\ell$ into blocks starting at $j_\ell M_\ell$ for $0\le j_\ell<w$, putting the final index $wM_\ell$ into the last block. Split each coefficient into $w$ signed base-$b_L$ digits, $b_L=\lceil e^L\rceil$, allowing the last digit to equal $b_L$ at equality. A block then gives terms

$$
b_L^v X_1^{j_1M_1}\cdots X_u^{j_uM_u} P_{\mathbf j,v}(X),\qquad 0\le v<w .
$$

Distribute the powers of $X_\ell^{M_\ell}$ over the first $j_\ell$ of the $w-1$ factors, separately for each $\ell$, and put $b_L$ on the first $v$ of those factors. The last factor is $P_{\mathbf j,v}$. This costs at most $w^{u+1}$ products. Each has the required bounds. All dependence on $u$ here is permitted because it is fixed.

Insert entries of a mask in decreasing row order, so the elementary matrices create no cross terms in their product. A step-$w$ entry equal to a product of $w$ factors is obtained by nested commutators using $[I+xE_{ij},I+yE_{jk}]=I+xyE_{ik}$ for $i<j<k$. The mask therefore uses $O_s(1)$ first-step moves of the stated sizes. When $\boldsymbol M=(M_0,\ldots,M_0)$ we may further expand each first-step polynomial into monomials at fixed cost.

## 5. Formal mask boxes

Let $\mu(\boldsymbol M,L)$ be the uniform list of unitriangular polynomial masks with step-$w$ entries of degrees $\le w\boldsymbol M$ and coefficient norm at most $e^{wL}$. Its log size is $O_s(V_{\boldsymbol M}(1+L))$. Use the ratio $r=1+1/(8s)$.

For an expansion with $\boldsymbol M\le\boldsymbol M'\le r\boldsymbol M$ and $L<L'\le rL$, take independent masks $g,u'$ of laws $\mu(\boldsymbol M,L),\mu(\boldsymbol M',L')$. Use §4 to move $g$ to $gu'$. A move with prefix $F_1$ needs the node offsets $e_i(j)$ inserted and then removed. For fixed $u',j$ this is a partial permutation of the original $g$ index by right translation with $F_1e_i(j)F_1^{-1}$. Indeed the offset and the move commute, so the same matching works at the start and end. Complete the matching arbitrarily on the boundary. All nontrivial step-$w$ entries of the translation are sums of $O_s(1)$ products of $j$ and at most $w-1$ first-step parameters. Their degrees are at most

$$
(w-1)\boldsymbol M'\le w\boldsymbol M.
$$

During the initial fixed-degree expansions use monomial moves with offsets $jX^\nu$ for $\nu_\ell\le M_0$, costing at most one more $M_0$ in each variable. Multiplication by $g$ also respects the old degree limits, since superdiagonal numbers add.

For the boundary calculation each step-$w$ coefficient of $g$ changes under the offset translation by at most

$$
C_s b V_{\boldsymbol M}^{C_s}
         \exp\big(wL-(1-(s-1)/(8s))L\big).
$$

Indeed a term uses at most $j'-1$ first-step parameters in a step-$j'$ entry of the translation and one entry of $g$ of step $w-j'$. Polynomial convolution of at most $s$ bounded-degree factors costs a fixed power of $V_{\boldsymbol M}$. For any positive integer $b'$, a uniform integer coefficient on $[-R,R]$ has probability at most $2b'/\lfloor R\rfloor$ of being in the strips that can exit under a displacement of size at most $b'$. A displacement of absolute value less than one vanishes. Sum over $O_s(V_{\boldsymbol M})$ coefficients. For the final match to $u'$ condition instead on $g$. Left multiplication by $g$ preserves the new degree limits and changes each coefficient by at most $C_s V_{\boldsymbol M}^{C_s}\exp(wL'-(L'-L))$. All matchings used here are injective before completion. Thus in either direction one step costs

$$
\begin{aligned}
 \text{leakage}&\le C_s\left(\sigma+
 V_{\boldsymbol M}^{C_s}\big(b e^{-3L/4}+e^{-(L'-L)}\big)\right),\\
 h_{\rm row}&\le C_s(q/\sigma)\big(L'+\log(2+b)+K_1\big).
 \end{aligned}                                                    \tag{1}
$$

The term $K_1$ can be omitted in the initial fixed-degree chains by the scaled monomial moves of §3. In the other steps the bound uses $\boldsymbol M'\le\boldsymbol m$ and the estimate for $\phi$. For all shifts and masks arising from the same expansion, the numbers of layers and repetitions may be chosen common by padding shorter words with zero shifts.

## 6. Common expansions

Write $\boldsymbol M_0=(M_0,\ldots,M_0)$. There is a constant $C_s^\circ\ge1$ such that $\log\#\mu(\boldsymbol M_0,L)\le C_s^\circ L$ for $L\ge1$. Take
$L_-=B/(2C_s^\circ)$, $L_+=c_+ B$ with a large fixed $c_+$ specified below, and use the two fixed-degree polynomial lists $\mu(\boldsymbol M_0,L_-),\mu(\boldsymbol M_0,L_+)$ as the external alphabets. Take $C_{\rm mask}\ge C_s^\circ c_+$. We describe the common expansion to the final degree vector.

For a geometric chain of fixed-degree expansions from $L_1$ to $L_{\rm end}$ use a ratio $r$ and round the end up to a grid point. A chain to a prescribed $L_+$ can instead choose $c_+$ so it is already a grid point. Apply (1) with the monomial moves and

$$
\sigma_L=e^{-\epsilon_s L}
        +e^{-\epsilon_s L_1}\sqrt{L/L_{\rm end}},
$$

where $\epsilon_s>0$ is sufficiently small, say $1/(1000s)$. For $L_1$ sufficiently large the leakage is bounded by $C_s e^{-c_s' L_1}$, since $b\ll_s e^{2\epsilon_s L}$ and the geometric sum of the square roots is bounded. The row-sum height is at most $C_s e^{\epsilon_s L_1}q L_{\rm end}$, by the second term of $\sigma_L$ and the same sum. All lower bounds on $\sigma_L q$ needed for the Hermite parameters follow for large $H$ since the lengths are $\ll H$ and $q\ge H/(2\gamma n)$. In particular take this expansion from $L_-$ to $L_+$ as the common first transport $P_0$. Choose $\lambda>0$ fixed sufficiently small that its leakage is $\le e^{-\lambda B}$. Now set $J=1000,\ \kappa=10J/\beta$ as in [V] and choose $c_+$ so large that expansions starting at $L_+$ have leakage $\le e^{-(\kappa+3)B}$ for large $B$. These choices are made before $B$, and hence before the final choice of the constants in the geometry of IR53 §9.

Starting at $L_+$, expand at fixed degree to a grid length $L^\sharp$ comparable to

$$
C_{s,B}\big(K_1+W^2\big)
$$

Grow the degree vector from $(M_0,\ldots,M_0)$ by replacing each $M_\ell$ by $\min(m_\ell,\lfloor r M_\ell\rfloor)$ until $\boldsymbol m$ is reached. The number of steps is $l=O_s(W)$. For these steps use $L_j=L^\sharp(1+(r-1)j/(l+1))$, for $0\le j\le l$, and choose

$$
\sigma=\frac{e^{-(\kappa+4)B}}{C_s'(l+1)}
$$

with $C_s'$ sufficiently large. Each increment $L_{j+1}-L_j$ is at least a large fixed multiple of $B+W$. The coefficient-bound constants in (1) are fixed, and $\log b=O_s(B+\log(2+l))$. Thus by enlarging $C_{s,B}$, the sum of all leakage terms over the $l$ steps is at most $e^{-(\kappa+3)B}$. The Hermite parameters are admissible since $q/W\to\infty$.

The sum of the row-sum heights through this stage is

$$
O_B(q\,\mathfrak C).                              \tag{2}
$$

Indeed the fixed-degree contribution is $O_B(qL^\sharp)$ by the scaled offsets, and the degree growth costs $O_B(qL^\sharp(l+1)^2)$. These stages are common to every label and channel. Use the same degree vector $\boldsymbol m$ for all remaining steps.

## 7. The large scales and the simulation primes

Use the remaining paths of [V] §§4.5–4.7 with polynomial masks. All elementary offsets in this section are $e_i(j)$, even if a final degree happens to equal $M_0$. The scaled offsets are confined to the initial fixed-degree expansions. On the grid $L_A r^j$ from $L_A=L_l$, let $L_{\rm sk}, L_b, L_{\rm end}$ be the first grid points at least $e^{-388X_0}H, e^{-300X_0}H,10H/k$ respectively. Since $K_1+W^2=o(H)$, all these scales eventually exceed $L_A$, with $L_{\rm sk}\le L_b/2<L_{\rm end}$. The encoded labels satisfy

$$
\log^+ |C(y_{*j})|_c\le3H/k,\qquad
 \log^+ |C(y_{ij})|_c\le e^{-389X_0}H\quad(i\ne *).
$$

Here $Q$, the bound on the number of input coordinates, is fixed before $H$ grows. Their coefficientwise congruence modulo $\ell^s$ holds by additivity of $C$.

Apply (1) with $\boldsymbol M=\boldsymbol M'=\boldsymbol m$, using the geometric chains with the same $\sigma_L$ as before, replacing $L_1$ in the second term by $L_+$ even when the path starts at $L_A$ or $L_{\rm sk}$. For the skeleton add $e^{-X_0}$ to $\sigma_L$. The bound $L\ge L_A\gg_s K_1+W$ absorbs the coefficient costs in (1). The preceding geometric sums give leakage at most $e^{-(\kappa+2)B}$ on each path, increasing $c_+$ if necessary. The extra term on the skeleton costs $O_s(X_0 e^{-X_0})$ since $L_{\rm end}/L_{\rm sk}\le e^{500X_0}$. Take $n$ sufficiently large. The path row heights are $O_B(q L_{\rm end,path})$. Throughout the construction $\log b=O_{s,B}(1+\log H)$. Thus simulation primes exceed every node count regardless of how large $T$ is. Integrality uses only primes dividing $b!$.

Write $\mu_L=\mu(\boldsymbol m,L)$. The target skeleton expands from $\mu_{L_{\rm sk}}$ to $\mu_{L_{\rm end}}$, matches the central shift, and reverses the expansion with all masks left translated. The central shift mismatches at most $C V_{\boldsymbol m} \exp(3H/k-sL_{\rm end})$ of the indices by a union over the shifted coefficients. This tends to zero since $W=o(H)$. For each label, suppress the channel index and denote the central mask by $\tau_i$. Take an independent buffer $h'$ of law $\mu_{L_b}$ and $\omega$ the law of $h'g$ with $g$ of law $\mu_{L_{\rm sk}}$. The route following the common expansion is

$$
\mu_{L_A}\longrightarrow\mu_{L_b}\longrightarrow\omega
 \longrightarrow \tau_i\omega\longrightarrow \tau_i\mu_{L_b}
 \longrightarrow\tau_i\mu_{L_A}.
$$

At the target the middle operation repeats the skeleton left translated by each buffer. The buffer matchings cost $O_s(\exp(C_sW-L_b/2))$ by the same coefficient-strip estimate, since $L_{\rm sk}\le L_b/2$. The exterior matrices can be chosen common to all labels when outputs are ordered after removing the central translation. Finish by reversing the translated common expansion from $\mu_{L_A}$ to the alphabet at $L_+$.

For a helper at $\ell$, replace the starting mask and shift in each skeleton interpolation by representatives modulo $\ell^s$ chosen coefficientwise in $A$, keeping the same nodes, orders and degrees. Reverse interpolations are written as forward blocks of negative shift. For a corrected scalar shift from $t$ to $t_0$ in $A$, take $c_u\in\mathcal O_F$ congruent to $\phi(t_0-t)^u$ modulo $\ell^{b_s}\mathcal O_F$ for $0\le u<b_s=\lfloor e^{-10X_0}T\rfloor$, using $c_0=1$. The coset bound in IR53 §3 gives $|c_u|_\square\le d^2 e^{5\delta_F/2}\ell^{b_s}$. This choice takes place **after evaluation**, so the degrees of $(t_0-t)^u$ cost nothing. Put

$$
\widetilde R_t=\sum_{u<b_s} c_u[Z^u]R_{\phi(t)+Z}.
$$

In monomial coordinates this is unitriangular since $c_0=1$. It is integral at the simulation primes and congruent to $R_{\phi(t_0)}$ modulo $\ell^{b_s}$ at every place above $\ell$, since $\phi(t_0-t)$ is divisible by $\ell$. As in [V] Lemma 4.2, the coefficient in a row of order $j$ for $j+u<\nu$ is $\binom{j+u}u$ times the ordinary row of order $j+u$. The discrepancy has the same row relation because the output mask is constant within one node. Thus only the last $b_s$ rows at each node can add rank, contributing relative leakage at most $C_{\rm dim}b_s/\nu\le e^{-8X_0}$ since $\sigma\ge e^{-X_0}$. The common cardinal polynomial denominator and the bound on $c_u$ give a joint row height, even for a layer mixing different $\ell$, of

$$
O_s\!\left((q/\sigma)\big(\log(2+b)+K_1+\log^+\max |t|_c\big)
           +K_1+b_s\log\ell_{\max}\right).                          \tag{3}
$$

Indeed the log coefficient sum for one cardinal polynomial after substitution of $j+\phi(t)+U+Z$ is $O(b\nu\log(2+b+|\phi(t)|_\square))$ by [W] Lemma 7.3. Taking row sums costs at most $\log(b\nu)$, and $2\nu\log(b!)$ bounds all finite-place contributions.

On a previously matched permutation edge write the replaced masks as $u_0,v_0$ before buffering. At the ends use the prescribed initial and translated final masks. The two sides of the edge are congruent in $A$ modulo $\ell^s$. Their log coefficient sizes are at most $e^{-380X_0}H$ for large $H$, by the scale of $L_{\rm sk}$, the reduced parameters, the helper size, the skeleton bound $\log b=O_s(1+X_0)$ and $W=o(H)$. Products and inverses of a bounded number of masks still satisfy the step degree bounds, adding $O_s(W)$ to a fixed multiple of the log coefficient bound.

**Repair with the original degree limits.** A step-$w$ entry of $u_0^{-1}v_0$ is divisible coefficientwise by $\ell^s$ and has degree vector at most $w\boldsymbol m$. Divide by $\ell^{w-1}$, leaving a multiple of $\ell$. Split the quotient into monomial blocks as in §4 but without splitting coefficients into digits. Put a factor $\ell$ on each of the first $w-1$ monomial factors in each block. Thus the original entry is a bounded sum of products of $w$ first-step polynomials, each divisible by $\ell$ and of degrees at most $\boldsymbol m$. This extra splitting is needed even though divisibility alone would suffice over $\mathbf Z$.

Use the nested commutators as before. There are $O_s(1)$ moves, with log coefficient norms of all intermediate masks and shifts at most $e^{-370X_0}H$. Use corrected blocks with $t_0=0$ and $\sigma=e^{-X_0}$. At intermediate mask $u'$ insert and remove the node offsets inside the buffer by matching $h'$ to $h'u'e_i(j)(u')^{-1}$. Each such translating element has the required step degree bounds and log coefficient size below $L_b/2$. This gives unmatched fraction $O_s(\exp(C_sW-L_b/2))$. Complete the permutations arbitrarily and use exact inverses, preserving congruence to the identity even on the unmatched portion. The additional leakage over $O_s(X_0)$ layers is $O_s(X_0e^{-X_0})+o(1)$. Edges already unmatched retain their original permutation and leakage bound.

Composition yields leakage of $P_0$ at most $e^{-\lambda B}$, and of everything after $P_0$ at most $e^{-\kappa B}$. The difference of the two packet maps for the product factors as the sum of two terms by [V] (4.8). One vanishes on the kernel of the common $P_0$ discrepancy, and the other has rank fraction at most $e^{-\kappa B}$. This gives both required rank bounds. The endpoint symbol maps are the original formal lists, with equal fibre sizes. The full matrices are integral and congruent as required at all simulation places.

## 8. Heights and list sizes

Summing across channels uses $nq\le T/\gamma$. By (2), the target paths have joint row-sum height bounded by

$$
O_B\big(T(\mathfrak C+L_b+H/k)\big).
$$

Choose $k$ large in terms of $B,\zeta$, then $n$ large, then $H/\mathfrak C$ large. This makes the displayed bound at most $\zeta TH/4$. For the helpers use the same common paths through the buffer and (3) for all middle layers. Since $K_1=o(H)$, their joint bound is

$$
O_B\big(T(\mathfrak C+L_b)\big)+O_s\big(T X_0 e^{-369X_0}H\big)
            \le e^{-200X_0} TH
$$

for these choices. In estimating the last term the middle layers use shifts of log coefficient size at most $e^{-370X_0}H$, $\sigma\ge e^{-X_0}$, and $b_s\log\ell_{\max}\le T e^{-409X_0}H$. All symbols and layer sizes except the label-dependent middle shifts are common.

For the length, multiply the two box cardinalities and the interpolation repetition $b\nu$ at each step, using the same repetitions for the bounded number of moves in a step and the same repair repetition throughout. The coefficient scales in the initial and final chains grow geometrically. In the degree growth stage $\sum_j V_{\boldsymbol M_j}=O_s(V_{\boldsymbol m})$. Indeed choose a coordinate taking the maximal number of steps. On all except its final step the ratio of the factors $1+M_\ell$ is at least $r M_\ell/(1+M_\ell)\ge1+1/(16s)$ since $M_\ell\ge32s$. The other coordinates are nondecreasing. All $L_j$ in this stage are $O_B(K_1+W^2)=o(H)$. Thus the total box contribution, including the buffer, is $O_{s,B}(V_{\boldsymbol m}H)$. With $O_{s,B,n}(1+\log H+W)$ steps and $\log(b\nu)=O_{s,B,n}(1+\log T+\log H)$ we obtain

$$
\log D=O_{s,B,n}\big(V_{\boldsymbol m}H+
        (1+\log H+W)(1+\log T+\log H)\big)=o(TH).
$$

The last equality uses $T\ge HV_{\boldsymbol m}$, $W=o(H)$ and $H\to\infty$. This proves Proposition IR54.2.

## 9. A field presentation with separate degree bounds

We prove the estimate needed for (B). For clarity now let $b_i$ denote the prescribed exponents $m_i$ for the $\alpha_i$ of §1. Put $v=\lceil h^{1/a}\rceil$. There exist $a$ integers $\beta_1,\ldots,\beta_a$ of $F$, of log house at most $4\log(2d)+2\delta_F$, whose monomials with each exponent $\le v$ span $F$ over $K$.

To prove this choose a rational basis of integers of house $\le d e^{2\delta_F}$ as in IR52 §2. Use integral linear combinations with coefficients on the grid $0,\ldots,hv$. For the $h$ embeddings extending one embedding of $K$, the evaluations of each such formal linear combination can be prescribed independently over $\mathbf C$ since the embedding matrix of the full basis is invertible. Use the $h$ monomials whose exponents encode $0,\ldots,h-1$ in base $v+1$. The evaluations are generically linearly independent by prescribing $j^{(v+1)^{i-1}}$ for the $i$th variable in embedding $j$, giving a Vandermonde matrix. The determinant has degree at most $hv$ in each coefficient. It is nonzero somewhere on this grid by polynomial interpolation. This gives

$$
h_\square(\beta_i)\le 2\log d+\log(hv)+2\delta_F
                    \le 4\log(2d)+2\delta_F .
$$

The rank test for one embedding proves spanning over $K$ by separability. With $\xi=(\alpha_1,\ldots,\alpha_t,\beta_1,\ldots,\beta_a)$ we now have $u=t+a$ variables and a rectangle $\boldsymbol b=(b_1,\ldots,b_t,v,\ldots,v)$ of monomials spanning $F$ over $\mathbf Q$.

Here are the changes in the proof of IR52 needed for this rectangle. Use the larger rectangle $\boldsymbol D=2\boldsymbol b+\boldsymbol 1$ for relations, with $N=\prod_\ell(1+D_\ell)$ monomials. Then

$$
\log N\ll_{a,t} L,\qquad
 R=\sum_\ell D_\ell h_\square(\xi_\ell)
               \ll_{a,t} B_K+h^{1/a}\mathcal L_F .
$$

The evaluation map from $\mathbf Z^N$ into the Minkowski space of $F$ has rank $d$. Each entry has absolute value at most $\sqrt2 e^R$. The central section and covolume proof of IR52 (4) applies verbatim with $M=\sqrt2 N e^R$, giving a product of the $N-d$ successive minima of the integral kernel in the cube at most $M^d$. Fewer than $d$ minima can exceed $M$ since every minimum is at least one. Thus relations of coefficient norm at most $M$ span a space of codimension less than $2d$.

Their gradients span $F^u$ at $\xi$. Otherwise the same direction test from IR52 would give $2d$ independent conditions using the $d$ conjugate points and the conjugates of a nonzero annihilating direction. Indeed a cardinal polynomial at one of the conjugate points lies in the original rectangle by spanning. Its square and its square times a linear form vanishing there and having derivative one in the given direction both belong to the enlarged rectangle. They vanish to second order at the other conjugates. This proves independence.

Choose $u$ such relations with independent gradients and form their divided-difference determinant $B(X,Y)$ as in IR52 §4. It has joint degree in $(X_\ell,Y_\ell)$ at most $uD_\ell$ for each $\ell$, vanishes at distinct conjugates of $\xi$ and satisfies $\tau=B(\xi,\xi)\ne0$. Let

$$
C(y)=\operatorname{Tr}_{F/\mathbf Q}\big(y B(X,\xi)\big)
$$

with the trace on coefficients. This gives integral coefficients, additivity and $\phi(C(y))=\tau y$. If $D_{\max}=\max_\ell D_\ell$, each entry in the divided-difference matrix has coefficient sum at most $D_{\max} N M$ before evaluation. Thus

$$
|C(y)|_c\le d\,u!\,(D_{\max} N M)^u e^{uR}|y|_\square .
$$

Use $m_\ell=\max(M_0,uD_\ell)$ for §2. We have $W\ll_{s,a,t} L$ and $K_1\ll_{s,a,t} B_K+h^{1/a}\mathcal L_F+L$. Proposition IR54.2 gives the obstruction at cost bounded by the quantity in (B). The upper bound on this cost is conjugation invariant. We may prescribe $T\ge HV_{\boldsymbol m}$ for each presentation since its rectangle depends only on the indicated data and the earlier choices.

## 10. Passage to the logarithmic determinant

Apply [IR53](55-uniform-obstruction.md) to smooth projective varieties birational to projective space over $\mathbf Q$. To avoid a clash of notation, its ground field is $\mathbf Q$ throughout this step. Its $K$ is unrelated to the intermediate field used in (B). The compact estimate so obtained has a single proper exceptional set and the error (B). The same holds for the Jacobian minors of IR49.

We record why its extension to the boundary does not change the stated order of the field error. At the point field $F$, use the degree-eight extension $F'/F$ in [IR48, Theorem IR48.2](50-one-coordinate.md). It satisfies

$$
[F':K]=8h,\qquad [F':\mathbf Q]=8d,\qquad
 \delta_{F'}\le\delta_F+O(1).
$$

The **same** subfield $K$ and monomial list are available in $F'$, with no requirement that $F'$ itself be cyclotomic or generated by radicals of the displayed kind. Thus its cost (B) is at most a fixed multiple of the old one. In IR48 the loss from the additional coordinate and missing contact is at most one reduced count plus an arbitrarily small multiple of the auxiliary height and $O(1+\delta_F)$, once the auxiliary multiplicity is fixed. The compact estimate is used only after fixing that multiplicity and before choosing the lift avoiding the exceptional locus. The cost (B) absorbs the last term. This gives the logarithmic estimate for rational varieties.

Finally use the toroidal diagram of [IR49 §4](51-jacobian-minors.md). It transfers the estimate on the rational pair to the given pair by subtracting the height of the excess boundary. Outside the fixed bad places the remaining reduced count is bounded by the count on $D$, including at intersections. The two maps in the diagram introduce no extension of the point field. All choices of birational open and exceptional sets precede the field and the point, and the change of model, metrics or omitted places has bounded cost as in IR48. This proves (B) and (A).

**Remaining gap.** For a general field one can take $a$ arbitrarily large **before** the proof. Choosing it as a function of $d$ would change the initial symbol set in §6, the word length in §4 and the parameters in the tensor comparison. This proof gives no uniform control for that operation. IR52 allows logarithmically many small generators. A uniform way to use that variable count while retaining the two rank estimates would address the outstanding distinction between (A) and the all-field statement in IR51.

[Checkpoint and independent checks](../../checkpoints/CP-IR54-polynomial-masks.md)
