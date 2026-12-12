# IR55 — Logarithmic differentiation and the ramified q-Witt Frobenius image

**F0.7, F0.7a, BN-02.** Theorems in this note are proved on the finite q-Witt inputs of [Chapter 47](../../manuscript/47-higher-ramified-qwitt.md), [Chapter 54](../../manuscript/54-qwitt-refinement-and-limit.md) and [Chapter 56](../../manuscript/56-frobenius-cofiber-realization.md). Independent review is pending. The calculation of the local Euler functional in §6 uses the definitions in OpenAI, [*Vojta’s conjecture and strong Bombieri–Lang*, §10.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L5215-L5289). The arithmetic results use no global conjectural inequality or external tensor comparison.

## 1. Statement

Let $C$ be the integer ring of a finite extension of $\mathbf Q_p$, with ramification index $e$, residue degree $f$ and maximal unramified integer ring $U$. Let

$$
W_j(C)=q\text{-}W_{p^j}(C),\qquad
 I_{j+h,j}=F_p^h W_{j+h}(C),\qquad B_j=W_j(C)/W_j(U)
$$

for $j\ge0$, $h\ge1$. Write $Q_{j+h,j}=W_j(C)/I_{j+h,j}$. The rank of $B_j$ over $\mathbf Z_p$ is $f(e-1)p^j$. The normalized image is a **lattice in the rational quotient**

$$
N_{j,h}=p^{-h}(I_{j+h,j}/W_j(U))\subset B_j[1/p].
$$

Thus $B_j\subset N_{j,h}\subset p^{-h}B_j$. Put $L_{j,h}=\operatorname{length}_{\mathbf Z_p}(N_{j,h}/B_j)$. Equivalently

$$
L_{j,h}=h f(e-1)p^j-\operatorname{length}_{\mathbf Z_p}Q_{j+h,j}.
 \tag{1}
$$

The next results relate these actual cofibers to the logarithmic derivative on the disc presenting $C$.

1. For the polynomial disc $U[T]$ the iterated Frobenius image consists exactly of elements whose specified logarithmic derivative is divisible by $p^h$ in one integral module of functions and derivatives. On specialization at a uniformizer, the analogous test uses the additive image of the derivative of the kernel of specialization. Keeping this additive image recovers $Q_{j+h,j}$ at every $j,h$.
2. If $c$ is the least nonnegative integer with $p^c(p-1)\ge e$, then $N_{j,h}\subseteq p^{-c}B_j$ and $N_{j,h}=N_{j,2c+1}$ for $h\ge 2c+1$, uniformly in $j$. For any $j,h$ one has $N_{j,h}=B_j$ **if and only if** $e\le p$.
3. A finite divided Frobenius calculation modulo $p^2$ gives the exact exponent of the excess lattice at all gaps, and all elementary divisors at gap one, including wild places. The [companion](57a-qwitt-smith.md) computes all tame elementary divisors at every gap.
4. For every $j,h$,

$$
\left|\frac{L_{j,h}}{fp^j}-
                 \left\lfloor\frac{e-1}{p}\right\rfloor\right|
       \le 32\frac e{p^2}.                                      \tag{2}
$$

For a number field $F$ of degree $d$ and $\delta_F=d^{-1}\log|\operatorname{disc}F|$, choose $j_v\ge0$, $h_v\ge1$ arbitrarily and independently at each finite place $v\mid p$. The normalized sum satisfies

$$
\begin{split}
 \mathcal L(F)&=\frac1d\sum_{v\mid p,\,p\ {\rm prime}}
       p^{-j_v}L_{j_v,h_v}(\mathcal O_{F_v})\log p \\
 &=\frac1d\sum_{v\mid p,\,p\ {\rm prime}}
       f_v\left\lfloor\frac{e_v-1}{p}\right\rfloor\log p+O(1)\\
 &\le\log\min\{d,2+\delta_F\}+O(1).                         \tag{3}
 \end{split}
$$

All constants are absolute. Fields of every degree $d\ge2$ attain $\log d+O(1)$ simultaneously at all choices of the two levels. In particular (3) bounds the loss in comparing the cofiber with its largest possible size, independently of the size and variation of the q-Witt stages.

## 2. A logarithmic derivative at all cyclotomic levels

We use Wagner's [*q-Witt vectors and q-Hodge complexes*](https://arxiv.org/abs/2410.23078), §§2.13–2.15, Lemmas 2.17 and 2.23, Corollaries 2.35 and 2.37, in the conventions of HQ1 and QL1. The ghost map on a $p$-torsion-free input $A$ embeds $W_j(A)$ into the product of $A[q]/\Phi_{p^i}(q)$ for $0\le i\le j$. We number ghosts by these cyclotomic layers and take $\Phi_1=q-1$. The top projection is onto with kernel $V_p W_{j-1}(A)$. Frobenius forgets the highest layer. Verschiebung multiplies the old layers by $p$ and appends zero. A Teichmüller representative $\tau_j(a)$ has ghost $a^{p^{j-i}}$ in layer $i$. For $U$ the unramified comparison gives surjective Frobenius transitions, $\mathbf Z_p$-rank $fp^j$, and the twisted cyclotomic order of QL1. These are the only q-Witt inputs.

For the remainder of this section take $A=U[T]$. On the rational ghost space set

$$
(D_j g)_i=p^{i-j}T\frac{d}{dT}g_i,\qquad
 \mathcal E_j=W_j(A)+D_jW_j(A).                                   \tag{4}
$$

The sum in (4) is additive. We will see that $\mathcal E_j$ is a $W_j(A)$-module, so $D_j$ is an integral derivation into this module. Directly on ghosts one has $D_j F_p=p F_p D_{j+1}$, with projection on derivative ghosts, and $D_{j+1}V_p$ on functions gives $D_j$ followed by appending zero.

**Theorem 1.** At every $j\ge0$, $h\ge1$,

$$
F_p^h W_{j+h}(A)
     =\{g\in W_j(A): D_jg\in p^h\mathcal E_j\}.                   \tag{5}
$$

**Proof.** Set $v_p(0)=+\infty$, $l_j(m)=\min(j,v_p(m))$ and $a_j(m)=j-l_j(m)$ for $m\ge0$. For $u\in W_{l_j(m)}(U)$ let $[m;u]_j$ have ghost $u_iT^{m/p^i}$ for $i\le l_j(m)$ and zero elsewhere. Write $M_j(m)$ for the image of this map. There is a direct sum decomposition

$$
W_j(A)=\bigoplus_{m\ge0}p^{a_j(m)}M_j(m).                         \tag{6}
$$

Indeed $p^{a_j(m)}[m;u]_j$ is
$V_p^{a_j(m)}(u\tau_{l_j(m)}(T^{m/p^{l_j(m)}}))$. In the top layer every polynomial lifts by the terms with $p^j\mid m$, since coefficients lift through the top projection of $W_j(U)$. After subtraction the kernel is the image of $V_p$ and induction gives (6). Disjoint monomials at every ghost give directness.

On $M_j(m)$ the operator $D_j$ is multiplication by $m/p^j$. For $v_p(m)<j$ its action on the summand in (6) therefore gives all of $M_j(m)$. For $v_p(m)\ge j$ that entire module is already in (6). Hence $\mathcal E_j=\bigoplus_m M_j(m)$.

To check the module property take a function of exponent $m$ and a term of $\mathcal E_j$ of exponent $n$. Write $l=\min(l_j(m),l_j(n))$, $k=l_j(m+n)$. Restrict the coefficient factors by Frobenius to level $l$, then multiply. To extend this product by zero to level $k$ one can apply $V_p^{k-l}$ provided the scalar $p^{k-l}$ is available. If $k>l$, both original levels equal $l$, so $a_j(m)=j-l\ge k-l$. If $k=l$ there is nothing to prove. This proves closure.

Projection from level $j+h$ to $j$ in exponent $m$ has image $p^{a_{j+h}(m)}M_j(m)$, by the unramified surjectivity. Inside the summand of (6) the relative exponent is

$$
a_{j+h}(m)-a_j(m)=
 \begin{cases}
 h,&v_p(m)<j,\\
 \max(0,h+j-v_p(m)),&v_p(m)\ge j .
 \end{cases}
$$

This is exactly the divisibility in (5), including $m=0$. $\square$

**Specialization.** Choose a uniformizer $\pi$ of $C$, so $A\to C$, $T\mapsto\pi$, is onto. Its q-Witt maps are onto by induction on the top projection and the Verschiebung kernel. Write $K_j$ for the kernel at level $j$. Then the map

$$
W_j(C)\longrightarrow
 \mathcal E_j/(p^h\mathcal E_j+D_jK_j),\qquad
        x\longmapsto D_j\widetilde x                                     \tag{7}
$$

is independent of the lift and has kernel $I_{j+h,j}$. In fact vanishing means precisely that the lift can be changed by an element of $K_j$ to satisfy (5), and any antecedent in $W_{j+h}(C)$ lifts to the polynomial disc. Thus the image of (7) is the actual additive Frobenius cofiber, canonically as an additive group with its transition maps when $h$ varies. Only the polynomial presentation is needed.

The use of an **additive** quotient in (7) at the leg is essential. For example let $p$ be odd, $C=\mathbf Z_p[\pi]$ with $\pi^2=p$, $j=0$, $h=2$. The logarithmic differential module at the leg has relation $2\pi^2\,d\log\pi=0$, so $d(p\pi)=0$. But $p\pi\notin I_{2,0}=\mathbf Z_p+p^2 C$ by §4 below. Passing to the module generated by the relations of the leg would erase this class.

## 3. Primitive integrals and a uniform bound

For the uniformizer $\pi$ identify $B_j$ with its image in the rational quotient and write a bar for projection to that quotient. The decomposition (6) gives

$$
N_{j,h}= B_j+
 \sum_{t=1}^h \sum_{b\ge1}
 W_j(U)\,\overline{p^{-t}\tau_j(\pi^{bp^t})}.                       \tag{8}
$$

Indeed the exponents with $v_p(m)<j$ contribute only to $B_j$ after division by $p^h$. For $m=p^j n>0$ the relative denominator is $p^{\min(h,v_p(n))}$. Every lesser denominator is also allowed, and the zero exponent is unramified. The inclusion of $B_j$ follows from $F_p^hV_p^h=p^h$. In particular the normalized images increase in $h$.

At $j=0$ the union in (8) is the image, modulo $\operatorname{Frac}(U)$, of the additive $U$-span of the values $\pi^n/n$ for $n\ge1$. These are exactly the evaluations of formal primitives with integral derivative and zero constant term. For power series the values converge because $n/e-v_p(n)\to+\infty$, and the resulting sum belongs to the same closed lattice by the bound below.

**Lemma 2.** For $a\in C$, $t\ge1$ and $v_p(p)=1$,

$$
p^{-t}\tau_j(a)\in W_j(C)
 \quad\Longleftrightarrow\quad
 v_p(a)\ge t+\sum_{i=1}^j p^{-i}.                                \tag{9}
$$

**Proof.** The top ghost forces $z=a/p^t\in C$. For $j=0$ this suffices. For $j>0$, subtract $\tau_j(z)$. Identifying the kernel of the top projection by $V_p$ leaves the condition

$$
\frac{u_{j-1,t}}{p}\,\tau_{j-1}(z^p)\in W_{j-1}(C),
 \qquad u_{j-1,t}=p^{-t}\tau_{j-1}(p^{tp})-1.
$$

Indeed the $i$-th lower ghost of $u_{j-1,t}$ is $p^{t(p^{j-i}-1)}-1$. These numbers vary with $i$. By induction applied to $p^{tp}$ over $U$, the element $u_{j-1,t}$ lies in $W_{j-1}(U)$ since $tp\ge t+1/(p-1)$. It is a unit there. In fact multiplication is integral on this full $\mathbf Z_p$-lattice and on the rational ghost product its determinant is a $p$-adic unit because every displayed ghost is a $p$-adic unit. Apply induction with $t=1$ to $z^p$ and divide the resulting bound on its valuation by $p$. $\square$

For $t>c$ one has

$$
\frac{p^t}{e}\ge\frac{p^{t-c}}{p-1}\ge t-c+\frac{1}{p-1}.
$$

Apply (9) with denominator $p^{t-c}$ to (8). This proves $N_{j,h}\subseteq p^{-c}B_j$, removing the dependence on the receiving stage in QL2. For $t\ge 2c+1$ one has $p^t/e\ge t+1/(p-1)$ because $1+p+\cdots+p^c\ge 2c+1$ and the estimate persists as $t$ increases. Thus terms of step $t\ge 2c+1$ in (8) are integral. This proves the claimed stabilization, with an inessential extra step in the stated cutoff.

For fixed $j$, the upper bound also gives a finite exact computation of all the $N_{j,h}$ in (8). At each $t$ discard every $b$ with $bp^t/e\ge t+1/(p-1)$. The number of retained $b$ is at most $(t+1/(p-1))e/p^t$, independently of the cyclotomic layer $j$.

## 4. The threshold $e=p$

**Lemma 3.** If $e\le p$, then $I_{j+h,j}=W_j(U)+p^hW_j(C)$ for every $j,h$. If $e>p$ this equality fails for every $j,h$.

**Proof.** The case $e<p$ follows from §3. To include $e=p$, first note that $x^p\in U+pC$ for every $x\in C$ if $e\le p$, by the description $C/pC=\kappa[T]/T^e$ over its residue field $\kappa$. We prove by induction on $j$ that

$$
\tau_j(a)\in W_j(U)+p W_j(C)\qquad(a\in U+pC).                    \tag{10}
$$

At $j=0$ this holds directly. Write $a=u+pz$, $u\in U$, $z\in C$. The difference $\tau_j(a)-\tau_j(u)$ is a sum
$\sum_{b=0}^j V_p^b\tau_{j-b}(r_b)$ with every $r_b\in pC$. Indeed set $r_0=pz$ and solve in order for

$$
p^b r_b=a^{p^b}-u^{p^b}-\sum_{i<b}p^i r_i^{p^{b-i}} .
$$

The first difference lies in $p^{b+1}C$ by iterated binomial expansion. Each subtracted term lies there since $i+p^{b-i}\ge b+1$. The ghost formulas give the claimed sum. For $b>0$ use the induction hypothesis. For the leading term use the exact identity

$$
\tau_j(pz)=p\tau_j(z)+V_p\big(u_{j-1,1}\tau_{j-1}(z^p)\big),
$$

and apply induction to $z^p\in U+pC$. This proves (10).

When $h=1$, (8) and (10) applied to $\pi^{bp}$ give the desired statement. Iterate $F_p$ and use surjectivity on unramified coefficients for every $h$. If $e>p$, the term $p^{-1}\tau_j(\pi^p)$ in (8) has nonintegral ramified top coefficient even modulo unramified constants, as $0<p<e$. This proves the converse. $\square$

This includes the genuinely nontrivial unramified residue in HQ3. For $\pi^p=p$ the class of $\tau_1(\pi^p)$ modulo $pW_1(C)$ can be nonzero while its projection modulo $W_1(U)+pW_1(C)$ is zero.

### 4.1. Exact exponent and a finite residue test

There is a sharp refinement of the uniform bound. Suppose $e>1$ and put

$$
a=\lfloor\log_p(e-1)\rfloor,\qquad
 s_j=\sum_{i=1}^j p^{-i}.
$$

Thus $p^a<e\le p^{a+1}$. On $S=C/pC$ consider the graph of HQ1 on coefficients,

$$
g_j:S\longrightarrow W_j(C)/pW_j(C),\qquad
 g_j(x)=\tau_j(\widetilde x^p)\bmod p .
$$

It is a ring map, and $W_j(U)/p$ is a subring of the target by saturation. Say that a class passes the test at depth $j$ if its $g_j$ belongs to this subring. Write $\eta_j=0$ if the class of $\pi^{p^a}$ passes and $\eta_j=1$ otherwise.

**Proposition 4.** The least integer $b\ge0$ for which $p^bN_{j,h}\subseteq B_j$ is

$$
b=\min(h,a+\eta_j).
$$

If $e$ is not a power of $p$, then $\eta_j=1$ precisely when $p^{a+1}/e<1+s_j$. For $e=p^{a+1}$ the following algorithm still computes $\eta_j$ on $S$ using the indicated divided power map from $C/p^2C$. At any depth, subtract from $x$ its residue constant, giving $y\in\mathfrak m_C/p$. If $y^p\ne0$ in $S$, the class fails. Otherwise it passes at depth zero. At positive depth replace $x$ by $\widetilde y^p/p\bmod p$ and decrease the depth by one.

**Proof.** The denominator $p^{\min(a,h)}$ is detected by the top projection of the corresponding term with index $t=\min(a,h)$ and power $1$ in (8) if $t>0$. Indeed $p^t<e$. At $t=a+1$, multiplication by $p^a$ leaves a possible denominator only on the power $1$, by (9) since $2p^{a+1}/e\ge2$. The remaining element is

$$
Z=p^{-1}\tau_j(\pi^{p^{a+1}}).
$$

It is integral in the rational quotient exactly when the test passes. For $t=a+1+l$ with $l\ge1$ we have $p^t/e\ge p^l\ge1+l+s_j$ except possibly for $p=2,l=1$. In this exception higher powers again give integral terms by (9). The term of power $1$ after multiplication by $p^a$ is $Z^2$. If the test passes write $Z=z+v/2$ with $z\in W_j(C)$ and $v\in W_j(U)$. Then $Z^2=z^2+zv+v^2/4$ is integral in the quotient. If the test fails, the uniform bound of §3 gives $b\le a+1$ since $p^{a+1}(p-1)\ge e$. This proves the exponent formula.

For the test we can subtract the residue constant by additivity of $g_j$. The top projection of $g_j(y)$ is $y^p$, which can be unramified only if zero. In that case $z=\widetilde y^p/p\in C$ has well-defined reduction, by binomial expansion under a change of lift. At $j>0$, the identity used in (10) gives

$$
g_j(y)=V_p\big(u_{j-1,1}g_{j-1}(\bar z)\big)
             \quad\bmod p .
$$

The map $V_p$ on the quotients modulo $p$ is injective by the torsion-free top sequence. Its intersection with the unramified subring is exactly the image of the unramified lower quotient. Indeed the unramified top sequence injects term by term into the full one after reduction, and the top map between the two sequences is injective as well. The multiplier is an unramified unit. This proves the recursion, including its dependence on the divided power in $C/p^2C$ when $e$ is a power of $p$.

Finally if $e$ is not a power of $p$, none of the successive valuations can hit zero in this recursion starting from $\pi^{p^a}$. While positive they obey $v\mapsto pv-1$. Equality with zero after $k\ge1$ steps would require $p^{a+k}=e(1+p+\cdots+p^{k-1})$, which is impossible. The $j+1$ inequalities for passing reduce to $p^{a+1}/e\ge1+s_j$. $\square$

For example take $e=p^m$ with $m\ge2$. The equations $\pi^e=p$ and $\pi^e=p(1+\pi)$ yield $\eta_1=0$ and $1$, respectively. Both have $\eta_0=0$. Even the largest elementary divisor of the normalized image can require a second cyclotomic layer.

### 4.2. All adjacent cofibers, including wild ramification

One can compute the whole adjacent cofiber by a descending sequence of subspaces in a single residue algebra. This gives a bound on the amount of arithmetic information needed at arbitrarily high cyclotomic level.

Put $\kappa=C/\mathfrak m_C$, let $\phi:S\to S$ be residue Frobenius, and define

$$
\rho:\ker\phi\to S,\qquad
 \rho(y)=\widetilde y^p/p\bmod p .
$$

This is well defined by the preceding proof. It is Frobenius-semilinear over $\kappa$. Indeed for the mixed terms in the binomial expansion each lift has valuation at least $1/p$, so after division by $p$ every mixed term still vanishes modulo $p$. For scalars take lifts in $U$. Define

$$
Y_0=S,\qquad
 Y_{i+1}=\phi(Y_i)+\rho(Y_i\cap\ker\phi),\qquad
 A_i=\dim_\kappa\phi(Y_i).
$$

**Theorem 5.** At every place, for all $j\ge0$,

$$
\dim_{\mathbf F_p} Q_{j+1,j}
     =f\sum_{i=0}^j\varphi(p^{j-i})(e-A_i),\qquad
 L_{j,1}=f\sum_{i=0}^j\varphi(p^{j-i})(A_i-1).
$$

Here $\varphi$ denotes Euler's totient. The $Y_i$ decrease, contain the constants and stabilize after at most $e-1$ strict drops. In particular $L_{j,1}/(fp^j)$ is exactly constant for $j\ge e-1$, and the calculation at all stages uses only $C/p^2C$ as an algebra over $\mathbf Z/p^2$.

**Proof.** Write $x=q-1$ and let $G_r(Y)$ be the $\mathbf F_p[x]$-span of $g_r(Y)$ in $W_r(C)/p$ for a $\kappa$-subspace $Y\subset S$. For $r=0$ its dimension over $\mathbf F_p$ is $f\dim_\kappa\phi(Y)$. At $r\ge1$ put $n=\varphi(p^r)$. The top image is the space of polynomials of degree $<n$ in $x$ with coefficients in $\phi(Y)$, since $\Phi_{p^r}(q)\equiv x^n\bmod p$. By HQ1 and the division identity above,

$$
\begin{split}
 x^ng_r(y)&=V_p g_{r-1}(\phi y),\\
 g_r(y)&=V_p\big(u_{r-1,1}g_{r-1}(\rho y)\big)
                                      \quad(y\in Y\cap\ker\phi).
 \end{split}
$$

The first line uses $V_p F_p=\Phi_{p^r}(q)$ on ghosts. To have zero top, a polynomial combination must have its coefficients at each power below $n$ in the second line, after using additivity to collect the corresponding arguments. All higher powers are covered by the first line. Conversely these terms all have zero top. Since $u_{r-1,1}$ and its inverse are scalars from $W_{r-1}(\mathbf Z_p)/p=\mathbf F_p[x]/x^{p^{r-1}}$, the kernel is precisely

$$
V_p G_{r-1}\big(\phi(Y)+\rho(Y\cap\ker\phi)\big).
$$

This also uses injectivity of $V_p$ after reduction, and $V_p$ commutes with $x$. Induct on $r$. The actual image of $F_p$ modulo $p$ is $G_j(S)$ by HQ1, and the full image contains $pW_j(C)$. Subtracting its rank gives the first identity. Equation (1) gives the second.

The operator on subspaces preserves inclusion and the property of containing the constants. Starting at $S$ gives the asserted stabilization, with no delay once equality occurs. In the normalized sum the weights are $(1-1/p)p^{-i}$ for $i<j$ and $p^{-j}$ for $i=j$. The total weight of a stationary tail starting at $i_0$ is $p^{-i_0}$ for every $j\ge i_0$. This gives the last assertion. $\square$

The [companion calculation](57a-qwitt-smith.md) gives every Smith factor for arbitrary gaps in the tame case, exhibits a wild pair with the same different and different $A_i$, and includes direct comparisons of Theorem 5 and Proposition 4 with ghost matrices.

## 5. Sharp global size of the loss

Put $m_e=\lfloor(e-1)/p\rfloor$. Project (8) onto the top cyclotomic component modulo integral and rational unramified terms. For $1\le b\le m_e$ the elements $\pi^{bp}/p$ are independent modulo that lattice, with coefficient module $(U/p)[q]/\Phi_{p^j}$. Indeed $1,\pi,\ldots,\pi^{e-1}$ form a $U$-basis of $C$ and the $q$-polynomial quotient has a free power basis. The top projection of $W_j(U)$ is onto. Therefore

$$
L_{j,h}\ge f\varphi(p^j)m_e.                                     \tag{11}
$$

For the upper bound a term at $t$ in (8) has order dividing $p^t$ and thus contributes at most $tfp^j$ to length. The terms with $t\ge2$ contribute in total, divided by $fp^j$, at most

$$
e\sum_{t\ge2}\frac{t(t+1)}{p^t}
 \le\frac{28e}{p^2}.
$$

For the last inequality bound $p^{2-t}$ by $2^{2-t}$ and sum. At $t=1$ and $bp<e$ use the bound $fp^j$ for each of $m_e$ terms. For $bp\ge e$ the top is integral. If $j=0$ this makes the term zero. Otherwise set $z=\pi^{bp}/p\in C$. Subtract $\tau_j(z)$ as in Lemma 2. The remaining representative lies in $p^{-1}V_pW_{j-1}(C)$, and multiplication by $W_j(U)$ on such representatives factors through $W_{j-1}(U)$ by low projection. Consequently this term contributes at most $fp^{j-1}$. There are at most $e/(p-1)$ such terms by (9). Together with (11) this proves (2).

Sum (2) over finite places with the indicated weights. The error is absolutely bounded by $32\sum_p(\log p)/p^2$ since $\sum_{v\mid p}e_vf_v=d$. The main term in (3) is the actual first-layer quantity $\mathcal L(F)$ at $j_v=0$, $h_v=1$, by the Frobenius image on $\kappa[T]/T^{e_v}$. It also equals the normalized log cardinality of the image of Frobenius on the possibly nonreduced special fiber modulo the residue constants.

Only $p<d$ can contribute to the main term. Its contribution above each rational prime is at most $(\log p)/p$. We use the elementary estimate $\sum_{p\le x}(\log p)/p=\log x+O(1)$ for $x\ge2$. For clarity, $\vartheta(x)=\sum_{p\le x}\log p=O(x)$ follows by applying $\prod_{n<p\le2n}p\le\binom{2n}{n}\le 4^n$ at dyadic $n$. Counting valuations in $\lfloor x\rfloor!$ then gives the estimate by Stirling's formula, since the total higher-power contribution is $O(x)$ and rounding the first powers costs $O(\vartheta(x))$. This proves the $\log d+O(1)$ bound. Splitting at $Y=2+\delta_F$, the smaller primes contribute at most $\log Y+O(1)$. The tail is at most

$$
\frac1{dY}\sum_{v\mid p,\,p>Y} f_v(e_v-1)\log p
      \le \delta_F/Y,
$$

by the ordinary different inequality. This proves (3).

For sharpness take $a=\prod_{p\le d}p$ and $F=\mathbf Q(a^{1/d})$ for $d\ge2$. The equation is Eisenstein at every $p\le d$, so $F$ has degree $d$, and $e_v=d$, $f_v=1$ there. Its main term is

$$
\frac1d\sum_{p\le d}\left\lfloor\frac{d-1}{p}\right\rfloor\log p
           =\log d+O(1).
$$

The errors are bounded using $\vartheta(d)=O(d)$. Equation (2) gives the same growth uniformly for all levels. Also $\delta_F\le\log d+(1-1/d)\vartheta(d)$ by the discriminant of the displayed polynomial. This proves sharpness of the leading coefficient in both versions of (3).

## 6. The Euler functional, including ramification indices above $p$

We make two comparisons. One takes the function-level obstruction to the trait. The other computes the length of its module span and the cost of the missing terms in (1). These operations differ even in tame extensions.

Suppose first that $p\nmid e$. After a finite unramified extension choose $\pi^e=p$. Put $\bar C=C/pC$ and write $\kappa$ for the residue field, working after this extension. At $j=0,h=1$ the derivative (7) can be evaluated directly on the trait. Indeed $T\partial_T$ sends $(T^e-p)$ to itself modulo $p$. With the normalization $1/e$, the derivative on the trait is

$$
\partial=\frac{\pi}{e}\frac{d}{d\pi}\colon\bar C\to\bar C.
$$

Its kernel is $\bar C^p$, exactly $I_{1,0}/pC$. The additive map (7) thus has the same kernel as trait evaluation, so evaluation identifies its image with

$$
Q_{1,0}\simeq
 \bigoplus_{\substack{1\le n<e\\p\nmid n}}\kappa\pi^n
      \subset\pi\bar C .                                           \tag{12}
$$

The $\bar C$-module generated by (12) is $\pi\bar C$, including the case $e=1$ where both are zero. The colength in this module over $\mathbf F_p$ is $f\lfloor(e-1)/p\rfloor=L_{0,1}$. Thus the leading term of (3) at tame places measures the loss in replacing the additive Euler image by its module span. The equality $\pi^e=p$ forces the change between two such uniformizers to be an unramified root of unity. Both the functional and this equality of lengths descend. The calculation of the ordinary kernel holds for every $e$ in the chart $C/pC=\kappa[\pi]/\pi^e$ with $\pi\partial_\pi$ in place of $\partial$. In the wild case the scalar $1/e$ is unavailable.

Here is an exact incidence test for a point. At a smooth chart of a pair over an unramified base, take regular coordinates $z_1,\ldots,z_r$ and boundary parameters $t_1,\ldots,t_b$ with $dz_i,d\log t_i$ a frame for the logarithmic cotangent. Pull them back to a point on the trait away from the boundary generically. On these generators take $\partial z_i$ and

$$
\theta(d\log t_a)=\frac{n_a}{e}+\frac{\partial u_a}{\bar u_a},
         \qquad t_a=\pi^{n_a}u_a,\quad u_a\in C^\times.             \tag{13}
$$

This is exactly the Euler functional of OpenAI §10.1 at its good places. The formula is defined also for every tame $e$ above that section's degree cutoff. The ordinary and logarithmic product rules give functoriality under a change of frame. Under a further tame extension of relative index $l$, substitution $\pi=\zeta\rho^l$ with an unramified root of unity $\zeta$ gives the same functional by extension of scalars. At a crossing (13) defines one linear functional, including cancellation among the branch residues.

For $z\in C$ put

$$
b(z)=\max\{0\le m\le e:z\in I_{1,0}+\pi^m C\}
   =\max\{0\le m\le e:z\equiv w^p\bmod\pi^m\text{ for some } w\in C\}.
$$

For $t=\pi^n u\ne0$ define $b_{\log}(t)=0$ if $p\nmid n$ and $b_{\log}(t)=b(u)$ otherwise. Equivalently $b_{\log}(t)$ is the largest $1\le m\le e$ such that $t/w^p\in1+\pi^m C$ for some nonzero $w\in C$, or zero if none exists. The equivalence follows by matching valuations and cancelling the power of $\pi$. With empty minima taken as $e$, the image length over $C$ of (13) on the full cotangent lattice is

$$
e-\min\big(\min_i b(z_i),\min_a b_{\log}(t_a)\big).               \tag{14}
$$

Indeed $b(z)$ is the first degree not divisible by $p$ with nonzero coefficient in the expansion of $z$ modulo $p$, or $e$ if all are zero. By (12) this is the order of $\partial z$ with a zero assigned order $e$. In (13) a nonzero constant gives order zero, and otherwise division by the unit preserves the order of the numerator. The image is the ideal generated by the displayed values in $C/pC$, proving (14). This gives a test in terms of actual q-Witt Frobenius incidence at every thickness up to $e$. It detects, for example, the ordinary coordinate $\pi^p$ as invisible whenever $e>p$ is tame, even though its residue modulo $p$ is nonconstant.

At a wild place one instead has the unnormalized logarithmic differential in [IR47](49-logarithmic-lines.md). In a fixed uniformizer chart the target is $C/(\pi f'(\pi))$ on a marked trait for Eisenstein polynomial $f$, and ordinary differentials land in its submodule $\pi C/(\pi f'(\pi))$. Since $v_\pi(\pi f'(\pi))\ge e$, reduction to $C/pC$ always exists. Its restriction to functions gives $\pi\partial_\pi$, whose kernel modulo $p$ is again $I_{1,0}/pC$. The kernel of reduction on the full logarithmic target has length $v_\pi(f'(\pi))-e+1$. The ordinary submodule contains the same kernel and has reduced image $\pi\bar C$. This accounts explicitly for the extra wild length. The normalized tame formula should not be imposed after wild base change.

## 7. A degree comparison and the open height step

Put $d_v=v_{\pi_v}(\mathfrak D_{F_v/\mathbf Q_p})$, and let $R$ be the normalized reduced mark sum of [IR47](49-logarithmic-lines.md). Set

$$
\delta_F^{\rm w}=\frac1d\sum_{v\mid p,\,p\ {\rm prime}}
                        f_v(d_v-e_v+1)\log p,\qquad
 \mathcal Q(F)=\frac1d\sum_{v\mid p,\,p\ {\rm prime}}
       \frac{\operatorname{length}_{\mathbf Z_p}Q_{j_v+h_v,j_v}}{h_vp^{j_v}}\log p.
$$

Both sums are nonnegative. Put $h_{\min}=\min_v h_v$. Equations (1) and (3) give

$$
0\le (\delta_F+R)-(\mathcal Q(F)+\delta_F^{\rm w}+R)
 =\frac1d\sum_{v\mid p,\,p\ {\rm prime}}
      \frac{L_{j_v,h_v}}{h_v p^{j_v}}\log p
 \le \frac{\log\min\{d,2+\delta_F\}+O(1)}{h_{\min}}.                \tag{15}
$$

In particular the actual finite cofibers recover the tame part of the discriminant within an absolute additive constant already at $h_v\ge 1+\log d$, for arbitrary receiving cyclotomic levels. The bounds apply uniformly in all number fields. No term in (15) multiplies the reduced mark. The absolute-value norms at infinity of the IR47 plus and minus lines agree, so the change of budget in (15) introduces no archimedean metric change.

Taking (14) as the local contribution in the cotangent determinant estimate of OpenAI at its good places is an exact reformulation there, conditional on that external bound. The new uniform estimates (2)–(3) and (15) concern the absolute base and give no inequality for the height of the moving point by themselves. In particular (12) records the additive image of all functions on a uniformizer chart. For a smaller family of coordinate functions one must take the actual image in (14) before computing the ideal length. Formula (3) does not bound the gap for arbitrary subspaces of functions. The problem of obtaining an independent upper bound for the degree of the modified geometric line, with one common exceptional locus for all point fields, remains open at this step.
