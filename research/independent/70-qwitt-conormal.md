# IR68 — Logarithmic q-Witt conormals and unramified trace generation of the full different

**F0.7, F0.7a, BN-02.** We use the finite q-Witt operations of [HQ1](../../manuscript/47-higher-ramified-qwitt.md), [IR55](57-qwitt-euler.md), [IR56](58-qwitt-trace.md) and the marked traits of [IR47](49-logarithmic-lines.md). Everything below is local algebra except the final summation of losses. The results are proved on those inputs, pending review. There is no assumption of a height inequality.

The key operation is to take the ideal of a relation on the coefficient ring **at all stages with Verschiebung** before taking its conormal. This gives a normalized first derivative on actual q-Witt elements and a precise logarithmic specialization at a ramified leg. We measure how much of that differential module comes from exact and logarithmic derivatives with only unramified coefficients. The answer has an exact threshold, with a uniform error decreasing exponentially in the square of the maximum auxiliary degree when all smaller unramified degrees are used.

## 1. Statement

Let $C$ be the integer ring of a finite extension $L/\mathbf Q_p$, with uniformizer $\pi$, absolute ramification index $e$, residue degree $f$, residue field $\kappa$, maximal unramified integer ring $U$ and different exponent $d_C$. Use $\epsilon=0$ at an unmarked place and $1$ at a marked place. Write $O_r=\mathbf Z_p[q]/\Phi_{p^r}(q)$, $O_0=\mathbf Z_p$, $W_j(B)=q\text{-}W_{p^j}(B)$ and $R_j=\mathbf Z_p[q]/(q^{p^j}-1)$. Let

$$
\Omega^\epsilon_C=C/(\pi^\epsilon P'(\pi))\,\omega_\epsilon,
     \quad \omega_0=d\pi,\quad \omega_1=d\log\pi,
     \qquad \mathcal C^\epsilon_j
          =\bigoplus_{r=0}^j \Omega^\epsilon_C\otimes_{\mathbf Z_p}O_r ,
                                                                    \tag{1}
$$

where $P$ is the Eisenstein equation of $\pi$ over $U$. These are ordinary or logarithmic relative differentials over the unmarked unramified base, so $d\pi=\pi\,d\log\pi$ at a mark. Use the action of $W_j(C)$ on each component through its actual $r$-th ghost. Let $V_d$ mean extension by zero in the upper layers, without a scalar multiplier.

We construct (1) by conormals in §2. It carries a derivation $\partial_j$ from $W_j(C)$ and logarithmic derivatives $\lambda_j(x)$, for $x\in C^\times$ or, with a mark, $x\in L^\times$. They satisfy

$$
\begin{split}
 \partial_j(V^{j-s}\tau_s(y))_r
   &=\begin{cases} y^{p^{s-r}-1}dy,&r\le s,\\ 0,&r>s,\end{cases}\\
 \lambda_j(x)_r&=d\log x \qquad (0\le r\le j).
 \end{split}                                                       \tag{2}
$$

Use the convention $y^0=1$ also for $y=0$. The ordinary derivative takes values in $\Omega_C^0$ and at a mark is composed with the inclusion into $\Omega_C^1$. These formulas do not prescribe division by $p$ on a torsion group.

Let $T$ be a finite nonempty set of positive integers. For $t\in T$, take the unramified degree-$t$ extension $L_t/L$ with integer ring $C_t$, maximal unramified integer ring $U_t$ and residue field $\kappa_t$. Use the natural isomorphism $\Omega_{C_t}^\epsilon=C_t\otimes_C\Omega_C^\epsilon$ and its coefficientwise trace. Define $G_j^\epsilon(T)\subseteq\mathcal C_j^\epsilon$ by the additive span of

$$
\partial_j W_j(C),\qquad
 V_d^{j-r}\operatorname{Tr}_{L_t/L}
         \big(z\lambda_r(x)\big)\quad
 \left(\begin{array}{l}
 0\le r\le j,\ t\in T,\ z\in W_r(U_t),\\
 x\in C_t^\times\ (\epsilon=0),\quad
 x\in L_t^\times\ (\epsilon=1).
 \end{array}\right)                                               \tag{3}
$$

The trace on a torsion differential here means the trace on the free coefficient factor, followed by reduction. The unramified traces are integral, with no division by the extension degree. In particular $T=\{1\}$ requires no extension. These are intrinsic operations, independent of the uniformizer. We restrict coefficients to the unramified ring in (3). Allowing every element of $C_t$ as a multiplier at the top would change the question.

Put

$$
\mathcal D(T)=\{n\ge1:n\mid t\text{ for some }t\in T\},
 \qquad D=f\sum_{n\in\mathcal D(T)}\varphi(n),\qquad m=e-\epsilon.
$$

**Theorem 1.** With either mark and arbitrary wild ramification the image of (3) on the highest component modulo $p$ has codimension exactly

$$
f\varphi(p^j)\left\lfloor\frac{m}{p^{D+1}}\right\rfloor
                \quad\text{over }\mathbf F_p .                     \tag{4}
$$

Writing $A_b=\lceil(d_C+1-b)/e\rceil$ for $1\le b\le e$, the entire integral defect satisfies

$$
\begin{aligned}
 \frac{\varphi(p^j)}{p^j}\left\lfloor\frac{m}{p^{D+1}}\right\rfloor
  &\le \frac{\ell_{\mathbf Z_p}(\mathcal C_j^\epsilon/G_j^\epsilon(T))}
                  {fp^j} \\
  &\le \sum_{b=1}^{m}\min\{A_b,(v_p b-D)_+\}
   \le\sum_{a>D}\left\lfloor\frac m{p^a}\right\rfloor
   \le\frac{m}{p^D(p-1)} .
\end{aligned}                                                      \tag{5}
$$

In particular at *any* stage the image is full if and only if $p^{D+1}>m$. In this case it is full at *every* stage. The normalized defect in (5) is
$\lfloor m/p^{D+1}\rfloor+O(m/p^{D+2})$ with an absolute constant.

For perspective, if all auxiliary degrees through $M$ are allowed, $D=f\sum_{n\le M}\varphi(n)$. This equals $f(3M^2/\pi_{\mathrm{circ}}^2+O(M\log(2M)))$, with $\pi_{\mathrm{circ}}$ the circular constant. Thus the exact threshold for the maximum permitted degree is of order $1+\sqrt{\log_p(\max(1,m))/f}$. The summatory totient estimate follows by counting coprime pairs by Möbius inversion, using $\sum_{n\ge1}\mu(n)/n^2=1/\zeta(2)$ and bounding the floor errors by $O(M\sum_{n\le M}1/n)$.

**Theorem 2.** For $h\ge1$, the additive image of $\partial_j$ in $\mathcal C_j^\epsilon/p^h$ is abstractly

$$
\bigoplus_{b=1}^{e-1}
         \left(\mathbf Z_p/p^{(\min(h,A_b)-v_p b)_+}\right)^{fp^j}.
                                                                    \tag{6}
$$

For the full unmarked module its cokernel length divided by $fp^j$ is

$$
\sum_{b=1}^e\min\{A_b,v_p b\}
           \in\left[\left\lfloor\frac ep\right\rfloor,v_p(e!)\right].
                                                                    \tag{7}
$$

The full marked cokernel before adding logarithms has normalized length one larger. At $h=1$ the projection of the actual Frobenius cofiber $Q_{j+1,j}$ to the derivative image is onto and its kernel has length

$$
fp^j\left\lfloor\frac{e-1}p\right\rfloor-L_{j,1},
                                                                    \tag{8}
$$

in the notation of IR55 (1). In particular $L_{j,1}\le fp^j\lfloor(e-1)/p\rfloor$. By IR55 (2) the kernel length divided by $fp^j$ is at most $32e/p^2$.

## 2. A conormal from the Verschiebung ideals

Let $B$ be a $p$-torsion-free $\mathbf Z_p$-algebra and let $I\subset B$ be an ideal. Define

$$
J_j(I)=\big\langle q^a V^{j-r}\tau_r(y):
         0\le r\le j,\ a\ge0,\ y\in I\big\rangle_{\mathbf Z_p}
            \subset W_j(B).
$$

All $V$ and $F$ on functions are the q-Witt operations. For $a\le b$ the product rule is

$$
V^a\tau_{j-a}(y)\,V^b\tau_{j-b}(z)
         =p^a V^b\tau_{j-b}(y^{p^{b-a}}z).
$$

These elements with $y$ arbitrary and their $q$-multiples generate the functions by lifting the top successively. Hence $J_j(I)$ is an ideal, $J_j(I)J_j(K)\subseteq J_j(IK)$, and the system is stable under $F,V$. There are strict top sequences

$$
0\longrightarrow J_{j-1}(I)\xrightarrow V J_j(I)
                 \longrightarrow I\otimes O_j\longrightarrow0 .
                                                                    \tag{9}
$$

Indeed modulo the first term the Teichmüller lift is additive on $I$ by the ordinary Witt carry polynomials with zero constant terms, evaluated on the q-Witt ghosts. It is $\mathbf Z_p$-linear there since for $c\in\mathbf Z_p$, $\tau_j(c)-c\in V R_{j-1}$, and multiplication by $\tau_j(y)$ carries this into $V J_{j-1}(I)$. Finally $\Phi_{p^j}\tau_j(y)=V\tau_{j-1}(y^p)$. These facts give the inverse to the indicated top projection on the quotient. If $B/I$ is $p$-torsion-free, the kernel of $W_j(B)\to W_j(B/I)$ is $J_j(I)$ by induction in (9) and the corresponding sequences for all functions.

For $K\subseteq I$ another ideal there is a canonical isomorphism

$$
\frac{J_j(I)}{J_j(I^2)+J_j(K)}
           \simeq \bigoplus_{r=0}^j
                       \big(I/(I^2+K)\big)\otimes O_r.             \tag{10}
$$

First take $K=0$. From right to left send $y$ at layer $r$ to $V^{j-r}\tau_r(y)$. Carries of positive index are homogeneous of degree at least $p$ in elements of $I$, and hence vanish modulo $J_j(I^2)$. The same product rule with $\tau_r(c)-c$ gives $\mathbf Z_p$-linearity. The relation with $\Phi_{p^r}$ holds since $y^p\in I^2$ for $r>0$. Thus the maps are defined, and induction using (9) for $I^2$ and $I$ proves the direct sum assertion. The image of $J_j(K)$ is the direct sum of the images of $K$ under these same identifications. This proves (10).

The action of $W_j(B)$ on component $r$ is through its $r$-th ghost reduced modulo $I$. Indeed multiplication in the $r$-th representative first restricts a multiplier by $F^{j-r}$, then the part in $V W_{r-1}(B)$ contributes powers of $y$ of exponent at least $p$, which vanish. The top part acts as claimed. Also $V$ on (10) is $V_d$ and $F$ is $p$ times the lower projection. On the top representative $F$ gives the Teichmüller element of $y^p$, which disappears. On lower representatives use $FV=p$.

For an ordinary algebra $A$ flat over $U$, take $B=A\otimes_U A$ and $I$ the diagonal ideal. In (10) with $K=0$ the coefficient is $\Omega^1_{A/U}$. The two embeddings of $A$ into $B$ differ on q-Witt functions by an element of $J_j(I)$. Take this difference, second minus first, in (10). It is a derivation since the two embeddings agree modulo $J_j(I)$ and the product of two differences is zero in (10). Its formula is (2). In detail,

$$
\tau_s(b)-\tau_s(a)=\sum_{l=0}^s V^l\tau_{s-l}(w_l(a,b)),
 \qquad
 w_l(a,b)\equiv a^{p^l-1}(b-a)\pmod{(b-a)^2}.
$$

The $w_l$ are integral Witt subtraction polynomials and the displayed congruence follows by taking the terms of degree one in $b-a$ in the ghost recursion. All lower polynomials in that recursion are raised to powers at least $p$. This verifies the formula universally over the integers before imposing any torsion relation.

For $A=C$ the ordinary presentation in (10) is equivalently

$$
B=C[Y],\qquad I=(Y-\pi),\qquad K=(P(Y)).
$$

For the logarithmic diagonal use instead

$$
B=C[Z,Z^{-1}],\qquad I=(Z-1),\qquad K=(P(\pi Z)).
$$

The linear terms are respectively $P'(\pi)(Y-\pi)$ and $\pi P'(\pi)(Z-1)$, yielding (1). It is essential to retain the latter equation before saturation by $p$. In fact $P(\pi Z)$ has the common scalar factor $\pi^e$, and removing it would lose exactly $e$ in the coefficient length. Formula (10) takes place in the $p$-torsion-free ambient polynomial ring. It makes no torsion-free assertion about its logarithmic quotient by $K$.

In the logarithmic presentation the ordinary differential maps to $\pi$ times its coefficient in the logarithmic generator. For $x=\pi^n u$ write $u=U_0(\pi)$, $U_0\in U[Y]$, $u\in C^\times$. The class of

$$
\tau_j\big(Z^n U_0(\pi Z)/u\big)-1
$$

in (10) has at every layer the first-order coefficient $n+\pi U_0'(\pi)/u$, by the same subtraction formula at $a=1$. This gives exactly $\lambda_j(x)$ in (2). For an unmarked unit use $U_0(Y)/u$ on the ordinary diagonal. These formulas show independence of the polynomial lifts. Independence of the frame follows from the ordinary differential and $d\log(v\pi)=d\log\pi+dv/v$ for any unit $v$. In particular $\partial_j(\tau_j(x))=\tau_j(x)\lambda_j(x)$ for integral nonzero $x$ for which the logarithm is defined.

Writing $P_d$ for lower projection on the split modules, one has

$$
\partial_{j-1}F=pP_d\partial_j,
       \qquad \partial_j V=V_d\partial_{j-1}.                     \tag{11}
$$

The action on (10) is $pP_d$ even at ramified places. The lower projection $P_d$ itself is defined by the splitting, without dividing a torsion class by $p$. These are different operations.

In (10), $J_j(I^2)$ is precisely the smallest system of ideals containing $J_j(I)^2$ at every stage and stable under $V$. Indeed the top of the square generates $I^2\otimes O_j$, and induction using (9) supplies the kernel. A proof with the same top argument works for products of different ideals. The distinction from the ordinary conormal with denominator $J_j(I)^2$ is quantified in the [companion calculation](70a-qwitt-graphs.md).

## 3. Exact additive derivatives and the Frobenius cofiber

Choose a $\mathbf Z_p$-basis $u_1,\ldots,u_f$ of $U$ lifting an $\mathbf F_p$-basis of $\kappa$. A $\mathbf Z_p$-basis of $W_j(C)$ consists of

$$
q^a V^{j-s}\tau_s(u_i\pi^b),
 \qquad 0\le a<\varphi(p^s),\quad 0\le s\le j,\quad
         1\le i\le f,\quad 0\le b<e .
$$

This follows by top lifting in (9). The derivative for $b=0$ vanishes. For $b>0$ its component at $s$ is

$$
q^a b u_i\pi^{b-1+\epsilon}\omega_\epsilon .
$$

Its lower components have the factor $b\pi^{b p^{s-r}-1+\epsilon}$ and are therefore killed by every power of $p$ that kills the component at $s$. In the target modulo $p^h$ the valuation cutoff is $\min(d_C+\epsilon,eh)$. Thus the order exponent at $s$ is $(\min(h,A_b)-v_p b)_+$ for both marks. The exponents of $\pi$ for distinct $b$ are distinct modulo $e$. For fixed $b$, independence to the indicated order follows by the basis of $U$ and the free polynomial basis of $O_s$. Equivalently, test separately in each $q$-coordinate and take the nonzero term of least uniformizer valuation. Consequently cancellation of the $s$-th projections of these generators kills their entire lower contributions. Descending in $s$ proves (6).

In the ordinary presentation the exponents $b-1+ke<d_C$ with $1\le b\le e$ and $k\ge0$ count exactly $A_b$ slots for each $b$. Thus $\sum_{b=1}^e A_b=d_C$. The different inequality

$$
e-1\le d_C\le e-1+e v_p(e)
$$

gives $A_e=\lfloor d_C/e\rfloor\le v_p(e)$. The upper bound follows directly from the leading derivative term of $P$ since the valuations of its nonzero differentiated terms at $\pi$ are distinct modulo $e$. If $p\mid e$ then $d_C\ge e$, since every term has that valuation or greater. For $b<e$ one has $A_b\ge1$. Thus the absent $b=e$ derivative in (6) corresponds to the full $A_e$-slot loss, and every positive multiple of $p$ through $e$ costs at least one. This proves (7) and the marked assertion by taking large $h$ in (6).

By (11) the $h$-fold Frobenius image maps to zero under the derivative modulo $p^h$, so this derivative factors through the actual additive cofiber. At $h=1$ the rank of the image from (6) is $fp^j(e-1-\lfloor(e-1)/p\rfloor)$. Subtraction from IR55 (1) gives (8). This does not identify the full cofiber with derivatives on the trait at arbitrary gaps. The difference between the additive relation lattice of IR55 (7) and the module of relations in (10) is material.

## 4. The number of independent trace sequences

We first prove a finite-field fact. For $t\in T$, all sequences indexed by $s\ge1$ of the form

$$
\big(\operatorname{Tr}_{\kappa_t/\kappa}
                   (w a^{p^s})\big)_{s\ge1},\qquad a,w\in\kappa_t,
                                                                    \tag{12}
$$

span over $\kappa$ exactly the space of sequences of period dividing $ft$. They have this period. Any relation on their first $ft$ entries yields, by nondegeneracy of the finite-field trace, a linearized polynomial
$\sum_{s=1}^{ft}c_s a^{p^s}=0$ on $\kappa_t$. Replacing $a^{p^{ft}}$ by $a$ gives degree strictly less than $|\kappa_t|$ and distinct exponents. All $c_s$ vanish, proving the assertion.

Take the sum of these spaces over $t\in T$. Its dimension is

$$
\deg\operatorname{lcm}_{t\in T}(X^{ft}-1)=D.                 \tag{13}
$$

More precisely restriction to the first $l$ terms has rank $\min(l,D)$. For the proof let $S$ be left shift on all sequences. For monic polynomials $A,B$ the kernel of $A(S)$ has dimension $\deg A$ by recursion, and two kernels intersect in the kernel of the gcd by Bézout. Their sum lies in the kernel of the lcm, and comparing dimensions gives equality. Iteration and the same recursion give the claim about prefixes.

To check the degree even in characteristic $p$, first take $f=1$. The product of $\Phi_n(X)$ over $n\in\mathcal D(T)$ reduces to the lcm. Indeed for $p\nmid v$ a primitive $v$-th root has multiplicity $\varphi(p^b)$ in the reduction of $\Phi_{vp^b}$, by factoring $X^{vp^b}-1=(X^v-1)^{p^b}$ in characteristic $p$ and using induction on the divisors. The included indices $vp^b$ form an initial segment, whose multiplicities add to the largest $p^b$ represented. This is precisely its multiplicity in the lcm. Substitution $X\mapsto X^f$ preserves gcd and lcm of monic polynomials by Bézout and multiplies degrees by $f$. This proves (13).

Use the Teichmüller lift of $a$ to $U_t$ and any lift of $w$ there. The corresponding sequences with $\operatorname{Tr}_{U_t/U}$ lift (12). The first $D$ positions of their $U$-linear combinations realize every vector of $U^D$, since a minor invertible modulo $p$ is a unit. In particular we may prescribe the first $s$ positions integrally for any $s\le D$.

## 5. Upper bound on the integral loss

We work first on the top of a stage, where the coefficients of $W_j(U_t)$ project onto $U_t\otimes O_j$. The available ordinary derivatives and logarithms at the top are thus the coefficient-level ones tensored with $O_j$. The ordinary derivatives form a $U$-module since $du=0$ for $u\in U$. For a mark the constant slot in $d\log\pi$ is fully available. Indeed $\operatorname{Tr}_{U_t/U}$ is onto by unramifiedness and reduction to the finite fields. Even if $p\mid t$, coefficients of trace one exist.

For $1\le b\le m$ we exhibit a combination whose leading term at $\pi$ is a unit times

$$
p^{(v_p b-D)_+}\pi^{b-1+\epsilon}\omega_\epsilon,
                                                                    \tag{14}
$$

with all remaining terms of strictly higher valuation. An assertion about a leading term is only needed when it lies below the cutoff $d_C+\epsilon$. For $p\nmid b$ take $d(\pi^b)$. Otherwise write

$$
s=\min(v_p b,D),\qquad k=b/p^s .
$$

In a formal variable $Y$ the allowed unit logarithms include the expansions

$$
d\log(1-aY^{ku})=-ku\sum_{l\ge1}a^l Y^{kul-1}dY
             \qquad (p\nmid u).
                                                                    \tag{15}
$$

Here $a$ is a Teichmüller element in one of the $U_t$. These series give the actual differentials at $Y=\pi$ by the geometric series for the reciprocal of a unit. Only finitely many terms survive under the fixed cutoff. We can reason with the ordinary powers first and compose $d\pi\mapsto\pi\,d\log\pi$ in the marked case.

Take $u=1$ and unramified weighted traces of (15). By §4 we can make the coefficients on $Y^{kp^a-1}dY$, divided by $-k$, zero at $1\le a<s$ and one at $a=s$. Correct the coefficient at $Y^{k-1}dY$ by a multiple of $d(Y^k)$. To kill the other terms $Y^{kn-1}dY$ with $n<p^s$, proceed in increasing order of the prime-to-$p$ part $u>1$ of $n$. For each $u$ the positive positions $a$ with $up^a<p^s$ form an initial segment of length $<s$. The already present coefficients are all multiples of $k$ in $U$. Since $u$ is a unit at $p$, (15) with this $u$ and the prefix assertion of §4 allow their exact cancellation. Correct also the $a=0$ position by $d(Y^{ku})$. None of these corrections changes an earlier prime-to-$p$ part, or the prescribed term at $n=p^s$, since every exponent index they introduce has prime-to-$p$ part a multiple of $u$. All coefficients remaining above the prescribed index are still multiples of $k$. The resulting leading coefficient is $-k$ at index $b$. Its $p$-valuation is $(v_p b-D)_+$, proving (14).

In the ordinary case the slots are those counted by $A_b$ for $b=1,\ldots,e$. With a mark the nonconstant slots are the exponents $b+le<d_C+1$ for $1\le b<e$, again counted by $A_b$, and multiples of $e$ are supplied by the constant slot. In each class $b$ modulo $e$, multiplying (14) by powers of $p$ and by a basis of $U$ realizes all successive residue classes starting at the indicated power of $p$. This is an assertion on the valuation filtration, so higher-valuation terms do not interfere. Hence the coefficient-level defect divided by $f$ is at most the sum in (5).

For the whole split module use the increasing filtration by support in layers $0,\ldots,r$. The $r$-th projection of the part of (3) supported in these layers contains the corresponding coefficient-level span tensored with $O_r$, by using $V_d^{j-r}$ and (11). The lengths of the successive quotient losses add, and $\sum_{r=0}^j\varphi(p^r)=p^j$. This gives the first upper bound of (5). The other two follow by summing $\sum_{b\le m}(v_p b-D)_+$ first by the powers of $p$.

## 6. The top obstruction and sharpness

Reduce the highest component modulo $p$. First omit its tensor factor $O_j/p$. In ordinary notation the coefficient of index $b>0$ means that of $\pi^{b-1}d\pi$, and in marked notation it means that of $\pi^b d\log\pi$. The positive indices present are

$$
1\le b\le m_0,\qquad
  m_0=\begin{cases}\min(d_C,e),&\epsilon=0,\\e-1,&\epsilon=1.\end{cases}
$$

The only possible difference from $m$ is the omission of $b=e$ when unmarked and $p\nmid e$. It affects no positive multiple of $p$. This identification follows from $C/pC=\kappa[\pi]/(\pi^e)$ and the different cutoffs. The ordinary derivatives span exactly the indices prime to $p$. The marked constant is available as in §5.

For a unit over $C_t$, lift its expansion modulo $p$ to a formal unit in $\kappa_t[[Y]]$. Its logarithmic coefficients $c_b$ satisfy

$$
c_{pb}=c_b^p.                              \tag{16}
$$

Indeed, apart from a constant, write it as $\prod_{n\ge1}(1-a_nY^n)$ by matching successive coefficients. Its logarithmic derivative has
$c_b=-\sum_{n\mid b} n a_n^{b/n}$, giving (16) in characteristic $p$. The coefficients used after evaluation at $\pi$ are independent of the lift. The only possible index at the truncation boundary is $b=e$, and when present it has $p\mid e$, so differentiating a change by $Y^e$ has no contribution there.

For each $u\ge1$ prime to $p$ consider the chain $up,up^2,\ldots,up^{l_u}\le m_0$. By (16) the weighted traces on this chain belong to the space of prefixes in (12), of dimension at most $\min(l_u,D)$ over $\kappa$. Therefore the missing dimension is at least

$$
\sum_{p\nmid u}(l_u-D)_+
                    =\left\lfloor\frac{m}{p^{D+1}}\right\rfloor ,
$$

counting empty chains as zero. Conversely (14) supplies independent leading terms on all indices with $v_p b\le D$, including the indices prime to $p$. In the present reduction the terms of higher formal index in that construction have higher valuation. This proves equality. Putting back $O_j/p$ multiplies the $\mathbf F_p$-dimension by $\varphi(p^j)$, since the top coefficients in (3) are unrestricted in this tensor factor. This proves (4), the lower bound in (5), and the asserted threshold. The final asymptotic in Theorem 1 follows from $\varphi(p^j)/p^j\ge1-1/p$ and bounding the upper tail from $D+2$ on. $\square$

## 7. A moving direction and the uniform global estimate

On a compatible smooth model at a point of the trait let $E$ be the original logarithmic cotangent lattice. Use the actual differential evaluation $\theta:E\to\Omega_C^\epsilon$ of IR47 and an arbitrary submodule $W\subseteq E$. For instance take the saturated lattice in a plane. Let $A(W)\subset I$ be the inverse image of $\theta(W)$ under $I\to I/(I^2+K)$ in the appropriate ambient chart of §2. This is an ideal because $B/I=C$ and $\theta(W)$ is a $C$-submodule. In the marked chart, if a vector of $W$ has expression $\sum_i c_i\,dz_i+\sum_a b_a\,d\log t_a$, one lift to this ideal is

$$
\sum_i c_i\big(Z_i(\pi Z)-Z_i(\pi)\big)
       +\sum_a b_a\left(Z^{n_a}\frac{U_a(\pi Z)}{U_a(\pi)}-1\right),
                                                                    \tag{17}
$$

where $z_i(P)=Z_i(\pi)$ and $t_a(P)=\pi^{n_a}U_a(\pi)$, with $U_a(\pi)$ a unit. The ordinary chart uses the analogous differences and unit ratios. The classes in (17) are taken **after summing**. This retains cancellations, including combinations of different boundary branches. Applying independent Teichmüller powers to coordinates before summing need not have this property on the lower ghosts.

By (10) the image of $J_j(A(W))$ in $\mathcal C_j^\epsilon$ is exactly

$$
H_j(W)=\bigoplus_{r=0}^j \theta(W)\otimes O_r.
$$

This constructs it inside the actual q-Witt quotient. In particular with $i(W)=\ell_C\theta(W)$ one has

$$
0\le i(W)-\frac{\ell_{\mathbf Z_p}(H_j(W)\cap G_j^\epsilon(T))}{fp^j}
              \le\frac e{p^D(p-1)}.                                \tag{18}
$$

Indeed the class of $H_j(W)$ modulo this intersection injects into the defect of (5). The construction is independent of the chart under the canonical identification with the differential module of the trait. At a crossing it can be computed after an unramified extension splitting the branches, since the *full* image $\theta(W)$ extends by base change. The group (3) and its intersection in (18) are computed over the stated trait with its stated $T$. Unramified base change may change the answer for (3).

Let $F$ be any number field of degree $d$, take arbitrary levels $j_v$ and finitely supported marks $\epsilon_v$ at the finite places, and allow unramified degrees through $M\ge1$ at every place. Put $D_0=\sum_{n\le M}\varphi(n)$, so locally $D=f_vD_0$. Multiplying (18) by $f_v\log p/d$ and summing gives a total loss at most

$$
\sum_p\frac{\log p}{p^{D_0}(p-1)}=O(2^{-D_0}).               \tag{19}
$$

Use $\sum_{v\mid p}f_v e_v=d$ and $p^{-D_0}\le 2^{1-D_0}/p$. The same estimate applies to (5) for the full target, for which the corresponding total normalized length is

$$
\delta_F+\frac1d\sum_v\epsilon_v\log Nv ,
        \qquad \delta_F=\frac{\log|\operatorname{disc} F|}{d}.
$$

Thus the full logarithmic different, and also the smaller charge seen by an actual plane, are recovered up to a uniform absolute additive error already without auxiliary extension. The error can be made arbitrarily small with a single bounded list of unramified degrees independent of the field and the plane. The plane assertion concerns the intersection in (18). It does not assert that every class there is a logarithmic derivative of a function defined on the geometric variety. Nor does it require the whole different when the plane detects less.

For comparison, taking only exact derivatives in the unmarked case, (7) gives the global normalized loss

$$
\frac1d\sum_v f_v\left\lfloor\frac{e_v}p\right\rfloor\log p
           +O(1)\le\log\min(d,2+\delta_F)+O(1).
$$

Indeed $v_p(e!)-\lfloor e/p\rfloor\le e/(p(p-1))$, the sum up to $\min(d,2+\delta_F)$ uses the Mertens estimate for $\sum(\log p)/p$, and the remaining nonzero terms have $e_v\ge p$ and $e_v\le2d_{C_v}$. The normalized loss in (8) summed over $v$ is $O(1)$ without any cutoff.

Finally, (1) is a split conormal. It is not being identified with the unsplit trace tower $S_j$ of IR56. In a uniformizer frame divide the coefficient of $\omega_\epsilon$ by $\pi^\epsilon P'(\pi)$ to identify the coefficient module with $S_0$. On each summand $r>0$, IR56 (11) gives the actual map

$$
S_0\otimes O_r \longrightarrow
                   \ker(F:S_r\to S_{r-1})
$$

by multiplication by $q^{p^{r-1}}-1$. Together with the identity at $r=0$ these compare (1) with the associated graded of the trace tower, with total kernel and cokernel lengths each $\sum_{r=1}^j\ell_{r,r-1}$ in that notation. Those extra errors are bounded by $f(e-1)(p^j-1)/(p-1)$ each, by IR56 (12). They are separate from (19). These local results provide neither a splitting of the trace tower nor an upper bound for the modified moving determinant at the infinite places. The scalar hypothesis of IR58 remains a separate input.

## 8. Exact checks

Run `python3 -B computations/CP-IR68/check_conormal.py` at the repository root. [The verifier](../../computations/CP-IR68/check_conormal.py) uses the code of [IR55](../../computations/CP-IR55/check_qwitt.py), [IR65](../../computations/CP-IR65/check_planes.py) and [IR62](../../computations/CP-IR62/check_slopes.py). The implementation uses Python 3.12.14 and no external packages.

The first check builds matrices on the remaining indices $p\mid b$ modulo $p$ for $p\in\{2,3,5,7\}$, $1\le f\le3$, eight cutoffs through 257 and the lists $\{1\},\{2\},\{3\},\{2,3\},\{2,4\},\{3,4\},\{4,6\}$. For a fixed $k$ use the Fourier sums on $a\in\mu_{p^{ft}-1}$ of $a^{-v}d\log(1-a\pi^k)$. After division by the group order these pick precisely the indices $kn$ with $n\equiv v\bmod p^{ft}-1$. These sums are weighted traces. On an orbit shorter than $t$ one can first multiply by a coefficient of relative trace one to the orbit field. Conversely every weighted trace for this $k$ is a linear combination of these sums since the coefficients $\operatorname{Tr}(w a^n)$ are constant on the indicated residue classes. All 672 rank comparisons passed, including 97 with nonzero obstruction.

For integral calculations take $\pi^e=p(1+u\pi)$, $1\le e\le18$, $u=0,1$ with $u=0$ at $e=1$, the same four primes, $0\le j\le2$, $ep^j\le80$ and both marks. The code computes (2) on the $V$-lifted basis, with coordinates reduced by the Eisenstein and cyclotomic polynomials. It compares all image lengths modulo powers of $p$ through the exponent of the target and checks (8) against direct Frobenius matrices for the smaller examples. All 636 derivative calculations passed.

The integral logarithmic tests take $p\le3$, $j=0$ or $ep^j\le30$, and $u=0$ or $p\mid e$. For $T=\{1\},\{2\},\{3\},\{2,3\}$ use all $1\le k\le d_C$ in the Fourier sums. At a stage $s$ the lift of $a^{-v}$ by $\tau_s$ selects the residue class $v p^{s-r}$ at layer $r\le s$. Relative trace-one factors, when needed, can be lifted with the same coefficient Frobenius twists at successive layers by the unramified comparison of QL1. Conversely at residue degree one, using a coefficient $w$ with these twists, the coefficient $\operatorname{Tr}(\varphi^{s-r}(w)a^n)$ is $\operatorname{Tr}(w a^v)$ when $n\equiv vp^{s-r}$, by trace invariance under coefficient Frobenius $\varphi$. Such coefficients and their $q$-multiples span $W_s(U_t)$. This justifies using the integral Fourier rows on all layers at once. All unit logarithms are included since a unit is a constant Teichmüller element times a convergent product of $1-a_k\pi^k$ with Teichmüller $a_k$, by successive approximation. Terms after $d_C$ have zero differential. Equivalently a final factor $1+\pi^{d_C+1}y$ has zero differential by the product rule.

All 800 integral trace-log comparisons passed. In seven cases the length was strictly between the two displayed bounds in (5) before division by $fp^j$. For $p=2$, $\pi^8=2$, $j=1$, no mark and $T=\{1\}$, these lengths were $2,5,6$ in increasing order. For $\pi^{16}=2$, $j=0$, no mark, the defects for $T=\{1\},\{2\},\{3\},\{2,3\}$ were respectively $7,2,1,0$. The exact threshold and global inequalities rest on the proof above.

[Graph intersections](70a-qwitt-graphs.md) · [Primitive boundary and tensor products](70b-qwitt-boundary.md)

[Checkpoint and tests](../../checkpoints/CP-IR68-qwitt-conormal.md)
