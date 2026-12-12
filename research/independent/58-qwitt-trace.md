# IR56 — The q-Witt trace dual retains ramification and the full logarithmic different

**F0.7, F0.7a, BN-02.** We use the finite q-Witt operations of [HQ1](../../manuscript/47-higher-ramified-qwitt.md), [QL1–5](../../manuscript/54-qwitt-refinement-and-limit.md), [CF1–3](../../manuscript/56-frobenius-cofiber-realization.md) and [IR55](57-qwitt-euler.md), abbreviated QE. The calculations below concern actual integral orders and dual lattices in their rational ghost spaces. They are proved on the indicated inputs, pending independent review. There is no assumption of an arithmetic height bound.

## 1. Statement

Let $C$ be the integer ring of a finite extension $L/\mathbf Q_p$, with ramification index $e$, residue degree $f$, unramified integer ring $U$ and different exponent $d_C=v_L(\mathfrak D_{L/\mathbf Q_p})$. Write $M_j=W_j(C)=q\text{-}W_{p^j}(C)$ and $R_j=\mathbf Z_p[q]/(q^{p^j}-1)$. The number of cyclotomic sheets counted with their degrees is $p^j$. Use $\epsilon=0$ at an unmarked place and $\epsilon=1$ at a marked place. With $\mathfrak m$ the maximal ideal of $C$, set

$$
J_j(\epsilon)=
 \left\langle q^a V_p^{j-r}\tau_r(y):
       0\le r\le j,\ a\ge0,\ y\in\mathfrak m^\epsilon
       \right\rangle_{\mathbf Z_p}\subset M_j .
$$

Write $\operatorname{Tr}_j$ for the coefficientwise field trace on the rational ghost algebra $L\otimes_{\mathbf Q_p}R_j[1/p]$ and set

$$
D_j(\epsilon)=
 \{z:\operatorname{Tr}_j(zJ_j(\epsilon))\subset R_j\},
 \qquad S_j(\epsilon)=D_j(\epsilon)/M_j .
$$

**Theorem 1.** With either mark, at every $j$ the quotient is defined and finite, of length

$$
\operatorname{length}_{\mathbf Z_p}S_j(\epsilon)=fp^j(d_C+\epsilon).
                                                                    \tag{1}
$$

The rational ghost Frobenius $F$ restricts to a **surjection** $D_{j+1}(\epsilon)\to D_j(\epsilon)$ and similarly on $S_j(\epsilon)$. The inverse limit $D_\infty(\epsilon)$ therefore maps onto every trace dual. The limit of the original orders is $W_\infty(U)$ by QL5. There are natural exact sequences

$$
0\longrightarrow W_\infty(U)\longrightarrow D_\infty(\epsilon)
             \longrightarrow S_\infty(\epsilon)\longrightarrow0,
                                                                    \tag{2}
$$

$$
0\to\frac{\ker(F^h:D_{j+h}\to D_j)}
              {\ker(F^h:M_{j+h}\to M_j)}
 \to\ker(F^h:S_{j+h}\to S_j)
 \xrightarrow{\partial} Q_{j+h,j}\to0,                              \tag{3}
$$

where $Q_{j+h,j}=M_j/F^hM_{j+h}$ is the actual Frobenius cofiber in degree zero. The same mark is used throughout. The kernels in (3) carry their actual projection transitions, and

$$
\ker(S_\infty(\epsilon)\to S_j(\epsilon))
                        \twoheadrightarrow M_j/W_j(U).              \tag{4}
$$

At $j=0,h=1$ the final quotient in (3) is precisely the additive Euler image in QE §6. The equations give a map from the full logarithmic trace comparison to the filtered cofiber at every level.

The size of this alternative inverse limit as an integral module is important. Let $\Lambda=\mathbf Z_p[[q-1]]$, acting by its projections to $R_j$. The minimum number of generators of $D_j(\epsilon)$ over $R_j$ equals

$$
\begin{cases}
 f\big(e+j(e-\lceil e/p\rceil)\big),&\epsilon=0,\\
 f\big(e+j(e-\lfloor e/p\rfloor)\big),&\epsilon=1 .
 \end{cases}                                                       \tag{5}
$$

Consequently $D_\infty(\epsilon)$ is not even topologically finitely generated over $\Lambda$ at any marked or ramified place. When $C$ is unramified and unmarked, the trace dual agrees with $M_j$ at every level. The finite projective category of [C1](../../manuscript/01-cyclotomic.md) cannot accommodate the whole tower as finite projective coefficients.

Theorem 2 gives the additional structure of the kernel of projection on the finite quotients. A trace-dual calculation on the omitted cyclotomic interval maps to this kernel with precisely the two periodic Tor errors of QL3. Both errors together have a uniform global bound tending to zero with the width of the interval, after the normalization of §6. At width one the same map compares the actual arithmetic differential evaluation with the trace-dual tower.

## 2. A strict filtration of the marked ideal

The top exact sequence, ghost formulas and notation for $F,V=V_p,\tau_r$ are as in QE §2. For $r\ge1$ put $O_r=\mathbf Z_p[q]/\Phi_{p^r}(q)$, and $O_0=\mathbf Z_p$. The assertion $J_j(0)=M_j$ follows by induction from top surjectivity. Each $J_j(\epsilon)$ is an ideal. Indeed products of two generators, omitting powers of $q$ and using $a\le b$, are

$$
V^a\tau_{j-a}(y)\, V^b\tau_{j-b}(z)
           =p^a V^b\tau_{j-b}(y^{p^{b-a}}z).
$$

If either element lies in $\mathfrak m^\epsilon$, so does the new argument. This identity and the movement of $q$ through $V$ follow on ghosts.

For every $j>0$ there is an exact sequence of free $\mathbf Z_p$-modules

$$
0\longrightarrow J_{j-1}(\epsilon)\xrightarrow{V}J_j(\epsilon)
       \longrightarrow\mathfrak m^\epsilon\otimes O_j\to0.          \tag{6}
$$

Here and below an unmarked tensor product with $O_j$ is over $\mathbf Z_p$. To prove the kernel assertion, work modulo $V J_{j-1}(\epsilon)$. The map $y\mapsto\tau_j(y)$ is additive there on $\mathfrak m^\epsilon$. In fact the ordinary integral Witt addition polynomials give

$$
\tau_j(y)+\tau_j(z)-\tau_j(y+z)
       =\sum_{a=1}^j V^a\tau_{j-a}(w_a(y,z)),
$$

by the ghost identities. The $w_a$ have no constant term, so belong to $\mathfrak m^\epsilon$. This uses only ordinary Witt carries as in [WD1](../../manuscript/29-higher-layers-and-defects.md), evaluated on q-Witt ghosts. Additivity here implies $\mathbf Z_p$-linearity by continuity, since the finite-rank submodules are closed and the ghost powers are continuous. Moreover

$$
\Phi_{p^j}(q)\tau_j(y)=V\tau_{j-1}(y^p)
$$

by the cyclotomic values on the lower and top layers. This gives a surjection from $\mathfrak m^\epsilon\otimes O_j$ to the quotient by $V J_{j-1}(\epsilon)$, inverse to the top projection there. This proves (6).

In particular $V$ has saturated image between the marked ideals. Comparing (6) with the unmarked sequence gives

$$
\operatorname{length}_{\mathbf Z_p}(M_j/J_j(\epsilon))
             =\epsilon f\sum_{r=0}^j\varphi(p^r)=\epsilon fp^j.      \tag{7}
$$

We will also use an intersection property. If $L'/L$ is any finite extension with integer ring $C'$, then

$$
J_j(C',\epsilon)\cap
        \big(L\otimes R_j[1/p]\big)=J_j(C,\epsilon),
                                                                    \tag{8}
$$

where the rational tensor products are over $\mathbf Q_p$. In the top quotient this follows from $\mathfrak m_{C'}^\epsilon\cap L=\mathfrak m_C^\epsilon$ and a free polynomial basis. Lift the top in the smaller marked ideal, subtract and apply induction in (6). The reverse inclusion is functorial.

## 3. The trace pairing and the full different

The coefficientwise field trace is integral on $M_j$. Indeed, go up to a Galois closure and sum the images under all embeddings over the receiving field. This sum lies in the larger order by functoriality and in the receiving rational ghost algebra by the ordinary field trace. Equation (8) places it in the receiving order. The same proof works on marked ideals and for a general finite relative extension with the same mark. Thus $M_j\subseteq D_j(\epsilon)$.

Let $t_j:R_j\to\mathbf Z_p$ take the coefficient of $q^0$ in the basis $1,q,\ldots,q^{p^j-1}$. The perfect integral pairing $t_j(ab)$ has the two dual bases $q^i,q^{-i}$. As $J_j$ is an $R_j$-module, the condition defining $D_j$ is equivalent to integrality for the scalar pairing

$$
\langle z,y\rangle_j=t_j\operatorname{Tr}_j(zy).
                                                                    \tag{9}
$$

In fact testing also on all $q^i y$ reads every coefficient of the trace. The rational pairing is nondegenerate. It identifies $D_j$ with the full $\mathbf Z_p$-dual of $J_j$ and is independent of a generator of the different.

For the determinant compare $M_j$ with $P_j=C\otimes R_j$ in the same rational ghost product. They have the same covolume because both have index length $ef\sum_{r=0}^{j-1}p^r$ in $\prod_{i=0}^j C\otimes O_i$, by HQ1 and the elementary cyclotomic CRT index [C3c](../../manuscript/01-cyclotomic.md). The lattices need not be equal. Their Gram determinants for (9) have the same valuation since a basis change contributes the square of its determinant. In the product basis of $P_j$, (9) is the field trace pairing tensored with a permutation pairing of size $p^j$. Its determinant therefore has valuation $fp^j d_C$ by the discriminant–different formula. It follows that

$$
\operatorname{length}_{\mathbf Z_p}(D_j(0)/M_j)=fp^j d_C .
$$

The dual inclusion $D_j(0)\subset D_j(\epsilon)$ has index length (7), giving (1).

At a finite extension with the same mark, inclusion carries the smaller dual into the larger one. Test the included element against the larger ideal and transfer that ideal by the relative trace just proved. Conversely relative trace carries the larger dual into the smaller by testing on the included smaller ideal. These maps preserve the integral order sublattices, commute with Frobenius and compose in towers by their ghost descriptions. Trace after inclusion is the field degree. No integral division by the degree is used.

## 4. Surjectivity on the trace dual and the cofiber

On $R_{j+1}[1/p]$, multiplication by $\Phi_{p^{j+1}}(q)$ realizes the lower embedding with factor $p$ and zero top. For a lower polynomial of degree $<p^j$ its product with $\Phi_{p^{j+1}}$ has constant coefficient equal to the old constant coefficient, since its degree is still $<p^{j+1}$. Hence

$$
\langle z,Vy\rangle_{j+1}=\langle Fz,y\rangle_j.                 \tag{10}
$$

The projection $F$ on the dual therefore corresponds to the integral dual of $V$ on (6). The last term of (6) is free, so every functional extends and $F$ is onto. In particular

$$
\ker(F:D_{j+1}\to D_j)
       \simeq\operatorname{Hom}_{\mathbf Z_p}
            (\mathfrak m^\epsilon\otimes O_{j+1},\mathbf Z_p).
$$

This gives surjectivity also on $S_j$. The original orders in the same diagram need not project onto the receiving order.

For (3), take $s\in\ker(F^h:S_{j+h}\to S_j)$ and represent it by $z\in D_{j+h}$. Send $s$ to the class of $F^h z\in M_j$ modulo $F^h M_{j+h}$. Changing representatives has no effect, and surjectivity on the dual gives surjectivity here. A class in the kernel can be represented with $F^h z=0$ by subtracting an element of $M_{j+h}$. The ambiguity is precisely the denominator in the first term of (3). These operations show directly that the transition from $h+1$ to $h$ induces the quotient map on $Q_{j+h,j}$. In particular the odd periodic Tor transition with its extra $p$-factor in QL4 would be different.

For (2), a coherent element of $S_\infty$ lifts coherently to $D_\infty$ by compactness. Indeed each inverse image of a prescribed class is compact and nonempty. Every finite family of compatibility equations can be solved from a lift at the largest stage by projection. The kernel is $\varprojlim_F M_j=W_\infty(U)$ by QL5. The map in (4) now takes the $j$-th coordinate of any lift in (2), modulo $W_j(U)$. Its surjectivity follows by lifting any element of $M_j\subset D_j$ to $D_\infty$ using surjectivity in (10). This realizes [CF1](../../manuscript/56-frobenius-cofiber-realization.md) inside the same trace-dual construction that gives the exact different.

## 5. The cost in integral generators

Set $X=q-1$, $A_r=J_r(\epsilon)/(p,X)J_r(\epsilon)$. The ring $R_r$ is local with residue field $\mathbf F_p$ since it is finite over $\mathbf Z_p$ and its reduction is $\mathbf F_p[X]/X^{p^r}$. By (9), reduction modulo $p$ of the dual is the vector space dual of $J_r/pJ_r$, with $X$ acting by the transpose. A square matrix and its transpose have cokernels of equal dimension. Thus Nakayama's lemma gives the desired minimum of generators as $\dim_{\mathbf F_p} A_r$.

For $r\ge1$, reducing (6) modulo $p$ and then taking $X$-coinvariants gives a surjection

$$
A_r\to\mathfrak m^\epsilon/p\mathfrak m^\epsilon
$$

whose kernel is the image of $A_{r-1}$. To compute the kernel of $A_{r-1}\to A_r$, take a class of $V y$ equal to $Xz$ modulo $pJ_r$. The top of $z$ is killed by $X$ in

$$
(\mathfrak m^\epsilon/p\mathfrak m^\epsilon)
             \otimes_{\mathbf F_p}\mathbf F_p[X]/X^{\varphi(p^r)}.
$$

It is therefore a sum of $X^{\varphi(p^r)-1}$ times constant top basis vectors. Lifting each basis vector $u\in\mathfrak m^\epsilon$ by $\tau_r(u)$, multiplication by the last $X$ gives

$$
X^{\varphi(p^r)}\tau_r(u)
      \equiv\Phi_{p^r}(q)\tau_r(u)=V\tau_{r-1}(u^p)\pmod{pJ_r}.
$$

The remaining ambiguity is in $V J_{r-1}$ modulo $p$ by (6), and its product by $X$ vanishes in $A_{r-1}$. Conversely each displayed class is killed. Thus the kernel is spanned by precisely the classes $\tau_{r-1}(u^p)$ for the chosen basis.

Take $u=c\pi^b$, $\epsilon\le b<e+\epsilon$, with $c$ running through lifts of an $\mathbf F_p$-basis of the residue field in $U$. Those with $pb<e+\epsilon$ give independent top images in $A_{r-1}$ because the powers are distinct and Frobenius preserves independence on the residue field. Those with $pb\ge e+\epsilon$ vanish. To see the latter, $u^p=pz$ with $z\in\mathfrak m^\epsilon$. At any positive level $l$, by QE Lemma 2,

$$
\tau_l(pz)=p\tau_l(z)+V\big(u_{l-1,1}\tau_{l-1}(z^p)\big),
 \qquad u_{l-1,1}=p^{-1}\tau_{l-1}(p^p)-1\in R_{l-1}^\times .
$$

Lift the scalar along $R_l\to R_{l-1}$. The remaining $V\tau_{l-1}(z^p)$ is $\Phi_{p^l}\tau_l(z)$, which lies in $(p,X)J_l$. Level zero is immediate.

The independent count is $f\lceil e/p\rceil$ when $\epsilon=0$ and $f\lfloor e/p\rfloor$ when $\epsilon=1$. At each step add $fe$ and subtract that count, starting with $\dim A_0=fe$. This proves (5). As $D_\infty$ maps onto every $D_j$, a fixed finite set of topological generators would bound all these minima. Their growth proves the last assertion of Theorem 1.

## 6. The two periodic defect groups in one trace comparison

Let $k=j+h$, $h\ge1$. Write

$$
a=q^{p^j}-1,\quad b=(q^{p^k}-1)/a,\quad
 A=\mathbf Z_p[q]/b,\quad m=p^k-p^j .
$$

Write a superscript $>$ for projection to the layers $j+1,\ldots,k$. The order $M^{>}=M_k^{>}$ and its ideal $J^{>}=J_k^{>}$ live in $L\otimes A[1/p]$. Form the **new** dual and quotient there with the same coefficientwise trace,

$$
D^{>}=\{z:\operatorname{Tr}(zJ^{>})\subseteq A\},\qquad S^{>}=D^{>}/M^{>}.
$$

We distinguish this from projecting $D_k$. The inclusion $M^{>}\subseteq D^{>}$ follows from trace integrality on $M_k$ by projection. The polynomial $a$ is invertible on the high rational algebra. Multiplying by $a$ and extending by zero on the lower tuple defines a map to the full tower.

**Theorem 2.** There is an exact sequence of $R_k$-modules

$$
0\longrightarrow\operatorname{Tor}^{R_k}_2(M_k,R_j)
 \longrightarrow S^{>}\xrightarrow{\ \times a\ }
 \ker(F^h:S_k\longrightarrow S_j)
 \xrightarrow{\partial}\operatorname{Tor}^{R_k}_1(M_k,R_j)
 \longrightarrow0.                                                  \tag{11}
$$

The middle terms each have length $fm(d_C+\epsilon)$. Both outer terms have length $\ell_{k,j}=\operatorname{length}_{\mathbf Z_p}Q_{k,j}$. On the right we use the *stagewise identification* in QL3. As $k$ grows with $j$ fixed, the transition induced by (11) on this last quotient is the cofiber transition in (3).

**Proof.** Inside $R_k[1/p]$ the intersection of $R_k$ with the high algebra is $aA$. Indeed the polynomials vanishing on the low roots are precisely the multiples of the monic $a$, and the ambiguity on dividing is a multiple of $b$. Thus a rational tuple supported on the high layers belongs to $D_k$ precisely when it belongs to $aD^{>}$. This follows by testing the trace against $J_k$, which projects onto $J^{>}$. Let $H$ be the intersection of $M_k$ with the high algebra. Then

$$
aM^{>}\subseteq H\subseteq aD^{>},\qquad
 0\to H/aM^{>}\to S^{>}\to aD^{>}/H\to0 .
$$

Here $aD^{>}/H$ is the first term after zero in (3). By QL3 the left-hand term identifies with every positive even periodic Tor group, and $Q_{k,j}$ with every positive odd one. For clarity the periodic resolution alternates $a,b$. The high kernel of $b$ on $M_k$ is $H$ and $aM_k=aM^{>}$. The low kernel of $a$ is $V^hM_j=p^hM_j$ in the low tuple by top exactness, and $bM_k=p^hF^hM_k$ there. These are precisely the two identifications, including the division by $p^h$ on the low kernel. Splicing with (3) proves (11). The length of the kernel of $F^h$ on $S_k$ follows from (1) and surjectivity. Equality of the two outer lengths is QL3, hence the middle lengths agree. This also explains the change of transition on identifying the last term with a Tor group. $\square$

The whole calculation on the high layers is a flat extension of the corresponding calculation with $(k,j)=(h,0)$. Write $A_0=\mathbf Z_p[u]/(1+u+\cdots+u^{p^h-1})$. The map $u\mapsto q^{p^j}$ gives $A$ free of rank $p^j$ over $A_0$, with basis $1,q,\ldots,q^{p^j-1}$. On the layer $i>j$, the coefficient of a generator $V^t\tau_{k-t}(y)$ is $p^t y^{p^{k-t-i}}$ for $i\le k-t$, zero otherwise. This is the same coefficient as on layer $i-j$ for the shorter interval, and $t\ge h$ gives zero. Taking the spans under all powers of $q$ proves the assertion for $M^{>},J^{>}$, using flatness to preserve the embeddings into rational tuples. For the trace dual, expand a rational tuple in the displayed free basis and test against the shorter ideal. Each coefficient must be in the shorter dual, and this condition suffices by multiplication in $A$. Quotients follow by flatness.

In particular for $h=1$ the left middle term of (11) is exactly $S_0\otimes O_{j+1}$. The comparison carries the full different and mark on a single cyclotomic layer to the actual Frobenius kernel. Its kernel is $\ker\gamma_{j+1}$ from HQ1, and its cokernel is the additive Frobenius defect computed in IR55 §4.2. At arbitrary gaps the two errors are small relative to the width of the interval. From $V^h$ and the unramified subring we obtain

$$
\frac{\ell_{j+h,j}}{f(p^{j+h}-p^j)}
       \le \frac{h(e-1)}{p^h-1}.                                     \tag{12}
$$

For an arbitrary subgroup of $S^{>}$ the decrease of length under (11) is at most $\ell_{k,j}$. There is the same bound for the length of the part of any subgroup of the target missed by the total image. This is an unsigned bound in each direction.

For a number field of degree $d$ and independently chosen intervals with all $h_v\ge H\ge2$,

$$
\frac1d\sum_{v\mid p,\,p\ {\rm prime}}
   \frac{\ell_{j_v+h_v,j_v}}{p^{j_v+h_v}-p^{j_v}}\log p
 \le\sum_p\frac{H\log p}{p^H-1}=O(H2^{-H}).
$$

Indeed $h/(p^h-1)$ decreases and $\sum_{v\mid p}f_v(e_v-1)\le d$. Use $p^{-H}\le 2^{2-H}p^{-2}$ to bound the series. This uniform estimate includes the wild places and is independent of every receiving level and of the marks. At $H=1$ the corresponding bound is $\log(2+\delta_F)+O(1)$ by splitting at $2+\delta_F$ as in IR55 §5. In this last estimate the sum of $(\log p)/(p-1)$ up to $Y$ differs from the sum with denominator $p$ by $O(1)$.

### 6.1. The moving direction on a single layer

Let $E^+$ be the lattice in IR47 §2 at a place with a log model. Use the actual differential evaluation there, with target $C/(\pi^\epsilon f'(\pi))$ in a uniformizer frame. Division by $\pi^\epsilon f'(\pi)$ identifies this target with $S_0$. Write $\lambda:E^+\to S_0$ for the resulting map and $i$ for its image length over $C$. Its image is independent of this choice as a submodule of $S_0$, since the changes are multiplication by units and $S_0$ is cyclic over the valuation ring.

There is an actual map, in the chosen frame,

$$
E^+\otimes_{\mathbf Z_p} O_k
    \xrightarrow{\lambda\otimes 1} S_0\otimes O_k
    \xrightarrow{\ \times(q^{p^{k-1}}-1)\ }
                     \ker(F:S_k\to S_{k-1}) \qquad(k\ge1).
$$

If its $\mathbf Z_p$-image length is $i_k$, then

$$
0\le fi-\frac{i_k}{\varphi(p^k)}
       \le\frac{\ell_{k,k-1}}{\varphi(p^k)}
       \le\frac{f(e-1)}{p-1}.                                       \tag{13}
$$

The same bound holds on any $C$-subspace lattice of $E^+$ with its own image length. Indeed the only loss is intersection with the left kernel of (11). Although that kernel need not be a $C$-module, the first arrow has image the full scalar extension of a $C$-module. Thus changing the target frame also preserves $i_k$. The global loss for the actual direction after these one-layer maps is at most $\log(2+\delta_F)+O(1)$ after division by degree and summation with $\log p$ weights. The right error of (13) vanishes at unramified places, including unramified crossings of many branches. This application uses the actual image of evaluation. Including its cokernel instead gives the determinant of the derived fiber in IR47. The distinction can be as large as the whole different.

## 7. Application to the degree of the arithmetic base

For a number field $F$, assign a mark $\epsilon_v$ at the support of an integral ideal and choose arbitrary finite levels $j_v\ge0$. At each $v\mid p$ take $C=\mathcal O_{F_v}$. The global normalized sum from (1) is exactly

$$
\frac1{[F:\mathbf Q]}\sum_v
  \frac{\operatorname{length}_{\mathbf Z_p} S_{j_v}(\epsilon_v)}
       {p^{j_v}}\log p
   =\frac{\log|\operatorname{disc}F|}{[F:\mathbf Q]}
         +\frac1{[F:\mathbf Q]}\sum_v\epsilon_v\log Nv .
$$

This is the different and reduced mark of [IR47](49-logarithmic-lines.md) on the actual q-Witt trace-dual lattices. It uses no restriction on the finite ramification and no dependence on the depth of a mark. At level zero the local dual is the usual $\mathfrak D^{-1}\mathfrak m^{-\epsilon}$ itself. In a relative extension of index $a$ and relative different exponent $d_{w/v}$, subtracting $a$ times the downstairs scalar length divided by $f_v p^{j_v}$ from the upstairs length divided by $f_w p^{j_w}$ gives $d_{w/v}-(a-1)\epsilon_v$ by transitivity. This is a comparison of normalized local lengths. We do not assert flat scalar extension of the higher q-Witt modules.

The maps (3)–(4) and QE (15) connect this full degree with the Euler image and the residual wild terms. This constructs a ramification-preserving dual realization, with the obstruction (5) to finite generation. It supplies neither the global archimedean comparison with the moving point nor a geometric trace formula for absolute L-functions. The required upper bound on the modified geometric degree in the all-degree Vojta problem remains a separate step.

## 8. Exact checks

Run `python3 -B computations/CP-IR56/check_trace.py` at the repository root. The [verifier](../../computations/CP-IR56/check_trace.py) imports the shared polynomial routines of [IR55](../../computations/CP-IR55/check_qwitt.py). The calculation uses Python 3.12.14 with no external packages. For $p\in\{2,3,5,7\}$, $0\le j\le3$, $1\le e\le10$, $ep^j\le48$, take $\pi^e=p(1+u\pi)$ with $u=0,1$ and just $u=0$ at $e=1$, and both marks. The program uses the basis in (6) with $y=\pi^b$, $\epsilon\le b<e+\epsilon$, $0\le a<\varphi(p^r)$.

For the pairing of the unmarked and marked bases, take the normalized sum over the $p^j$-th roots of unity of the field trace of the product. This equals (9) by coefficient extraction. The sum over primitive roots in each layer uses the integer Ramanujan sum. The exact determinant is calculated by fraction-free elimination. The second test computes multiplication by $q-1$ on the marked basis, solves successively from the top ghost to the bottom, and computes the rank modulo $p$.

All 366 determinant and generator comparisons passed. At $(p,e,u,j)=(3,4,0,2)$ the unmarked length and generator count were $27,8$ and the marked values were $36,10$. At $(2,8,1,2)$ they were $32,16$ and $36,16$. These tests check the implementation on the specified fields. The proofs above are uniform.
