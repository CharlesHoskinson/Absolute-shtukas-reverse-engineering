# IR65 — A functorial q-Witt lift of moving planes and their arithmetic modifications

**F0.7, F0.7a, BN-01, BN-02, BN-09.** The construction uses the finite q-Witt ghost operations in [HQ1](../../manuscript/47-higher-ramified-qwitt.md), [QL1–5](../../manuscript/54-qwitt-refinement-and-limit.md), [QE](57-qwitt-euler.md), [the trace dual](58-qwitt-trace.md) and [the global lattice conventions](64-qwitt-slopes.md). It applies to the actual residue and full differential lattices of [IR58](60-residue-tensors.md) with no assumption on a geometric height estimate. It is a homogeneous polynomial lift. In higher rank the ghosts are symmetric powers of varying ranks, and the two periodic Tor lengths generally differ. Independent review is pending.

## 1. Statement

Let $F$ be any number field of degree $d$ and $E$ a Hermitian projective $\mathcal O_F$-module of rank $r\ge1$. Use $\delta_F=d^{-1}\log|\operatorname{disc}F|$. The notation $E_F$ denotes its generic fiber. For positive integers $N,b$ we construct a canonical lattice $\mathscr T_{N,b}(E)$ in

$$
\bigoplus_{m\mid N}
       \operatorname{Sym}^{bN/m}_F E_F\otimes_{\mathbf Q}\mathbf Q(\zeta_m).
                                                                    \tag{1}
$$

This is a module over the unmarked q-Witt order $\mathscr M_N$. Use the quotient Hermitian norm on a symmetric power from the Hilbert tensor power. In (1) sum squares over all the field embeddings and the roots, dividing by $N$ as in the Parseval metric of the slope note. Put

$$
d_k=\binom{k+r-1}{r-1},\qquad
 A_{N,b,r}=\sum_{m\mid N}\varphi(m)\binom{bN/m+r-1}{r},\qquad
 D_{N,b,r}=\sum_{m\mid N}\varphi(m)d_{bN/m}.
$$

The rank over $\mathbf Z$ is $dD_{N,b,r}$. At $b=1$ the primitive $N$ part is the original vector space tensored with $\mathbf Q(\zeta_N)$.

**Theorem 1.** The lattice is functorial for integral linear maps. For a subspace $W\subseteq E_F$, the lift of $W\cap E$ is precisely the intersection of the ambient lift with (1) for $W$, with its induced metric. There are natural Frobenius and Verschiebung maps

$$
\mathscr T_{N,b}(E)
     \underset{V_p}{\overset{F_p}{\rightleftarrows}}
             \mathscr T_{N/p,pb}(E)\qquad(p\mid N)
$$

with $F_pV_p=p$. The change $b\mapsto pb$ is essential. For any inclusion $E'\subseteq E$ of full rank, at each rational prime $p$ one has

$$
\ell_{\mathbf Z_p}\big((\mathscr T_{N,b}(E)/
                  \mathscr T_{N,b}(E'))\otimes\mathbf Z_p\big)
   = A_{N,b,r}\sum_{v\mid p} f_v\ell_{\mathcal O_v}(E_v/E'_v).      \tag{2}
$$

At the other endpoint the analogous formula uses $A_{N/p,pb,r}$. Both maps intertwine the modifications. The exact local blocks, including the actual q-Witt coefficient ideals, appear in §3. Moreover

$$
\frac{\widehat{\deg}_{\mathbf Q}\mathscr T_{N,b}(E)-
       \widehat{\deg}_{\mathbf Q}\mathscr T_{N,b}
                      (\mathcal O_F^{\oplus r})}{d A_{N,b,r}}
             =\widehat{\deg}_F E,                                  \tag{3}
$$

with standard orthonormal metrics on the reference module. In §4 we compute all the terms of this normalization separately.

**Theorem 2.** At a local ring $C=\mathcal O_{F_v}$, the map from level $p^{j+a}$ to $p^j$, $a\ge1$, has an explicit monomial decomposition into scaled copies of coefficient Frobenius. The positive odd periodic Tor at this specialization is its cofiber. The positive even Tor generally has smaller length. For fixed prime $p$, $a,b\ge1$ and rank $r\ge2$ the difference of the lengths divided by the rank of the receiving lattice tends to $a$ as $j\to\infty$. This holds also for an unramified coefficient ring. In rank one the difference is zero. The calculation in §5 specifies the two groups without identifying their transition maps.

The specialization for a moving plane and the fate of the positive polynomial degrees in the two inverse systems are in §§6–7. Section 9 applies the lift to maps into the trace dual, with a precise norm obstruction in arbitrary degree.

## 2. Homogeneous parts of the local q-Witt algebra

Fix a local integer ring $C$ over $\mathbf Z_p$, with ramification index $e$ and residue degree $f$, and let $L$ be free of rank $r$ over $C$. Write $A=\operatorname{Sym}_C L$. Use the q-Witt convention $M_j(A)=q\text{-}W_{p^j}(A)$ with the ghosts numbered by the conductor $p^i$, $0\le i\le j$. Set

$$
T_{j,b}(L)=M_j(A)\cap
        \prod_{i=0}^j \left(\operatorname{Sym}^{b p^{j-i}}_C L
                       \otimes_{\mathbf Z_p} O_{p^i,p}\right),
 \qquad O_{p^i,p}=\mathbf Z_p[q]/\Phi_{p^i}(q).
$$

All intersections are in the ghost space. Use the same construction at $b=0$ for the coefficient order $M_j(C)$. Projection to the highest conductor gives a strict exact sequence

$$
0\longrightarrow T_{j-1,pb}(L)
    \xrightarrow{V_p} T_{j,b}(L)
    \longrightarrow \operatorname{Sym}^{b}_C L\otimes O_{p^j,p}
    \longrightarrow0\qquad (j>0).                               \tag{4}
$$

Indeed $q^a\tau_j(y)$ lifts $q^a y$ for each homogeneous $y$ of degree $b$. The ghost powers $y^{p^{j-i}}$ have exactly the requested degrees. An element with top zero lies in $V_pM_{j-1}(A)$, and dividing the low tuple by $p$ leaves the indicated degrees. The last term is free over $\mathbf Z_p$. The actual Frobenius forgets the top, giving $T_{j,b}\to T_{j-1,pb}$. Multiplication by $M_j(C)$ preserves the construction.

For $N=p^j L_0$, $p\nmid L_0$, define the local lattice at $p$ as the product over $v\mid p$ and $n\mid L_0$ of

$$
T_{j,b L_0/n}(E_v)\otimes_{\mathbf Z_p}(O_n\otimes\mathbf Z_p),
       \qquad O_n=\mathbf Z[\zeta_n].
$$

Use the group-ring coordinates $q=q_p q_{L_0}$ and the primitive $n$ factor at the prime-to-$p$ level. When $p\nmid N$ this just gives the separate integral symmetric powers. Intersection defines the announced global lattice in (1). For $p^j\parallel N$, $j\ge1$, there is a global exact sequence

$$
0\to\mathscr T_{N/p,pb}(E)\xrightarrow{V_p}\mathscr T_{N,b}(E)
     \to\mathscr T_{N/p^j,b}(E)\otimes O_{p^j}\to0 .                \tag{5}
$$

At $p$ this is (4). Elsewhere the primitive $p$ factors split integrally and multiplication by $p$ on the retained factors is invertible. This also proves integrality of $F_p$ at the other primes. All the maps with different prime indices have their usual ghost compatibilities, in particular the iterated projections in distinct primes commute.

Every linear map of lattices induces a graded map of symmetric algebras and hence respects these local constructions. For $W\subseteq E_F$ the saturated intersection is locally a direct summand, with a linear retraction from $E_v$. Apply functoriality to the inclusion and the retraction. This proves the claimed equality with the integral intersection. The equality of metrics follows from an orthonormal basis adapted to the subspace and the construction of the symmetric quotient metric.

## 3. Monomial blocks and both endpoints of a modification

Choose a basis $X_1,\ldots,X_r$ for $L$. For $\alpha\in\mathbf Z_{\ge0}^r$ write $|\alpha|=\sum_i\alpha_i$, $v_p(\alpha)=\min_i v_p(\alpha_i)$ with $v_p(0)=+\infty$, and $l_j(\alpha)=\min(j,v_p(\alpha))$. For $|\alpha|=b p^j$, $l=l_j(\alpha)$, $u\in M_l(C)$, put $[\alpha;u]_j$ equal to $u_i X^{\alpha/p^i}$ in layers $i\le l$ and zero otherwise. Then

$$
T_{j,b}(L)=
     \bigoplus_{|\alpha|=bp^j}
              p^{j-l_j(\alpha)}[\alpha;M_{l_j(\alpha)}(C)]_j .     \tag{6}
$$

Indeed each summand is $V_p^{j-l}(u\tau_l(X^{\alpha/p^l}))$. The terms with $l=j$ generate the highest quotient of (4), and induction gives the others. Distinct indices give disjoint monomials at every layer on which they appear. This generalizes QE (6) to arbitrary ramified coefficients and any number of variables.

Suppose $L'\subset L$ has a Smith basis $X'_i=\pi^{\lambda_i}X_i$ at the local uniformizer $\pi$. Under (6) the inclusion on the $\alpha$ block is multiplication by the actual q-Witt element

$$
\tau_l(\pi^{s_\alpha})\in M_l(C),
         \qquad s_\alpha=\sum_i\lambda_i\alpha_i/p^l .              \tag{7}
$$

Hence its quotient is $M_l(C)/\tau_l(\pi^{s_\alpha})M_l(C)$. This describes the integral quotient beyond its ghost valuations. Its length is $f s_\alpha\sum_{i=0}^l\varphi(p^i)p^{l-i}$ by the rational ghost determinant. The result is independent of the chosen Smith basis.

Between levels $j+a$ and $j$ the total weight is unchanged at $|\alpha|=b p^{j+a}$. Write $l=l_j(\alpha)$ and $c=l_{j+a}(\alpha)-l$, $0\le c\le a$. In the coefficient coordinates of (6) the two maps are

$$
F_p^a=p^{a-c}F_p^c:M_{l+c}(C)\to M_l(C),\qquad
        V_p^a=V_p^c:M_l(C)\to M_{l+c}(C).                         \tag{8}
$$

The equations mean the corresponding coefficient operations after identifying the monomial blocks, as follows directly by comparing the factors $p^{j-l}$. The exponent in (7) for the receiving layer is $p^c$ times that for the source. Thus both maps respect the modified ideals, by the Teichmüller identity and the multiplication rule $yV_p^cx=V_p^c((F_p^cy)x)$.

For (2) one may sum the local determinants directly over all primitive $m$. In degree $k=bN/m$ the Smith diagonal exponents on the symmetric basis are $\sum_i \alpha_i\lambda_i$, $|\alpha|=k$, whose sum is $kd_k\sum_i\lambda_i/r$. This equals $\binom{k+r-1}{r}\sum_i\lambda_i$. The index of the q-Witt lattice inside the separate ghost lattices depends only on the rank and the field by (5), so these indices cancel for the two inputs. The contribution at $v$ is multiplied by $f_v$ for lengths over $\mathbf Z_p$ and by $\varphi(m)$ for the primitive component. This proves (2).

## 4. All degree corrections

With $k=bN/m$ in the following sum, put

$$
C_{k,r}=\tfrac12\sum_{|\alpha|=k}\log\binom{k}{\alpha},\qquad
 B_{N,m}=\log(N/m)-\sum_{p\mid m}\frac{\log p}{p-1}.
$$

The arithmetic degree on the prescribed metric is

$$
\frac{\widehat{\deg}_{\mathbf Q}\mathscr T_{N,b}(E)}d
   =\sum_{m\mid N}\varphi(m)
     \left[\binom{k+r-1}{r}\widehat{\deg}_F E
           +C_{k,r}-\frac{d_k}{2}(\delta_F+B_{N,m})\right].          \tag{9}
$$

Indeed the rank-$d_k$ symmetric power has normalized degree
$\binom{k+r-1}{r}\widehat{\deg}_F E+C_{k,r}$ by the symmetric determinant character and the squared norm $\binom{k}{\alpha}^{-1}$ of an orthonormal-frame monomial. Restriction to $\mathbf Z$ contributes the ordinary $-d_k\delta_F/2$ after dividing by $d$. In the strict filtration (5), iterated over all primes, the primitive block is $\operatorname{Sym}^k E\otimes O_m$ with metric factor $\sqrt N/m$ against the sum of squares. This uses the factor $p$ of $V_p$ on the retained roots and orthogonal projection to the primitive factor at each step. The cyclotomic discriminant and this metric factor give $-d_k B_{N,m}/2$, as in (4)–(5) of the slope note. This proves (9) and (3).

For size estimates let

$$
Q=\frac{\sum_{m\mid N}\varphi(m) k d_k}{D_{N,b,r}}
      =\frac{r A_{N,b,r}}{D_{N,b,r}} .
$$

Then

$$
Q\ge b\prod_{p^j\parallel N}(1+j(1-1/p)),\qquad
 0\le\frac{\sum_m\varphi(m)C_{k,r}}{A_{N,b,r}}
                   \le\frac r2\log r,\qquad
 0\le\frac{\sum_m\varphi(m)d_k B_{N,m}}{A_{N,b,r}}
                   \le\frac{r\log Q}{Q}.                          \tag{10}
$$

The first bound uses nonnegative covariance of $k$ and $d_k$ under the divisor probabilities $\varphi(m)/N$, followed by summing $k=bN/m$ in each prime factor. The second follows from $\binom{k}{\alpha}\le r^k$. For the third, $B_{N,m}$ has mean zero and is a sum of functions nondecreasing in the separate omitted prime exponents $j-v_p(m)$. The same monotonicity holds for $d_k$. Conditional on the other prime exponents the covariance with each summand is nonnegative, by the one-variable difference identity for covariance. Independence and the zero means give the lower bound. For the upper bound use $B_{N,m}\le\log k$ and concavity of $\log$ with probability weights $\varphi(m)d_k/D_{N,b,r}$.

In particular the discriminant and the cyclotomic terms divided by $A_{N,b,r}$ cost at most $r(\delta_F+\log Q)/(2Q)$, which tends to zero for fixed field and rank along a prime-power tower. The symmetric metric term is explicit and independent of the moving point.

## 5. The periodic groups of the homogeneous lift

Use the local notation of §2. Let $T=T_{j+a,b}(L)$, $T'=T_{j,p^a b}(L)$, and put $R_k=\mathbf Z_p[q]/(q^{p^k}-1)$. Use the resolution of $R_j$ over $R_{j+a}$ by the two factors $q^{p^j}-1$ and $(q^{p^{j+a}}-1)/(q^{p^j}-1)$ in [QL3](../../manuscript/54-qwitt-refinement-and-limit.md). For $k>l$ use $I_{k,l}=F_p^{k-l}M_k(C)$, $Q_{k,l}=M_l(C)/I_{k,l}$ and let $H_{k,l}$ denote the positive **even Tor group** of QL3, namely the high intersection modulo $(q^{p^l}-1)$ times the high projection. Set $I_{l,l}=M_l(C)$ and $H_{l,l}=Q_{l,l}=0$.

For each monomial in (8) the positive periodic groups in the indicated parities are

$$
\mathrm{odd}:\quad M_l(C)/p^{a-c} I_{l+c,l},\qquad
 \mathrm{even}:\quad H_{l+c,l}.                                    \tag{11}
$$

To verify this directly, the low-supported part is $V_p^a T'$ by iterating (4). The complementary polynomial acts by $p^a$ on the low tuple and zero above it. Dividing the low tuple by $p^a$ thus gives $T'/F_p^aT$ for the odd group, yielding (11) by (8). When $c=0$ there is no high support on that monomial, so the even group is zero. Otherwise $l=j$ and the high projection and high intersection are exactly those for $M_{j+c}(C)$ in coefficient coordinates. Multiplication by $q^{p^j}-1$ is also the same. This proves the even formula. Direct sums give the groups for $T$.

The difference in lengths of the two groups on a block is $(a-c)efp^l$ by QL3. In particular for rank one $c=a$ and the difference vanishes. For all ranks the total difference is

$$
a\operatorname{rank}_{\mathbf Z_p}T'
              -ef p^j\sum_{h=1}^a d_{b p^{a-h}}.                  \tag{12}
$$

Indeed $\sum_\alpha efp^l$ is the rank of $T'$ by (6). For $c\ge h>0$ the condition is precisely that $p^{j+h}$ divides every coordinate of $\alpha$, giving $d_{bp^{a-h}}$ such monomials, and $l=j$ on them. Sum over $h$.

For $r\ge2$ and fixed $a,b,p,r$, the last term divided by the rank of $T'$ tends to zero. That rank is $ef\sum_{i=0}^j\varphi(p^i)d_{bp^{j+a-i}}$. It grows at least as fast as $(j+1)p^j$ times a positive constant, by $d_k\ge k+1$. The odd group is killed by $p^a$ and is a quotient of $T'$. Thus its length divided by this rank tends to $a$, and the even length divided by the same rank tends to zero. This proves Theorem 2. One cannot apply equality of the periodic lengths from the coefficient case to a moving plane of rank at least two.

## 6. The actual modification of a moving plane

At a point in the setting of [IR58](60-residue-tensors.md), let $E^0$ be the original cotangent bundle on the arithmetic point and let $E^\rho$ be its residue kernel, with identical infinite metrics. For a plane $W$ of dimension $r$ in a tensor power of exponent $t$, over a finite extension $K/F$, use the saturated lattices

$$
L^0=W\cap(E_K^0)^{\otimes t},\qquad
 L^\rho=W\cap(E_K^\rho)^{\otimes t} .
$$

Use ordinary scalar extension of the two lattices before taking the intersections, as in IR58. With $\mathcal R_t$ its actual normalized charge, Theorem 1 gives

$$
\frac{\log[\mathscr T_{N,b}(L^0):\mathscr T_{N,b}(L^\rho)]}
            {[K:\mathbf Q] A_{N,b,r}}
       =\mathcal R_t(P,W;F).                                      \tag{13}
$$

Thus the higher primitive components together recover the charge exactly, including vanishing on a plane, cancellations among branches and the actual Plücker valuations. Formula (7) specifies the ideals of its lift in a local Smith basis. The same result holds for the full differential kernel, with its own charges. No restriction on wild ramification was used.

Both lifts of the plane are saturated inside the lifts of the respective tensor lattices, by the retraction argument. After further scalar extension of the original plane and its lattices, the normalized charge is unchanged by the local degree formula. This assertion compares the actual normalized indices after reconstructing the q-Witt stages. It does not assert ordinary flat base change of a ramified q-Witt order.

One may also use the multigraded algebra $\bigoplus_{k\ge0}\bigotimes_{i=1}^t\operatorname{Sym}^k E_i$ in place of the symmetric algebra. The Segre homomorphism from $\operatorname{Sym}(\bigotimes_i E_i)$ onto this diagonal algebra is integral and surjective in every degree, by pairing the lists of basis factors of a monomial. The corresponding homogeneous q-Witt maps are surjective by lifting in (4) and induction. At infinity the maps in each primitive component are metric quotients since they factor the Hilbert tensor quotient by simultaneous permutations through the further quotient by independent permutations. The top primitive map at $b=1$ is the identity on the original tensor space, though higher components can have a nontrivial kernel. The plane construction in (13) uses the symmetric algebra of the tensor space itself so retains all its directions.

Equation (13) and the formulas above construct a functorial polynomial lift of the modification. They do not prove the scalar hypothesis (S) of IR58 or supply an independent upper bound for the moving determinant.

## 7. The two inverse systems of the disc

For $w\ge0$ use the homogeneous weight $w$ piece $\mathcal H_{j;w}$ of $M_j(A)$, meaning that layer $i$ has degree $w/p^i$ when this is integral and is zero otherwise. The coefficient piece is $M_j(C)$. The whole algebra is the direct sum of these pieces. Indeed the monomial proof of (6) applies with arbitrary $\alpha$, first lifting every monomial at the top and then applying (4) to the lower layers. For $w>0$, $s=v_p(w)$ and $j\ge s$ one has

$$
\mathcal H_{j;w}=V_p^{j-s} T_{s,w/p^s}(L).
$$

In this range $V_p$ is an isomorphism between consecutive weight pieces and $F_p$ corresponds to multiplication by $p$. Hence every positive weight disappears in the ordinary $F_p$ inverse limit. Weight zero gives

$$
\varprojlim_{F_p}M_j(A)=W_\infty(U)
$$

by QL5 for the maximal unramified coefficient ring $U$.

By contrast on additive $\mathbf Z_p$-duals use the transitions adjoint to $V_p$. Then

$$
\varprojlim_{V_p^*}\operatorname{Hom}_{\mathbf Z_p}(M_j(A),\mathbf Z_p)
      \simeq D_\infty(C,0)\times
                \prod_{w\ge1} T_{v_p(w),w/p^{v_p(w)}}(L)^* ,         \tag{14}
$$

by the trace-dual calculation at weight zero, duality of a direct sum and the eventual isomorphisms in positive weights. This is an additive statement. The identity $(V_p x)(V_p y)=pV_p(xy)$ introduces a factor $p$ in comparing the duals of multiplication. Thus an unscaled multiplication law on stable representatives must be checked separately. The [graded closure calculation](67a-qwitt-divided.md) does this on the full set of conductors.

## 8. Exact checks

Run `python3 -B computations/CP-IR65/check_planes.py` at the repository root. [The verifier](../../computations/CP-IR65/check_planes.py) imports functions from [IR55](../../computations/CP-IR55/check_qwitt.py) and [IR62](../../computations/CP-IR62/check_slopes.py). The local examples are $\pi^e=p(1+u\pi)$ for $p\in\{2,3,5,7\}$, $1\le e\le5$, $u=0,1$ with $u=0$ in degree one, $1\le r\le3$, $0\le j\le2$, $1\le a,b\le2$ and source rank at most 90. The script constructs the $V_p$ lifts of a full basis at each layer in (4), forgets high ghosts for $F_p^a$ and multiplies by $q^{p^j}-1$ for the periodic differential, solving back into integral coordinates by triangular elimination. The lengths are computed by elimination modulo $p^a$. For the even group this uses the torsion of the cokernel of that differential, of free rank equal to the receiving rank and with torsion killed by $p^a$ by the complementary polynomial. The predictions use (11) and direct coefficient matrices. The verifier also compares the sum of the lengths from (7) for exponents $1,\ldots,r$ against (2).

All 410 triples of tests passed with Python 3.12.14. In 166 examples the two lengths differed. For $p=e=r=2$, $u=j=a=b=1$ the odd and even lengths were 12 and 4. A separate example with $(p,e,u,j,a,b,r)=(3,1,0,0,2,1,3)$ gave 97 and 0. The calculations check the indicated local examples. The uniform results use the proofs above.

## 9. A nonzero homogeneous comparison into the trace dual

Let $C$ now denote a **Hermitian line over** $\mathcal O_F$. Take a nonzero integral ideal $\Gamma$, $R=d^{-1}\log\mathrm N\Gamma$, $B_F=\delta_F+R$, and use the lattices, trace and Parseval metric of [IR62](64-qwitt-slopes.md). A rational map

$$
\psi:\mathscr T_{N,b}(C)_{\mathbf Q}
                                \longrightarrow\mathscr D_{N,\mathbf Q}
$$

is called linear over the rational order if it commutes with the common algebra $F\otimes_{\mathbf Q}\mathbf Q[q]/(q^N-1)$ acting by multiplication. Thus at conductor $m\mid N$ it is multiplication from the line $C_F^{\otimes k}$ to the scalar algebra, with $k=bN/m$. Write $h_C=\widehat{\deg}_F C$, and let $\mathcal L(\psi)$ be the signed sum of the log operator norms, with the original integral structures at all finite places and the real Hilbert operator norm at infinity. Scaling by a nonzero rational number preserves this sum.

**Theorem 3.** For such a map nonzero on the $m$-th component,

$$
\mathcal L(\psi)\ge k h_C-B_F.                  \tag{15}
$$

If its only nonzero component is $m$, let $L_m$ be the infimum of $\mathcal L$ over all these nonzero pure maps. Put

$$
\beta(m)=\sum_{p\mid m}\frac{\log p}{p-1},\qquad
 \eta_p=\frac1d\sum_{\substack{v\mid p\\e_v>1\ {\rm or}\ v\mid\Gamma}}e_v f_v.
$$

Then

$$
\begin{aligned}
 \beta(m)+\sum_{p^j\parallel N}(1-\eta_p)(j-v_p(m))\log p
 &\le L_m-(k h_C-B_F)\\
 &\le\tfrac12\delta_F+\log(N/m)+\omega(m)\log 2 ,
 \end{aligned}                                                    \tag{16}
$$

where $\omega(m)$ is the distinct prime count. This applies also at $m=1$. There is no assumed bound for $h_C$.

**Proof.** Locally the source is a free rank-one module over the unmarked order. For an integral frame $x$ of $C$ at a place, the generator has primitive entries $x^{bN/l}$ at $l\mid N$. Indeed in every local factor of (6) on a line the unique monomial has $l_j=j$ at each relevant weight. The coefficient module is exactly the local order, and the change of frame acts by a unit. In particular a map integral at a rational prime has its coefficients on these generators in the actual trace-dual lattice at that prime. This statement can be checked on individual local field factors, since these are direct factors in the local coefficient order. It also suffices to check these generators, by stability of the trace dual under multiplication by the order.

Scale $\psi$ to be integral and primitive at every rational prime. Then $\mathcal L(\psi)=\log\|\psi\|_\infty$. By [IR62a §3](64a-qwitt-simultaneous.md#3-two-ways-to-count-the-local-index), every primitive projection of the dual is contained in $\Gamma^*\otimes O_m$, $\Gamma^*=\mathfrak D_F^{-1}\Gamma^{-1}$. At any geometric component where the coefficient is nonzero this gives a nonzero integral line map over a normal splitting field from a conjugate of $C^k$ to the corresponding conjugate of $\Gamma^*$. At infinity the $1/\sqrt N$ factors cancel and every component norm is at most $\|\psi\|_\infty$. The determinant-line degree identity gives (15).

For a pure map consider a prime $p^j\parallel N$, with $r'=v_p(m)$. Test the pure coefficient against the actual projection of the marked ideal on this conductor. The projection contains $p^{j-r'}\Gamma_v\otimes O_{p^{r'}}$ in each local field factor, with the auxiliary prime-to-$p$ cyclotomic factor understood. This follows by $V_p^{j-r'}$ and top surjectivity. In fact it contains the full primitive lattice at every unramified unmarked factor since the coefficient Frobenius there is surjective. Thus in the first case the scalar pairing with denominator $p^j$ forces the coefficient into

$$
\Gamma_v^*\otimes p^{r'}O_{p^{r'}}^* .
$$

In the second case it forces the additional factor $p^{j-r'}$. For $r'>0$, $p^{r'}O_{p^{r'}}^*=(1-\zeta_p)O_{p^{r'}}$, of valuation $1/(p-1)$ with $v_p(p)=1$. At $r'=0$ the cyclotomic factor is the unit ideal. In the product formula for one nonzero geometric component, embeddings of its field coefficient induce $v$ with proportions $e_v f_v/d$, independently of any overlap with the cyclotomic field. This adds exactly the stated lower allowances.

For the upper bound apply weighted Minkowski to the field line $\Gamma^*\otimes C^{-k}$, obtaining a nonzero integral section $s$ with maximum archimedean norm at most
$\exp(k h_C-B_F+\delta_F/2)$. In an arbitrary frame this is the fractional ideal calculation of [IR61 §2](63-small-generators.md#2-balancing-one-generator), taking inverse radii proportional to the frame norms. Use at the single component $m$ the multiplier

$$
s\,(N/m)\prod_{p\mid m}(1-\zeta_p)
$$

with each primitive $p$-th root chosen in $O_m$. It is integral into the trace dual, since even testing against the entire primitive lattice $\Gamma\otimes O_m$ permits the factor $N O_m^*$ under the normalized trace. The source projects into the ordinary primitive lattice of $C^k$ and the displayed scalar generates $N O_m^*$ apart from $s$. Each root difference has absolute value at most two. This proves (16). $\square$

**Exact rational case.** Suppose $F=\mathbf Q$, $\Gamma=(g)$. Use $A B=N$ as in [IR63 §11](65-qwitt-minimum.md#11-all-successive-minima-over-the-rational-field), and $m=u v$, $u\mid A,\ v\mid B$. When at most one prime $>3$ divides $m$,

$$
L_m=k h_C-\log g+\log(B/v)+
                 \sum_{p\mid m}\log\max_{1\le i<p}|1-\zeta_p^i| . \tag{17}
$$

Indeed the pure projection of the marked ideal, meaning its **image under projection**, is $g(A/u)O_m$ by IR63 §11 and ordinary top projection from $R_B$. Thus the pure dual intersection is

$$
(B/v)g^{-1}\,m O_m^* .
$$

The source is free on the weight lift of an integral generator of the rational line. We must minimize the house of a nonzero element of $m O_m^*$.

By the array calculation of IR63 §11 its squared sum of conjugate absolute values is $m$ times the integer squared norm of an array with the specified zero sums. Its least possible array norm squared is $2^{\omega(m)}$, with equality exactly for products of differences, up to sign.

Separate the powers of two and three. For these primes every product of differences has constant absolute value $\sqrt{m_0 2^{\omega(m_0)}/\varphi(m_0)}$ on the primitive roots, where $m_0$ is the part supported there. With no remaining prime this is optimal by the squared-sum bound. For a remaining prime power $p^r$ take the array as a family of $m_0$-arrays indexed by the $p^r$ coordinate. If there are exactly two nonzero slices they are opposite in one fiber and the polynomial value factors. The separate maxima multiply, since the cyclotomic coordinates are independent. If there are at least four nonzero slices, the mean square is at least $4p/(p-1)$ times the minimum mean square at $m_0$, strictly larger than the candidate maximum squared.

If exactly three slices are nonzero, they lie in one fiber and sum to zero. At $m_0$ the second distinct nonzero squared length is at least twice the minimum. Indeed the coordinate for two in IR63 (16) gives opposite copies, while a nonzero integer zero-sum triple has squared length two or at least four. Different fibers are orthogonal. This argument also includes a missing prime coordinate and $m_0=1$. So if a slice is longer than minimal, the preceding mean-square bound still applies.

In the last case all three slices are shortest. At any primitive $m_0$-root they give three complex numbers of the same nonzero modulus, adding to zero. After dividing by their common modulus and phase, the $p$-polynomial is

$$
P(X)=1+\rho X^a+\rho^2 X^b,\qquad
           \rho^3=1,\quad \rho\ne1,\quad 0,a,b\text{ distinct modulo }p .
$$

An overall monomial of modulus one is irrelevant. The variable runs over the nonidentity $p$-th roots. The second and fourth moments over **all** $p$-th roots are respectively three and at least fifteen. For the latter, the constant Fourier coefficient of $|P|^2$ is three. Each ordered pair of distinct monomials contributes modulus one to a nonconstant Fourier coefficient. Two ordered pairs with the same difference necessarily form a three-term progression since $p>3$. Their contributions have equal phase, because the three phases in progression order are a cyclic ordering of the three cube roots in one orientation or the other. Thus the sum of squares of the nonconstant coefficients is at least six. Since $P(1)=0$, the maximum squared modulus off one is at least $15/3=5$, again larger than the candidate in the $p$-coordinate. A single nonzero slice is impossible. The product of differences is optimal, proving (17).

**Consequence.** For a moving $C=C^+$ of [IR47](49-logarithmic-lines.md) with reduced mark $\Gamma$, (15) applies to any nonzero rational-order-linear comparison as above. At $k=1$ a controlled norm would suffice for the marked degree. For larger $k$ the coefficient of the moving height on the left grows to $k$, whereas the base term is still $B_F$. In particular arbitrarily high weights cannot by themselves make the cost small on a line of positive degree. At $N=m=1$ over the rational field (17) already gives the exact difference. The estimates concern maps in the stated direction and linearity class. A genuinely relation-dependent construction with an independent cost estimate is still missing.

[Divided-power closure](67a-qwitt-divided.md) · [Checkpoint and tests](../../checkpoints/CP-IR65-qwitt-planes.md)
