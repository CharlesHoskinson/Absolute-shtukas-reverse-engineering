# IR62 — Absolute slopes of the marked q-Witt trace dual

**F0.7, F0.7a, BN-02, BN-01.** The calculations use the integral q-Witt operations of [HQ1](../../manuscript/47-higher-ramified-qwitt.md), [QL1](../../manuscript/54-qwitt-refinement-and-limit.md), [QE](57-qwitt-euler.md) and [the trace-dual construction](58-qwitt-trace.md). They concern a specified global lattice and its Parseval metric. The proofs are independent of any Diophantine conjecture and await separate review. For background on quotient slopes and the limitations of direct trace comparisons see [Chapter 30](../../manuscript/30-kummer-codifferent-slopes.md) and [Chapter 34](../../manuscript/34-trace-norm-obstruction.md).

## 1. Main result

Let $F$ be any number field of degree $d$, $\Gamma$ a nonzero integral ideal of $F$, and put

$$
\delta_F=d^{-1}\log|\operatorname{disc}F|,\qquad
 R=d^{-1}\log\mathrm N\Gamma,\qquad
 a_F=\begin{cases}
 0&d=1,\\
 \min(\tfrac12\log 2,\tfrac14\log|\operatorname{disc}F|)&d=2,\\
 \tfrac12\log 2&d\ge3 .
 \end{cases}
$$

The unit ideal means there are no marks. Allow arbitrary multiplicities in the ideal, including at wildly ramified primes. At cyclotomic level $N$, the marked q-Witt ideal $\mathscr J_N$ and its trace dual $\mathscr D_N$ of §2 are Hermitian lattices of rank $dN$ over $\mathbf Z$. Their infinite metric is the sum over the embeddings of $F$ of the mean square over the $N$ roots of unity. The trace pairing is normalized only in the cyclotomic direction.

**Theorem 1.** At every prime-power level $N=p^j$, including $j=0$,

$$
\widehat\mu(\mathscr D_N)=\tfrac12\delta_F+R .
$$

For every nonzero subspace $W$ of $\mathscr D_N$ of rank $k$ with its induced metrics, and every nonzero quotient $Q$ with its quotient metrics,

$$
\begin{aligned}
 \widehat\mu(W)&\le \delta_F+R-a_F+\tfrac12\log\frac{dN}{k},\\
 \widehat\mu(Q)&\ge
 \max\left(0,\ R+a_F-\tfrac12\frac{\log p}{p-1}\right).
 \end{aligned}                                                     \tag{1}
$$

These statements hold after arbitrary ordinary finite scalar extension with normalized arithmetic degree. In particular every quotient has nonnegative slope, and for $d\ge3$ its slope is at least $R$. Every subspace of rank at least $\rho dN$ has slope at most $\delta_F+R+\tfrac12\log(1/\rho)$, uniformly in the level, the field and the marks.

The coefficient $1/2$ of the rank term and the term itself are sharp. For $F=\mathbf Q$ and $\Gamma=(p)$ equality in the upper bound holds at every $k=p^i$, $0\le i\le j$. We give the full Harder–Narasimhan polygon for these examples. No bound independent of the level can hold for all lines, even for this fixed field and fixed mark.

At general levels there is a precise finite list controlling every subspace and quotient in Theorem 2. The [simultaneous-prime theorem](64a-qwitt-simultaneous.md) proves positivity for all quotients, with lower bound $R-A_N$, and gives an upper error independent of field degree for a fixed positive fraction of the rank. A positive proportion of the rank can have slope exceeding $\delta_F+R$ by an unbounded additive amount when the set of primes in the level grows. The obstruction already occurs for $F=\mathbf Q$ with all these primes marked. We also give a logarithmic upper bound for that loss in §7.

## 2. Global lattices and normalization

Put $R_N=\mathbf Z[q]/(q^N-1)$ and $H_N=F\otimes_{\mathbf Q}(R_N\otimes_{\mathbf Z}\mathbf Q)$. Equip $H_N$ with the Hermitian norm on its complexification

$$
\|z\|_N^2=\frac1N\sum_{\sigma:F\hookrightarrow\mathbf C}
                    \sum_{\zeta^N=1}|z_\sigma(\zeta)|^2 .          \tag{2}
$$

Thus the coefficient basis $1,q,\ldots,q^{N-1}$ is orthonormal in the group-algebra factor, by Parseval. The trace pairing is

$$
[x,y]_N=t_N\operatorname{Tr}_{F/\mathbf Q}(xy),
 \qquad t_N\left(\sum_{a=0}^{N-1}b_aq^a\right)=b_0 .
$$

It is the same normalized sum as (2) with the product of the values and no complex conjugation. Hence it identifies the Hermitian dual isometrically with the original space. This uses a sum over $\sigma$, without division by $d$.

For a rational prime $p$ write $N=p^j L$, $(L,p)=1$. Use $R_N=R_{p^j}\otimes R_L$ via $q\mapsto q_p q_L$. In the local component $v\mid p$, take

$$
(\mathscr J_N)_{v}=
 J_j(\mathcal O_{F_v},\epsilon_v)\otimes_{\mathbf Z_p}
                       (R_L\otimes\mathbf Z_p),\qquad
 \epsilon_v=\operatorname{ord}_v(\Gamma),
$$

where $J_j$ is the ideal generated additively by
$q_p^a V_p^{j-r}\tau_r(y)$ for $y\in\mathfrak m_v^{\epsilon_v}$ as in the trace-dual note. Its strict sequence (6), index (7), determinant formula (1) and dual surjectivity (10) remain valid for every integer $\epsilon_v\ge0$. Indeed all positive-degree Witt carries in the inputs lie in $\mathfrak m_v^{\epsilon_v}$, the top quotient is $\mathfrak m_v^{\epsilon_v}\otimes O_{p^j}$ of index length $f_v\epsilon_v\varphi(p^j)$ in the unmarked top quotient, and duality uses the same saturated $V_p$. We do not extend the intersection claim (8) there with unchanged multiplicity across a ramified extension. For $p\nmid N$ this just means $\Gamma_v\otimes R_N$. These local lattices define a unique full global $\mathbf Z$-lattice by intersection, since only finitely many differ from $\mathcal O_F\otimes R_N$. Define $\mathscr M_N$ by the same construction with unit ideal and set $\mathscr D_N=\mathscr J_N^*$ via the displayed pairing. This is a construction by local q-Witt lattices. It does not need an identification of all composite levels with a global q-Witt functor.

As the group-algebra factor $R_L$ is integrally self-dual, the local dual is $D_j(\mathcal O_{F_v},\epsilon_v)\otimes (R_L\otimes\mathbf Z_p)$. The trace-dual calculation gives

$$
\mathscr J_N\subseteq\mathscr M_N\subseteq\mathscr D_N,\qquad
 \log[\mathscr D_N:\mathscr M_N]=dN(\delta_F+R),\qquad
 \log[\mathscr M_N:\mathscr J_N]=dNR .                              \tag{3}
$$

For a Euclidean lattice over $\mathbf Z$ we use degree $-\log\operatorname{covol}$ and slope equal to degree divided by rank. Over a number field use normalized arithmetic degree with all complex embeddings counted. Thus (3) and duality give
$\widehat\mu(\mathscr D_N)=\delta_F/2+R$. This identity holds for all levels.

## 3. The strict filtration

Let $O_m=\mathbf Z[\zeta_m]$, with $O_1=\mathbf Z$, and give this lattice the sum-of-squares norm over its $\varphi(m)$ embeddings. Use the same convention for fractional ideals in $F$. For a positive scalar $s$, write $[s]P$ for a lattice $P$ with its norm multiplied by $s$.

The $V_p$ filtrations, one prime at a time, give a filtration by saturated sublattices with the following successive quotients with their induced metrics, one for each $m\mid N$:

$$
\operatorname{gr}_m\mathscr J_N\simeq
       [\sqrt N/m]\,(\Gamma\otimes O_m),\qquad
 \operatorname{gr}_m\mathscr D_N\simeq
       [m/\sqrt N]\,(\Gamma^*\otimes O_m^*).                       \tag{4}
$$

The second filtration is dual to the first in reverse order. Here $\Gamma^*=\mathfrak D_F^{-1}\Gamma^{-1}$ and $O_m^*$ is the cyclotomic codifferent, with the same sum-of-squares conventions by trace duality.

Indeed, first vary the exponent $r$ of one prime $p$ of $N=p^jL$. At level $p^rL$, the projection to the primitive $p^r$ roots has image $\mathscr J_L\otimes O_{p^r}$ and kernel $V_p\mathscr J_{p^{r-1}L}$ for $r\ge1$. At $p$ this is exactly the strict sequence of the trace-dual note tensored with $R_L$. At any other prime the $p$ part is an ordinary group ring. There the assertion follows from the cyclotomic quotient and multiplication by $\Phi_{p^r}$ on the lower group ring. On the rational space $V_p$ multiplies the old roots by $p$ and appends zero in the new primitive part, so its metric factor is $\sqrt p$. The quotient metric uses the orthogonal primitive part, with factor $p^{-r/2}$ against the sum of squares in $O_{p^r}$. Accordingly the $r$-th block inside level $p^jL$ has factor $p^{(j-r)/2}p^{-r/2}$. The formula includes $r=0$. Iteration over primes proves (4), since for coprime conductors the tensor product of the cyclotomic integer rings identifies isometrically with the ring at the product conductor. This last assertion follows from the root generators, equality of ranks and the bijection of embedding sets.

The filtration exists regardless of whether it splits integrally. Treating the primitive projections as integral direct summands in general would lose the $V_p$ factors.

## 4. Two elementary slope estimates

Write $\mu_{\max}$ for the largest slope of a nonzero subspace with induced lattices and metrics.

**Lemma 1.** For any Euclidean lattice $P$ over $\mathbf Z$,

$$
\begin{aligned}
 \mu_{\max}(P\otimes O_m)&=\mu_{\max}(P)-\tfrac12\Delta_m,\\
 \mu_{\max}(P\otimes O_m^*)&=\mu_{\max}(P)+\tfrac12\Delta_m,
 \qquad
 \Delta_m=\log m-\sum_{p\mid m}\frac{\log p}{p-1}.
 \end{aligned}                                                     \tag{5}
$$

The equalities remain true for absolute maximum slope, allowing ordinary scalar extension.

**Proof.** Recall why a unique largest subspace of maximum slope exists over any fixed number field. In bounded rank, subspaces of degree bounded below form a finite set over that field by the Plücker embedding and Northcott's theorem. For subspaces $A,B$ the induced degrees satisfy

$$
\widehat{\deg}(A+B)+\widehat{\deg}(A\cap B)
                   \ge \widehat{\deg}(A)+\widehat{\deg}(B).
$$

Indeed $B/(A\cap B)\to(A+B)/A$ is a contraction at infinity and integral at finite places. Apply the determinant degree inequality. Thus sums of maximizing subspaces are maximizing and their largest member is unique. Passing to a finite normal extension, the largest one is Galois invariant and descends. Saturated subspaces and their degrees commute with ordinary scalar extension by flatness over Dedekind rings and normalization of degree. This proves invariance of maximum slope under all finite extensions.

Over $\mathbf Q$ the largest maximizing subspace of either tensor product must be invariant under multiplication by $\zeta_m$ and the cyclotomic Galois group. Both actions are integral isometries on both cyclotomic lattices. The first invariance makes it a $\mathbf Q(\zeta_m)$-subspace and the second descends it to $P'_{\mathbf Q}\otimes\mathbf Q(\zeta_m)$ for a saturated sublattice $P'\subseteq P$. Its integral intersection is exactly the tensor product with $P'$, as a saturated sublattice is a direct summand as an abelian group. Degrees of tensor products give the sum of the slopes. Conversely any such tensor subspace is admissible. The cyclotomic discriminant formula gives $\log|\operatorname{disc}\mathbf Q(\zeta_m)|/\varphi(m)=\Delta_m$, and the covolume of the integer ring is the square root of the absolute discriminant. This proves (5). $\square$

**Lemma 2.** For any nonzero fractional ideal $I$ in $F$,

$$
\mu_{\max}(I)\le -d^{-1}\log\mathrm NI-a_F .                      \tag{6}
$$

**Proof.** Put $B=(\mathrm NI)^{1/d}$. Every nonzero vector in $I$ has norm at least $\sqrt d\,B$ by the arithmetic-geometric mean applied to its conjugates, since its principal ideal lies in $I$. For $d=1$ this suffices. For $d=2$ use it in rank one and use the exact full covolume $\sqrt{|\operatorname{disc}F|}\,\mathrm NI$ in rank two.

Suppose $d\ge3$. We give the short Blichfeldt packing argument to specify the constant. A rank $k$ lattice with shortest length at least $H$ has covolume at least

$$
\int_{\mathbf R^k}\max(1-2\|x\|^2/H^2,0)\,dx
       =\frac{\pi^{k/2}}{\Gamma_{\rm Euler}(k/2+2)}
                   \left(\frac H{\sqrt2}\right)^k .
$$

In fact the translates of the integrand sum to at most one. For the $n$ points $x_i$ contributing positively, $n\sum_i\|x_i\|^2\ge\sum_{i<l}\|x_i-x_l\|^2\ge n(n-1)H^2/2$. Integrate over a fundamental region. For $H=\sqrt d\,B$ the lower bound is at least $(\sqrt2 B)^k$. Rank one is immediate from the length. For $k=2$ use $\pi d/8>1$. For $k\ge3$ set $d=k$ in the ratio of these two bounds, giving $(\pi k/4)^{k/2}/\Gamma_{\rm Euler}(k/2+2)$. This exceeds one for $k=3,4$ and the ratio of successive terms two apart is
$\pi(k+2)(1+2/k)^{k/2}/(2(k+4))>1$. Taking degrees proves (6). $\square$

In particular $\mu_{\max}(\Gamma)\le-R-a_F$ and $\mu_{\max}(\Gamma^*)\le\delta_F+R-a_F$.

## 5. The general list and its prime-power specialization

Form the following list of length $dN$, retaining multiplicities,

$$
b_{N,m}=\log(N/m)-\sum_{p\mid m}\frac{\log p}{p-1}
       \quad\text{with multiplicity }d\varphi(m)
       \quad(m\mid N).                                          \tag{7}
$$

In descending order denote its entries by $b_1\ge\cdots\ge b_{dN}$. The sum of the list is zero. This follows either from the prime-power sums below and independent multiplicities over primes, or from the determinant of (4).

**Theorem 2.** For any level $N$, any subspace $W$ of $\mathscr D_N$ and any quotient $Q$ of $\mathscr D_N$, each of positive rank $k$, one has

$$
\begin{aligned}
 \widehat\mu(W)&\le\mu_{\max}(\Gamma^*)+\frac{1}{2k}\sum_{i=1}^{k}b_i,\\
 \widehat\mu(Q)&\ge-\mu_{\max}(\Gamma)+\frac{1}{2k}\sum_{i=dN-k+1}^{dN}b_i.
 \end{aligned}                                                     \tag{8}
$$

**Proof.** By (4) and (5) the maximum slope of the dual block at $m$ is $\mu_{\max}(\Gamma^*)+b_{N,m}/2$, as the change of norm contributes $\log(\sqrt N/m)$ and the cyclotomic factor contributes $\Delta_m/2$. For the ideal block it is $\mu_{\max}(\Gamma)-b_{N,m}/2$. Intersect a subspace with the filtration. Each successive quotient injects into a block, integrally at finite places and contractively at infinity, since the quotient metric on the full block permits more lifts. Its degree is therefore at most its rank times the indicated maximum slope. The ranks used in each block are at most the multiplicities in (7). Maximizing the sum chooses the first $k$ entries for the dual. For quotients use the dual subspace in the ideal, which chooses the last $k$ entries. $\square$

For $N=p^j$, put $\beta_p=\log p/(p-1)$. The entries for $m=p^r$ are in descending order as $r$ increases and equal

$$
b_{N,p^r}=(j-r)\log p-\mathbf1_{r>0}\beta_p.
$$

The partial sums at the block endpoints are

$$
\sum_{r=0}^i d\varphi(p^r)b_{N,p^r}=dp^i(j-i)\log p
             =dp^i\log(dN/(dp^i)).                               \tag{9}
$$

Indeed consecutive right sides differ by exactly the corresponding block. Include the endpoint $(0,0)$. Between endpoints the cumulative sum is linear and lies below the concave function $s\log(dN/s)$. This proves the upper bound in (1). The last entry is at least $-\beta_p$, giving the other estimate except for the nonnegative floor.

If $d\ge3$ then $a_F\ge\beta_p/2$. In degree two this remains true unless $|\operatorname{disc}F|=3$ and $p=2$. In degree one and in this exceptional quadratic case a nontrivial mark gives $R\ge(\log 2)/d$, which suffices. For $F=\mathbf Q$ without marks the ideal lattice is the ordinary group ring with orthonormal coefficients, whose maximum slope is zero. For $F=\mathbf Q(\sqrt{-3})$ without marks and $p=2$, the place above $2$ is unramified and its Frobenius is induced by complex conjugation on $F$. The twist applying the $(j-r)$-th power of this field automorphism to the coefficients of the primitive $2^r$ component is the unramified comparison of QL1 at $2$. Elsewhere it preserves the ordinary lattice because the cyclotomic components are integrally split there. It permutes the field embeddings at each root in (2). Thus $\mathscr J_N$ is isometric to $\mathcal O_F\otimes R_N$ with its ordinary coefficient norm, an orthogonal direct sum of copies of $\mathcal O_F$. The maximum slope of such a sum is bounded by the largest individual maximum slope, by the filtration argument just used. This completes Theorem 1.

## 6. Integral splitting and equality

**Proposition.** The filtration (4) splits as an orthogonal direct sum of integral lattices in the rational primitive components if and only if

$$
(p-1)\epsilon_v\ge e_v
                   \quad(v\mid p,\ p\mid N).
$$

**Proof.** It suffices to prove splitting of the marked $p$-power filtration locally at $p$. At other primes the primitive $p$-power components already split. Write $C=\mathcal O_{F_v}$, $\mathfrak m=\mathfrak m_v$, $e=e_v$, $\epsilon=\epsilon_v$. Assume first the displayed inequalities. For $a\in C$ with $v_C(a)\ge e+\epsilon$, one has

$$
p^{-1}\tau_l(a)\in J_l(C,\epsilon)
                 \qquad(l\ge0).                                 \tag{10}
$$

For $l=0$ this is immediate. Write $a=pz$ with $z\in\mathfrak m^\epsilon$. The ghost identity of QE Lemma 2 gives

$$
p^{-1}\tau_l(a)
   =\tau_l(z)+V_p\big(u_{l-1,1}\,p^{-1}\tau_{l-1}(z^p)\big),
 \qquad u_{l-1,1}=p^{-1}\tau_{l-1}(p^p)-1\in R_{p^{l-1}}\otimes\mathbf Z_p.
$$

Since $v_C(z^p)\ge p\epsilon\ge e+\epsilon$, induction proves (10). For $y\in\mathfrak m^\epsilon$ subtract $V_p(p^{-1}\tau_{l-1}(y^p))$ from $\tau_l(y)$. The result is supported only in the top component and has top value $y$. Its $q$-multiples span the full top lattice $\mathfrak m^\epsilon\otimes O_{p^l}$ locally. The kernel consists of the strict lower $V_p$ image, so induction gives the asserted direct sum. Orthogonality follows from the disjoint sets of roots.

Conversely, an integral decomposition projects to one at level $p$ on discarding higher layers. More explicitly, the supported part at conductors $1,p$ is $V_p^{j-1}J_1(C,\epsilon)$ at the given place and a fixed prime-to-$p$ component, so projection onto its $p$ component must preserve $J_1(C,\epsilon)$. Take $y$ of valuation $\epsilon$. Subtracting the pure top projection from $\tau_1(y)$ leaves the component $y^p$ at level zero. Its required membership in $p\mathfrak m^\epsilon$ forces $p\epsilon\ge e+\epsilon$. The condition for the dual is equivalent by integral duality, since projections are self-adjoint. $\square$

In particular for $F=\mathbf Q$ and $\Gamma=(\operatorname{rad}N)$, the summands of $\mathscr D_N$ are absolutely semistable by Lemma 1, each of slope $R+b_{N,m}/2$. The full Harder–Narasimhan polygon consists of these slopes in descending order with multiplicities $\varphi(m)$. Indeed (8) bounds the polygon and the sums of whole summands attain its vertices. For $N=p^j$, summing the components through $m=p^i$ gives

$$
\widehat\mu(W)=R+\tfrac12\log(N/p^i),\qquad \operatorname{rank}W=p^i
$$

by (9). In particular $m=1$ gives a line of slope $\log p+(j/2)\log p$ for the fixed mark $(p)$. Its element supported only at $q=1$ with value $1/p$ has norm $1/(p\sqrt N)$ and generates the integral intersection. This illustrates the cost of projecting to a single cyclotomic direction.

## 7. Simultaneous primes

Write $B_N=\sum_{p\mid N}\log p/(p-1)$. In the uniform distribution on the list (7), the exponents $v_p(m)$ are independent with probabilities $\varphi(p^r)/p^j$ for $p^j\parallel N$. The expectation of $\log(N/m)$ is

$$
\sum_{p^j\parallel N}\log p\sum_{i=1}^{j}p^{-i}\le B_N .
$$

Thus a subspace of rank at least $\rho dN$ and any nonzero quotient satisfy

$$
\widehat\mu(W)\le\delta_F+R-a_F+B_N/(2\rho),\qquad
 \widehat\mu(Q)\ge R+a_F-B_N/2 .                                  \tag{11}
$$

When every $p\mid N$ is ramified in $F$ or lies below a mark, $\log\operatorname{rad}N\le d(\delta_F+R)$. By the elementary Mertens estimate $\sum_{p\le x}\log p/p=\log x+O(1)$ and convergence of $\sum_p\log p/(p(p-1))$, splitting at $x=2+\log\operatorname{rad}N$ gives

$$
B_N\le \log(2+\log\operatorname{rad}N)+O(1)
      \le \log(2+d(\delta_F+R))+O(1)
$$

under this support condition. The last bound is allowed to depend on $d$.

The order of the logarithmic loss cannot be removed in general. Let $F=\mathbf Q$, $N=\prod_{p\le x}p$, $\Gamma=(N)$, and take the direct sum $W$ of the components in §6 for which $m$ omits at least one prime in $(\sqrt x,x]$. The complementary proportion of the rank is

$$
u=\prod_{\sqrt x<p\le x}(1-1/p)=\tfrac12+o(1)
$$

by Mertens' product theorem. Conditionally on the complement, each prime in this interval contributes $-\log p/(p-1)$ to $b_{N,m}$ and smaller primes still have mean zero. As the unconditional mean is zero,

$$
\widehat\mu(W)-R
     =\frac{u}{2(1-u)}\sum_{\sqrt x<p\le x}\frac{\log p}{p-1}
     =(\tfrac14+o(1))\log x .
$$

The proportion tends to $1/2$. By the prime number theorem $R=\log N\sim x$. The example is an obstruction to a uniform additive constant for subspaces of positive density at simultaneous levels with varying marks. It does not obstruct an $\varepsilon R+O_\varepsilon(1)$ allowance.

## 8. Scope

For a single prime the calculation gives unconditional positivity for every quotient of the actual global trace dual and a sharp upper bound for every subspace, even with wild local ramification. The inverse system from the trace-dual note therefore has finite-stage slope constraints with a prescribed metric. The estimate uses the fraction of the full rank carried by a subspace, and a single direction may evade any uniform upper bound. In particular it would be invalid to use the mean degree to bound a rank-one evaluation or a geometric modification without controlling its induced metric. These results do not construct the required comparison with the moving point, prove a global Vojta inequality or identify an absolute-shtuka trace formula.

[Simultaneous estimate](64a-qwitt-simultaneous.md) · [Checkpoint and checks](../../checkpoints/CP-IR62-qwitt-slopes.md)
