# IR62a — Simultaneous q-Witt slope bounds independent of field degree

**F0.7, F0.7a, BN-02, BN-01.** This note strengthens [the prime-power and general-list bounds](64-qwitt-slopes.md) using the actual incidence maps of [the marked trace construction](58-qwitt-trace.md). In particular all quotient slopes are nonnegative for arbitrary composite levels. The argument estimates the cost of the missing cyclotomic congruences by the valuations of Plücker coordinates. It uses no global conjectural inequality. Independent review is pending.

## 1. Statement

Use the notation and the sum over field embeddings of the mean-square cyclotomic metric in [the slope note](64-qwitt-slopes.md), §§1–2. In particular $F$ is a number field of degree $d$, $\Gamma$ is a nonzero integral ideal, $R=d^{-1}\log\mathrm N\Gamma$ and $\delta_F=d^{-1}\log|\operatorname{disc}F|$. The mark at $v$ is $\epsilon_v=\operatorname{ord}_v(\Gamma)$. Set

$$
c_p=\sum_{v\mid p}f_v(e_v-1+\mathbf1_{\epsilon_v>0}),\qquad
 \Lambda_N=\frac1d\sum_{p^j\parallel N}
       c_p\frac{1-p^{-j}}{p-1}\log p,\qquad
 \Lambda_\infty=\frac1d\sum_p c_p\frac{\log p}{p-1}.
$$

Sums over $p^j\parallel N$ use $j\ge1$. Also put

$$
A_N=\frac1d\sum_{p\mid N}\sum_{v\mid p}
           f_v\min\!\left(\epsilon_v,\frac{e_v}{2(p-1)}\right)\log p .
$$

**Theorem.** For every $F,\Gamma,N$ and every nonzero quotient $Q$ and nonzero subspace $W$ of $\mathscr D_N$, with the actual quotient and induced metrics, one has

$$
\begin{aligned}
 \widehat\mu(Q)&\ge R-A_N\ge0,\\
 \widehat\mu(W)&\le\mu_{\max}(\Gamma^*)+\frac{\Lambda_N}{2\rho}
                 \le\delta_F+R-a_F+\frac{\Lambda_N}{2\rho},
                 \qquad \rho=\frac{\dim W}{dN}.
 \end{aligned} \tag{1}
$$

The inequalities hold after arbitrary ordinary finite scalar extension. Here $\Gamma^*=\mathfrak D_F^{-1}\Gamma^{-1}$ and $a_F\ge0$ is as in the slope note. The costs satisfy

$$
A_N\le\min(R,\Lambda_\infty/2),\qquad
 \Lambda_N\le\Lambda_\infty\le\log(2+\delta_F+R)+O(1)              \tag{2}
$$

with an absolute constant. In particular the upper bound for $\rho$ bounded below by a positive constant is $\delta_F+R+O_\rho(\log(2+\delta_F+R))$ independently of the degree, the primes used and the cyclotomic exponents.

The lower bound is attained for $F=\mathbf Q$, $\Gamma=(\operatorname{rad}N)$ by the primitive $N$ quotient, by §6 of the slope note. Its §7 shows logarithmic losses can occur also above $\delta_F+R$ at a fixed positive proportion of the rank. The prime-power entropy bound in that note is sharper for some ranks.

To check (2), observe that $0\le c_p\le d$, $\sum_p c_p\log p\le d(\delta_F+R)$ by the lower bound $d_v\ge e_v-1$ on the local different exponent, and $c_p\ge\sum_{v\mid p,\,\epsilon_v>0} f_v e_v$. Split the sum for $\Lambda_\infty$ at $x=2+\delta_F+R$. The terms up to $x$ are bounded by $\log x+O(1)$ by Mertens' estimate for $\sum_{p\le x}\log p/p$ and the convergence of $\sum_p\log p/(p(p-1))$. The tail is at most $(\delta_F+R)/(x-1)$.

## 2. Invariant subspaces suffice

The lattice $\mathscr J_N$ is preserved by multiplication by $q$ and by $q\mapsto q^u$ for $u\in(\mathbf Z/N)^\times$. Indeed the first assertion is the group-ring module property. The second follows on the local generators $q^a V_p^{j-r}\tau_r(y)$, since the non-monomial factor is constant on each cyclotomic layer. Both are isometries of (2) in the slope note and preserve $\mathscr D_N$ as well, by duality.

For a real $b$ consider the maximum of $\widehat{\deg}(Z)-b\dim Z$ over subspaces of one of these lattices, including zero. Over any fixed finite normal extension it exists by Plücker coordinates and Northcott's theorem. The degree inequality for sums and intersections in Lemma 1 of the slope note gives a unique largest maximizing subspace. This subspace is Galois invariant and descends to $\mathbf Q$. It is invariant under both sets of isometries. Consequently any affine upper bound of slope $b$ on degrees of invariant rational subspaces, valid also for zero, holds for all subspaces after every ordinary finite extension.

The invariant rational subspaces in the rational group algebra with $F$ coefficients are of the form

$$
Z=\bigoplus_{m\mid N} U_m\otimes_{\mathbf Q}\mathbf Q(\zeta_m),
 \qquad U_m\subseteq F\ \text{a rational subspace},\quad k_m=\dim U_m .
                                                                    \tag{3}
$$

Invariance under $q$ gives the cyclotomic summands and their field actions, and the units modulo $N$ surject onto the Galois group of each summand, giving descent. This decomposition is rational and orthogonal at infinity. We measure its integral congruences explicitly below.

Use either $I=\Gamma$, $P=\mathscr J_N$, or $I=\Gamma^*$, $P=\mathscr D_N$. Put $L_m=U_m\cap I$, a saturated sublattice of $I$, and

$$
B(Z)=\bigoplus_{m\mid N} L_m\otimes O_m,\qquad O_m=\mathbf Z[\zeta_m].
$$

The inclusion $P\cap Z\subseteq B(Z)$ for $\mathscr J_N$ follows from the generator ghosts. The corresponding inclusion for $\mathscr D_N$ is proved in §3. Write $i_p(P,Z)$ for the local index length in $B(Z)$ over $\mathbf Z_p$. The actual degree is

$$
\begin{aligned}
 \widehat{\deg}(P\cap Z)
 &=\sum_{m\mid N}\varphi(m)\widehat{\deg}(L_m)\\
 &\quad+\tfrac12\sum_{p^j\parallel N}
         \big(H_p(Z)+T_p(Z)-2i_p(P,Z)\big)\log p,\\
 H_p(Z)&=\sum_{m\mid N}\varphi(m)(j-v_p(m))k_m,\qquad
 T_p(Z)=\sum_{\substack{m\mid N\\p\mid m}}\frac{\varphi(m)}{p-1}k_m .
 \end{aligned} \tag{4}
$$

In fact the primitive lattice $L_m\otimes O_m$ has its sum-of-squares norm scaled by $1/\sqrt N$. Its degree contributes $\varphi(m)\widehat{\deg}(L_m)$ and a correction $\varphi(m)k_m(\log N-\Delta_m)/2$, by the cyclotomic discriminant formula in Lemma 1 of the slope note. The latter correction gives exactly $(H_p+T_p)\log p/2$ summed over primes. At $p\nmid N$ the primitive decomposition is integral and $i_p=0$.

## 3. Two ways to count the local index

Fix $p^j\parallel N$ and abbreviate $C=\mathcal O_F\otimes\mathbf Z_p$, $G=\Gamma\otimes\mathbf Z_p$, $G^*=\Gamma^*\otimes\mathbf Z_p$. Write $J_r,D_r$ for the products of the marked local lattices at $v\mid p$. They are dual under the coefficient trace pairing at level $p^r$. For $m=p^r n$, $(n,p)=1$, the factor $O_n\otimes\mathbf Z_p$ is an independent tensor factor of rank $\varphi(n)$, since $R_{N/p^j}$ splits into these factors over $\mathbf Z_p$. It suffices to do the following calculations for each $n$ and multiply lengths by $\varphi(n)$. This just uses that the integral intersection of a lattice with a subspace commutes with tensoring by a finite free scalar factor, as is seen in a basis.

For a lattice inside a product of the primitive layers, take the increasing filtration by support in layers $0,\ldots,r$. Its index in the product of the receiving lattices is the sum of indices of the successive projected $r$-th lattices. This follows by the determinant of a block triangular basis, or by the exact sequences of the projections. The same holds for the opposite filtration by support in layers $r,\ldots,j$. These statements apply to $P\cap Z$ with the respective receiving lattices $L_{p^rn}\otimes O_{p^r}$ localized at $p$.

**First bounds.** One has

$$
i_p(\mathscr J_N,Z)\ge H_p(Z),\qquad
           i_p(\mathscr D_N,Z)\ge T_p(Z).                          \tag{5}
$$

For the ideal, an element supported in layers through $r$ lies in $V_p^{j-r}J_r$ by the strict sequences of the trace-dual note. Its projection to $r$ is divisible by $p^{j-r}$ in $G\otimes O_{p^r}$. Since $L_{p^rn}$ is saturated the same divisibility holds in the receiving lattice. The first filtration gives $H_p$.

For the dual, $F_p^{j-r}$ maps $D_j$ to $D_r$. At $r=0$ the receiving lattice is $G^*$. For $r>0$ put $\xi_r=\zeta_{p^r}^{p^{r-1}}-1$. The lattice $J_r$ contains all vectors supported on the top with top value in $G\otimes\xi_r O_{p^r}$, by multiplying a top lift by $q^{p^{r-1}}-1$. The trace dual of the cyclotomic integer lattice satisfies

$$
p^r O_{p^r}^*=\xi_r O_{p^r}                   \tag{6}
$$

over $\mathbf Z_p$, by differentiating $\Phi_{p^r}$ at its primitive root and using the monogenic different formula. Testing the dual against these top vectors with the normalized factor $1/p^r$ forces its top to be in $G^*\otimes O_{p^r}$. This proves the integral inclusion needed in (4). If all lower components vanish, one may test against the entire top projection $G\otimes O_{p^r}$, so (6) forces the top into $G^*\otimes\xi_r O_{p^r}$. The index of $\xi_r O_{p^r}$ has length $p^{r-1}$, the norm exponent of $1-\zeta_p$ in this extension. The opposite filtration now gives $T_p$ since $p^{r-1}=\varphi(p^r)/(p-1)$.

**Second bound for the dual.** One has

$$
i_p(\mathscr D_N,Z)\ge H_p(Z)-
       \sum_{m\mid N}\varphi(m)(j-v_p(m))\min(k_m,c_p).             \tag{7}
$$

Indeed, let an element $z\in D_j$ be supported on layers through $r$. On every unmarked factor $v$ write $U_v$ for the maximal unramified integer subring of $C_v=\mathcal O_{F_v}$. The map

$$
\theta:G^*\to\prod_{\substack{v\mid p\\\epsilon_v=0}} U_v
$$

is given by relative trace to those subrings, omitting the marked factors. It is surjective, since the inclusion of $U_v$ in $C_v$ is saturated and the absolute codifferent of $U_v$ is $U_v$. The target has rank $d-c_p$.

Testing $z$ against the unramified q-Witt orders on the unmarked factors gives

$$
\theta(F_p^{j-r}z)\in
        p^{j-r}\prod_{\substack{v\mid p\\\epsilon_v=0}} W_r(U_v).
                                                                    \tag{8}
$$

In fact those orders lie in $J_j$ and project onto the orders at level $r$. Pairing on the supported layers has the extra normalization $p^{r-j}$, and the unramified orders are self-dual by the trace-dual theorem. This proves (8). It implies divisibility by $p^{j-r}$ after applying $\theta$ to the top of the truncation. The reduction of $\theta$ on $L_{p^rn}$ has rank at least $(k_{p^rn}-c_p)_+$ by saturation and the kernel dimension on the full reduction. Such a number of independent coordinates impose divisibility of index length at least $(j-r)(k_{p^rn}-c_p)_+$ before tensoring with the cyclotomic factor, by a unit minor. The increasing filtration proves (7).

Adding the two dual estimates (5), (7) and using

$$
\sum_{m\mid N}\varphi(m)(j-v_p(m))
   =N\sum_{a=1}^j p^{-a}=N\frac{1-p^{-j}}{p-1}
$$

in (4) gives

$$
\widehat{\deg}(\mathscr D_N\cap Z)
      \le \mu_{\max}(\Gamma^*)\dim Z + dN\Lambda_N/2 .
$$

By §2 this holds for all subspaces after ordinary finite extension. Lemma 2 of the slope note now gives the upper bound in (1).

## 4. The reverse bound for the ideal

For each $m\mid N$ put $L=L_m\subseteq\Gamma$, $k=k_m$. For $p^r\parallel m$ with $r\ge1$, define for $1\le s\le r$

$$
x_s=\dim_{\mathbf F_p}\ker\big(
       L/pL\to G/pG,\quad y\longmapsto y^{p^s}\big),\qquad x_0=0.
$$

This map is linear. Binomial cross terms are in $pG$ since $G$ is an ideal, and changes of lifts by $pL$ have the same property. The kernels are increasing and the index-zero kernel is zero by saturation. Define

$$
E_{p,m}=\sum_{s=1}^r (x_s-x_{s-1})\frac{p^{1-s}}{2(p-1)}
 \quad (p\mid m),\qquad E_{p,m}=0\quad (p\nmid m).                  \tag{9}
$$

We claim the opposite filtration gives

$$
i_p(\mathscr J_N,Z)\ge T_p(Z)
                    -2\sum_{m\mid N}\varphi(m)E_{p,m}.             \tag{10}
$$

For this, use the actual top incidence map

$$
\alpha_r:G\otimes O_{p^r}\longrightarrow J_{r-1}/pJ_{r-1},\qquad
      y\longmapsto\tau_{r-1}(y^p)\bmod pJ_{r-1}.
$$

It is defined by lifting the top to $J_r$ and applying $F_p$ modulo $pJ_{r-1}$, and extended linearly in $q$. The ambiguity is $V_p J_{r-1}$, whose projection is $pJ_{r-1}$. Its kernel consists exactly of the top values admitting a lift with zero lower layers. In the opposite filtration an element vanishing on layers below $r$ projects under $F_p^{j-r}$ to such a top-only lift. Hence its $r$-th index is at least the dimension of the image of $\alpha_r$ restricted to $L\otimes O_{p^r}$ locally at $p$.

In $J_{r-1}/pJ_{r-1}$ this image contains all $q$-multiples of

$$
V_p^{s-1}\tau_{r-s}(y^{p^s}),\qquad
             1\le s\le r,\quad y\in L\otimes\mathbf Z_p .         \tag{11}
$$

Indeed start at $s=1$ and successively multiply by $\Phi_{p^{r-1}},\Phi_{p^{r-2}},\ldots$, using $\Phi_{p^b}\tau_b(y)=V_p\tau_{b-1}(y^p)$. In the strict $V_p$ filtration modulo $p$ the classes (11) lie in successively deeper steps. At the $s$-th associated quotient their span has dimension $\varphi(p^{r-s})(k-x_s)$, since it is the span of $y^{p^s}$ in $G/pG$ tensored with the entire cyclotomic factor modulo $p$. Strict exactness survives reduction because the top quotients are free. The image rank is therefore at least

$$
\sum_{s=1}^r\varphi(p^{r-s})(k-x_s)
     =p^{r-1}k-\sum_{s=1}^r p^{r-s}(x_s-x_{s-1})
     =p^{r-1}k-2\varphi(p^r)E_{p,m}.
$$

Multiplying by $\varphi(n)$, $m=p^r n$, and summing proves (10).

Adding the ideal estimates (5), (10) in (4) leaves

$$
\widehat{\deg}(\mathscr J_N\cap Z)
   \le\sum_{m\mid N}\varphi(m)\left(
        \widehat{\deg}(L_m)+\sum_{p\mid m}E_{p,m}\log p\right).
                                                                    \tag{12}
$$

The quantity in parentheses is now a problem on an ordinary lattice in the field $F$, retaining the actual reductions of its vectors.

## 5. Plücker coordinates absorb the incidence loss

For any $m$ and $L=L_m$ of positive rank $k$ choose an integral basis $y_1,\ldots,y_k$. The $d$ rows of their field embeddings span the dual, so choose $k$ rows with a nonzero determinant $D$. It belongs to a finite Galois splitting field $K$ of $F$. At each infinite embedding of $K$, the resulting determinant is another embedding minor, of absolute value at most $\operatorname{covol}L$ by Cauchy–Binet with the sum-of-squares metric. The product formula gives a lower bound for $\log\operatorname{covol}L$ by the sum of the mean finite valuations of $D$ times $\log p$, with valuations normalized by $v_p(p)=1$.

At $p\mid m$ choose a $\mathbf Z_p$-basis of $L\otimes\mathbf Z_p$ reducing to a basis adapted to the increasing kernels in §4. This only multiplies the determinant by a $p$-adic unit. For a column first in the kernel at step $s$ assign the cost

$$
b_\ell=p^{1-s}/(2(p-1))\le p^{-s}.
$$

For a column outside all the kernels assign zero. These costs sum to $E_{p,m}$, and all are at most $a_p=1/(2(p-1))$. When $p\nmid m$ use zero for all costs and $a_p=0$.

At a fixed embedding in $\overline{\mathbf Q}_p$, consider a row inducing the place $v$ of $F$. Every entry in that row has valuation at least $\epsilon_v/e_v$. For a column first killed at step $s$ the defining inclusion $y_\ell^{p^s}\in pG$ also gives valuation at least $p^{-s}$ in every row. Thus the entry in row $v$ and column $\ell$ has valuation at least

$$
b_\ell+(\epsilon_v/e_v-a_p)_+.
$$

Each term of the determinant uses every row and column once. Taking the valuation of the sum preserves this lower bound added over rows and columns. Averaging over embeddings $K\to\overline{\mathbf Q}_p$, each fixed row runs through the local places with proportions $e_v f_v/d$. The mean valuation of $D$ is at least

$$
E_{p,m}+\frac{k}{d}\sum_{v\mid p} f_v(\epsilon_v-e_v a_p)_+ .
$$

Consequently

$$
-\widehat{\deg}(L)=\log\operatorname{covol}L
     \ge \sum_{p\mid m}E_{p,m}\log p +k(R-A_m)
     \ge \sum_{p\mid m}E_{p,m}\log p +k(R-A_N).                    \tag{13}
$$

This argument needs only one nonzero Plücker coordinate and its conjugates. It does not assume that the full decomposition into cyclotomic components splits integrally.

Substitute (13) in (12). The result is
$\widehat{\deg}(\mathscr J_N\cap Z)\le-(R-A_N)\dim Z$.
The invariant maximum argument of §2 extends this to all subspaces. Dualizing gives the claimed lower bound for every quotient of $\mathscr D_N$, completing the proof.

## 6. Consequence and scope

With the actual q-Witt incidences and a fixed Parseval metric, the normalized logarithmic base degree $\delta_F+R$ controls every positive-density subspace up to a logarithmic error, while all quotient slopes have a nonnegative lower bound. Thus for fixed $\rho>0$ and $\eta>0$ the upper estimate is at most $(1+\eta)(\delta_F+R)+O_{\rho,\eta}(1)$, uniformly in the level and the field. The geometric comparison would still need to realize a sufficiently large family of directions carrying the moving height with controlled norms, or compensate its rank loss. Nothing here identifies an arbitrary arithmetic line with such a family. The single-line example in the slope note prevents dropping the rank condition from this upper estimate.

## 7. Exact checks

Run `python3 -B computations/CP-IR62/check_slopes.py` at the repository root. [The script](../../computations/CP-IR62/check_slopes.py) imports the cyclic reduction formulas of [IR55](../../computations/CP-IR55/check_qwitt.py). The script constructs the actual inclusion matrix of the marked ideal in primitive coordinates from the ghosts of $q^a V_p^{j-r}\tau_r(y)$. The reverse test for the dual uses the scalar cyclotomic trace matrix given by the Ramanujan sums and the field basis trace-dual to the marked basis. Indices are computed independently by elimination modulo $p^j$. Indeed $p^j$ times the receiving primitive lattice lies in the ideal, as $p^r$ times a top value can be lifted on its single layer using (6) or the top-annihilating factor, then placed at level $j$ by $V_p^{j-r}$. For the dual the image of the scalar tests multiplied by $p^j$ modulo $p^j$ measures exactly the integral pairing defect.

The test covers $p=2,3,5,7$, $1\le j\le4$, $1\le e\le9$, total local rank $dp^j\le48$, integer rings defined by $\pi^e=p(1+u\pi)$ for $u=0,1$ with $u=0$ in degree one, and all mark orders in $\{0,1,2,4,\lceil e/(p-1)\rceil\}$. The product cases adjoin two rational factors, one simply marked and one unmarked, subject to the same rank limit. Each of the 834 local products and levels is tested on 18 choices of subspaces in the individual cyclotomic layers, including single whole layers and flags in integral unimodular bases with seed 20261212. The two dual and two ideal bounds (5), (7), (10) passed all 15012 paired comparisons with Python 3.12.14. In 9667 cases at least one reverse index required a correction. The script checks the exact split indices of §6 of the slope note whenever the local splitting hypothesis holds, and strict loss in the top-only ideal index whenever it fails. These finite computations concern the local congruences. The uniform global assertions follow from the proofs above.

[Primitive filtration](64-qwitt-slopes.md) · [Checkpoint](../../checkpoints/CP-IR62-qwitt-slopes.md)
