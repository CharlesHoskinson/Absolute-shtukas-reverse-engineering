# IR58 — One residue direction for every tensor power over varying fields

**BN-01, BN-02 and BN-09.** We prove a transfer from an all-field scalar logarithmic determinant estimate to a simultaneous estimate for every algebraic subspace of every tensor power. The bound uses the actual lattice change on the plane. At a finite prime it only uses one linear functional over the residue field, even when the point field is wildly ramified. The proof also gives a basis of the tangent space over the point field with simultaneous integrality and archimedean bounds. No symmetric power of degree equal to the field degree occurs in the argument.

**Status.** The transfer and the local lattice statements below are proved on the indicated classical geometric inputs, pending review. Applying the transfer with [IR54](56-polynomial-masks.md) is conditional on the December inputs listed there. We do not assume the subspace or tangent bounds of the December preprint. The [IR51 tensor calculation](../../checkpoints/CP-IR51/vojta/03-euler-tensors.md) had a bounded-degree input of that kind. Here the input is scalar, with a field cost retained through the proof. Our output is qualitative.

## 1. The transfer

Use absolute heights and normalized degrees as in [IR47](49-logarithmic-lines.md). Allow a collection of number fields $F\subset\overline{\mathbf Q}$ with costs $G_F\ge1$. A field can occur with several different costs, indexed by auxiliary data. Put $d=[F:\mathbf Q]$ and $\delta_F=d^{-1}\log|\operatorname{disc}F|$.

**Scalar hypothesis.** For every fixed number field $K$, smooth geometrically integral projective $Y/K$ with reduced strict normal crossings boundary $B$, ample $H$ and $\eta>0$, there is a proper closed exceptional locus, independent of the field and the auxiliary data, such that outside it

$$
h_{K_Y+B}(y)\le N^{(1)}(B,y;FK)+\eta h_H(y)+O(G_F)
                   \qquad (y\in Y(FK)).                              \tag{S}
$$

The implied constant may depend on the fixed data. The compositum with a **fixed** $K$ permits the use of resolutions, geometric components and rational images over algebraic constants. All counts can omit fixed finite sets of places. It is enough to have (S) through dimension $a+\lfloor a^2/4\rfloor$ in the following theorem.

Let $X/k$ be smooth proper integral of dimension $a>0$, $D$ a reduced normal crossings divisor and $A$ big. Take $k\subset F$ in the given family. At $P\in(X\setminus D)(F)$ write

$$
E=P^*\Omega^1_X(\log D).
$$

Take Hermitian metrics and model lattices $E_v^0$ at the finite places, allowing bounded adelic changes. Outside a fixed finite set take smooth models with normal crossings over an unramified base and retain all contacts. At a contact place $v$, on an étale branch chart write $t_i(P)=\pi_v^{n_i}u_i$, with $u_i$ a unit. Set

$$
\rho_v=\sum_i n_i\,\mathrm{res}_i:E_v^0\longrightarrow\kappa_v,
          \qquad E_v^\rho=\ker\rho_v .                               \tag{1}
$$

The integer multiplicities are taken in the residue field. Ordinary differentials give zero. This functional descends under unramified extension of the chart, since changes of branch equation by a unit add ordinary differentials. At omitted places and away from contacts put $\rho_v=0$. Keep the metrics at infinity. Denote the resulting bundle by $E^\rho$. Its local change is either zero or multiplication of one coordinate by $\pi_v$. In particular several branch residues can cancel on a given plane.

For any finite extension $L/F$ use **scalar extension of these lattices**. For a $t$-plane $W\subset E_L^{\otimes m}$, $m,t\ge1$, define

$$
\mathcal R_m(P,W;F)=\frac{1}{[L:\mathbf Q]}\sum_{w\ {\rm finite}}
      \log Nw\;\ell_{\mathcal O_w}
   \frac{W_w\cap(E_w^0)^{\otimes m}}
        {W_w\cap(E_w^\rho)^{\otimes m}} .                            \tag{2}
$$

The sum is unchanged on further extension by flatness and the local degree formula. Formula (1) is computed over the stated point field $F$. Recomputing it over a ramified extension can change the functional.

**Theorem 1.** Assume (S). For every $\epsilon>0$ there is one proper closed locus $Z\subset X$, containing $D$, and a bound

$$
B(P,F)=\epsilon h_A(P)+C G_F\ge0
$$

outside $Z$, with the following simultaneous properties.

**Subspaces.** For every $P\in(X\setminus Z)(F)$ and every algebraic plane $U\subset E_{\overline{\mathbf Q}}$,

$$
\widehat{\deg}_{E^\rho}U=
        \widehat{\deg}_E U-\mathcal R_1(P,U;F)\le B(P,F).           \tag{3}
$$

In particular for $F$-rational $U$ its charge counts just the primes where (1) is nonzero on the reduction of its saturated lattice.

**A short basis.** There is an $F$-basis $v_1,\ldots,v_a$ of $E^\vee$ integral in the dual of $E^\rho$ at every finite place, with

$$
\sum_{i=1}^a\log^+\max_\sigma\|v_i\|_\sigma
         \le B'(P,F):=B(P,F)+\tfrac a2\delta_F+C_a .               \tag{4}
$$

In a good model the allowed pole is simple, with residue in the span of (1). The basis lies in the unmodified dual lattice wherever the functional vanishes.

**Tensor powers.** For every $m\ge1$, $\mathrm{GL}(E)$-stable subspace $V\subset E_{\overline{\mathbf Q}}^{\otimes m}$ and $t$-plane $W\subset V$, one has

$$
\begin{split}
 \widehat{\deg}_{E^{\otimes m}}W
       &\le\mathcal R_m(P,W;F)+c_t(V)B'(P,F),\\
 \mathcal R_m(P,W;F)
       &\le c_t(V)\mathcal R_1(P,E;F)
           \le c_t(V)N^{(1)}(D,P;F).
 \end{split}                                                       \tag{5}
$$

Here $c_t(V)$ is the sum of the $t$ largest exponents of $\operatorname{diag}(z,1,\ldots,1)$ on $V$, with multiplicity. For the entire tensor power the weight $b$ occurs $\binom mb(a-1)^{m-b}$ times, with the usual convention for zero powers. For $\bigwedge^m E$ one has $c_t=\min(t,\binom{a-1}{m-1})$. We use induced tensor lattices and metrics on the representations in (5).

The count in (5) uses the same model and omissions. For arbitrary fixed Weil functions bounded changes are absorbed in the constant after division by $c_t(V)$. The locus can be fixed before the choice of omitted places, height representatives, $F,L,m,V,t,W$. All statements include extensions defining the planes of arbitrarily large degree. The constants for fixed (S), geometry and tolerance are independent of those parameters.

**Conditional consequence.** By IR54 one may take for every fixed $\eta>0$

$$
G_F=d^\eta(1+\delta_F)
$$

or, with the parameters and field presentation of IR54 (B),

$$
G_F=\big(B_{K_0}+[F:K_0]^{1/b}\mathcal L_F+L_0^2\big)L_0^2 ,
$$

where $b$ denotes the fixed integer called $a$ there and $L_0$ its logarithmic parameter. Indeed the presenting subfield $K_0$ stays available after compositum with any fixed $K$, the relative degree increases by at most $[K:\mathbf Q]$, and $\delta_{FK}\le\delta_F+\delta_K$. The latter inequality follows by divisibility of the different under base change, or by applying the local different bound at the finitely many primes ramified in $K$ for a bound $\delta_F+O_K(1)$. Thus (4) and (5) have the same order of field cost as (3). In particular all these assertions hold conditionally with polylogarithmic dependence on the degree and linear dependence on $1+\delta_F$ for the cyclotomic and radical families specified in IR54. Our simultaneous tensor assertion goes beyond what is needed for the scalar height statement. It does not give a new general polylogarithmic estimate by itself.

## 2. A geometric consequence of the scalar hypothesis

Here is the form of the slope argument needed with varying fields. Consider a generic sequence $y_n$ on a smooth geometrically integral projective $Y$ over $\overline{\mathbf Q}$. Thus it eventually avoids each proper closed subset. The points are defined over $F_nK$ for a fixed number field $K$, and we have a scale $H_n\to\infty$ such that an ample height is $O(H_n)$ and $G_{F_n}=o(H_n)$. Use the enlarged point fields $F_nK'$ when a fixed extension $K'/K$ is needed for a model, divisor or rational map. Normalized reduced counts are unchanged up to $O_{K'}(1)$ in this operation. Indeed away from finitely many rational primes this is unramified base change, and at each rational prime the total reduced count is at most $\log p$.

Take the diagonal limits of [IR50 §2](52-degree-descent.md) on all fixed smooth projective birational models over $\overline{\mathbf Q}$,

$$
\alpha(M)=\lim h_M(y_n)/H_n,\qquad
 b(B)=\lim N^{(1)}(B,y_n)/H_n .
$$

Here $M$ is a line bundle, $B$ a reduced divisor. There are countably many choices. We lift the generic sequence to the common isomorphism open for each fixed model. Heights there are $O(H_n)$ by rational presentation and projectivity. For effective $G$ one has $b(G_{\rm red})\le\alpha(G)$, also for any subcollection of the contacts. The limits on divisors are movable numerical classes, by positivity against effective divisors and the ample perturbation argument of IR50 §2. We use $b$ on unions. By (S), on every such model with strict normal crossings boundary $B$ and also on every dominant rational image of the sequence,

$$
\alpha(K_Y+B)\le b(B).                           \tag{6}
$$

This follows on applying (S) with arbitrary positive tolerance. When $Y$ changes we retain the same scale.

**Lemma 2.** Let $V$ be a subspace of the cotangent at the generic point and $\mathcal V$ its saturation in $\Omega^1_Y(\log B)$. Let $R_B(V)$ be the union of components of $B$ where this saturation has nonzero generic residue. Then

$$
\alpha(\det\mathcal V)\le b(R_B(V)).              \tag{7}
$$

Determinants of saturated sheaves are taken reflexively.

**Proof.** We spell out the inputs from IR50 §§3–4 to justify the change of fields and the use of a union. The difference of the two sides of (7) cannot decrease after a smooth birational modification and enlargement to a strict normal crossings boundary containing the full inverse support. Pullback followed by saturation gains an effective divisor. A new component with nonzero residue away from the inverse image of the old residual support must lie in that gain. Indeed the old determinant form is ordinary regular there, by regularity in codimension one and extension. A primitive generator of the new determinant with nonzero residue has a genuine logarithmic pole, since only one direction has nonzero residue and the remaining directions are independent tangentially by saturation. This proves monotonicity using $b(G_{\rm red})\le\alpha(G)$.

On the fixed model choose rational $0<\beta_E<1$ for each component with $\sum_E|\beta_E\alpha(E)-b(E)|<\xi$. The argument of IR50 (5)–(8) gives, for every subspace,

$$
\alpha(\det\mathcal V)-\sum_{E\subset R_B(V)}\beta_E\alpha(E)
                   \le 2\xi .                                      \tag{8}
$$

For precision, on the adapted Galois cover of Campana–Păun, Definition 5.1 and Lemma 5.2, the orbifold cotangent of coefficients $1-\beta_E$ imposes a factor $t^{e\beta_E}$ in the normal logarithmic direction at $x=t^e$. Off the prescribed boundary use ordinary pullback, including at the extra branch divisors. With the movable class measured by normalized pushforward, the degree for a subspace from the base is the left side of (8). Maximize this orbifold degree plus $\theta$ times rank on the cover, with $0<\dim(Y)\theta<\xi$. The largest maximizer exists by the boundedness and supermodularity argument of IR50 §3. It descends to the base by invariance under the deck group. In the present setting the data on the base are invariant under automorphisms of $\mathbf C/\overline{\mathbf Q}$, since divisor classes and their effective cone are obtained by spreading as in IR50 §2. The unique largest maximizer therefore descends to $\overline{\mathbf Q}(Y)$ by row reduction. The weights on distinct geometric components are allowed to differ.

If (8) fails, the maximizer is nonzero and proper by (6) and the union bound. It has strictly positive difference in (7). Its annihilator in the orbifold tangent has minimum slope at least $\theta$ and the complementary quotient has maximum slope at most $\theta$, by comparison with superspaces and subspaces. These give the two strict hypotheses of Campana–Păun, Theorem 1.4, as used in IR50. Algebraic integrability supplies a rational quotient whose differentials span the maximizer. First integrals can be chosen over $\overline{\mathbf Q}$ by the coefficient argument of IR50 §4. Resolve and use weak toroidalization over a fixed number field of definition, including the old boundary in the prescribed closed set. For the resulting toroidal map $g:(Y',B')\to(T,C)$ the saturated image is $g^*\Omega_T^1(\log C)$, since the logarithmic monomial matrix has full rank in characteristic zero. The residual support is exactly $(g^{-1}C)_{\rm red}$. Its count agrees with the count on the image off fixed primes. Applying (6) on $T$ contradicts monotonicity. This proves (8).

To pass to a union, fix an integer $M$. Subdivide the original boundary cones by blowing up strata until every nonzero integral contact vector of coordinate sum at most $M$ lies on a ray. As in IR50 §6, for one such vector blow up the intersection of its positive coordinates. Keep a smallest positive coordinate and subtract it from the others in the corresponding chart. The sum decreases while there is more than one positive coordinate, and subdivisions retain the earlier rays. There are only finitely many vectors. On the refined smooth model the primes still having multiple contact had original total contact $>M$, outside fixed primes. Their count divided by $H_n$ has limsup at most $\alpha(B)/M$, using the **original** boundary height. At most $\dim Y$ components meet. Thus (8) on this refinement bounds its difference in (7) by $3\xi+(\dim Y)\alpha(B)/M$. Use monotonicity to return to the original model and let $\xi\to0$, $M\to\infty$. $\square$

## 3. From generic residues to the actual residue at a point

Generic nonvanishing along a divisor does not guarantee nonvanishing at the reduction of a point. The following step is needed even for lines.

Suppose $f:Y\to X$ is dominant, $Y$ as in §2, with $B$ containing the reduced inverse image of $D$. Suppose a subbundle $\mathcal U\subset f^*\Omega^1_X(\log D)$ is given. Pull it to $\Omega^1_Y(\log B)$ by logarithmic differentials. The map has full generic rank on $\mathcal U$ by dominance and characteristic zero. Write $U_n$ for its original fiber plane at $P_n=f(y_n)$, with the original saturated lattices. We claim

$$
\alpha(\det\mathcal U)
       \le\liminf_n\mathcal R_1(P_n,U_n;F_n)/H_n                  \tag{9}
$$

when the pair of the point and plane is defined over $F_n$. To calculate over $F_nK'$ use that (1) is compatible with unramified extension, with a bounded difference at the finitely many other primes. Fixed models, vector bundles, maps and inclusions spread out after deleting finitely many primes. In particular the subbundle is saturated on the model fibers in use.

Choose $M\ge1$ and first make the boundary subdivision in the last paragraph of §2. Up to primes of limiting cost at most $\alpha(B)/M$ for the original $B$, every contact is with a **single** new component $E$, to order $1\le k\le M$. In fact the old vector of a contact with a ray is the order times the primitive ray, and every old vector of sum $\le M$ is now on such a ray. Omit also the fixed primes $p\le M$.

On this refined model the morphism from $\mathcal U$ to the log cotangent has a residue homomorphism

$$
r_E:\mathcal U|_E\longrightarrow\mathcal O_E .
$$

Let $Z_E\subseteq E$ be its zero scheme, allowing all of $E$. Use its ideal $\mathcal I_{Z_E}$ in the ambient variety. On a further smooth projective model principalize, for every $E$, the ideals

$$
\mathcal I_E+\mathcal I_{Z_E}^{\,M+1}.                 \tag{10}
$$

This can be done by dominating the finitely many blowups and taking a log resolution, isomorphic off the boundary. Give the new model the reduced total boundary $B'$. Keep the notation $\mathcal U$ for its bundle pullback.

At a retained single contact the actual functional on $U_n$ reduces to $k\,r_E(y_n\bmod v)$, by the logarithmic product rule. Indeed a boundary equation of $X$ pulls back to a monomial times a unit. The ordinary terms have zero residue. As $p>M$, the functional vanishes exactly when the reduction is in $Z_E$. If it vanishes, a local equation $x$ for $E$ generates (10) on the lifted trait, since every generator of the second summand has order at least $M+1>k$. The lifted closed point therefore lies in the chart of the blowup where $x$ generates (10). On this open the inverse image of $E$ maps into $Z_E$ set-theoretically, because every $(M+1)$st power from its ideal is divisible by $x$ there.

Consequently any component $E'$ of $B'$ through the lifted reduction in this case has zero generic residue on the pullback of $\mathcal U$. To see this work over the original single-component open. Its intersection with the indicated chart is open on $E'$, and at its generic point the residue is the order of $x$ along $E'$ times the pullback of $r_E$, which vanishes. This description also applies after spreading. Components with empty intersection on the generic fiber can only contribute over a fixed finite set of primes, by constructibility. The use of (10) avoids a contact simultaneously staying on a strict transform with nonzero generic residue.

Let $\mathcal V'$ be the saturation of the image in $\Omega^1(\log B')$. For an effective divisor $G$ we have

$$
\det\mathcal V'=(\det\mathcal U)(G).
$$

If the pullback of $\mathcal U$ has zero generic residue on $E'$ and the saturation has nonzero residue there, $E'$ occurs in $G$. This follows by reduction of the inclusion of same-rank lattices at its generic discrete valuation ring. Hence the union count for $R_{B'}(V)$ is covered by the actual nonvanishing events, the support of $G$, and the discarded contacts. At a retained contact with nonzero functional, (2) for the plane counts exactly one copy of the prime. Take a subsequence realizing the liminf in (9) if necessary. Lemma 2 gives

$$
\alpha(\det\mathcal U)+\alpha(G)
       \le b(R_{B'}(V))
       \le \liminf_n\mathcal R_1(P_n,U_n;F_n)/H_n
                   +\alpha(G)+\alpha(B)/M .
$$

Cancel $\alpha(G)$ and let $M$ increase. This proves (9). All resolutions in this argument were fixed before measuring the limiting count at their primes. The proof makes no assumption on the absolute ramification of a retained trait.

## 4. The moving plane and descent

First take $X$ projective and $D$ strict normal crossings. Work away from the closed subset where the big height fails to dominate a positive multiple of a fixed ample height up to a constant. This is possible by writing a multiple of $A$ as an ample plus an effective divisor. We may arrange a lower bound for $h_A$ there. For a fixed $P$ the function on all algebraic subspaces $U$ given by $\widehat{\deg}_{E^\rho}U$ is bounded above and supermodular. A frame comparison bounds degrees by a constant depending on $P$ minus a Plücker height. Supermodularity follows from saturation at finite places and orthogonal projection at infinity, as in IR50 §7. Both facts apply to the pulled-back modified lattices even over extensions ramified over $F$.

There is a unique largest maximizing subspace. Indeed choose the largest rank whose supremum equals the overall supremum. If it is below full rank, all larger ranks miss by a uniform positive gap. Two distinct subspaces of the chosen rank sufficiently close to the supremum then contradict supermodularity by taking their sum and intersection. A maximizing sequence in that rank is eventually constant. Full rank and rank zero cause no difficulty. Sums of maximizers again maximize. The largest maximizer is Galois invariant over $F$, so it is defined over $F$. Thus an upper bound uniform over $F$-planes and ranks, including zero, suffices for (3).

If (3) fails for fixed $\epsilon$, choose a generic sequence of points $P_n$ with $F_n$-planes $U_n$ of fixed positive rank $r$ such that

$$
\widehat{\deg}_E U_n-\mathcal R_1(P_n,U_n;F_n)
                   >\epsilon h_A(P_n)+nG_{F_n}.                    \tag{11}
$$

To see this enumerate proper closed subsets over the ground field, enlarge the exceptional set by a finite union at each step, and pass to a subsequence of fixed rank. On a geometrically reducible $X$ work on a fixed geometric component after a subsequence. A proper subset there of smaller dimension has a proper union of conjugates on $X$. Choose an ample height $H_n\ge1$ of $P_n$. On the relative Grassmannian of $r$-planes the height of the determinant of the tautological subbundle is $\widehat{\deg}_E U_n+O(1)$ in the induced Plücker metrics. Its inverse tensored by a large fixed ample pullback is ample. Thus $\widehat{\deg}_E U_n\le C_0 H_n+O(1)$. By (11), $H_n\to\infty$, $G_{F_n}=o(H_n)$, and the lifted pairs have ample height $O(H_n)$.

Choose an irreducible closed subvariety over $\overline{\mathbf Q}$ of least dimension containing infinitely many pairs. The resulting subsequence is generic on it and it dominates the component of $X$. Resolve to a smooth projective $Y$ with boundary containing the reduced inverse image of $D$. The dimension is at most $a+r(a-r)$. The morphism to the Grassmannian supplies the subbundle $\mathcal U$ of §3. These constructions and the lifts on the isomorphism open use only a fixed extension of constants, so §2 applies. By the height identity the left side in (9) is $\lim\widehat{\deg}_E U_n/H_n$. This contradicts (11), since $\liminf h_A(P_n)/H_n>0$.

For smooth proper $X$ or general normal crossings take a smooth projective birational model with strict normal crossings reduced inverse boundary. On the isomorphism open, log pullback is generically invertible. It has bounded operator norms at all places with unit bounds at almost all finite places, by properness and spreading. At such places it carries the kernel in (1) into the upstairs kernel by the monomial rule, including at a crossing. Thus the original modified degree of a subspace is bounded above by the upstairs modified degree of its image plus $O(1)$, uniformly in the plane and field. At the remaining finitely many places a one-residue modification costs at most one $\log p$ per rational prime after normalization. The big line pulls back to a big line, and the image of the exceptional locus together with the excluded complement is proper. This proves (3). The same bounded-change argument gives the asserted independence from fixed omissions and choices of metrics, since only ranks through $a$ are used in (3).

## 5. A basis and all tensor powers

Let $\Lambda$ be the lattice in $E^\vee$ given by the finite duals of $E^\rho$. Regard it as a lattice of rank $ad$ over $\mathbf Z$ at infinity. Use the maximum of the Hermitian norms over the embeddings and let $\lambda_1\le\cdots\le\lambda_{ad}$ be its ordinary successive minima. Minkowski's second theorem gives

$$
\frac1d\sum_{j=1}^{ad}\log\lambda_j
       \le \widehat{\deg}E^\rho+\frac a2\delta_F+C_a .               \tag{12}
$$

Indeed in orthonormal coordinates with ordinary real and complex Lebesgue measure the covolume is
$2^{-ar_2}|\operatorname{disc}F|^{a/2}\exp(d\widehat{\deg}E^\rho)$, where $r_2$ counts complex pairs. The unit body is a product of real and complex balls of fixed dimensions $a,2a$. Thus the remaining normalized constants depend only on $a$.

Choose $v_i$ successively of smallest norm outside the $F$-span of the preceding vectors. If $b_i=\max_\sigma\|v_i\|_\sigma$, then $b_i\le\lambda_{(i-1)d+1}$ because the preceding span has rational dimension $(i-1)d$. Consequently $\sum_i\log b_i$ is at most the left side of (12). Let $T$ be spanned by the $v_i$ with $b_i<1$, using saturated lattices in the dual and the induced metrics. Their exterior product gives

$$
-\sum_{b_i<1}\log b_i\le\widehat{\deg}T .
$$

Indeed it is integral, and the archimedean volume is bounded by the product of those norms. Since $\widehat{\deg}E^\rho+\widehat{\deg}T=\widehat{\deg}_{E^\rho}T^\perp$ for the annihilator with induced metrics, (3) and (12) give (4). This argument controls the sum of the **positive** log norms by a single subspace bound. Charging a separate bound for each basis element would lose the weight coefficient below.

Take the dual tensor words in this basis. Their restrictions span $W^\vee$ over a field of definition of $W,V$. Select $t$ words whose restrictions are independent and wedge them. This is an integral functional on the determinant of $W$ with its lattice from $(E^\rho)^{\otimes m}$. At an archimedean embedding the operator norm is at most the product of the norms of the selected words by Hadamard's inequality. Each basis label $i$ occurs at most $c_t(V)$ times in their combined list. Indeed the selected words are still independent upon restriction to $V$, and words with a given count of label $i$ lie in the corresponding weight of the dual representation. Their number is bounded by that weight multiplicity. Permuting basis labels does not change the weight profile. The product formula on this nonzero determinant functional and (4) yield

$$
\widehat{\deg}_{(E^\rho)^{\otimes m}} W
                    \le c_t(V) B'(P,F).
$$

Restoring the original tensor lattice gives the first inequality of (5). This proof uses neither a tensor semistability conjecture nor the choice of a new exceptional set for each representation.

For clarity there is a direct local formula for the exact charge. Choose a basis of $E_v^0$ in which the first coordinate alone is multiplied by $\pi_v$ in $E_v^\rho$, when (1) is nonzero. After extension to $w\mid v$ in $L$, let $b_I$ be the total number of occurrences of this first coordinate in a selection $I$ of $t$ coordinate words of length $m$. Let $p_I$ be the Plücker coordinates of $W$ in this tensor basis, normalized by $\min_I v_w(p_I)=0$ with integral valuation. The local length in (2) is

$$
\max_{I:p_I\ne0}\{e_{w/v} b_I-v_w(p_I)\}.           \tag{13}
$$

Indeed in the modified tensor basis the valuations of the determinant coordinates decrease by $e_{w/v}b_I$. Multiplying a generator of the old determinant by the indicated valuation restores a primitive exterior vector. Over a discrete valuation ring this generates the determinant of the saturated intersection, by completion of a saturated basis to a basis. For every $I$ occurring in (13) the coordinate functionals are independent on $V$, so $b_I\le c_t(V)$ by the weight argument. Summing and using the local degree formula proves the remaining two inequalities of (5). At places where the functional is zero the whole charge is zero.

For the field cost in (5) there is also a version without the discriminant term of (4). Apply the filtration argument of [IR51](../../checkpoints/CP-IR51/vojta/03-euler-tensors.md) to (3) on the present bundle, using Gaudron–Rémond, Corollary 1.4(2), on the graded factors. It gives the first line of (5) with $c_t(V)B'(P,F)$ replaced by $c_t(V)B(P,F)+(tm/2)\log a$. Indeed (3) is exactly the required upper bound on the partial sums of slopes and the same weight calculation applies. Since the mean normal weight is $m/a$, one has $tm\le a c_t(V)$, so the added term divided by $c_t(V)$ is bounded in terms of $a$ alone. The proof via (4) gives an actual basis over $F$ and suffices for the stated applications.

For $V=E^{\otimes m}$, $t=a^m$, one has $c_t=ma^{m-1}$, the exact determinant coefficient. For a line in $\bigwedge^mE$ the coefficient is one. Formula (13) can be strictly smaller than the coefficient bound even when the point meets the boundary.

## 6. The actual absolute modification

The direction in (1) is intrinsic to the marked trait of IR47. At a contact place let $C=\mathcal O_{F_v}$, $\mathfrak m=(\pi)$, and let $f$ be the Eisenstein equation in that presentation. In the generator $d\log\pi$ the full logarithmic differential evaluation takes values in $C/(\pi f'(\pi))$. Ordinary functions differentiate into the submodule generated by $\pi$. The residue of $d\log(\pi^n u)$ is $n$. Thus reduction modulo $\mathfrak m$ gives precisely (1), even at a wild place. At an unmarked place take the zero residue, retaining the original lattice. Write $E^\theta$ for the kernel of **full** differential evaluation at compatible model places, with the original lattices at omitted places. Then

$$
E^\theta\subseteq E^\rho\subseteq E^0 .
$$

The first inclusion holds at an unmarked place as well. In particular (3) bounds the degree of every subspace in the full kernel, and the first inequality of (5) holds also with its larger actual charge. At tame primes the full evaluation agrees with the Euler functional of IR55 §6 up to the indicated unit and the inclusion of the ordinary differential target. The full kernel commutes with arbitrary extension of the trait by IR47 §3. Only unramified compatibility was needed for (1).

Here is a precise realization in the tower of [IR56](58-qwitt-trace.md). At a marked place its quotient is $S_j=D_j(1)/M_j$ at stage $j$, with

$$
S_j\twoheadrightarrow S_0=\mathfrak D_C^{-1}\mathfrak m^{-1}/C
      \longrightarrow S_0/\mathfrak m S_0 .
$$

The first map is $F^j$ and the second is reduction. Dividing the evaluation in the chosen frame by $\pi f'(\pi)$ identifies the last target with the one in (1). The changes of frame multiply by a unit and leave the kernel unchanged. The maps are linear over $M_j$ with action on the last two targets through $F^j:M_j\to C$. Denote the composite, in the chosen frame, by $b_j$.

In particular the fiber product of $E_v^0$ and $S_j$ over $\kappa_v$ via $\rho_v,b_j$ maps onto $E_v^0$, with kernel $\ker b_j$. Its projection to $S_j$ has kernel $E_v^\rho$ embedded by the zero second coordinate. These fiber products have surjective transitions by IR56. They retain the actual residue condition even where the order transition on functions is not onto. No choice of a splitting of the trace-dual tower is used. At the level of the framed disc in IR47, a basis adapted to (1) specializes the modification by the diagonal matrix $(T,1,\ldots,1)$ at a nonzero residue, and by the identity otherwise. Tensor powers specialize with the integer weights in (13). This describes actual specialized lattices, without asserting a canonical Frobenius lift of every moving plane.

For comparison, IR47's **derived** determinant includes the whole cokernel of differential evaluation. Its loss is $\delta_F+N^{(1)}$ for the given marks, even when the map has zero image. The charge (2) records only the part seen by the moving plane at the first residue level. At top rank (3) gives

$$
h_{K_X+D}(P)\le
   \frac1d\sum_{\rho_v\ne0}\log Nv+\epsilon h_A(P)+O(G_F).
$$

Hence (3) recovers the scalar inequality for the original fields. The argument does not derive (S) from the degree of the trace dual, and does not identify a cup on the original supported comparison.
