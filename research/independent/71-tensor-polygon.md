# IR69 — One slope polygon bounds every tensor test of the marked shtuka

The short tangent basis in [IR58](60-residue-tensors.md) costs half a log root discriminant per basis direction. That cost can be removed entirely from the estimate on tensor planes. We prove a more precise statement. A single arithmetic slope polygon of the original modified lattice controls the degrees of **all** planes in **all** tensor powers. The only loss depends on the ranks of the semistable pieces. For a filtration with rank-one pieces of decreasing slopes the tensor polygon is exact.

Here the tensor algebra is internal to the arithmetic bundle. The argument uses elementary invariant theory and does not use a global comparison for adelic tensors. On the [absolute modification of IR68b](70b-qwitt-boundary.md) the polygon, all charges and all the resulting bounds are invariant under arbitrary point-field extension. The geometric upper bound on the positive part of the polygon is still conditional where we use the scalar input of IR58. Independent review is pending.

## 1. Statement

Let $\bar E$ be a Hermitian projective lattice of rank $a$ over a number field $F$, with the usual Euclidean exterior norms, Hilbert tensor norms and integral exterior and tensor powers. All degrees are normalized by the absolute field degree. Use induced subspace metrics and saturated lattices, and quotient metrics and lattices on quotients. The degree of a subspace over $\overline{\mathbf Q}$ is calculated over any finite field of definition containing $F$. Write $P_E$ for the least concave majorant on $[0,a]$ of all the points

$$
(\dim U,\widehat{\deg}_{\bar E} U),
                     \qquad U\subset E_F .
$$

Write $\mu_1\ge\cdots\ge\mu_a$ for its successive slopes, each repeated by its horizontal length, and $r_i$ for the length of the entire constant-slope segment containing the $i$-th step. Put

$$
B_E=\max_{0\le j\le a}P_E(j)=\sum_i\mu_i^+,\qquad
 \xi(r)=\tfrac12\left(\log r+\frac{\log(r!)}r\right),
       \qquad \lambda_i=\mu_i+\xi(r_i).                    \tag{1}
$$

In particular $\xi(1)=0$ and $\xi(r)\le\log r$. The polygon does not change under extension of the field, as proved in §2.

Let $m\ge1$ and let $V\subset E_{\overline{\mathbf Q}}^{\otimes m}$ be a nonzero subspace stable under $\mathrm{GL}(E_{\overline{\mathbf Q}})$. Use the metric and lattices induced by the ambient tensor power. In any basis of $E$ take the diagonal torus weights $\alpha=(\alpha_1,\ldots,\alpha_a)$ of $V$ with their multiplicities. They are nonnegative integer vectors of sum $m$. Let $S_t(V,z)$ be the sum of the $t$ largest values $\sum_i\alpha_i z_i$ for this list and put $c_t(V)=S_t(V,(1,0,\ldots,0))$. The weight multiset is invariant under permutation of the basis.

**Theorem 1.** Every algebraic $t$-plane $W\subset V$ satisfies

$$
\begin{split}
 \widehat{\deg}_{\bar E^{\otimes m}} W
       &\le S_t(V,\lambda)\\
       &\le S_t(V,\mu)+mt\,\xi(a)\\
       &\le c_t(V)B_E+mt\,\xi(a)
           \ \le\ c_t(V)\big(B_E+a\xi(a)\big).
 \end{split}                                                \tag{2}
$$

For the full power $T=E^{\otimes m}$ the entire polygon satisfies, at integer $t$, with $l=\min(t,a^m-t)$,

$$
0\le P_T(t)-S_t(T,\mu)\le ml\,\xi(a).                      \tag{3}
$$

One can replace $a$ in $\xi(a)$ by the largest $r_i$ in both bounds. There is no degree-of-definition term or discriminant term. Formula (3) does not assert semistability of tensor products of arbitrary semistable bundles.

**Corollary 2.** At a good model point of [IR58](60-residue-tensors.md) use the logarithmic cotangent space with its original metrics $\bar E^0$ and either of the two modifications $\bar E^\circ=\bar E^\rho,\bar E^{\rm pr}$. Compute $\lambda,\mu,B$ on the modified lattice. Use the actual corresponding charge $\mathcal R_m^\circ$, on the chosen field for $\rho$ and on any point field for $\mathrm{pr}$. Then simultaneously

$$
\widehat{\deg}_{(\bar E^0)^{\otimes m}} W-\mathcal R_m^\circ(P,W)
       \le S_t(V,\lambda)
       \le c_t(V)B+mt\,\xi(a).                              \tag{4}
$$

In the primitive case the left side uses the single finite flat graph and mixed contractions of [IR68b, Theorem 2](70b-qwitt-boundary.md#4-every-tensor-plane-from-one-higher-graph). For either lattice the independent problem is now to bound $B$, the **largest subspace degree in tensor degree one over the point field itself**. If the scalar hypothesis (S) of IR58 is used, its conclusion (3) gives $B\le\epsilon h_A(P)+CG_F$ off the same exceptional locus. Inequality (4) then removes the separate $a\delta_F/2$ of IR58 (4)–(5) from the tensor bound. The cost already inside $G_F$ remains. No improvement to the short basis assertion over $F$ is inferred.

## 2. Arithmetic slope facts

For fixed rank, the subspace degrees are bounded above and the maximum is attained over the original number field. Indeed in a fixed frame the negative degree differs from the ordinary projective Plücker height by a bounded amount. Use Northcott's theorem. For subspaces $U,V$ one has

$$
\widehat{\deg} U+\widehat{\deg} V
       \le\widehat{\deg}(U\cap V)+\widehat{\deg}(U+V).
                                                               \tag{5}
$$

The map $V/(U\cap V)\to(U+V)/U$ is integral and an archimedean contraction, with the same generic rank on the two sides. Take its determinant and use additivity of degree for the induced metrics. For a real $c$, the function $\widehat{\deg}U-c\dim U$ therefore has a unique largest maximizer, since sums and intersections of maximizers again maximize it. The maximizers are nested as $c$ decreases. In fact if $c>c'$ and $U,V$ maximize for $c,c'$ respectively, use $U\cap V,U+V$ as competitors. By (5) their total value gains at least $(c-c')(\dim U-\dim(U\cap V))$, forcing $U\subseteq V$.

In a finite normal extension the largest maximizers are Galois stable by uniqueness and descend as subspaces. Saturation commutes with scalar extension of integer rings by flatness, and the degree is unchanged by the local degree formula. Taking a normal closure proves invariance of all the maxima and hence of $P_E$. This proves the assertion also for any fixed algebraic plane after adjoining its field of definition.

The vertices of $P_E$ are obtained by these largest maximizers, choosing slopes of supporting lines strictly between the adjacent slopes. They give a flag with quotients $\bar G_j$ of ranks $d_j$ and strictly decreasing slopes $\sigma_j$, repeated $d_j$ times in the list $\mu$. Each $\bar G_j$ is semistable over every finite extension. Indeed the inverse image of a subspace of slope greater than $\sigma_j$ would give a point above the polygon. This also proves that $B_E$ in (1) is attained at a subspace over $F$.

In a filtered Hermitian space, taking the associated graded of a subspace can only increase its degree when graded pieces use the subspace structures in the ambient quotients. This follows step by step from the integral contraction in (5). For later use consider a tensor filtration by product flags with an ordered list of weights on each factor, higher weights first. The span of tensor words of total weight at least $c$ is well defined by the flags. Its graded piece of weight $c$ is the orthogonal direct sum of the corresponding tensor products of graded pieces, with the direct sum lattice at finite places. To see this choose bases adapted to the flags, orthonormal at each infinite place and integral bases of the successive saturated summands at finite places. Changes of such splittings raise the weight in the off-diagonal terms. This proves the assertion, including ties in the total weight.

## 3. A determinant bound for a line in a product of semistable spaces

We give details to control both the finite integrality and the infinite norms in the invariant-theoretic step. Let $\bar D_i$ be semistable Hermitian spaces of ranks $b_i$ and slopes $\sigma_i$, $1\le i\le n$, and let $x\ne0$ be a vector of

$$
\mathcal T=\bigotimes_i D_i^{\otimes u_i}
$$

over an algebraic extension. The $u_i$ are positive integers. Repeated copies with the same index are acted on diagonally. We prove

$$
\widehat{\deg}(\overline{\mathbf Q}x)
             \le\sum_i u_i\left(\sigma_i+
                           \frac{\log(b_i!)}{2b_i}\right).       \tag{6}
$$

### Selecting a flag

In each choice of complex bases, the support of $x$ is the set of tensor weights with a nonzero coefficient. For each such support form its convex hull and take the point of least Euclidean norm. Among all bases choose one maximizing that minimum norm. This is possible since there are finitely many possible supports. The same support can be realized over $\overline{\mathbf Q}$, since its defining polynomial equalities and inequations have a complex solution. Call the minimizing point $\beta$. It is rational by orthogonal projection to the affine span of the face containing it in its relative interior. Each block $\beta_i$ has nonnegative entries of sum $u_i$. Reorder the bases to make each block decreasing.

For every occurring weight $\alpha$ we have

$$
\alpha\cdot\beta\ge\|\beta\|^2
$$

by the characterization of the nearest point to the origin. Filter each $D_i$ by the prefixes ending at the successive distinct values $\beta_{ij}$ of $\beta_i$. Denote the graded pieces by $D_{ij}$, of ranks $b_{ij}$. By §2 the vector $x$ maps at weight $\|\beta\|^2$ to a nonzero $x_0$ in the direct sum of the graded tensor words of that weight. This map increases or preserves the line degree. Indeed it is the quotient contraction on the corresponding filtration step, with saturation in the target.

In **every** set of complex bases of the $D_{ij}$, the weight hull of $x_0$ contains $\beta$, with block coordinates identified by their ordered places. Otherwise a linear functional $v$ would separate it strictly, with $\min_\alpha (\alpha-\beta)\cdot v>0$ on this support. Lift these bases using a block diagonal change on the original spaces. All remaining weights of $x$ still pair strictly higher with $\beta$. For small positive $t$, every occurring weight then satisfies

$$
\alpha\cdot \frac{\beta+tv}{\|\beta+tv\|}>\|\beta\|.
$$

For the weights on the face this follows by differentiating at zero. This contradicts the maximal choice of the minimum norm, proving the claim.

### An integral nonvanishing contraction

Take a positive integer $q$ clearing the $\beta_{ij}$. Let $G=\prod_{ij}\mathrm{GL}(D_{ij})$. In the tensor product of the $q$-th tensor power of the graded space containing $x_0$ with

$$
\bigotimes_{ij}(\det D_{ij})^{-q\beta_{ij}}
$$

consider $z=x_0^{\otimes q}\otimes\ell$ for a nonzero vector $\ell$ in the indicated line. The weight hull in every choice of bases contains zero. Indeed before twisting, the weight hull in the tensor power is $q$ times the original hull. Twisting subtracts $q\beta$.

For completeness this implies an invariant homogeneous polynomial of positive degree nonzero at $z$. If zero lay in the complex orbit closure there would be a sequence $g_h z\to0$. One may use the ordinary topology here. The orbit is constructible by Chevalley's theorem and contains a dense Zariski open subset of its irreducible closure, which is dense also in the ordinary complex topology. In each factor write $g_h=k_h\exp(A_h)u_h$ by singular value decomposition with unitary factors and real diagonal $A_h$. Use unitary tensor metrics for this argument and pass to a subsequence $u_h\to u$. Every weight occurring in $uz$ must pair with $A_h$ tending to $-\infty$, since its component in $u_hz$ stays bounded below in norm. This is impossible for a weight hull containing zero. Thus some polynomial vanishing at zero is identically one on the orbit closure, by its defining ideal. Average it over the compact unitary group. The result is a polynomial, still one at $z$, invariant under the complex group by Zariski density of the unitary group. For the latter, its real Lie algebra spans the complex Lie algebra and the complex group is connected. A homogeneous component of positive degree is nonzero at $z$.

Polarize the polynomial, say of degree $h$. Untwisting gives an equivariant map of graded tensor spaces to

$$
\bigotimes_{ij}(\det D_{ij})^{c_{ij}},
             \qquad c_{ij}=qh\beta_{ij},
$$

nonzero on $x_0^{\otimes qh}$. Project to one ordered word of the direct sum on which the corresponding summand of the map is nonzero on that component of the vector. There are exactly $b_{ij}c_{ij}$ slots of type $ij$ in the word, by testing scalar matrices on that type.

The map on this word is a linear combination of individual contractions which partition the slots of each type into groups of $b_{ij}$ and take the exterior product in each group. Here is a short argument for this form of the tensor invariant theorem. Insert the determinant lines back into tensor powers by antisymmetrization. For a single space $D$ the commutant of the permutation action on $D^{\otimes n}$ is spanned by $A^{\otimes n}$ for invertible $A$. Indeed it is the symmetric tensors in $\operatorname{End}(D)^{\otimes n}$ by conjugation of the slots. Polarization and density of invertible matrices give the span. By the finite-dimensional double commutant theorem for the complex permutation algebra, the commutant of $\mathrm{GL}(D)$ is therefore spanned by the permutations. The same proof for the product group uses the tensor product of these commutants, or the commuting actions one factor at a time. Apply this to the equivariant endomorphism obtained by insertion and then project back by wedge products. Projecting after insertion multiplies by a nonzero product of factorials. This proves the claimed span.

Choose **one** contraction nonzero on the given vector. It is defined by the word projection, permutation and exterior products over the field of the chosen flags. Neither the coefficients of the polynomial obtained by averaging nor the factorial denominators from polarization occur in this map. Every finite operator norm is at most one. At infinity projection and permutation have norm one and the exterior product from $D^{\otimes b}$ for $\dim D=b$ has Hilbert operator norm $\sqrt{b!}$ by an orthonormal basis. The line inequality therefore gives

$$
\widehat{\deg}(\overline{\mathbf Q}x)
       \le\sum_{ij}\beta_{ij}
           \left(\widehat{\deg}D_{ij}+\tfrac12\log(b_{ij}!)\right).
                                                               \tag{7}
$$

For each $i$, summation by parts along its flag bounds the degree contribution by $u_i\sigma_i$, using semistability on every prefix and decreasing $\beta_{ij}$. Also $\log(r!)/r$ increases with $r$, so the factorial contribution is at most $u_i\log(b_i!)/(2b_i)$. This proves (6).

### From a line to a plane

For a plane of rank $t$ in $\mathcal T$ insert its determinant by the alternating sum into $\mathcal T^{\otimes t}$. At a finite place in a basis adapted to the saturated plane, one coefficient is a unit. At every infinite place the operator on that line multiplies lengths by $\sqrt{t!}$. Thus its image line has degree exactly the plane degree minus $\frac12\log(t!)$. Applying (6) to that line with multiplicities $tu_i$ gives

$$
\widehat{\deg} W
 \le t\sum_i u_i\left(\sigma_i+
                           \frac{\log(b_i!)}{2b_i}\right)
                +\tfrac12\log(t!)
 \le t\sum_i u_i\big(\sigma_i+\xi(b_i)\big),                     \tag{8}
$$

since $t\le\prod b_i^{u_i}$. This argument over any extension uses only semistability of the individual factors.

## 4. Weights of the ambient representation

Use the flag of §2 on every factor. A graded tensor word in the $G_j$ has an ordered list of $m$ labels. Its content $n=(n_j)$ records how often each label occurs. The graded piece of slope weight $\sum n_j\sigma_j$ splits orthogonally and integrally as a direct sum over all words of that weight. A subspace in this direct sum admits a filtration by the successive coordinate summands, with graded pieces that are subspaces of the individual words. Its degree is bounded above by the sum of their degrees.

For a $\mathrm{GL}$-stable $V$, in a splitting of the flag over the generic field the block scalar torus acts on $V$. Its content-$n$ space has dimension equal to the number, with multiplicity, of weights $\alpha$ in $V$ whose sums along the blocks are $n_j$. This description passes to the associated graded because in that splitting the filtration is exactly by the indicated slope weights. In case of equal weights first refine by the content and only then by the individual words. The total dimension of the graded parts of $W$ of content $n$ is at most this dimension for $V$. No splitting of the integral lattice of $V$ is being assumed.

Use (8) on each resulting word. Its bound per unit rank is $\sum n_j(\sigma_j+\xi(d_j))$. The total ranks used are $t$, within the multiplicity constraints just proved. Taking the largest $t$ available values gives the first line of (2). For any $t$ selected weights, their sum in each individual coordinate is at most $c_t(V)$ by permutation invariance. This bounds the $\mu$ contribution by $c_t(V)\sum\mu_i^+$. Also $a c_t(V)\ge mt$, since the total of all coordinate sums is $mt$. This proves the remaining inequalities of (2).

For $T$ itself the upper bound applies to the whole polygon by concavity of the partial sums of sorted weights. For the lower bound take the filtration steps of §2. At every break of the sorted tensor list the step has degree equal to that partial sum. Indeed the full tensor word on the $G_j$ has its exact mean slope $\sum n_j\sigma_j$ by the determinant formula for a tensor product, and the filtration has the stated induced norms. Concavity gives the result between the breaks as well. Finally the dual polygon satisfies

$$
P_T(t)=\widehat{\deg}T+P_{T^\vee}(a^m-t)
$$

by taking annihilators with the induced dual metrics and lattices. The dual slopes of $E$ are the negatives in reverse order by the same argument. Apply the upper estimate on the dual power to obtain the complementary bound in (3). This proves Theorem 1.

## 5. Application to the marked object

The local difference of the two saturated plane lattices contributes exactly the term $\mathcal R_m^\circ$ of (4), by the definition in [IR58 (2)](60-residue-tensors.md#1-the-transfer) and its primitive variant. There is no change in infinite metrics. Apply Theorem 1 to the modified lattice. This proves (4). In the primitive case Theorem 1 of IR68b identifies all the modified lattices under extension. The degree and quotient comparisons of §2 therefore apply even if the contact data are computed anew. In the first-residue case use the extension convention of IR58. For the last conditional assertion of the corollary use the inclusion $E^{\rm pr}\subseteq E^\rho$ to decrease every subspace degree.

For example, if the modified lattice has rank two and its two slopes differ, both graded ranks are one. Its full $m$-th tensor polygon has exactly the slopes

$$
j\mu_1+(m-j)\mu_2,\qquad
          \text{with multiplicity }\binom mj,\quad 0\le j\le m .
$$

This does not require the two lines to split over the original integer ring with the original metrics. It is a statement about the polygon. For a log curve the rank is one and (4) reduces to equality in the full modified tensor line. Thus the tensor calculation cannot supply the missing estimate on that line by itself.

[Checkpoint and tests](../../checkpoints/CP-IR69-tensor-polygon.md)
