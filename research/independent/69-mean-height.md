# IR67 — Fourier towers, the heights of exterior powers and an optimal scale

The transfer for the marked determinant can use the average height of all ratios of relative conjugates. This removes the cost of a few large conjugates. We identify this parameter with the area under a concave sequence of exterior-power heights and compute the optimal rescaling of the Mahler measure. These results strengthen [IR60](62-fourier-towers.md) and [IR61](63-small-generators.md). The arithmetic arguments below are unconditional. All geometric, tensor and Diophantine conclusions retain the external hypotheses and uniformity qualifications in IR60. We use its original integer exterior alphabets, normal forms, fields of coefficients and order of choices. Independent review is pending.

## 1. Statements

Write $h$ for the absolute logarithmic Weil height of an algebraic number and $h_\square$ for log house truncated at zero. Put $\delta_L=[L:\mathbf Q]^{-1}\log |\operatorname{disc}L|$. Allow a point field $F$, an extension $L/F$ and a tower

$$
\mathbf Q=K_0\subsetneq\cdots\subsetneq K_l=L,\qquad
K_i=K_{i-1}(\theta_i),\quad \theta_i\ne0,\qquad r_i=[K_i:K_{i-1}].
$$

No generator needs to be integral. Write

$$
R=\max(\{2\}\cup\{r_i\}),\quad U=1+l+\log R,\quad
 W=1+\log(2[L:\mathbf Q]),\quad E=W+\delta_L .
$$

For the $r_i$ conjugates $\gamma\theta_i$ relative to $K_{i-1}$, define

$$
\psi_i=\frac1{r_i^2}\sum_{\gamma,\gamma'} h\left(\frac{\gamma\theta_i}{\gamma'\theta_i}\right).
$$

**Theorem.** Each of the following field costs works in IR60, Theorem 1, with the same uniformity of the exceptional locus and constants.

$$
U^2\left(E+\max_i r_i h(\theta_i)\right),\qquad
  W^3\left(E+\max_i r_i\psi_i\right).                     \tag{1}
$$

For the second bound one may use zero in a cyclic step as in IR61. A single-radical step automatically has $\psi_i=0$. Empty maxima are zero. In particular all consequences in IR60 for the specialized logarithmic determinant and tensor estimates hold with (1), subject to the same inputs.

The second criterion can be strictly smaller than the relative projective-height criterion for a chosen presentation. For each pair, the projective height of those two coordinates is bounded by the height of the full tuple. Thus $\psi_i$ is at most that tuple height. It is also at most $2h(\theta_i)$. A generator with one very large conjugate and many small ones is admissible at the cost of its average height.

## 2. A relation with a simple zero at a nonintegral generator

In a step let $K'=K(\theta)$, $r=[K':K]\ge2$, $n=[K':\mathbf Q]$, $e=[K:\mathbf Q]$. Assume

$$
\log(2n)+\delta_{K'}+r h(\theta)\le Z.                   \tag{2}
$$

We prove there is a nonzero $f\in\mathcal O_K[X]$ of degree $<2r$ satisfying

$$
f(\theta)=0,\qquad f'(\theta)\ne0,\qquad h_\square(f)\ll Z.
                                                                    \tag{3}
$$

Use a covering radius $C\ge1$ simultaneously for $\mathcal O_K$ and $\mathcal O_{K'}$ in the house norm with $\log C\ll Z$, as in IR60 §2. Let $\mathfrak d=\{a\in\mathcal O_{K'}:a\theta\in\mathcal O_{K'}\}$, the integral denominator ideal. Denote the $n$ complex embeddings by $\sigma$, counting both members of conjugate pairs, and set $b_\sigma=\max(1,|\sigma\theta|)$. Then

$$
n h(\theta)=\log N\mathfrak d+\sum_\sigma\log b_\sigma.
                                                                    \tag{4}
$$

Take all polynomials of degree $<2r$ with coefficients of house $\le M$ in $\mathcal O_K$. For $M\ge 2C$ there are at least $(M/(2C))^{2n}$ such polynomials, by comparing volumes with fundamental cells. Their evaluations lie in $\mathfrak d^{-(2r-1)}$ with $\sigma$-radii $2rM b_\sigma^{2r-1}$. In each coset of $\mathcal O_{K'}$ in this fractional ideal, distinct points have sup distance at least one, by the product formula. Packing balls of radius $1/2$ bounds the count there by

$$
\prod_\sigma(1+4rM b_\sigma^{2r-1}).
$$

The formula uses intervals and complex disks, with the multiplicity two of a complex pair. There are exactly $(N\mathfrak d)^{2r-1}$ cosets. By (4) the total number of evaluations is at most

$$
(5r M)^n \exp\big(n(2r-1)h(\theta)\big).
$$

Choose $M=64r C^2\exp(2r h(\theta))$. Two different polynomials have equal evaluations. Their difference proves (3), since a double zero forces divisibility by the square of the minimal polynomial in $K[X]$.

## 3. Divided differences and a balanced trace multiplier

Put $b(X)=f(X)/(X-\theta)$ and $\tau=f'(\theta)=b(\theta)$. Then

$$
b\in\mathcal O_{K'}[X],\qquad h_\square(b)\ll Z,
                 \qquad h(\tau)\ll Z.                            \tag{5}
$$

At a finite place the Gauss norm satisfies $\|b\|=\|f\|/\max(1,|\theta|)\le1$. This follows also by reducing the product of two locally normalized primitive polynomials. At an infinite embedding with $|\theta|\le1$ use synthetic division from the leading coefficient. When $|\theta|>1$ start from the constant coefficient and divide each recurrence by $\theta$. Either direction bounds every coefficient by $2r$ times the maximum absolute coefficient of $f$. Lastly $h(\tau)\le h_\square(b)+\log(2r)+(2r-2)h(\theta)$ by evaluation. This gives (5) without a house bound for $\tau$.

For $u\in K'$ with denominator ideal $\mathfrak d_u$ and an integer $k\ge0$, there is $0\ne z\in\mathfrak d_u^k$ with

$$
|\sigma z|\max(1,|\sigma u|)^k\le
             \exp\big(k h(u)+\delta_{K'}/2\big)\quad(\text{all }\sigma).
                                                                    \tag{6}
$$

Indeed the radii $e^{k h(u)}\max(1,|\sigma u|)^{-k}$ have product $(N\mathfrak d_u)^k$ by (4). Apply the weighted Minkowski bound in IR53 §3 to $\mathfrak d_u^k$. In particular $zu^a$ is integral with log house $\le k h(u)+\delta_{K'}/2$ for every $0\le a\le k$.

Apply (6) to $u=\tau$ and $k=2s-1$ and fix one $z$ for the entire step. Put

$$
\lambda=z\tau^{2s-1},\quad
 H_v(X)=\operatorname{Tr}_{K'/K}\left(
 z v b(X)^s\sum_{j=0}^{s-1}(-1)^j\binom{s+j-1}{j}
              \tau^{s-1-j}(b(X)-\tau)^j\right),\qquad v\in\mathcal O_{K'}.
$$

Here the trace acts only on coefficients. The identity embedding gives $\lambda v$ through order $s-1$ at $\theta$ by the binomial inverse. Under any other relative embedding the conjugate of $b$ vanishes at $\theta$. Expanding the products before taking traces and using (5)–(6) gives

$$
\begin{gathered}
  0\ne\lambda\in\mathcal O_{K'},\quad H_v\in\mathcal O_K[X],
   \qquad \deg H_v\le4sr,\qquad
  H_v(\theta+T)\equiv\lambda v\pmod{T^s},\\
   h_\square(H_v)\le h_\square(v)+O_s(Z),\qquad
   h_\square(\lambda)\ll_s Z .                                  \tag{7}
 \end{gathered}
$$

The number of coefficient products in each coefficient is at most $(2r)^{O_s(1)}$, and the trace introduces at most $r$ summands. These are precisely the conclusions of IR60 (6).

## 4. Clearing the Fourier transfer simultaneously

Keep the notation $M,\nu,N=M\nu,\Phi$ of IR60 §4. Use the same two directed matrices

$$
R^+=\Phi\operatorname{diag}(\theta^j)_{0\le j<N}\Phi^{-1},\quad
  R^-=\Phi\operatorname{diag}(\theta^{N-1-j})_{0\le j<N}\Phi^{-1}.
$$

Apply (6) with $u=\theta$ and $k=N-1$, obtaining a single $z_N$ common to every node, entry, direction and digit of this Fourier block. Use $z_N R^+$ and $z_N R^-$. Every diagonal entry after scaling is integral and has log house $\le(N-1)h(\theta)+\delta_{K'}/2$. By IR60 (9)–(11) the only remaining denominators divide $M^{2\nu-1}$ and the joint row height is

$$
O\big(\nu\log(2M)+M\nu h(\theta)+\delta_{K'}\big).       \tag{8}
$$

The same scalar may be used on all repetitions, or on identity padding when needed. Blocks on direct sums may instead be multiplied by their own nonzero scalars, since every block transports its own packet sum. Arbitrary denominators of the off-list nodes $\theta\omega$ do not enter any simulation congruence. At certificate places omit the finitely many primes at which an intermediate evaluation is undefined or a required nonzero scalar vanishes, with all data fixed. The intersection calculations in both directions are unchanged.

All old endpoint masks are integral over $K$ by (7), with the bound in IR60 (12). The whole-ring comparison in its §5 needs only the new $\lambda$ and (7). Its ordinary cleared translations use no lower bound for $\lambda$. In the rest of the comparison the final unscaled ring, probes and repair matrices are unchanged.

For the first assertion in (1), take $Z=E+\max_i r_i h(\theta_i)$. The original preliminary cyclotomic extension by the power of two in IR60 (15) contributes $O_B(U)$ to the logarithm of the degree and to the log root discriminant. Relative degrees can only decrease and absolute heights do not change. Hence (2) holds with $O_B(Z)$ at every actual step. The estimate (8) is $O_B(qZ/\sigma)$ since $M\nu\ll_s rq/\sigma$. All subsequent common, individual and reverse estimates in IR60 hold with this $Z$, proving the first cost in (1).

## 5. Removing common scales among the relative conjugates

For one original step as in §2 let $v_{\mathfrak p}$ have value group $\mathbf Z$ on $K$, and extend it to $K'$ without renormalizing. Set

$$
c=N_{K'/K}(\theta)^{-1},\qquad z^r=c,\qquad \beta=z\theta .
$$

Over a normal field containing the conjugates one has

$$
\beta^r=\prod_{\gamma}\frac{\theta}{\gamma\theta},
            \qquad h(\beta)\le\frac1r\sum_\gamma h(\theta/\gamma\theta)=\psi .
                                                                    \tag{9}
$$

The equality follows by transitivity of the relative Galois action and invariance of absolute height. Define

$$
S=\frac1e\sum_{r\nmid v_{\mathfrak p}(c)}\log N\mathfrak p .
$$

Then

$$
S\le4(\delta_{K'}-\delta_K)+4r\psi .        \tag{10}
$$

In fact at such a prime the local-degree-weighted mean $-v_{\mathfrak p}(c)/r$ of the valuations of $\theta$ is fractional. If at least half the relative local degree is ramified, the relative different charges at least one quarter of the normalized prime weight, as in IR61 (3). Otherwise more than half the local degree is unramified. At every such unramified component the valuation of $\beta$ has absolute value at least $1/r$, using the retained normalization on all extensions. The average absolute logarithmic contribution to $h(\beta)+h(\beta^{-1})$ is therefore at least $(\log N\mathfrak p)/(2re)$. Summing and using (9) proves (10).

Set $\Omega=E+\max_i r_i\psi_i$. For each $c_i$ constructed above use the radicand construction of IR61 §3 (its input is the support bound on $c_i$). The union of the supports for the resulting $1+\lceil\log_2 r_i\rceil$ integers in $K_{i-1}$ has normalized weight $O(\Omega+(1+\log r_i)\delta_{K_{i-1}})$. Each has log house of the same order. Their $r_i$-th roots, together with $\mu_{r_i}$, supply $z_i$ over $K_{i-1}$.

Start with $L(\mu_{[L:\mathbf Q]})$ and adjoin all those roots. As in IR61 (6), the resulting $L^*$ satisfies

$$
\delta_{L^*}+\log(2[L^*:\mathbf Q])\ll W\Omega .
$$

Indeed the logarithm of the relative degree over the cyclotomic enlargement is $O(W^2)$ and the union of ramified supports over it has weight $O(W\Omega)$. The extension there is Galois and the different bound of IR61 applies. Present $L^*$ starting at the cyclotomic base over $\mathbf Q$. For each original step first insert its radicals and then $\beta_i$. All earlier fields are present since $\theta_i=\beta_i/z_i$. Every radical contributes at most $O(W\Omega)$ to the product of relative degree and ordinary height. The same holds for $\beta_i$ by (9) and the upper bound $r_i$ for its actual relative degree. There are $O(W)$ steps, with log maximum degree $O(W)$. The first bound in (1) on this presentation proves the second one.

At a cyclic step first make the cyclotomic enlargement of IR61. The actual step over that cyclotomic base is cyclic and its degree divides the original one. Kummer theory supplies a single radical, for which (9) is zero. For steps not receiving this discount one uses the original normalization and roots above, so no change of the pair average under an enlargement is required. The support and tower estimates are the same as in IR61.

## 6. Consequences for defining equations

Let $F$ be generated by roots $\alpha_j$ of any finite collection of nonconstant integral polynomials $f_j$. Drop redundant adjunctions and denote the ordinary coefficient Euclidean norm by $\|f_j\|_2$. With $W=1+\log(2[F:\mathbf Q])$ the first bound in (1) gives

$$
O\left(W^2\left(W+\delta_F+\max_j\log\|f_j\|_2\right)\right).
                                                                    \tag{11}
$$

Indeed the irreducible primitive minimal polynomial of $\alpha_j$ divides $f_j$ and every other integral factor has Mahler measure at least one. Its log Mahler measure is $[\mathbf Q(\alpha_j):\mathbf Q] h(\alpha_j)$ by the usual formula. Jensen's inequality and Parseval bound this by $\log\|f_j\|_2$. The actual degree used in the tower is no larger. Neither the number of roots nor the size of the largest individual conjugate enters (11).

For example $X^n-3X^{n-1}-1$ has a root larger than $3$ for every $n\ge2$ and has coefficient norm $\sqrt{11}$. It is irreducible by the elementary Perron criterion. On the unit circle its term $-3X^{n-1}$ dominates the remaining sum, hence exactly one root lies outside by Rouché. A proper factorization over $\mathbf Z$ would give a nonconstant monic factor with all roots of modulus less than one and nonzero integer constant coefficient, which is impossible. Thus the product of degree and log house on this generator grows at least as $n\log3$ while the mean-height product is bounded. In any compositum of these fields (11) has size $O(W^2 E)$.

## 7. A formula in exterior powers

Consider a list $\alpha=(\alpha_1,\ldots,\alpha_t)$ of nonzero algebraic numbers, with repetitions allowed. Let $A$ be the diagonal matrix with these entries. Define $H_j$ as the absolute projective height of the list of eigenvalues of $\bigwedge^j A$. Thus $H_0=H_t=0$. Let $\psi(\alpha)=t^{-2}\sum_{i,i'}h(\alpha_i/\alpha_{i'})$, as in §1. We claim the exact identities

$$
\begin{split}
 t\psi(\alpha)&=\frac2t\sum_{j=1}^{t-1} H_j,\\
 \mathcal M(\alpha):=\inf_{b\in\overline{\mathbf Q}^\times}
                  \sum_i h(\alpha_i/b)&=\max_{0\le j\le t} H_j,\\
 \mathcal M(\alpha)&\le t\psi(\alpha)
                  \le 2(1-1/t)\mathcal M(\alpha).
 \end{split}                                                     \tag{12}
$$

The second expression optimizes the **logarithmic** Mahler measure of the monic polynomial on the rescaled list, including its finite Gauss terms. The optimizing scales need not be adjoined to the field tower.

**Proof.** In any one number field $D$ containing the list, write $a_{1v}\ge\cdots\ge a_{tv}$ for the decreasing rearrangement of the numbers $\log|\alpha_i|_v$. Use local degree weights $n_v$. Put $h_i=\sum_v n_v a_{iv}$. Then $H_j=\sum_{i\le j}h_i$, so $H_j$ is a concave sequence and its last term vanishes by the product formula. Summing the local positive parts of all differences gives

$$
t^2\psi(\alpha)=\sum_{i=1}^t(t+1-2i)h_i
                     =2\sum_{j=1}^{t-1}H_j .
$$

The last line of (12) will now follow from the middle one by comparing with the two straight segments joining a maximum to the two endpoints. The case $t=1$ is immediate.

For any $b$, at every place of a common field, put $x_v=\log|b|_v$. The sum of the positive parts of $a_{iv}-x_v$ dominates $\sum_{i\le j} a_{iv}-j x_v$ for each $j$. This gives the lower bound. Conversely, if the maximum is positive take an interior maximizing $j$, so $h_j\ge0\ge h_{j+1}$. Choose $x_v$ between $a_{j+1,v}$ and $a_{jv}$ with $\sum n_v x_v=0$, using the same convex interpolation parameter everywhere. For these numbers the preceding inequality at $j$ is an equality at every place. If the maximum is zero, all the $h_i$ vanish, and $a_{1v}=a_{tv}$ at every $v$. Then $b=\alpha_1$ suffices.

To approximate the selected $x_v$ take a finite set $S$ containing the infinite places and all finite places in the support of the list. The logarithm vectors of $S$-units span the weighted sum-zero hyperplane in $\mathbf R^S$. Indeed the ordinary units span the infinite-place sum-zero subspace by Dirichlet's theorem. At each finite prime in $S$ a positive power is principal by finiteness of the class group, supplying the remaining independent directions. Approximate real coefficients in this spanning set by rational coefficients with common denominator $m$. An $m$-th root of the corresponding product with integer exponents has those approximate logarithms at all prolongations, and zero logarithms outside $S$. Local degree weights add under prolongation. Continuity proves the infimum. $\square$

A concrete scale over a small radical extension is $b=(\prod_i\alpha_i)^{1/t}$. The triangle inequality for height gives $\sum h(\alpha_i/b)\le t\psi(\alpha)$, so (12) compares its cost with the optimum. For relative conjugates it is exactly the scale used in (9). The arithmetic construction in §§2–5 realizes the height estimate without any dependence on the denominators $m$ in the approximation argument.

## 8. Presentations by equations and linear operators

For any sublist $\alpha'$ of $\alpha$, $\mathcal M(\alpha')\le\mathcal M(\alpha)$ by the infimum formula. Consequently for steps given by a root of **any** equation over the preceding field, with nonzero root list $\alpha^{(i)}$, one can use

$$
W^3\left(E+\max_i\mathcal M(\alpha^{(i)})\right) \tag{13}
$$

in the conditional estimate. The equation may be reducible, and a different sublist can become the conjugate list at each step. An absolute factor of two is absorbed. The cyclic discount of (1) is still available. This also applies if one adjoins several or all roots by repeated steps.

For a polynomial $f$ over a number field define $m(f)$ by taking the weighted sum of logs of its local Gauss norms at finite places and of its local Mahler measures at infinity. The product formula and multiplicativity give $m(f)=\sum_{\alpha_i\ne0}h(\alpha_i)$. Thus one can use $U^2(E+\max_i m(f_i))$ in the first estimate in (1). At infinity Jensen's inequality bounds the local term by the log Euclidean coefficient norm. This recovers (11) and allows coefficients in a varying preceding field.

One can also avoid computing polynomial coefficients altogether. Let $B$ be an invertible matrix over a number field, with eigenvalue list $\alpha$. Give exterior powers the Euclidean operator norm at infinity in the exterior basis, and the maximum entry norm at the finite places. Then

$$
\mathcal M(\alpha)\le
        \max_j\sum_v n_v\log\|\bigwedge^j B\|_v .                  \tag{14}
$$

This follows by dominance of spectral radius at every place, passing to a splitting field. The right side is invariant under multiplying $B$ by a scalar and subadditive under taking products of matrices of the same size, by the operator inequality for each $j$. It vanishes on signed permutations. For a shear $I+cE_{ab}$ with $a\ne b$ it is at most $h(c)+\log 2$ uniformly in size. Its exterior action is identity plus $c$ times a signed partial permutation, since two changed factors wedge to zero. Therefore (13) applies to any compositum of eigenvalue fields of matrices over $\mathbf Q$ assembled from signed permutations and shears, with $\max\mathcal M$ replaced by the largest sum of $h(c)+\log 2$ for the shears of a single product. The same calculation works relatively. This condition permits arbitrarily large repeated scalar factors and large characteristic-polynomial coefficients.

**A restriction.** If the normal closure of a relative step is contained in a totally real field, at most two relative conjugates of $\theta$ have ratio $\pm1$ with any one of them. Every other ratio has height at least $c=\frac14\log(3\sqrt3/2)$ by [IR61 §7](63-small-generators.md#7-a-limitation-already-visible-over-the-real-numbers). Thus

$$
r\psi\ge (r-2)c,\qquad
            \mathcal M\ge\tfrac12(r-2)c .
$$

In fact for a primitive step of degree greater than two there is only one such conjugate for each fixed input. A distinct negative conjugate would make $K(\theta^2)$ a proper intermediate field by the quadratic equation and the degree assumption. Thus optimizing the common scale cannot remove the linear cost on such direct presentations. The auxiliary extension in (1) need not be totally real. We have no general construction of an auxiliary presentation with cost polynomial in the logarithm of the degree and linear in $1+\delta_F$.

[Checkpoint and exact checks](../../checkpoints/CP-IR67-mean-height.md)
