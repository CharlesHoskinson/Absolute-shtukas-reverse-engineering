# The minimum at level one

Can a higher level lower the cost of a homogeneous comparison in [IR65 §9](67-qwitt-planes.md#9-a-nonzero-homogeneous-comparison-into-the-trace-dual)?
A nonzero integral section of norm at most one at every embedding rules this out.

Let $C$ be a Hermitian line over the integers of a number field $F$ and let $\Gamma$ be a nonzero integral ideal with ordinary trace dual $\Gamma^*$.
For each positive integer $k$ put

$$
\lambda_k=\min_{0\ne u\in\operatorname{Hom}_{\mathcal O_F}(C^{\otimes k},\Gamma^*)}
                  \max_{\sigma:F\hookrightarrow\mathbf C}\|u_\sigma\|.
$$

The minimum exists by discreteness of the Hom lattice.

**Theorem (level-one bound).** At level $N\ge1$ and weight $b\ge1$, let $\psi$ be a nonzero map from the rationalization of $\mathscr T_{N,b}(C)$ to that of $\mathscr D_N$, linear over the rational order of IR65.
Use the signed sum of log operator norms $\mathcal L(\psi)$ with the given finite lattices
and the real Parseval metrics at infinity.
Choose a conductor $m\mid N$ on which $\psi$ is nonzero and on whose proper divisors it vanishes.
With $k=bN/m$, the signed cost satisfies

$$
\mathcal L(\psi)\ge\log\lambda_k+\log\frac m{\varphi(m)}.
$$

**Proof.** Clear denominators and divide by the content in integral bases.
The product formula preserves the cost, now $\log\|\psi\|_\infty$ since every finite operator norm is one.
Write $z$ for the multiplier at $m$ and take the trace on the cyclotomic factor alone to form the $F$-linear maps

$$
u_i=\frac1m\operatorname{Tr}_{\mathbf Q(\zeta_m)/\mathbf Q}(\zeta_m^{-i}z)
  :C_F^{\otimes k}\to F,\qquad 0\le i<m.
$$

To see why these maps are integral, fix a rational prime $p$ and choose a frame $x$ of $C$ over $\mathcal O_F\otimes\mathbf Z_p$.
By IR65, the corresponding local generator maps into the trace dual with entry $z(x^{\otimes k})$ at $m$.
For each $\gamma\in\Gamma$, lift $\gamma\otimes\zeta_m^{-i}$ to the marked ideal $\mathscr J_m$ by top surjectivity.
Apply the Verschiebungs from level $m$ to level $N$.
By [IR62 §3](64-qwitt-slopes.md#3-the-strict-filtration), each step multiplies the old entries by its prime and sets the new ones to zero.
Only divisors of $m$ remain, and only $m$ contributes to the pairing.
The normalized trace pairing contributes the factor $(N/m)/N=1/m$, so

$$
\operatorname{Tr}_{F/\mathbf Q}\bigl(\gamma\,u_i(x^{\otimes k})\bigr)\in\mathbf Z_p.
$$

Thus each $u_i$ takes $C^{\otimes k}$ into $\Gamma^*$.
The vanishing on proper divisors matters. Take the trivial line over $\mathbf Z$ and the identity on the unmarked group ring at prime level $p$.
Both conductors are active, and at $m=p$ the trace of one gives $u_0=(p-1)/p$.

At each embedding, the $u_i$ are the inverse Fourier coefficients of the primitive multipliers extended by zero to the other $m$-th roots.
Some $u_i$ is nonzero by Fourier inversion.
The common Parseval factors cancel, so each multiplier has norm at most $\|\psi\|_\infty$.
The triangle inequality bounds every coefficient at every embedding by $\varphi(m)\|\psi\|_\infty/m$, as required.

**Corollary.** Suppose $C$ has a nonzero integral section $t$ of norm at most one at every embedding.
For fixed $b$, the minimum cost over all levels and comparisons above is $\log\lambda_b$.
Allowing all positive weights gives $\log\lambda_1$.

**Proof.** Since $k\ge b$, precomposition with multiplication by $t^{\otimes(k-b)}$ gives $\lambda_b\le\lambda_k$.
The same argument gives $\lambda_1\le\lambda_b$.
At level one a minimizer for $\lambda_b$ has finite norms at most one and infinite norm $\lambda_b$, so it attains the bound.

The section hypothesis cannot be dropped. Take $F=\mathbf Q$, $\Gamma=\mathbf Z$ and a basis of $C$ of norm two.
At weight $b=2$ the level-one minimum is $\log(1/4)$.
At level $N=2$ send the lifted basis to $1+q$ in the self-dual group ring $\mathbf Z[q]/(q^2-1)$.
This integral map has multipliers $(2,0)$ at the roots $(1,-1)$.
The source at the first root has basis norm $2^4$, so the cost is at most $\log(2/16)<\log(1/4)$.
