# Field cost for subfields of division and Kummer composita

[CP-S06 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/e8d5d6a32f8ae0aed9c1ef8b5510dffeb25a84c5/checkpoints/CP-S06-post-IR79-research-routes.md#L27-L46) treats full division fields and flags the cost of passing to an overfield. One can stay inside the point field, even for a nonnormal subfield and arbitrarily many curves.

**Claim.** Fix a bound $b$ on the degrees of the base number fields, a finite set of primes and a rank bound $r$. Take any finite compositum of fields cut out over such bases by finite-level representations in $\mathrm{GL}_r(\mathbf Z/\ell^j)$, allowing different levels, bases, ranks up to $r$ and primes from the set. Every intermediate field $\mathbf Q\subseteq F$ of this compositum admits a tower from $\mathbf Q$ of relative degrees bounded solely in terms of these fixed data. Consequently the field cost in [IR60, Theorem 1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/62-fourier-towers.md#1-statement) is
$$
 O_{b,r,\{\ell\}}\big((W+\delta_F)W^2\big),\qquad
 W=1+\log(2[F:\mathbf Q]),\quad
 \delta_F=\frac{\log|\mathrm{disc}(F)|}{[F:\mathbf Q]} .
$$
The field construction is elementary. The geometric conclusions below are conditional on IR60 and its inputs.

## Descending a filtration

Let $L/\mathbf Q$ be finite Galois with group $G$, and write $F=L^H$. For adjacent subgroups $N\supseteq K$ normal in **all** of $G$, take the corresponding step inside $F$ from $L^{HN}$ to $L^{HK}$. Its degree satisfies
$$
 [HN:HK]\,[H\cap N:H\cap K]=[N:K].
$$
Indeed $HN/HK$ as a coset set is transitive under $N$ with stabilizer $N\cap HK=(H\cap N)K$. This gives the identity without assuming $H$ normal. In a normal filtration from $G$ to $1$, delete repetitions after multiplying by $H$. Every surviving step divides its old degree and there are at most $\log_2[F:\mathbf Q]$ of them. The intermediate fields are precisely $F\cap L^N$ for the chosen levels.

[Lean](../../formal/SubfieldStep.lean) and [Natural Lean](../../natural/Reading/SubfieldStep.lean) check the index identity and divisibility. The [finite examples](check.py) include a failure without normality. Two distinct transpositions in $S_3$ generate a group of order six, so adjoining one to the other gives index three from a step of size two.

## Building the filtration

Over a base $B$ of degree at most $b$, take the kernel fields through levels $1,\ldots,j$. Each is Galois over $B$. The first degree is at most $\ell^{r^2}$ by counting matrices. Every later kernel embeds via $1+\ell^i A\mapsto A\bmod\ell$ in the additive matrix space for $i\ge1$, giving the same bound, including at two.

Start over $\mathbf Q$ by adjoining the normal closure of $B$, of degree at most $b!$. At each level adjoin **all** conjugates of the level field together. There are at most $b$ conjugate fields because each is normal over its own base. The preceding field already contains each corresponding lower level. Adjoining them one by one for the degree estimate costs at most $\ell^{br^2}$ in product. The simultaneous levels are Galois over $\mathbf Q$. Repeat this procedure for each component in turn, taking composita with the fields already accumulated. Relative degrees cannot increase under this base change. Thus a uniform bound is
$$
 M=\max\left(2,b!,\max_\ell \ell^{br^2}\right).
$$
Pass to the final Galois group and apply the filtration argument. No linear disjointness or uniform bound on the number of components was used.

For example, over $B$ let $E$ be an elliptic curve, $P\in E(B)$ and $\ell^jQ=P$. The full torsion and one such $Q$ generate the kernel field of the affine action $\sigma\mapsto (\sigma|_{E[\ell^j]},\sigma Q-Q)$. Homogeneous coordinates put this group in rank three. The successive reduction kernels actually have at most $\ell^6$ elements, from four linear and two translation entries. Arbitrarily many rational marks can be handled as separate components. This covers fields of selected division points or joint stabilizers, including number-field instances of the [elliptic one-motive description](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/e8d5d6a32f8ae0aed9c1ef8b5510dffeb25a84c5/research/grh-comparison/49-synchronized-elliptic-one-motive.md#L18). It presupposes actual number-field data.

## Different and marked line

Every intermediate field has log root discriminant at most $\delta_F$ by transitivity of the different. The short basis and primitive grid in S06.1 therefore give integral generators of log house $O(W+\delta_F)$ at every step. In IR60 (1) take $L=F$. Then $U=O_M(W)$ and $Z=O_M(W+\delta_F)$, proving the asserted cost.

One may also replace $\delta_F$ in this upper bound by
$$
 \sum_{p\mid\mathrm{disc}(F)}\log p+\pi(M)\log [F:\mathbf Q],
$$
where $\pi(M)$ counts primes up to $M$. Indeed any ramification index is a product of local indices at most $M$. At $v\mid p$ the different exponent is at most $e_v-1+e_v v_p(e_v)$. To see this, remove the unramified part and evaluate the derivative of the Eisenstein polynomial at a uniformizer. Nonzero derivative terms have distinct valuations modulo $e_v$, so the leading term bounds the minimum. Weight by residue degrees, divide by the global degree and sum. The wild term vanishes for $p>M$ and costs at most $\log [F:\mathbf Q]$ for each remaining prime. This argument does not assume $e_v$ divides the global degree.

With IR60's fixed geometry and tolerance, its **same** exceptional locus works for all these fields containing the ground field. For [IR47.1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/49-logarithmic-lines.md#L23-L38) with the full reduced count, substitution gives
$$
 \widehat{\deg} C^- \le \epsilon h_A(x)+O_{\epsilon,M}((W+\delta_F)W^2)-\delta_F .
$$
No auxiliary-field correction enters. If one changes fields anyway, the local length is still $d_{w/v}-(e_{w/v}-1)\epsilon_v$ in IR47's notation. This estimate on a specialized determinant supplies neither a supported map to the original marked coefficient nor an independent global degree sign. Unbounded coefficient primes and unrestricted point fields remain open.
