# What survives proper pushforward of the ordinary Cartier residue?

**Result.** On the whole [AP177 blowup](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md), pushforward of the ordinary total-to-strict structure-sheaf comparison to the root base is precisely the [AKS36 inclusion](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/100-conductor-marked-descent-and-weighted-transfer.md). Even a base-linear reverse inducing a scalar on the entire strict residue pays the conductor. Matching the ordinary multiplication trace alone has an unscaled solution. For a comparison carrying two marked homotopies the test below is on a **single joint class**. Its use for higher supported comparisons requires an identified ordinary realization.

## The two charts matter

Use the root DVR $B$, $r^M=p$, $M=p^n$, $b=r^v$ with $v>0$, and a unit $a$. Take the raw equation $g=Z^M-b^M a$ and retain $W^M=1-Z$. Denote the raw and strict algebras by
$$
C=B[Z,W]/(g,W^M-1+Z),\qquad D=B[V,W]/(V^M-a,W^M-1+bV).
$$
Work over the affine $Z$ chart of the projective line. The support of the total transform maps into the raw divisor, which misses infinity. Both divisors lie over the open where $1-Z$ is invertible since $1-b^M a$ is a unit. Hence one may take the monic second cover first on this affine chart, then localize if desired. Its free $W$ basis commutes with the following calculation.

On the ambient blowup of $(b,Z)$ use the charts $B[V]$, $Z=bV$, and $B[Z,s]/(Zs-b)$, with overlap $B[V,V^{-1}]$, $s=V^{-1}$. The second chart injects into the overlap: reduce mixed monomials to the constant, positive $Z$ powers and positive $s$ powers, then use regularity of $b$. Its image contains every negative power of $V$ and its coefficient at positive $V^i$ runs through $b^i B$. The difference map of the two charts to the overlap is surjective. Their intersection is $B[bV]=B[Z]$. This proves the ambient Čech complex has just $B[Z]$ in degree zero. The proof persists after the free second cover. It is performed before any torsion reduction.

The pullback of $g$ is regular on each chart, with equations $b^M(V^M-a)$ and $Z^M(1-s^M a)$. Taking the cone of multiplication by $g$ on that Čech complex gives derived global sections of the total divisor, concentrated in degree zero with value $C$. The strict divisor lies entirely in the first chart since $1-s^M a=0$ forces $s$ invertible. Its sections are $D$. The induced map is
$$
i:C\longrightarrow D,\qquad Z^iW^j\longmapsto b^i V^iW^j\quad(0\le i,j<M).
$$
Here the index $i$ on monomials is an exponent. All identifications are over the base. Completion follows as well by reducing the resulting finite free complexes at every precision and taking the inverse limit with surjective termwise maps. Derived reduction is essential if the divisor equations cease to be regular.

This is a comparison of ordinary residue sheaves. [AP181 §§1–3](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/114-total-cartier-log-support-correction.md) computes the log residue locally near the strict divisor. I do not assume a global map between the two logged complexes on the other chart. In particular the proof only uses the globally defined restriction of Cartier structure sheaves.

## The correction moves into degree one

Let $J$ be the kernel sheaf of restriction from the total divisor to the strict one. The sequence is surjective as sheaves. The calculation above gives
$$
H^0(J)=0,\qquad H^1(J)=D/C=\bigoplus_{i=1}^{M-1}(B/b^i)^{M},
\qquad H^{>1}(J)=0.
$$
In the first chart the kernel is locally multiplication by $V^M-a$ on the thick exceptional module modulo $b^M$. The local base-linear section of [AKS38 §1](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/a8adec04d058dcc97df31891845b288eeced5bef/research/grh-comparison/105-total-cartier-base-linear-and-multiplicative-correction.md) need not glue. The strict section $V^{M-1}$ has connecting class of exact annihilator $(b^{M-1})$ on the whole blowup. Thus discarding the second chart loses a base-visible obstruction.

A base-linear map $s:D\to C$ with $i s=\alpha\,\mathrm{id}$ exists exactly for $\alpha\in b^{M-1}B$. Necessity follows from that last monomial. Sufficiency is diagonal division by $b^i$. Allowing chain homotopies cannot alter the test on degree zero. Modulo $p^N$, the least exponent for $\alpha=p^j$ is
$$
j=\min\{N,\lceil v(M-1)/M\rceil\}.
$$
This follows by solving each diagonal equation modulo $r^{MN}$. At this precision the cone also has a kernel contribution in degree $-1$, so the integral cokernel alone cannot replace the reduced complex.

At $p=5$ the root-DVR lengths of $D/C$ are $vM^2(M-1)/2$. A check of the diagonal exponents and precisions $1\le N\le6$ gave the following integral results, in root, power, second-endpoint order.

| $M$ | $v$ | maximum $r$ exponent | length | least $p$ exponent |
|---|---|---|---|---|
| 5 | 1,5,2 | 4,20,8 | 50,250,100 | 1,4,2 |
| 25 | 1,5,2 | 24,120,48 | 7500,37500,15000 | 1,5,2 |

## An exact joint test for maps over the base

Suppose a proposed simultaneous comparison induces a map on these ordinary residues with a perfect source $P$ over $B$ and two **specified** base-complex arrows $f_i:A\to L_i$, with shifts already included. The required hypothesis is that the ordinary targets with their arrows really are tensor products of this base diagram with $C$ and $D$, and that comparison is the natural restriction. Put
$$
K=\operatorname{RHom}_B(P,\operatorname{fib}(A\xrightarrow{(f_1,f_2)}L_1\oplus L_2)).
$$
The fiber differential on pairs is $(dx,fx-dy)$. A class in $H^q(K)$ thus retains the map and the two nullhomotopies together. For prescribed inhomogeneous homotopies one can apply the test to differences from a fixed compatible reference when one exists.

For an actual strict class $\xi=\sum \xi_{ij} V^iW^j\in H^q(K\otimes_B D)$, lifting that class after base pushforward requires and suffices that
$$
\boxed{\quad \xi_{ij}\in b^i H^q(K)\quad\text{for all }i,j.\quad}
$$
Indeed both coefficient algebras are finite free and the map of complexes is diagonal, including on the two homotopy components. This works with arbitrary torsion in $H^q(K)$ and after replacing $K$ by its actual derived reduction. It does not require an underived reduction of cohomology. For an ordinary diagram with a specified comparison $u$ but without this tensor description, the necessary and sufficient class test is vanishing in the cofiber of the induced map of joint complexes. The diagonal formula then needs a separate proof. AKS36 §3 gives the chain map incorporating non-strict comparison homotopies.

**Adversarial example on these coefficient rings.** Take $P=A=L_1=L_2=B$ in degree zero with both arrows multiplication by $b$. In joint degree one choose the strict pair $(0,bV^{M-1})$. Each individual class is zero, since either coordinate lies in $bD$. But their difference survives the joint quotient by pairs $(bx,bx)$. The difference of a lifted pair would belong to $C$, whereas $bV^{M-1}\notin C$ for $M>2$. Its exact scalar obstruction ideal is $(b^{M-2})$. This falsifies sufficiency of two separate tests even after base pushforward. The arrows in this example are test arrows, without identification with the original marked cups.

## Trace alone and the actual marked comparison

On the monic two-root algebras the ordinary multiplication trace is $M^2$ times the constant coefficient. Iterating the two monic bases proves this since each nonconstant power below $M$ has zero multiplication trace at its own stage. Taking $s_0:D\to C$ to retain just the constant coefficient therefore gives $\operatorname{Tr}_C s_0=\operatorname{Tr}_D$ with no scalar. One can even retain the entire $V^0$ row. Such a map does not reverse $i$. This refutes any deduction of the conductor cost solely from equality of these traces. This test does not equate multiplication trace with dualizing coefficient extraction or with a weighted gauge trace.

[AP176 §2](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/109-ordinary-weighted-cup-overlap-obstruction.md) detects the actual nonzero first-bottom overlap at $M=5,25$ before transfer by the mixed form $dX\wedge dY$. Forgetting module structure along an affine map preserves nonzero ordinary module morphisms on cohomology, but taking a trace or changing the support map need not. In particular AP176's ordinary overlap is before adjoining the splitting root of $1-Z$. Its Kummer factor trivializes upon adjoining that root. No identification of its mixed projection with an individual coefficient $\xi_{ij}$ above is given. [AP177 §§2–4](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/d7b5a1c8e77d223c73793afb0aead2520bb31c1f/research/additive-period-geometry/110-ambient-blowup-supported-row-transfer.md) provides an ambient open-support transfer with a prescribed trace without a raw row lift. The conductor bound applies to any simultaneous map whose ordinary residue composite must be scalar identity on the whole strict row. It is not a bound on that transfer merely from its trace. To apply the finer test to the requested marked class one needs the ordinary realization of both original arrows, source ideals and homotopies, including the comparison from single-total logarithmic support. The cited results do not supply that identification.
