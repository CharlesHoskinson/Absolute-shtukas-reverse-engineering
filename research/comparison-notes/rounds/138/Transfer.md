# What survives transfer and base change?

[Guide](Studies.md) · [Finite examples](Transfer.py)

Nonunit interpolation parameters and ramification have explicit costs. Normalized base change alone does not remove them.

**Verdict:** `counterexample` (explicit missing factor-of-2 parameter constraint in `81a-transfer-models.md:139` vs `:143, 163`, surviving CP-S05 `brox/f43f023d`, together with verified local conditional reduction lemmas and explicit constants across denominators, base change / field extensions, and boundary contacts).
**Scope boundary:** Every Diophantine deduction in `79a`, `79b`, `81a`, `81`, `81b`, `45`, and `46` remains conditional on its cited unverified external inputs ([W], [V], [ACH], Pasten, IR42). No P0 proof or independent certification of the December manuscripts is claimed ([`brox/f43f023d/MASTER_PLAN.md:7-24, 97`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/MASTER_PLAN.md#L7-L24); [`brox/ffcbb5ce/BOTTLENECKS.md:187-197, 213-239`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ffcbb5ce06dc9b6d677cad3ab1ce781c38e8ea96/BOTTLENECKS.md#L187-L197)).

 Note the document-ID mapping: `79a-uniform-transport.md` is **IR77-U** (companion to `79b-transport-review.md`, IR77 review), `81a-transfer-models.md` is **IR79a** (appendix to `81-effective-degree.md`, IR79, and `81b-simulation-scales.md`, IR79b), `45-general-height.md` is **IR43**, and `46-number-fields.md` is **IR44**.

---

## 1. Exact Definitions and Transfer Architecture

Let $F$ be a number field of degree $d=[F:\mathbf Q]$, integer ring $O_F$, absolute different $\mathfrak D_F$, logarithmic root discriminant $\delta_F=d^{-1}\log|\operatorname{disc}F|$, $R=1+\log(2d)$, and $E=R+\delta_F$ ([`brox/63679bc2/research/independent/79a-uniform-transport.md:11-15`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L11-L15)). Normalized local weights $n_w=[F_w:\mathbf Q_v]/d$ satisfy $\sum_{w\mid v}n_w=1$ at every rational place $v$. Houses $h_\square(x)=\log^+\max_{\sigma:F\to\mathbf C}|\sigma x|$ and joint row heights
$$
h_{\rm row}(\mathcal M)=\sum_{w\mid\infty}n_w\log^+\max_{A\in\mathcal M}\|A\|_{\infty,\mathrm{rows}}+\sum_{w\nmid\infty}n_w\log^+\max_{A\in\mathcal M}\|A\|_w
$$
are defined in [`brox/63679bc2/research/independent/79a-uniform-transport.md:21, 83-88`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L21).

The four stress-tested transfer models are:
1. **IR79a ([`brox/328e4725/research/independent/81a-transfer-models.md:1-189`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/81a-transfer-models.md#L1-L189)):** recursive ZFC-fragment sentences specifying (a) the numerical matrix exclusion (A1) (`:24-70`), (b) finite packet/derivative identities (`:72-80`), and (c) the prime-independent geometric witness implication (A2)$\implies$(A3) (`:81-188`), supplying the undifferentiated cone polynomials required by IR78 §1 ([`brox/5dc7ad00/research/independent/80-single-point.md:29-46`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/5dc7ad00d2122a9989ff25a9ff1aa8873395c042/research/independent/80-single-point.md#L29-L46)).
2. **IR77-U ([`brox/63679bc2/research/independent/79a-uniform-transport.md:1-462`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L1-L462)) and IR77 review ([`brox/63679bc2/research/independent/79b-transport-review.md:1-99`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79b-transport-review.md#L1-L99)):** standalone growing-generator transport (Lemma U), common indexed refinement, Hermite denominator clearing (`(U11)`), Taylor correction (`(U21)`), buffered inverse-permutation repairs, and halved midpoint curvature (`R77-B`).
3. **IR48 / IR49 boundary-contact and base-change transfers ([`brox/aeaa8ada/research/independent/50-one-coordinate.md:112-273`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/aeaa8adaf8cea8226fbe034f2c54dbaf928321c6/research/independent/50-one-coordinate.md#L112-L273); [`brox/78ec84ab/research/independent/51-jacobian-minors.md:146-177`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/78ec84ab32feaefc8ad147d735c94edaebe7eb6b/research/independent/51-jacobian-minors.md#L146-L177); inherited by [`brox/63679bc2/research/independent/79b-transport-review.md:93`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79b-transport-review.md#L93) and [`brox/328e4725/research/independent/81-effective-degree.md:111-218`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/81-effective-degree.md#L111-L218)):** degree-8 auxiliary field extension with $\delta_L\le\delta_F+C_*$, principalization $J_\pi\ge B$ on $X\times\mathbf P^1$, and weak toroidalization $K_Y+E=f^*(K_T+B)$.
4. **IR43 / IR44 arithmetic-surface height transfers ([`brox/63189622/research/independent/45-general-height.md:1-155`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/45-general-height.md#L1-L155); [`brox/1d7774d6/research/independent/46-number-fields.md:1-259`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/1d7774d6b55f09e513425d81ee9520fd460ae668/research/independent/46-number-fields.md#L1-L259)):** multi-modification height bounds over $\mathbf Q$ and arbitrary number fields $K$, local blowup equations, close/nonclose archimedean overlap, and fractional-ideal counting.

---

## 2. Explicit Counterexample in IR79a §4 (`81a-transfer-models.md:139`)

### 2.1 First unsupported step and exact factor-of-2 cutoff defect

In [`brox/328e4725/research/independent/81a-transfer-models.md:96-143`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/328e472550620b4750ca10b53ce7845e4556503f/research/independent/81a-transfer-models.md#L96-L143), with $s\ge 2$, $l=s-1$, $P=p^l$, $D=AP$, $\ell_0\ge 2$ satisfying $\ell_0-1\ge J_0+(1+c_0')M_0$, and rational $\omega>0$ with $A\omega\in\mathbf Z$, the numerical tests impose:
- `81a-transfer-models.md:119-123`: $A\ge J'$, $rlh_*\le 1/2$, and (A2);
- `81a-transfer-models.md:135-136`: $b_Y=A(a(\ell_0+6\omega)+1+2s\omega q_Y)$ and $b_Z=A(b(\ell_0+6\omega)-1+2s\omega q_Z)$;
- `81a-transfer-models.md:139`:
  $$4\omega A\ge 2ms+2,\qquad \min(b_Y,b_Z)\ge s(2ms+1),\qquad \omega(6a+2sq_Y)\le\delta,\qquad \omega(6b+2sq_Z)\le\delta.$$

From these hypotheses, `81a-transfer-models.md:143` asserts existence of the polynomials of IR78 §1 ([`brox/5dc7ad00/research/independent/80-single-point.md:31-40`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/5dc7ad00d2122a9989ff25a9ff1aa8873395c042/research/independent/80-single-point.md#L31-L40)) with **"agreement through weight $(2ms+2)P$"**. However, the verification in `81a-transfer-models.md:163` states verbatim:
- *"use $T_0=T=A$ and cutoff $2\omega D$. The base factors start with exponent $(\ell_0+6\omega)D$ and retain at least $(\ell_0+4\omega)D$ ... Agreement holds through $2\omega D$ by the truncation argument."*

Since $D=AP$ (`81a-transfer-models.md:102`):
1. The retained base-factor exponent is $(\ell_0+4\omega)D=(\ell_0 A+4\omega A)P=(L+4\omega A)P$, which satisfies $(L+4\omega A)P\ge (L+2ms+2)P>(L+2ms+1)P$ (`80-single-point.md:35-36`) under $4\omega A\ge 2ms+2$.
2. The truncation agreement weight is $2\omega D=(2\omega A)P$. The hypothesis $4\omega A\ge 2ms+2$ only guarantees $2\omega A\ge ms+1$, **not** $2\omega A\ge 2ms+2$.

**Counterexample Proposition 2.1 (Explicit missing factor-of-2 parameter constraint).**
For every $m\ge 1$ and $s\ge 2$, the integer band
$$
k:=A\omega \in \left[\left\lceil\frac{ms+1}{2}\right\rceil,\; ms\right]
$$
is nonempty (cardinality $\lfloor(ms+1)/2\rfloor\ge 1$). Every $k$ in this band satisfies $4\omega A=4k\ge 2ms+2$ (passing `81a-transfer-models.md:139`) and $L+4\omega A>L+2ms+1$, yet produces truncation agreement weight
$$
2\omega D=(2k)P\le 2ms\,P < (2ms+2)P,
$$
strictly violating the claimed conclusion of `81a-transfer-models.md:143` (and `80-single-point.md:40`) by $(2ms+2-2k)P\in[2P,(ms+1)P]$.

**Concrete full-tuple counterexample satisfying ALL of `81a-transfer-models.md:96-139` (including (A2)).**
Take $r=1$, $\nu=1$, $C_0=1$ ($C_{\rm coh}=8$), $J'=J_0=c_0'=0$, $a=b=2$, $m=2$, $q_Y=q_Z=0$, $\delta=1/2$, $l=2^{4098}$, $s=l+1$, $N=l+1$. Using the exact elementary harmonic-block bound $1+j/2\le H_{2^j}\le 1+j$ (proved by grouping the $j$ dyadic blocks $(2^{t-1},2^t]$ of $2^{t-1}$ terms each, bounded between $1/2$ and $1$), we have $H_l\in[2050,4099]$, hence:
- $q_0=16/H_l\le 16/2050$, so $C_{\rm coh}\cdot 2^2(q_0+q_0)=64 q_0\le 1024/2050=512/1025<1/2$ with slack $1/2050$;
- $M_0=(l+1)/H_l\in[(l+1)/4099,(l+1)/2050]$; let $A$ be any integer multiple of $\operatorname{denom}(M_0)$ with $A\ge 10^6 l^3$;
- $rlh_*=l^3/(M_0 A)\le 4099 l^3/((l+1)\cdot 10^6 l^3)<1/2$, and $C_{\rm coh}(G'M_0 h_*+4Grlh_*)\le 8(l^2/A+4(2+1/M_0)l^3/A)<1/2050$, so **(A2) holds strictly**;
- take $\ell_0=2+\lfloor M_0^{\rm hi}\rfloor$ (so $\ell_0-1\ge M_0$) and set $k=A\omega=ms=2s\in\mathbf Z$, $\omega=2s/A$:
  - $4\omega A=8s\ge 4s+2=2ms+2$ (**passes `:139`**);
  - $\min(b_Y,b_Z)\ge 3A\ge 3\cdot 10^6 l^3\ge s(4s+1)=s(2ms+1)$ (**passes `:139`**);
  - $\omega(6a+2sq_Y)=\omega(6b+2sq_Z)=24s/A\le 24s/(10^6 l^3)<1/2=\delta$ (**passes `:139`**);
  - **yet** $2\omega D=(2k)P=4sP<(4s+2)P=(2ms+2)P$, failing `:143` and `:163`.

### 2.2 Clean local repair and verification of the remaining `(A2) => (A3)` steps

**Repair Lemma 2.2.** Replacing $4\omega A\ge 2ms+2$ in `81a-transfer-models.md:139` by
$$
2\omega A \ge 2ms+2 \qquad(\text{equivalently } A\omega \ge ms+1)
$$
closes the cutoff gap unconditionally: $2\omega D=(2\omega A)P\ge (2ms+2)P$ establishes `:143` from `:163`, and automatically strengthens the retained base-factor excess to $4\omega A\ge 4ms+4>2ms+1$ for `80-single-point.md:35-36`. Existence of standard $(s,\ell_0,\omega,A)$ in `81a-transfer-models.md:173` is unaffected since $A$ is chosen last as a sufficiently large common multiple of $\operatorname{denom}(M_0)$ and $\operatorname{denom}(\omega)$.

The remainder of `(A2) => (A3)` in `81a-transfer-models.md:147-187` is locally sound:
- For $b_j=c_j-H_l/N$, $\sum b_j=0$, $|b_j|\le 1$ (since $H_l\le l<rl+1=N$), and $\sum b_j^2=\sum_{j=1}^l j^{-2}-H_l^2/N<\pi^2/6<2$;
- $g(x)=x(2+2x)^{r-1}$ satisfies $g(x)\le 2^{2r}(x+x^r)$ and $g'(x)=(2+2x)^{r-2}(2+2rx)\le r(2+2Z_*)^{r-1}=G'$ on $[0,Z_*]$;
- Cell coordinate widths sum to $\frac{r}{M_0 A}\sum_{j=1}^l j p^{j-l}\le \frac{rl(l+1)}{2M_0 A}\le h_*$, with excess volume $(1+h_*)^{rl}-1\le 2rlh_*$ for $rlh_*\le 1/2$;
- Cohomology restriction induction satisfies $1+2\cdot 3^{a'-1}\sum_{k=1}^{b'}(1+k)^{a'-1}\le 3^{a'}(1+b')^{a'}$, and $h^0-h^1$ is superadditive on short exact sequences (the extra term $\dim\operatorname{im}(H^1(C)\to H^2(A))\ge 0$).

---

## 3. Denominators, Non-Unit Clearing, and Taylor Repairs in IR77-U (`79a`)

**Lemma 3.1 (Sharp Hermite denominator and small-prime pole obstruction; `79a-uniform-transport.md:155-185, 294`).**
For node count $M\ge 2$ and multiplicity $\nu\ge 1$, every polynomial entry of $R_Z=\Phi\operatorname{trans}_Z\Phi^{-1}\in\mathbf Q[Z]^{M\nu\times M\nu}$ has degree $\le M\nu-1$ and coefficient denominator dividing $((M-1)!)^{2\nu-1}$, which strictly divides $(M!)^{2\nu}$.
*Proof sketch:* In the cardinal factor $g_j(Z)=\prod_{i\ne j}\big(\frac{Z-i}{j-i}\big)^\nu$, $\prod_{i\ne j}|j-i|=j!(M-1-j)!\mid (M-1)!$. In the truncated reciprocal $g_j(j+U)^{-1}\bmod U^\nu=\prod_{i\ne j}(1+U/(j-i))^{-\nu}$, each term of order $a<\nu$ has denominator $\prod_{i\ne j}|j-i|^{k_i}$ with $\sum k_i=a$; since every $|j-i|\le M-1$ divides $(M-1)!$, its $p$-adic valuation is at most $a\cdot v_p((M-1)!)$. Multiplying by $U^h$ ($0\le h<\nu$) uses $a\le\nu-1-h\le\nu-1$, so every cardinal coefficient has denominator dividing $((M-1)!)^{2\nu-1}$. Divided Taylor sampling $[U^{h'}]c_{j,h}(j'+Z+U)$ introduces only integer binomial coefficients. Equality holds at $(M,\nu)\in\{(2,1),(3,1),(4,1)\}$, and at $(4,2)$ the exact LCM denominator is $108=2^2\cdot 3^3$ with sharp $v_3(108)=3=v_3((3!)^3)$. Consequently, if any simulation prime satisfies $\ell\le M-1$, $R_Z$ can have a genuine $\ell$-adic pole (witnessed at $(4,2),\ell=3$ in `NC2`), making `79a:294`'s bound $\ell_{\min}>M_{\max}$ necessary as well as sufficient.

**Lemma 3.2 (Non-unit $\tau$ clearing, Taylor correction, and inverse-permutation buffer repair; `79a-uniform-transport.md:177-180, 255-271, 322-358`).**
Let $t,\tau\in O_F$ with $\tau\ne 0$, and $A_t=\tau^{M\nu-1}R_{t/\tau}$, $A_{-t}=\tau^{M\nu-1}R_{-t/\tau}$ (`(U11)`). Then:
1. $A_t=\sum_{k=0}^{M\nu-1} C_k t^k\tau^{M\nu-1-k}\in ((M-1)!)^{-(2\nu-1)}\mathrm{Mat}_{M\nu}(O_F)$ has **no $\tau$-denominator** (whereas uncleared $R_{t/\tau}$ acquires a $w$-adic pole whenever $v_w(\tau)>v_w(t)$, witnessed in `NC3`), and $h_{\rm row}(A_t)$ needs no bound on $h_\square(\tau^{-1})$.
2. $A_{-t}A_t=\tau^{2(M\nu-1)}I_{M\nu}$ and $\det(A_t)=\tau^{M\nu(M\nu-1)}$. Multiplying a congruent middle layer $\mathrm{Mid}_i\equiv \mathrm{Mid}_*\pmod{\ell^{b_s}O_{F,w}}$ on both sides by $A_{-t}, A_t$ preserves integrality and $\ell^{b_s}$-congruence in identical coordinates even when $w\mid\tau$ (verified over $\mathbf Z$ and $\mathbf Z[\sqrt{D}]$ for $D\in\{-1,-3,2,5\}$).
3. At good certificate primes $p\nmid N_{F/\mathbf Q}(\tau)\cdot(M-1)!$, $\tau\bmod p\in\mathbf F_p^\times$, and by linearity $\Delta(cR)=c\Delta(R)$ (`79a:106, 186, 373`), scalar clearing leaves $\ker E_{ij}$ and $\operatorname{rank}E'_{ij}$ strictly invariant.
4. For $t_0-t\in\ell O_F$ and $\ell\ge M$, the Taylor-corrected block $\widetilde R_t=\sum_{0\le a<b_s}c_a[Z^a]R_{t+Z}$ (`(U21)`, $c_0=1$, $c_a\equiv(t_0-t)^a\bmod\ell^{b_s}O_F$) satisfies $\Phi^{-1}\widetilde R_t\Phi$ unitriangular with diagonal $1$, hence $\det(\widetilde R_t)=1$; $\widetilde R_t\equiv R_{t_0}\pmod{\ell^{b_s}O_{F,w}}$ (failing if $\ell\nmid(t_0-t)$ with $b_s<M\nu$, `NC4`); exact row identity $[Z^a]R_{t+Z}[j\nu+h,:]=\binom{h+a}{a}R_t[j\nu+h+a,:]$ for $h+a<\nu$, yielding discrepancy rank increase at most $C_{\rm dim}(b_s-1)/\nu<C_{\rm dim}b_s/\nu$ (`79a:330`); and $\Pi^{-1}\widetilde R_t\Pi\equiv I\pmod{\ell^{b_s}}$ for any completion permutation $\Pi$ (`79a:352`).

---

## 4. Base Change and Finite Field Extensions (Ramified & Unramified)

**Lemma 4.1 (Base-change invariance of IR77-U / IR79a (A1) transfer data; `79a:366`; `81a:26, 41-44`; `81b:237`).**
Let $L/F$ be any finite extension of number fields (Galois or non-Galois, tamely or wildly ramified). For every place $w$ of $F$, $\sum_{w'\mid w} n_{w'}=n_w$ and $|x|_{w'}=|x|_w$ for all $x\in F$. Therefore:
1. $h_\square$, $h_{\rm row}(\mathcal M)$, and weighted local probe minima $\sum_w n_w\min_\alpha\log\|S_\alpha\|_w$ are **strictly invariant** under $F\hookrightarrow L$.
2. For any rational simulation prime $\ell$, $O_{F,w}\subset O_{L,w'}$ and $|\ell^{b_s}|_{w'}=\ell^{-v_{w'}(\ell^{b_s})/e(w'/\ell)}=\ell^{-b_s}$ independent of ramification index $e(w'/\ell)$. Hence simulation-prime integrality and normalized approximation errors $\le\exp(-e^{-410X}h/2)$ are **strictly invariant** under $F\hookrightarrow L$.
3. Every rational prime $p$ splitting completely in $L$ splits completely in $F$ with identical residue field $\mathbf F_p$. Thus passing to $F(i)$ (`79a:366`, `81b:237`) preserves all hypotheses of (A1) (`81a:28-51`) with zero quantitative loss.

**Lemma 4.2 (Ramification–Truncation Conservation Law for boundary contacts; `50-one-coordinate.md:121-188`; `81:139-162`; `46:10-43`).**
Let $L/F$ be a finite extension of degree $[L:F]$, and let $S$ be a finite set of finite places of $F$ carrying positive contact orders $n_v>0$, pulled back to $n_w=e(w/v)n_v$ for $w\mid v$. Then:
1. The untruncated contact height $h_D(P)=\frac{1}{D_F}\sum_{v\in S}n_v\log Nv$ is strictly invariant under $L/F$.
2. The truncated counting function $N^{(1)}(D,P;L)=\frac{1}{D_L}\sum_{v\in S}\sum_{w\mid v}\log Nw$ satisfies the exact conservation identity and inequality
   $$
   0 \le N^{(1)}(D,P;F) - N^{(1)}(D,P;L) = \frac{1}{D_L}\sum_{v\in S}\sum_{w\mid v}(e(w/v)-1)\log Nw \le \frac{1}{D_L}\sum_{\text{all }w} v_w(\mathfrak D_{L/F})\log Nw = \delta_L - \delta_F,
   $$
   with $N^{(1)}(D,P;L)=N^{(1)}(D,P;F)$ if and only if $L/F$ is unramified at every $v\in S$ (failing strictly whenever $L/F$ ramifies on $S$, witnessed in `NC5`).
3. At any wildly ramified place $w\mid v$ ($p\mid e(w/v)$), $v_w(\mathfrak D_{L/F})>e(w/v)-1$ strictly (witnessed for $\mathbf Q(i)/\mathbf Q$ at $2$, $\mathbf Q(\sqrt{2})/\mathbf Q$ at $2$, and non-Galois $\mathbf Q(\sqrt[3]{2})/\mathbf Q$ at $3$ in `NC6`), so $\delta_L-\delta_F$ strictly exceeds $N^{(1)}_F-N^{(1)}_L$ by the wild excess plus off-$S$ ramification.
4. For IR48.2's elementary abelian degree-8 extension $L/F$ (`50-one-coordinate.md:123-188`): all 9 primes $\{17,41,73,89,97,113,137,193,233\}$ are prime and $\equiv 1\pmod 8$; Case 2's dyadic 3-partition gives kernel dimension $\ge D/2+t-(D+2t)/3-D/128-2=\frac{61}{384}D+\frac{t}{3}-2>2$ for all $D\ge 128, t\ge 1$; Serre's bound $v_w(\mathfrak D_{L/F})\le e-1+v_w(e)$ gives $\delta_L-\delta_F\le \max(\log 8, \frac12\log(137\cdot 193\cdot 233))<\log 8+\log 2+3\log 233=C_*$; and the balance identity $E_i^{\rm fin}+E_i^{\rm arch}=\delta_L/2$ yields total contact loss $\le m(\delta_L+2\log J)\le 2m(\delta_L+\log J)$ (and in fact $m(\delta_L+\log J)$ by the equal-size split of places), with $R_L\le R_F$ causing zero inflation of the reduced-count coefficient `1`.

---

## 5. Boundary Contacts, Crossings, IR43/IR44 Surfaces, and IR77-U Geometry

1. **IR48 principalization at $k$-fold normal crossings (`50-one-coordinate.md:200-206`; `81:135`; `79b:93`):** Along any exceptional divisor $E$ with orders $v_1,\dots,v_k$ on crossing components of $D$ ($v=\sum v_j\ge 1$) and order $w\ge 1$ on $Z$, pulling back $\frac{dx_1}{x_1}\wedge\dots\wedge\frac{dx_k}{x_k}\wedge\frac{dy}{y}\wedge\cdots$ produces at most a simple pole in $du/u$ (since $\frac{du}{u}\wedge\frac{du}{u}=0$), giving $\operatorname{ord}_E(J_\pi)\ge v+w-1\ge v\ge\min(v,m_0 w)=\operatorname{ord}_E(B)$ for all $m_0\ge 2$.
2. **IR49 toroidal crossing indicator (`51-jacobian-minors.md:156-176`; `81:178-196`):** With $E'=B_1+B_2=(f^{-1}B)_{\rm red}$, the local contact indicator satisfies $I(E')-I(B_2)=\max(I(B_1),I(B_2))-I(B_2)=I(B_1)(1-I(B_2))\le I(B_1)$ for all $(I(B_1),I(B_2))\in\{0,1\}^2$, retaining coefficient `1` even at simultaneous crossings.
3. **IR44 (`46-number-fields.md:52-235`) and IR43 (`45-general-height.md:23-103`):** The local blowup exponent identity $|e_{\mathfrak p}|+k_{\mathfrak p}-2(-e_{\mathfrak p})_+=e_{\mathfrak p}+k_{\mathfrak p}$ (`46:91-95`) holds identically on $S_0\sqcup S_1\sqcup S_\infty$. At nonclose embeddings ($|z_\sigma-1|>1/2$), $R_1+R_z=(1+|z_\sigma|)/8<|1-z_\sigma|$ (strictly disjoint); at close embeddings ($|z_\sigma-1|\le 1/2$), IR43's radii $(1/2,|z|/4)$ overlap (`NC8`), while IR44's nested radii $R_1=1, R_z=|1-z_\sigma|/2$ satisfy $B(z_\sigma,R_z)\subset\{0<|T-1|\le 3/4\}$ and $R_z/|z_\sigma|\ge|1-z_\sigma|/3>|1-z_\sigma|/8$. The prime-norm ordering bound (`46:228`) satisfies $N_i\ge 1+i/D>i/D$ even including prime-power norms. Under base change $L/K$, Theorem IR44.1 (`46:21-28`) has invariant LHS $\log^+H$ while its RHS grows linearly in $[L:K]$ via $\frac12\log|\operatorname{disc}L|$ and $D_L$.
4. **IR77-U profiles, constant DAG, and `79b` midpoint curvature (`79a:38, 200-217, 255-263`; `79b:59-71`; `81a:53-58`):** The constant-choice order in `79a:38` is a strict 12-node DAG with $C_7,C_8\prec C_6\prec D_0\prec C_3\prec C_4,C_5,u_0$. Rectangular degree protection $(w-1)r_0\le w$, displacement exponent $(w-j)+(j-1)r_0\le w-7/8<w-3/4$, omitted-root balanced inequalities (failing under a double-step mutation, `NC7`), halved midpoint curvature $\frac{1+\sqrt{1+4t^2}}{2}-\sqrt{1+t^2}\le t^2/2$, and `(A1)` numerical margins (`81a:53-58`) all hold cleanly.

---

## 6. CP-S05 Upstream Delta (`brox/f43f023d`)

We inspected [`brox/f43f023d/checkpoints/CP-S05-IR77-79-reviewed-transfer.md:1-30`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/checkpoints/CP-S05-IR77-79-reviewed-transfer.md#L1-L30), [`brox/f43f023d/research/independent/81c-review-and-refinements.md:76-142`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81c-review-and-refinements.md#L76-L142), and [`brox/f43f023d/research/independent/81a-transfer-models.md:110-170`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81a-transfer-models.md#L110-L170):
- **No material change to our `counterexample` verdict:** CP-S05 left [`brox/f43f023d/research/independent/81a-transfer-models.md:139`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81a-transfer-models.md#L139) (`4\omega A \ge 2ms + 2`), `:143` (agreement through `(2ms+2)P`), and `:163` (cutoff `2\omega D`) **completely unchanged**. Thus Proposition 2.1's factor-of-2 cutoff defect remains open in CP-S05.
- **Refinements verified under CP-S05:** R79-A ([`brox/f43f023d/research/independent/81a-transfer-models.md:114-115`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81a-transfer-models.md#L114-L115); `81c-review-and-refinements.md:78-98`) replaces $q_0$ by $5r^2\nu/H_l$ and $h_*$ by $r(2l-2+2^{1-l})/(M_0 A)$ (exact mesh sum at $p=2$; our checker verifies both $\sum_{j=1}^l j 2^{j-l}=2l-2+2^{1-l}$ and $2^{r+1}\cdot 3\cdot r!<(5r)^r$ for $r\ge 2$). Under R79-A, the concrete full-tuple counterexample to `:139` becomes even smaller ($l=2^{1282}$ instead of $2^{4098}$, verified as case 2 of `ir79a_full_tuple_counterexamples=2` in `Transfer.py`). R79-B (`81c:102-112`) generalizes $\Sigma_{1000}$ to a fixed $\Sigma_j$ fragment, and `81c:122-128` confirms the IR77-U, IR48, and IR49 transfer interfaces matching §§3–5 above.

---
