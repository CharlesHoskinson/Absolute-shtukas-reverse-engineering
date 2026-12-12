# IR53 — From Witt sections to a degree bound over varying number fields

Let $C^-$ be the specialized determinant of [IR47](49-logarithmic-lines.md). In the absence of a boundary its degree is $h_{K_X}-\delta_F$, where $\delta_F$ is the logarithmic root discriminant of the point field. We give an arithmetic criterion for an upper bound on this degree, first on rational varieties. By [IR48](50-one-coordinate.md) and [IR49](51-jacobian-minors.md) this suffices for general logarithmic determinants when the error is controlled on the auxiliary fields there.

**Conditional transfer.** The inputs from the December manuscripts are specified separately. Write [V] for [OpenAI, *Vojta’s conjecture and strong Bombieri–Lang*](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf), [W] for [*The abc conjecture*](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/paper.pdf) and [ACH] for [*Adelic comparison for tensors and Hodge filtrations*](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/paper.pdf), all at the [IR51 pin](../../checkpoints/CP-IR51-december-audit.md). We use [[V] Proposition B.2](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L8418-L8462) for polynomial witnesses and [Proposition 13.3](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L6632-L6752) for the twist. The original arithmetic argument in [Appendix C](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L8649-L9162) treats rational points. Here the number field varies before the choice of the auxiliary degree, the target can be isolated, and there is a single exceptional set. We use neither preprint’s main Diophantine conclusion.

The missing arithmetic ingredient in the strongest generality is a system of matrices over number fields. Section 9 proves sufficiency of explicit matrix conditions, conditional on the indicated tensor comparison. This distinguishes the arithmetic work still required from geometric questions about the Witt sections.

## 1. Conditional result

Let $K$ be a fixed number field, $X/K$ smooth projective and $K$-rational of positive dimension $m$. Let $A$ be ample. For a finite extension $F/K$ write

$$
d=[F:\mathbf Q],\qquad \delta_F=d^{-1}\log|\operatorname{disc} F|,\qquad
 \Lambda_F\ge 1+\delta_F+\log(2d),\qquad
 n_v=[F_v:\mathbf Q_{v_0}]/d .
$$

Take any family of fields $F/K$ closed under $K$-conjugation, and any such cost $\Lambda_F$ invariant under those conjugations. We may also work with pairs of fields and a specified presentation of each, taking the conjugate presentation along. Write $O_F$ for the ring of integers. Use absolute logarithmic heights, maximum norms and absolute values extending the usual ones on $\mathbf Q$. The house of an array of algebraic integers is the maximum entry norm over all archimedean embeddings, written $\|\cdot\|_\square$.

Suppose a line bundle $L$ on $X$ satisfies the [section condition of [V]](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L6371-L6404), with the following splitting provision. For every finite extension of $K$ there are arbitrarily large rational primes splitting completely in that extension and $\mathbf Q(i)$, with the required Witt section at a place of $K$ above each. The parameters $s,T_0,M$ stay fixed. For the canonical twists the sections are available at all sufficiently large good split primes by the argument of [V] Proposition 13.3. The applications through IR49 require only $K=\mathbf Q$. For other base fields include the split-place versions of those two propositions as explicit hypotheses. This avoids inferring any arithmetic uniformity from a change of ground field.

**Theorem IR53.1.** Assume the arithmetic obstruction in §2 for this family and cost. For every $\epsilon>0$ there is a proper closed $Z\subset X$ over $K$, independent of $F$, and a constant independent of $F$, such that

$$
h_L(x)\ge -\epsilon h_A(x)-O_{X,K,L,A,\epsilon}(\Lambda_F)
 \quad\text{for all included }F/K,\quad x\in (X\setminus Z)(F).                    \tag{1}
$$

In particular, applying (1) to $L=c(A-M'K_X)$ for a sufficiently large integer $M'$ and the fixed positive multiple $c$ of [V] Proposition 13.3 gives

$$
h_{K_X}(x)\le \epsilon h_A(x)+O_{X,K,A,\epsilon}(\Lambda_F).             \tag{2}
$$

The cost in (2) is the same one as in the obstruction, up to a constant. We do not obtain coefficient one on $\delta_F$ or an algorithm for $Z$.

## 2. Minimal sufficient one-target hypothesis

Fix $s\ge2$, a number $b_0\ge2$ of alternatives, $C_*\ge1$, $\rho>0$, $0<\zeta\le1$. Use the order of parameters in [[V] Theorem 3.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L1332-L1418). Choose large $B$, then large $k$, any power of two $Q\ge2$, then large $n$ divisible by $Q^2$. Write $X_0=nB$. All these choices precede $F$. For each field and scale we may prescribe a finite extension containing $F(i)$ for the splitting condition, and a lower bound $T_{\min}(F,H)\ge H$ on an integer $T$. To state the obstruction, fix these prescriptions. The obstruction asserts that the following data are impossible along any sequence with $H/\Lambda_F\to\infty$ and all preceding parameters fixed.

The forbidden data use $T\ge T_{\min}(F,H)$, $b_{\rm sim}=\lfloor e^{-10X_0}T\rfloor$, $f\le Q$, $r\times D_{\rm col}$ matrices with $\log r=o(TH)$, $\log(r/D_{\rm col})\le n$. They consist of the following.

* One target $z_*\in \mathcal O_F^f$ of house at most $e^{2H/k}$ and $b_0$ full-column-rank probes $S_\alpha$ over $O_F$, each on its own disjoint row block. Their houses are at most $e^{3TH}$ and

$$
\sum_v n_v\min_\alpha\log\|S_\alpha\|_v\le-\zeta TH.
$$

* Between $e^{900X_0}$ and $e^{999X_0}/b_0$ distinct rational primes $\ell$ in

$$
e^{-400X_0}H\le\log\ell\le e^{-399X_0}H .
$$

For each, a single label $z_\ell\in \mathcal O_F^f$ with $\log^+\|z_\ell\|_\square\le e^{-390X_0}H$, and matrices $D_{\ell,\alpha}$ for $\alpha\ne1$, with $\log^+\|D_{\ell,\alpha}\|_\square\le e^{-150X_0}TH$. Require

$$
z_\ell\equiv z_*\pmod{\ell^s O_F},\qquad
 D_{\ell,\alpha}\equiv S_1-S_\alpha\pmod{\ell^{b_{\rm sim}} O_F}
 \quad(\alpha\ne1).
$$

* For arbitrarily large rational primes $p$ splitting completely in a prescribed finite extension of $F$ containing $i$, and one chosen place over $p$, there is a $D_{\rm col}\times r$ matrix $G$ of scalar Witt polynomials over $\mathbf F_p$ with weighted degrees $\le C_*TP$, $P=p^{s-1}$. Map all centers to $W_s(\mathbf F_p)$ via that place modulo $p^s$, and reduce the probes modulo $p$. Through weight $\rho TP$ the identities are

$$
GS_\alpha=I\text{ at } z_*\quad(\text{all }\alpha),\qquad
 GD_{\ell,\alpha}=0\text{ at }z_\ell\quad(\text{all }\ell,\alpha\ne1).
$$

This one-label version needs no general lists of sums at a simulation prime. The restricted target requirements are stronger than $GS_1=I$. The fixed-alternatives change adds no geometric obstruction to [V] §5. Stack all helper differences at $M$ and append all target differences at $M$ in $U'$. The local simulation map appends each target difference from its own helper block simultaneously. In Lemma 5.2 choose the minimizing alternative separately at each place and select its corresponding difference. In Lemma 5.3 treat $(\ell,\alpha)$ as separate tags and use the same transport for repeated labels. The total number of tags stays below $e^{1000X_0}$. Section 9 verifies this implication including the two orders of limits.

## 3. Uniform balancing and digits

For a nonzero fractional ideal $I$ and real numbers $t_v$ at infinity with $\sum_{v\mid\infty} n_v t_v=(\log NI)/d$, Minkowski's convex body theorem on intervals and disks gives $0\ne u\in I$ with $|\sigma u|\le \exp(t_v+\delta_F/2)$. Indeed the covolume in ordinary real and complex coordinates is $2^{-r_2}N I\exp(d\delta_F/2)$ and the ratio of the volume to $2^d$ times the covolume is $(\pi/2)^{r_2}$. Equality is handled by enlarging and taking a limit.

Use the $d$ independent algebraic integers $b_i$ of house $\le d e^{2\delta_F}$ from [IR52 §2](54-field-interpolation.md). The vectors $u b_i\in I$ are a real basis of the Minkowski space. In coordinates scaled by $e^{-t_v}$, rounding in this basis gives covering radius in the maximum norm at most

$$
R=d^2\exp(5\delta_F/2).
$$

Thus every coset of $I$ in $F$ contains an element $g$ with $|\sigma g|\le R e^{t_v}$ at every embedding, and an element with $R e^{t_v}\le|\sigma g|\le 3R e^{t_v}$ by aiming at $2R$ in each scaled coordinate. The real targets respect complex conjugation.

For a nonzero homogeneous block $y=(y_i)$ put $\mathfrak a=\sum y_iO_F$ and $h_y=h([y])$. Take $I=\mathfrak a^{-1}$ and $t_v=h_y-\log\max_i|y_i|_v$. The required mean is $-(\log N\mathfrak a)/d$. The second choice of $g$ in $I$ makes $Y=gy$ integral with

$$
R e^{h_y}\le\max_i|\sigma Y_i|\le3R e^{h_y}.
$$

The extra ideal $g\mathfrak a$ has normalized log norm at most $\log(3R)$. No principal-ideal representative or bound on a regulator is required.

Write $L_F=\log(3R)=O(\Lambda_F)$. If $h=h_Y+h_Z$ for two such projective blocks with $h>0$ and $\beta=\lceil e^{h/k}\rceil$, each balanced coordinate in the first block admits an exact expansion in $O_F$ with

$$
l_Y=1+\lfloor k h_Y/h\rfloor
 \quad\text{digits of house at most }5R\beta .
$$

Indeed, successively divide by $\beta$ choosing the current remainder in its coset modulo $\beta O_F$ with house at most $\beta R$. After $l_Y-1$ divisions the quotient has house at most $3R e^{h_Y}/\beta^{l_Y-1}+2R\le5R\beta$. Use this quotient as last digit. The second block is identical. This works also for a single digit. The number of input slots is independent of $d$.

## 4. A single exceptional set for all algebraic points

Choose embeddings of $X$ by two very ample line bundles with difference $L$, of block sizes $a,b$. Write $h=h_Y+h_Z$ for the sum of corresponding projective heights. Then $h_L=h_Y-h_Z+O(1)$ and $h\le c_A h_A+O(1)$ with constants uniform on algebraic points. It suffices to rule out

$$
h_Y-h_Z\le-\gamma h,\qquad h/\Lambda_F\text{ arbitrarily large},       \tag{3}
$$

off one fixed proper closed set, for any fixed sufficiently small rational $\gamma>0$. Indeed, for bounded $h/\Lambda_F$ one has $|h_Y-h_Z|\le h=O(\Lambda_F)$, and otherwise choose $\gamma c_A<\epsilon$.

Use [V] Proposition B.2 with $0<\delta<\gamma/4$. Denote its integer by $l\ge2$, its exclusion degree by $e$, and the chart by $t:X^\circ\longrightarrow\mathbf A^m$. Shrink this chart to an isomorphism onto an open. As in that proof let $\theta(t)=(\theta_Y(t),\theta_Z(t))$ be a polynomial representative of its inverse, with coefficients in $O_K$ after fixed clearing. Keep a principal open on which all coordinates are nonzero and the formulas hold. Choose $\rho$ small enough for B.2, with $\rho<1/4$, $\rho T_*\in\mathbf Z$ and

$$
c_Y=al+1+\delta\ge(l+\rho)(a-1),\qquad
 c_Z=bl-1+\delta\ge(l+\rho)(b-1).
$$

Exhaust $\overline{\mathbf Q}$ by an increasing sequence of finite Galois number fields containing $K$ and $i$. Choose strictly increasing good primes $p_j$ splitting in the $j$th field and places where the witnesses are available. Extend the chosen places to $\overline{\mathbf Q}$. All sufficiently late primes split in each fixed finite extension, and all fixed algebraic coefficients reduce at these places away from finitely many indices. Fix the nonzero exclusion polynomial $R_{p_j}$ of B.2, of degree at most $e$, for each index.

Let $\nu_e$ be the vector of all monomials of degree at most $e$. Let $E$ be the set of algebraic parameters $u$ such that for every $K$-conjugate $u'$ of $u$ one has $R_{p_j}(\bar u')=0$ eventually. Its vectors $\nu_e(u)$ cannot span the full space over $\overline{\mathbf Q}$. Otherwise a finite basis determinant remains nonzero after reduction for all sufficiently large $j$, contradicting the nonzero coefficient vector of $R_{p_j}$ even on the original members of the basis. The span is Galois stable. Its annihilator has a basis over $K$, as seen by uniqueness of the reduced row echelon form. Thus a single nonzero polynomial of degree at most $e$ over $K$ vanishes on $E$.

Exclude its pullback by $t$ together with the earlier chart exclusions. The result is proper by dominance. After replacing each remaining target and its field by a suitable $K$-conjugate there are infinitely many usable indices. The two block heights and $\Lambda_F$ are unchanged. No simultaneous nonvanishing is required at the helpers, which only use agreement on the open. This choice of exceptional set precedes $F$, the target and all simulation primes. The degree bound does not give a procedure to recognize eventual vanishing.

## 5. Target probes and their normalized saving

Take

$$
B_0=c_Y+c_Z+1,\quad H=B_0 h,\quad
 C_0=(s-1)(c_Y+c_Z),\quad C_*=C_0+4,\quad
 \zeta=\gamma/(2B_0),\quad b_0=ab .
$$

Choose $B,k$ as in §2, taking $k$ so large that $(2l+2\delta+\rho)/k<\gamma/8$. Use the balanced digits of §3. They give a label $z_*$ consisting of the base and digits, with $f=1+a l_Y+b l_Z=O_k(1)$ and

$$
\log^+\|z_*\|_\square\le h/k+O(\Lambda_F).
$$

All $O_k$ constants include the fixed geometry and all earlier parameter choices, never $F,n,H$. In a contradiction sequence (3), take any multiple $T$ of $T_*$ above the prescribed lower bound, $J=\rho T$, $j_0=\lfloor J/2\rfloor$. Eventually $T\ge f$ and the label size requirement holds.

For independent ordinary variables $w$ reconstruct each coordinate by

$$
g_\kappa(w)=\sum_{j=0}^{l_\kappa-1} w_{\kappa,j}w_{\rm base}^j.
$$

For each $\alpha=(i,j)$ let $q_\alpha$ be the product of all $g_\kappa$ except $g_{Y_i},g_{Z_j}$ and set

$$
d_q=(a-1)l_Y+(b-1)l_Z,\quad M_k=c_Yl_Y+c_Zl_Z,\quad
 R_\alpha=q_\alpha^{lT+J},\qquad
 L_T=\lfloor M_kT\rfloor-(lT+J)d_q+J\ge J .
$$

Over every field $q_\alpha$ has degree $d_q$. For an integral label $z$ let $S_{z,\alpha}$ vanish off its own row block and set

$$
S_{z,\alpha}[(\alpha,I),R]=[u^R]R_\alpha(z+u)(z+u)^I,\qquad
 |I|\le L_T,\quad |R|\le J .                                           \tag{4}
$$

The target probes $S_\alpha$ restrict to $z=z_*$ and $|R|\le j_0$. Multiplication by $R_\alpha(z_*+u)$ is invertible on the truncated Taylor ring over $F$ since all coordinates are nonzero. Translates of monomials through degree $j_0$ span this ring, so the probes have full column rank. Their common dimensions satisfy

$$
r=ab\binom{L_T+f}{f},\qquad D_{\rm col}=\binom{j_0+f}{f},\qquad
 \log(r/D_{\rm col})=O_k(1),\qquad \log r=O_k(\log(2T)).
$$

In particular $\log r=o(TH)$ even for unbounded $T/H$. Thus the bounds on both hold after the choice of sufficiently large $n$ and then sufficiently large $h/\Lambda_F$.

Each probe is divisible entrywise by $q_\alpha(z_*)^{lT}$ over $O_F$, since at most $J$ of the $lT+J$ factors contribute a positive increment degree. After removing that factor, the entries are integral polynomials in the label of degree at most

$$
Jd_q+L_T\le T\big((l+1+\delta)l_Y+(l-1+\delta)l_Z+\rho\big)
$$

and coefficient $1$-norm at most $\exp(O_k(T))$. This follows by the binomial expansion around $q_\alpha(w)$ as in [V] (C.6)–(C.7), pp.108–109. At every archimedean place we consequently have

$$
T^{-1}\log\|S_\alpha/q_\alpha(z_*)^{lT}\|_v
 \le (l+1+\delta)h_Y+(l-1+\delta)h_Z+\eta,\qquad
 \eta=(2l+2\delta+\rho)h/k+O_k(\Lambda_F).
$$

For $h/\Lambda_F$ sufficiently large, $\eta\le\gamma h/4$. Restoring the factor costs at most $l((a-1)h_Y+(b-1)h_Z)+O_k(\Lambda_F)$ per $T$, by balancing. This gives the target house bound.

At every place, omit a maximal coordinate of each integral block, yielding $\alpha_v$. The product formula on $\prod_iY_i\prod_j Z_j$ gives exactly

$$
\sum_v n_v\log|q_{\alpha_v}(z_*)|_v=-h .
$$

This identity includes the common ideal content of both blocks. It holds without any assumption that the coordinate ideals are principal or primitive. At finite places the quotient matrices have norm at most one. Hence

$$
T^{-1}\sum_v n_v\min_\alpha\log\|S_\alpha\|_v
 \le h_Y-h_Z+\delta h+\eta\le-\gamma h/2=-\zeta H.                     \tag{5}
$$

There is no field-degree loss in the coefficient of $h$.

## 6. Small integral graph simulation

Fix a power of two $Q$ covering every possible $f$. Choose $n$ as in §2 large enough for the row bound and all subsequent comparisons, whose constants depend on $k$ and earlier choices only. The choices made below are uniform for all sufficiently large $h/\Lambda_F$.

On the chart write the given balanced blocks exactly as

$$
u=t(x),\qquad Y=c\,\theta_Y(u),\qquad Z=c'\,\theta_Z(u)
$$

with $c,c'\in F^\times$. The fixed rational expressions for $t$ give $\sum_i h(u_i)=O(h+1)$. Balancing and the formulas using the first nonzero coordinate in each block give $h(c)+h(c')=O(h+\Lambda_F)$. One may also evaluate a fixed nonzero polynomial cutting out the complement of the parameter open. The sum of the heights of all these quantities is $O(h+\Lambda_F)$. Exclude rational primes below a pole of any quantity, a zero of a required nonzero quantity, or primes of bad fixed reduction. Zero parameters require no exclusion. By the product formula the sum of $\log\ell$ over the excluded rational primes is at most $O(d(h+\Lambda_F))$. Consequently only $O(d e^{400X_0})$ primes can be excluded within the simulation interval.

The prime number theorem supplies at least $\exp(\tfrac12e^{-399X_0}H)$ rational primes in that interval once $H$ is large for fixed $X_0$. This exceeds the exclusions plus $\lceil e^{901X_0}\rceil$ for $H/\Lambda_F$ sufficiently large, since $\log d\le\Lambda_F$. Use $\lceil e^{901X_0}\rceil$ of the remaining primes. The number of excluded rational primes can grow with the degree even at a fixed ratio of heights.

For each such $\ell$, lift $u,c,c'$ modulo $\ell^s O_F$ to $\widehat u,\widehat c,\widehat c'$ in $O_F$ of houses at most $\ell^s R$. Here the residues of elements integral at all primes over $\ell$ are defined by localization and CRT, and the bound is §3 for $I=\ell^s O_F$. The nonvanishing conditions remain units at all these primes. Thus

$$
\widehat Y=\widehat c\,\theta_Y(\widehat u),\qquad
 \widehat Z=\widehat c'\,\theta_Z(\widehat u)
$$

give exact integral points of the open multicone, congruent to the original blocks modulo $\ell^s O_F$. In particular the required polynomial open conditions remain nonzero in characteristic zero. All these quantities have log houses $O(\log\ell+\Lambda_F)$, with the fixed coefficients of $\theta$ bounded at every embedding.

Lift the base and all digits of positive index of $z_*$ in the same manner. For each coordinate determine its digit of index zero by subtracting the reconstructed positive-index tail from the prescribed coordinate of $\widehat Y,\widehat Z$. This gives

$$
z_\ell\equiv z_* \pmod{\ell^s O_F},\qquad
 \log^+\|z_\ell\|_\square=O_k(\log\ell+\Lambda_F).
$$

All graph equations hold exactly. There is no need for the new base to have the original size, nor for the helper digits to form a canonical expansion.

Expand the row polynomials (4) at $z_\ell$. For $|R|\le J$, $|S|\le j_0$ take $M_\ell[R,S]$ to be an integral lift, of house at most $R_{\rm bal}\ell^{b_{\rm sim}}$ with $R_{\rm bal}=d^2 e^{5\delta_F/2}$, of

$$
\binom RS(z_*-z_\ell)^{R-S}\pmod{\ell^{b_{\rm sim}}O_F}
$$

when $R\ge S$ componentwise, and zero otherwise. The omitted Taylor coefficients of total order above $J$ would be multiplied by elements divisible by $\ell^{s(J+1-j_0)}$, and $s(J+1-j_0)>b_{\rm sim}$ for large $n$. Therefore

$$
D_{\ell,\alpha}=(S_{z_\ell,1}-S_{z_\ell,\alpha})M_\ell
   \equiv S_1-S_\alpha\pmod{\ell^{b_{\rm sim}}O_F}.
$$

The entries of (4) are integral polynomials of degree $O_k(T)$ and log coefficient norm $O_k(T)$. Summing the $\binom{J+f}f$ terms per matrix entry yields

$$
\log^+\|D_{\ell,\alpha}\|_\square
 \le O_k(T(\log\ell+\Lambda_F))+b_{\rm sim}\log\ell .
$$

All constants here are independent of $n$. Since $\log\ell\le e^{-399X_0}H$ and $\Lambda_F/H$ can be taken arbitrarily small *after* fixing $n$, these are the two smallness bounds in §2. No extension of $F$ was used to choose the helpers.

## 7. A single certificate over the split prime field

For these fixed labels take any sufficiently large usable $p=p_j$ from §4 splitting completely in all prescribed finite extensions. All target and helper cone points then extend above the required open over the chosen local ring. Their reductions modulo $p^s$ give actual Witt points of the multicone. Choose the [V] B.2 witnesses $f_\alpha$ for the target. For Witt digit variables $U$ substitute the $g_\kappa$ via Witt ring operations and put $V=U_0^P$ componentwise. The resulting polynomials have the following bounds.

$$
\Phi_\alpha(U)=f_\alpha((g_\kappa(U))_\kappa),\qquad
 \deg\Phi_\alpha\le M_k TP,\qquad
 \operatorname{en}(\Phi_\alpha)\le C_0TP,\qquad
 q_\alpha(V)^{lT+3J}\mid\Phi_\alpha .
$$

The weight of slot $i$ is $p^i$ and its energy $ip^i$. The degree and energy bounds follow from [V] Lemma 12.2, including invariance of the energy upper bound under arbitrary ring polynomial substitutions. The divisibility uses the prime-field identity $q_\alpha(U_0)^P=q_\alpha(V)$. The witnesses agree in arbitrary ambient increments at every cone label through weight $JP$. Hence so do the $\Phi_\alpha$ in arbitrary digit increments. They have common nonzero target value.

For completeness, write each $\Phi_\alpha$ uniquely as a sum of $m_0(U)Q(V)$ where each base exponent of $m_0$ is less than $P$. Distinct basis terms have disjoint monomials. Each $Q$ is divisible by $q_\alpha^{lT+3J}$, $\deg Q\le\lfloor M_kT\rfloor$, and $\deg m_0\le C_0TP+f(P-1)\le(C_0+1)TP$. At every label, with $U=\widetilde z+\xi$ in Witt addition and $w=\bar z+u$ in ordinary addition, one has

$$
V-w=\xi_0^P-u .
$$

This uses splitting to give $\bar z\in\mathbf F_p^f$. In the product of the Witt jet through weight $JP$ and the ordinary jet through degree $J$, terms of degree greater than $2J$ in $V-w$ vanish. Expand $Q(V)$ about $w$ through that degree. Every retained term contains $q_\alpha(w)^{lT+J}=R_\alpha(w)$. The ordinary degree is at most $\lfloor M_kT\rfloor$ and the extra Witt degree at most $2JP$. Thus

$$
\Phi_\alpha(U)\equiv R_\alpha(w)\Psi_\alpha(U,w),\qquad
 \deg_w\Psi_\alpha\le L_T-J,\qquad
 \deg_U\Psi_\alpha\le(C_0+1+2\rho)TP
$$

on the product jets at every label.

Let $A_*(U)$ be the inverse of the common target jet represented in Witt increment coordinates through weight $JP$ and then translated back, of weighted degree at most $JP$. For $|S|\le j_0$ put

$$
G_{S,(\alpha,I)}(U)=[w^I] A_*(U)(w-\bar z_*)^S\Psi_\alpha(U,w).
$$

All necessary $w$-coefficients are included by the row degree bound. On the Witt jet at $z$, pairing with (4) gives

$$
(G S_{z,\alpha})_{S,R}
 \equiv[u^R] A_*(U)(\bar z+u-\bar z_*)^S\Phi_\alpha(U).
$$

It is independent of $\alpha$ through the full helper order $J$, and is the identity on the restricted target columns. Hence $GD_{\ell,\alpha}=0$ on the prescribed Witt jets at the helpers, since right multiplication by $M_\ell$ preserves zero. The weighted degrees are at most $(C_0+1+3\rho)TP\le C_*TP$. The identities form a finite affine linear system over $\mathbf F_p$ for the bounded-degree coefficients of $G$. Solvability over $\overline{\mathbf F}_p$ descends by matrix rank. Thus all hypotheses of the obstruction hold, contradicting (3).

## 8. Consequence for the Jacobian bound

Let $G$ give a rational projective map on $\mathbf P^m_K$ by forms of one positive degree with generic Jacobian rank $m+1$. Resolve the graph of $G$ and of the map to the Grassmannian of its Jacobian column span. This resolution $X$ is $K$-rational. Let $\mathcal W$ be the rank-$(m+1)$ tautological column bundle pulled back to $X$ and $\mathcal L=G^*O(-1)$. Euler's formula gives $\mathcal L\subset\mathcal W$, and the derivative factors through $\mathrm{Hom}(\mathcal L,\mathcal W/\mathcal L)$ since this is true generically and the quotient is locally free. The determinant gives a nonzero map $(\det\mathcal W)^\vee\to K_X\otimes G^*O(m+1)$. Apply (2), and use $h_A(\tilde x)=O(h(x)+1)$ on the birational open by the rational inverse map. After decreasing the tolerance and excluding a fixed proper set this yields

$$
h(\operatorname{Pl}J_G(x))\le(m+1)h(G(x))+\epsilon h(x)+O(\Lambda_F)
$$

uniformly for all included $F/K$. The exceptional set can be chosen over $K$ throughout. This gives exactly the polynomial input to IR49 for $K=\mathbf Q$ and lists of $m+2$ forms, with the specified cost.

## 9. Tensor comparison for the enlarged range of fields and degrees

**Theorem IR53.2.** Assume [[W] Theorem 9.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L3490-L3541), [Propositions 9.3 and 9.4](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L3661-L3815), Proposition 10.1 and Corollary 10.3, in particular [[ACH] Theorem A.1(1)–(3)](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex#L326-L424). Then the matrix conditions below imply the obstruction in §2. This section uses the tensor notation $d=D_{\rm col}$ and $h=TH$. The comparison can be carried out after extending the coefficient field to $F(i)$, since normalized sums of the old norms are unchanged and all the certificate primes split in that field.

### Matrix conditions

Keep the geometry, all constant parameters and the scales in [V] §§3–5, pp. 16–36. Allow any fixed sufficiently small $\lambda>0$ and sufficiently large $C_{\rm mask}$, in the same order of choices as there. Use the resulting geometry and require the numerical inequalities on the detours, scales, size and final gap in [V] §5. They hold for sufficiently large $B$ and subsequent parameters by the same formulas. In particular set $J=1000,\ X=nB,\ m_*=\lceil e^{100X}\rceil,\ N=\lceil e^{JX}\rceil,\ h=TH$. Fix the parameters through $n$, then let $H\to\infty$, with $T\ge H$ arbitrary and no upper bound. Let $F$ be any totally imaginary field, allowed to vary along this sequence. Norms have local degree weights $n_v=[F_v:\mathbf Q_{v_0}]/[F:\mathbf Q]$. Work with the following data.

* Take a finite set of alternatives $S_a$, with distinguished $S_1$, over $\mathcal O_F$, of common size $r\times d$, full column rank, and $\log(r/d)\le n$. It suffices that at least one $S_1-S_a\ne0$. Disjoint row supports, as used in [V], imply this. Assume $\max_{a,v\mid\infty}\log\|S_a\|_v\le3h$ and $\sum_v n_v\min_a\log\|S_a\|_v\le-\zeta h$.
* Take helper probes $D_i$ over $\mathcal O_F$ with maximum log house $e^{-150X}h$, numbering at most $e^{999X}$. Require $1+\#\{i\}+\#\{a\}\le N$ and a nonempty helper list. All targets share the same center, mask maps and transport matrices $R_{*j}$.
* Assume the matrix and residue conclusions of [[V] Proposition 4.1](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L1579-L1645) with entries in $F$. Use local-degree-weighted heights, a max over the whole family of helpers **before** summing over places, and $ \log(rD)=o(h)$ in place of $\log r,\log D\le H$. At every chosen certificate prime require an unramified degree-one place of $F$, which is automatic for completely split primes. The decoder need only recover $S_1$ and kill every helper. Use the discrepancy and mask assumptions of [V], with arbitrary finite symbol sets satisfying the two cardinality bounds and equal fibers. The symbols identify packet sections. No property of particular numerical masks enters §5.
* At every place above each of at least $e^{900X}$ rational simulation primes require integrality of all transports. For each alternative $a$, assume simultaneous approximation of $W_*\otimes(S_1-S_a)$ by a linear combination over $F$ at $M$ of the helper blocks $W_i\otimes D_i$, with entrywise error at most $\exp(-e^{-410X}h/2)$. Here $W_i$ has entries $\mathbf 1_{\alpha=m^-(x)}\mathbf 1_{\delta=m^+(y)}\prod_{j=1}^n(R_{ij})_{y_j,x_j}$ indexed at $A,L,M,T_0$ respectively by $\alpha,x,y,\delta$, with the symbol maps applied componentwise, as in [V] p. 29. Place the probe column at $M$ and the row at $T_0$. This follows from transport congruences and probe simulation modulo $\ell^{\lfloor e^{-10X}T\rfloor}$ at $\log\ell\ge e^{-400X}H$. Probe simulation may use arbitrary integral right multipliers on each helper and separate helper groups for different alternatives. Repetition and overlap between these groups are harmless.

Then the data do not exist for all sufficiently large indices. With the same proof it suffices if $\log(rD)/h$ is bounded by a sufficiently small positive function of the fixed parameters. In particular it allows fixed-field data for which $D$ is exponential in $[F:\mathbf Q]H$ and $r$ is polynomial in $T$, by taking $T$ sufficiently large for each field.

In more detail there are invertible $D\times D$ matrices $R_{ij}$ for each label and channel, with the sum of channel heights at most $\zeta h/4$ at the target, and the sum of joint channel heights at most $e^{-200X}h$ for the helpers. A height uses the normalized sum of positive log maximum entry norms. Each channel uses the same input and output symbols $m^-(x)$ and $m^+(y)$, with $\log m_-\le B$ and $\log m_+\le C_{\rm mask}B$ for the two alphabet sizes. At $p$ there is a projection $\pi:V\to\mathbf F_p^b$ with $d_V=\dim V\le C_{\rm dim}b$ polynomially bounded in $p$, and sections $F^-_\alpha,F^+_{ij,\delta}$ with the indicated dependence. Repeating them block diagonally by the symbols, one needs

$$
\Delta_{ij}=(R_{ij}\otimes I_V)\mathbf F^--\mathbf F^+_{ij}(R_{ij}\otimes I_b)=E_{ij}+E'_{ij},
 \quad \operatorname{codim}\bigcap_i\ker E_{ij}\le e^{-\lambda B}Db,\quad
 \operatorname{rank}E'_{ij}\le e^{-\kappa B}Db .
$$

Here $\beta$ is the permitted fraction of arbitrary factors and $\kappa=10J/\beta$. For each tuple of output symbols a single decoder on $V^{\otimes n}\otimes\mathbf F_p^r$ has to give $\pi^{\otimes n}(v)\otimes x$ on $v\otimes S_1x$ and zero on $v\otimes D_i x$. In each test $v$ is a product in the corresponding label's output images except for at most $\beta n$ arbitrary factors. We only need invertible reduction at sufficiently large certificate primes for each fixed data set.

### Proof

First [V] Lemma 5.1, pp. 27–28, is valid over $F$ without change. More generally let the approximation places have arbitrary positive errors $e^{-a_v}$. With $\Lambda=\sum n_v\log^+ F_v(Y)$, where the archimedean norm is Euclidean, and $\Delta=\mathcal H(Y)-\mathcal H(U)$, one has for every $\theta>0$

$$
0\le\theta\Lambda+
 w\sum_{v\in\Sigma} n_v
 \log\big(e^{-\Delta/w}+e^{-\theta a_v/w}\big).
$$

Indeed the error and the approximation are each restrictions at the same point $M$, the former of $Y$ and the latter of $U$. Integrality at $v$ follows from that of $Y$ and the approximation accuracy. Apply [W] Theorem 9.1 to both tensors and the sum rule to their sum before taking expectations. For $a_v\ge a>0$ the displayed inequality gives exactly [V] (5.3) by optimizing over $\theta$.

Form $U$ as in [V] of the helper blocks only, and adjoin **all** the differences $W_*\otimes(S_1-S_a)$ as distinct blocks at $M$ in $U'$. Thus $U'\ne0$. Each approximation at a given place is a row of one map at $M$. No summation over alternatives or bound on its height is needed. The max-norm logarithmic heights satisfy

$$
\mathcal L(U)\le(e^{-200X}+e^{-150X})h,\qquad
 \mathcal L(U')\le (3+\zeta/4+e^{-200X}+e^{-150X})h+\log2.
$$

At infinity the summand $\log 2$ allows even overlapping row supports. Half the log entry count is at most $\tfrac12\log N+2n\log D+\log r=o(h)$ by the equal mask fibres. Consequently $\Lambda\le5h$, while $\sum_{\Sigma} n_v\ge e^{900X}$ since all places over each rational prime are counted. The weaker $e^{512X}$ suffices for the bound $u\le10 e^{-102X}$ of [V] p. 30. Thus $U\ne0$ and $m_*(\mathcal H(U')-\mathcal H(U))<1$.

Write $H_0=\mathcal H(U)$ and use the same insertion word $X_m$, $1\le m\le m_*$, of [V] pp. 30–31. At each place choose one minimizing alternative $a$. The error tensor $E_v$ uses $S_a$ at the unknown position. It is nonzero and the log max-entry norm is

$$
(m-1)\log\|U\|_v+\log\|W_*\|_v+\min_a\log\|S_a\|_v .
$$

The remaining tensor uses $S_1-S_a$ at that position. It is zero or a single restriction of $(U')^{\otimes m}$ at $M$, selecting the words with that particular difference once, no other differences, and helpers elsewhere. The archimedean log Euclidean correction in either tensor is bounded by

$$
\tfrac12\log m+\tfrac m2(\log N+4n\log D+2\log r)=o(h)
$$

uniformly over $m\le m_*$ since $n,B$ were fixed first. For large $H$ this is at most $\zeta h/8$. The positive log sums are at most $10h$ and the signed sum for $E_v$ is at most $-\zeta h/2$, as $m_*\mathcal L(U)\le\zeta h/8$. These estimates are independent of $[F:\mathbf Q]$. Apply [W] Proposition 9.3 to get $\mathcal H(X_m)\le m H_0+L_c$, with precisely the constant on [V] p. 31. This proves the required multi-alternative insertion bound.

In the remaining argument of [V] §5 the only alternative used again is $S_1$. For clarity we record the comparison, using the geometry of the four points in [V]. The estimate for the ideal block uses transport invertibility, equal mask fibers, convexity and rank $d$ at $S_1$. The horizontal error rank is at most $(Db)^n e^{-\beta\lambda X/4}$ using the common quotient and the individual discrepancies. The vertical rank is at most $N(m_-+m_+)^n$ using the unsplit expression. Thus the **value of the error** is at most $P_{\rm id}-c_0X+o(1)$ by [the rectangle estimate and the two rank cuts](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L2620-L2719). The symbol $P_{\rm id}$ denotes the sum of the reference value and $s_A n\log b$ in that argument. In particular $\log r$ enters here only through $\log(r/d)\le n$, after subtracting the ideal wire cost.

Supply the common test position on the $A,T_0$ wire and perform the decoder at that position. For the ideal output the shared position can be copied to $L$ and the direct sum rule applied. With $Z=(m_*-1)H_0+P_{\rm id}+s_A\log m_*$ this gives a lower bound $Z+85e_{\rm gap}X+o(1)$. For the actual output the insertion bound gives the upper bound $Z+L_c+n(|MT_0|+s_A\log C_{\rm dim})+o(1)$. For each tested position their difference has two contributions, the target error times $U^{\otimes(m_*-1)}$ and the helper error times $X_{m_*-1}$. These $2m_*$ terms cost at most $Z+L_c-c_0X+e_{\rm gap}\log m_*+w\log 2+o(1)$ together. This gives exactly [the final contradiction](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/build/main.tex#L2720-L2787) by the gap inequality there. For clarity about the limits, for each index the field $F$, the transports and the tensor powers are **fixed** while passing to certificate primes. The degree-one places have weights $1/[F:\mathbf Q]$, positive and fixed in this limit, which is exactly what [W] Proposition 9.4 needs. Taking the certificate-prime limit separately for each index removes every residue error before the arithmetical sequence is considered.

This proves Theorem IR53.2. The two theorems together reduce the height estimate to the construction of the matrices and residue spaces. The existence of such a construction at the cost $\Lambda_F\ll(1+\delta_F)\log^b(2d)$ for general fields, with $d$ again the field degree, remains a separate problem.

[Checkpoint and input list](../../checkpoints/CP-IR53-uniform-obstruction.md)
