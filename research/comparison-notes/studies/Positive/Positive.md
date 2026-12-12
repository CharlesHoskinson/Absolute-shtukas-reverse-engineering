# Audit of Proposed Independent Real Bounds Across F0.5c, Explicit Metric-Normalization Ledger, Unified Obstruction Hierarchy, and Strictly Weaker Sufficient Lemmas

## Main claim

This document audits the strongest proposed independent real bounds across the `F0.5c` program in `absolute-shtuka` (`brox/main/MASTER_PLAN.md:95-102`, manuscript Chapters 03, 13–14, 16, 18, 20, 23–24, 29–30, 34, 42, 45, 50–51, 53, 55, 57–58, 62, branches `F0.5c-A`, `F0.5c-B`, `F0.5c-C/D`, `F0.5c-H`, `rounds/025/Family.md`, and primary PDFs `papers/pdf/bost-kunnemann-geometry.pdf`, `papers/excerpts/bost-kunnemann-atiyah-p019.pdf`, `papers/excerpts/cais-integral-derham-p018.pdf`, `papers/excerpts/cais-integral-derham-p026.pdf`, `library/Waterloo-statements.pdf`). It builds on, without repeating, the non-circular period-to-norm trace of `CB46` and `CB100` already frozen in `studies/Real/Real.md`.

### Core Audit Findings

1. **No existing `F0.5c` real bound closes the missing global arithmetic inequality (`P0` remains open).** Across all eight metric normalizations audited (§1), the quantity $c/\operatorname{rad}(abc)$ (or its elliptic/Szpiro analogue $e^{2h_F}/N_E$) is conserved by the product formula and is never eliminated by a change of rational frame, metric normalization, exterior determinant, finite étale pullback, capacitary continuation, or auxiliary pencil optimization.
2. **Strongest unconditional positive bounds found across `F0.5c` (§2):**
   - *Archimedean nondegeneracy / period-norm bound (`F0.5c-C/D`):* `CB46` (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:7-142`) + `CB40` (`23-weight-four-real-quotient.md:9-104`) + `CB100` (`95-real-deligne-compact-support-and-second-digit.md:9-50`), giving $\log\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty = -h_\infty + O(k\log(2+k+Y))$ and $\log\|\bar z^\vee\|_{\rm Deligne} = h + O(k\log(2+k+Y))$ for all even $k\ge 4$ (non-circular on pinned `AP24`/`AP19` inputs per `studies/Real/Real.md:468-484`). **First unsupported step:** the resulting identities $\log\operatorname{covol}(M_{{\rm line},k}) = \log R_* - h + O(E_k)$ and $\widehat{\deg}(D_{{\rm bdy},{\rm Deligne}}) = \log R_* - h - \log I_k + O(E_k)$ are exact accounting recalculations (with $R_*$ inserted strictly by prescribed finite $\ell$-scaling), not independent lower bounds; `CB100 §3` proves $\operatorname{Hom}_{{\rm MHS}_{\mathbb R}}(\mathbb R(0), D_{\rm MHS}) = 0$, and `rounds/025/Family.md:5-6,64-74` proves a conditional linear negative degree $\widehat{\deg}(\bigoplus_k D_k^{\rm bdy}) \le -5h/6 + O_{C_0}(h^{4/5})$ on the unnormalized band sum.
   - *Positive arithmetic source slopes (`F0.5c-A` and `F0.5c-C/D`):* `TN1` (`brox/main/manuscript/34-trace-norm-obstruction.md:17-28`) proves $\mu_{\min}(B^\vee) \ge \frac12\log N$ on every rank-$N$ finite étale codifferent with mean-square orbit norm, and `FL6` (`brox/main/research/grh-comparison/69-relative-elliptic-and-entropy-tests.md:103-119`) proves $\log\operatorname{covol}(H_{\rm Hess}) = \frac12\log R_{\rm odd} \ge 0$ for the scalar entropy Hessian. **Exact obstruction:** forward comparison costs defeat both — `TN2` (`34-trace-norm-obstruction.md:42-78`) forces $\inf_{\phi\ne 0} L(\phi) = \log(c/R) + \log\eta + \frac12\log(N d_{\min}) + O(1)$ (worsening with $N$), `A33` (`brox/main/checkpoints/F0-5c-A6-dense-mixing.md:85-111`) forces linear height cost at high rank, and `FL6` pays linear forward cost $\frac12\log(abc) + \frac12\log R_{\rm odd} - \log R_*$ ($\ge \frac{N}{2}\log 2$ on $(3\cdot 2^N, 5, 3\cdot 2^N+5)$).
3. **Unified Obstruction Hierarchy (Theorem O1, §3):** We prove an exact product-formula metric-invariance conservation law (O1a) and classify the six sharp negative-tail barriers across `F0.5c`:
   - `M_line` / Ch. 18 `T` / `U_Q`: irreducible deficit $\ge (4\sqrt{e}-o(1))\sqrt{h}/\log h$ (`CB55–56`), falsifying any $o(\sqrt{h}/\log h)$ error bound.
   - Single-weight $D_k^{\rm bdy}$: conditional negative tail $\le -\frac{5}{3C_0}h^{4/5} + O(h^{2/5}\log h)$ (`rounds/025/Family.md:64-65`), falsifying per-weight $o(h^{4/5})$ bounds.
   - Unnormalized direct sum $\bigoplus_{4\le k\le C_0 h^{1/5}} D_k^{\rm bdy}$: conditional negative tail $\le -5h/6 + O_{C_0}(h^{4/5})$ (`rounds/025/Family.md:6,72`), falsifying $\widehat{\deg}\ge -(1-\theta)h - C$ for every $\theta > 1/6$ and falsifying $-\varepsilon h - C_\varepsilon$.
   - Higher-rank motion bundle $T_{\rm mot}$ ($m\ge 4$): unconditional $\mu_{\min}(T_{\rm mot})\le -(k-1)\log 2 + \frac12\log 2$ and $\widehat{\deg}(T_{\rm mot})\le -(k-2)\log 2 + \frac12\log 6$ on $(0,1,2^k,2^k+1)$ (`Ch. 55 PQ1–2`), falsifying every $\theta > 0$.
   - Uncharged varying-field Hodge extension $U_{E/K}$: unconditional $s(U_{E_n/K_n}) = -2h_F - \log\pi + O(1/n)$ (`AHE31`), falsifying every $\delta < 2$.
   - Dualizing extension $L$ (conductor dropped): unconditional $s(L)\le -6h_F + O(1)$ on $y^2+y=x^3-nx$ (`AHE3`), falsifying every $\delta < 6$.
4. **Strictly Weaker Sufficient Lemmas (Lemmas W1 and W2, §4):** We derive and prove two **strictly weaker** sufficient lemmas that bypass **every** known counterexample and obstruction (`PQ1–2`, `CB17`, `CB23`, `CB30`, `CB50`, `CB55–56`, `BP1/BP1b`, `BT-D1`, `TN2`, `A33`, `FL6`, `NC1–2`, `rounds/025/Family.md`, `AHE3`, `AHE4`, `AHE31`) while still unconditionally yielding a nontrivial polynomial `abc` inequality $c \le C R_*^{1/\theta'}$ (sufficient for `brox/main/MASTER_PLAN.md:97` once proved independently):
   - **Lemma W1 (`F0.5c-A/C/D` & rank-1 metric targets):** Fixed single slope $\theta\in(0,1)$ (five independent strict weakenings: fixed $\theta<1$, large-deficit locus $\mathcal X_\theta(C_0)$ only, existential single weight or Cesàro average in $[4,K_*(h)]$, signed total log-norm $L(\phi_k)$ rather than $B^+(\phi_k)$, rank-1 triple-dependent comparison map, with **no upper bound needed on $I_k$**).
   - **Lemma W2 (`F0.5c-H` arithmetic Hodge extension):** Discriminant-charged large-deficit bound $s(U_{E/K}) \ge -\delta h_F - C_H$ with $\log\operatorname{rd}(K)\le \eta_K h_F + C_{\rm rd}$ and $\delta+\eta_K < 2$ on $\mathcal X_{1-(\delta+\eta_K)/2}(C_0)$, plus its high-dyadic reduction to a single-exponent Diophantine floor $\min_{P/Q\text{ adm.}}|f(L/H)-P/Q|\ge c_1 H^{-(1-\gamma)}$ (or $Q\le H^{1-2\gamma}$ inside `AHE33`'s compact detector locus).
5. **Exact Computational Verification (§5):** `studies/Positive/Positive.py` (Python stdlib only, zero floating-point operations, verified by AST inspection) verifies 200 exact rational/integer assertions covering every identity, counterexample, and conditional deduction, plus six explicit failing negative controls (`NC-A`, `NC-B1–3`, `NC-C1–2`) that the audit gate rejects.

---

## 1. Explicit Eight-Family Metric-Normalization Ledger

To prevent any hidden absorption of $c/\operatorname{rad}(abc)$ (or $e^{2h_F}/N_E$) into a choice of frame, local ball, or Archimedean rescaling, we record all eight metric families occurring across `F0.5c` in one uniform Arakelov convention: for a rank-$1$ metrized $\mathbb Z$-lattice $\overline L = (\mathbb Z e, \|\cdot\|_\infty)$ (or adelic unit balls $\mathcal L_v$),
$$
\widehat{\deg}(\overline L) := -\log\|e\|_\infty = -\log\operatorname{covol}(\overline L), \qquad
\widehat{\deg}_{\rm norm}(\overline L_K) := \frac{1}{[K:\mathbb Q]}\widehat{\deg}(\overline L_K).
$$
For a rank-$r$ Hermitian lattice $\overline E$, $\mu_{\min}(\overline E) := \inf_{E\twoheadrightarrow Q\ne 0}\widehat{\deg}(Q)/\operatorname{rk}(Q)$ (quotient metric) and $\mu_{\max}(\overline E) := \sup_{0\ne F\subset E}\widehat{\deg}(F)/\operatorname{rk}(F)$ (subspace metric), matching Bost–Künnemann (`papers/pdf/bost-kunnemann-geometry.pdf`, pp. 31–32 eqs. (3.1)–(3.6), pp. 34–38 Props. 3.2.1–3.3.1). For primitive positive $a+b=c$, set $h := \log c$ and $R := \operatorname{rad}(abc)$ (with $R_* \asymp R$ denoting the active-prime convention in `CB41`/`CB98`, differing by at most a factor of $2$, `rounds/025/Family.md:62`).

### 1.1 Master Metric-Normalization Table

| # | Metric Family & Primary `the source notes` Sources | Space / Integral Lattice & Finite Normalization | Archimedean Norm $\|\cdot\|_\infty$ | Exact Arakelov Degree / Covolume Formula | Where $\log R$ vs. $\log c$ Enters | Does $c/R$ Hide? |
|---|---|---|---|---|---|---|
| **M1** | **Rank-1 log-cotangent / max metric** (`degree/result.md:11-38`; `brox/main/manuscript/03-global-comparison.md:39-54`; `16-global-cornerstone.md:16-25,76-85`) | $L=[a:c]^*\Omega^1_{\mathbb P^1/\mathbb Z}(\log D)\cong\mathcal O(1)$, frame $e=\eta/c$; $M=R^{-1}\mathbb Z$ | $\|e\|_\infty = 1/c$; $\|1/R\|_\infty = 1/R$ | $\widehat{\deg} L = \log c$, $\widehat{\deg} M = \log R$; $\log c = \log R + \log\|T\|_\infty - \log[M:T(L)]$ | $\log c$ from $L$, $\log R$ from $M$; exact min integral norm is $c/R$ | **Exposed:** exact ratio $c/R$ |
| **M2** | **Wolpert / embedded-disc / genus-0 difference height** (`13-intrinsic-disc-metric.md:57-63,83-89,118-148`; `14-controlled-descent.md:67-103`; `library/Waterloo-statements.pdf`, pp. 3, 5–6, 11) | Stable model $\psi$-line; finite places $R_{\rm emb}(t) = \|dt\|_{\rm model}$ (Thm. S3) | $e^{-2\pi}\|dt\|_W \le R_{\rm emb}(t) \le \|dt\|_W$ (Prop. S4) | $h_\psi^{\rm st} \le h_{\rm emb} \le h_\psi^{\rm st}+2\pi$ (Prop. S5); $h_{\rm diff}-\log 8-2\pi \le h_\psi^{\rm st} \le h_{\rm diff}$ (DSR3) | Bounded $O(1)$ equivalence with $h = \log c$; finite conductor unmodified | **Exposed:** $O(1)$-invariant |
| **M3a** | **Euclidean quotient metric on arithmetic differentials** (`18-arithmetic-differential-lattice.md:56-118`; `24-number-field-quotients.md:18-74,113-119`) | Quotient $T = L/\mathbb Z(1,1,1)$; $\ell(L) = (\eta/R)\mathbb Z$, $1\le\eta\le\prod v_p(abc)=c^{o(1)}$ (`AD2–3`) | $\|\ell\|_\infty = \sqrt{3}/\sqrt{a^2+b^2+c^2}$ (or $1/\sqrt{b^2+c^2}$ if $a=1$) | $\widehat{\deg} T = \log R - \log c - \log\eta + O(1)$; over $K$: $\widehat{\deg}_{\rm norm}(T_K\otimes\mathfrak D_{K/\mathbb Q}^{-1}) = r_K + d_K - h_2 + \frac12\log 3$ (`NF2`) | Relaxed `AD4` congruence gives exact $\min|x_b-x_a|=c/R$ (verified in `Positive.py` Check 1) | **Exposed:** exact $c/R$ (up to $\eta=c^{o(1)}$) |
| **M3b** | **Edge-log Hermitian motion metric ($m\ge 4$) & Hardy/$\ell^2$ jet metric** (`20-prime-dependent-jets.md`; `23-coupled-jet-lattice.md:100-125`; `29-higher-layers-and-defects.md:55-135`; `51:10-48`; `53:57-70`; `55:11-86`; `58:9-29`) | $T_{\rm mot} = L/\mathcal O_K x$ with $q_{ij}\mid(y_j-y_i)$; prime-separated jets $cE$ (`MJ4`) | $\|y\|_\sigma^2 = \sum_{i<j}|(y_i-y_j)/(a_i-a_j)|^2$ (quotiented by mean slope); $\ell^2$ on jets | $\widehat{\deg}_{\rm norm} T_{\rm mot} = r_{\rm tree} - h_{K_m}(f)$ (`LT2–3`); jets $\min\|cE\|_2\ge c/2$, axis quotient $= c/R$ (`MJ4:121`) | On $(0,1,2^k,2^k+1)$: $\widehat{\deg} T_{\rm mot}\le -(k-2)\log 2+\frac12\log 6$ (`PQ2`) | **Exposed & broken for $m\ge 4$:** $T_{\rm mot}$ collapses to $-\infty$ |
| **M4** | **Mean-square orbit metric on finite étale codifferents** (`30-kummer-codifferent-slopes.md:15-62`; `34-trace-norm-obstruction.md:9-91`; `F0-5c-A6-dense-mixing.md:9-111`) | Finite étale $F$-algebra $B$ of rank $N$, unnormalized trace dual $M = B^\vee$ (note: metric dual $B^*$ scales $\|\cdot\|_\infty$ by $N$, `34:14-16`) | $\|z\|_\sigma^2 = N^{-1}\sum_{\tau|_F=\sigma}|\tau(z)|^2$ | $\mu_{\max}(B)\le \frac12\log N$, $\mu_{\min}(M)\ge \frac12\log N$ (`TN1`); $\inf_{\phi\ne 0} L(\phi) = -\widehat{\deg}_{\rm norm} T + \frac12\log(N d_{\min})$ (`TN2`) | Increasing $N$ raises $\mu_{\min}(M)$ **and** raises $L(\phi)$ identically; high rank $k/\ell^2>2/3+1/\ell$ pays linear $h$ (`A33`) | **Exposed:** conflating $B^\vee$ vs. $B^*$ would hide $N$, explicitly blocked |
| **M5** | **Capacitary tangent metric** (`F0-5c-B-capacitary-leaf.md:7-25,83-118`; Chs. `42`, `45`, `50`, `57`, `62`; `F0-5c-B10:7-24`; `F0-5c-B12:5-48`) | Tangent line $V_{\rm cap}$ in frame $e=d/dt$ of $\psi_\lambda$; adapted adelic tubes $\Omega_v$ of radii $\rho_v$ | $\|e\|_v^{\rm cap} = 1/\rho_v$ (Bost–Chambert-Loir Ex. 5.12, Def. 5.16, Thm. 7.9) | $\widehat{\deg}(V_{\rm cap}) = \sum_v \log\rho_v \le 0$ for any nonalgebraic $A$-analytic germ | Every tested germ hits $\le 0$: lemniscates (`B4–5`), mirrors capped at $p^{k/3}$ (`MS4`/`DM4`), iteration $-\log(4A)/d^n\to 0^-$ (`NC1–2`), multi-profile `B61` | **Exposed:** product formula forces neutral ceiling $\le 0$ |
| **M6** | **Polarized real Hodge / exterior & Euclidean quotient metric** (`CB9/16/40/41/43/46`: `23-weight-four-real-quotient.md:9-180`; `24-growing-weight-real-rank.md:120-170`; `27-all-weight-real-rank.md:7-142`; frozen `studies/Real/Real.md:97-358`) | Unscaled $Q_\ell^0 = \ell^{a_\ell}\mathbb Z_\ell\bar z$ ($|\sum a_\ell\log\ell| = O(E_k)$); **prescribed** $M_{{\rm line},\ell} = \ell^{\mathbf 1_{\rm act}} Q_\ell^0$ (`CB41:112`) | Polarized $A_{\rm area}^{j-i}/\binom{k}{i}$ on $\operatorname{Sym}^k$; $\|\bar z\|_{\rm CB41} = v_B/\|\kappa\|$, $\log\|\bar z\|=-h+O(E_k)$ (`CB46`) | $\log\operatorname{covol}(Q^0)=-h+O(E_k)$; $\log\operatorname{covol}(M_{\rm line}) = \log R_* - h + O(E_k)$ (`CB41:175`); $\widehat{\deg}(M_{\rm line}) = h - \log R_* + O(E_k)$ | $\log R_*$ enters **exclusively** via prescribed finite $\ell$-scaling, zero in periods (`studies/Real/Real.md:446-466`) | **Exposed:** removing prescribed scaling yields $-h+O(E_k)$ |
| **M7a** | **Real Deligne dual point-complex metric** (`CB98/100`: `91-compact-support-and-jet-determinants.md:49-136`; `95-real-deligne-compact-support-and-second-digit.md:9-60`; `rounds/025/Family.md:5-74`) | $D_{{\rm bdy},\ell} = \ell^{-1} D_\ell^{\rm bdy}$ (active), $(Q_\ell^0)^\vee$ (inactive); index $I_k = \prod_{\rm act}\ell^{a_\ell+t_\ell}\ge 1$ | $\|\lambda\|_{\rm Deligne} = \|\eta_k\|_\infty\|\lambda\|_{\rm CB98,dual}$; $\log\|\bar z^\vee\|_{\rm Deligne} = h+O(E_k)$ | $\widehat{\deg}(D_{{\rm bdy},{\rm Deligne}}) = \log R_* - h - \log I_k + O(E_k)$ (`CB100:46-48`); $\operatorname{Hom}_{{\rm MHS}_{\mathbb R}}(\mathbb R(0),D_{\rm MHS})=0$ (`CB100:52-60`) | $\log R_*$ from prescribed $\ell^{-1}$ scaling; $-\log I_k$ adds extra negative loss (`Family.md`: $\bigoplus_k D_k^{\rm bdy}\le -5h/6$) | **Exposed:** $-\log I_k$ hurts lower bounds on $D_{\rm bdy}$ |
| **M7b** | **Scalar entropy Hessian metric** (`FL6`: `69-relative-elliptic-and-entropy-tests.md:103-119`) | Rank-1 Hessian line $H_{\rm Hess}$, finite unit ball $p^{\lceil d_p/2\rceil}\mathbb Z_p$ ($d_p=v_p(abc)$) | $d^2G=(bu-av)^2/(abc)$, real norm $|f|/\sqrt{abc}$ | $\log\operatorname{covol}(H_{\rm Hess}) = \frac12\log R_{\rm odd} \ge 0$ unconditionally (`Positive.py` Check 3) | Forward comparison $M_k\to H_{\rm Hess}$ pays $\frac12\log(abc)+\frac12\log R_{\rm odd}-\log R_*$ (linear $(N/2)\log 2$ on $(3\cdot 2^N,5,3\cdot 2^N+5)$) | **Exposed:** positivity paid back in forward map norm |
| **M8** | **Faltings / Hodge metric & Bost–Künnemann extension size** (`F0.5c-H`: `AHE0–5`, `AHE14–15`, `AHE30–33`; `BK I` pp. 6, 31–32, 41–48, 53–56, 63–68; `Cais` pp. 18, 26; `Waterloo-statements.pdf`, pp. 7–8) | Semistable $E/\mathbb Q$: $L=\mathbb Z w+\mathbb Z v$, $U=\mathbb Z Nw+\mathbb Z(v+rw)$ (`Cais` Prop. 5.7 p. 18, Thm. 6.3 p. 26); over $K$: subline $I\cdot W$, quotient $B=W^\vee$ (`AHE5:53-57`) | $u^2=A=\frac{i}{2}\int w\wedge\bar w$, $h_F=-\log u$, $v_B=\pi/u$; $e^{s(U)}=\frac{A}{\pi}\min_{m\equiv r\,(N)}|\alpha+m|$ (`BK I` eq. (3.44) p. 42, Ex. 4.1.2 p. 53; `AHE2:46-49`) | $2h_F+s(U)\le \frac{\log N_{K/\mathbb Q}I}{[K:\mathbb Q]} + \log\operatorname{rd}(K) - \log(2\pi)$ (`BK I` Thm. 3.7.3 eq. (3.63) p. 48; `AHE5:60`); on Frey: $2h_F\ge \log H - O(\log(2+\log H))$ (`AHE5:66-67`) | Full physical factor $NA/\pi = Ne^{-2h_F}$ is **inside** $e^{s(U)}$; on Frey `AHE14`: $e^{s(U_{\mathbb Q})}=\frac{4KK_c}{\pi}\min|f(t)-u/H|$ | **Exposed:** dropping $U\to L$ (`AHE3`), $NA/\pi$ (`HANDOFF:43`), or $\log\operatorname{rd}(K)$ (`AHE31`) explicitly trapped |

### 1.2 Four Metric-Hiding Traps Explicitly Guarded Against

1. **Non-unit-product rescaling (`Positive.py` Negative Control NC-A):** Multiplying $\|\cdot\|_\infty$ by $R/c$ while keeping finite balls unchanged produces $\widehat{\deg}(L_{\rm fake}) = 0$, violating the Arakelov product condition $\prod_v \alpha_v = 1$. Any valid change of rational frame $e\mapsto\lambda e$ ($\lambda\in\mathbb Q^\times$) multiplies finite norms by $|\lambda|_p^{-1}$ and the infinite norm by $|\lambda|_\infty$, leaving $\widehat{\deg}$ strictly invariant.
2. **Trace-dual vs. metric-dual confusion in M4 (`34-trace-norm-obstruction.md:14-16`):** Replacing the unnormalized trace dual $M = B^\vee$ by the metric dual $B^*$ multiplies $\|\cdot\|_\infty$ by $N$ without changing the finite codifferent, shifting $\widehat{\deg}$ by $+\log N$. Retaining the explicit `TN1`/`TN2` normalization shows that $\mu_{\min}(M) \ge \frac12\log N$ and $\inf L(\phi) = -\widehat{\deg}_{\rm norm} T + \frac12\log(N d_{\min})$ move in lockstep.
3. **Splitting-distance vs. physical-size confusion in M8 (`brox/main/research/arithmetic-hodge-extension/HANDOFF.md:43`; `PROMOTION.md:72`; `AHE4:34`):** Controlling $\operatorname{dist}((\alpha+r)/N,\mathbb Z)$ alone omits the physical factor $Nu/v_B = NA/\pi$, and Bott–Chern energy $\frac12\log(1+d^2)\to 0$ as $d\to 0$ is blind to $\log|d|\to -\infty$.
4. **Faltings-height convention match (`Waterloo-statements.pdf`, pp. 7–8 vs. `AHE2:45` and `AHE5:66-67`):** Both `library/Waterloo-statements.pdf` (pp. 7–8, eqs. (19)–(21)) and `AHE2:45` use $h_F(E) = -\frac12\log\operatorname{area}(\Lambda) = -\log u$ (up to an absolute convention constant), giving $2h_F \ge \log H - O(\log(2+\log H))$ for semistable Frey curves uniformly across all shapes $t\in (0,1)$, and $h_F = \frac12\log H + O(1)$ on any compact shape interval (`AHE33:13`).

---

## 2. Audit of the Strongest Proposed Independent Real Bounds Across F0.5c

We rank every candidate independent real bound across `F0.5c` and identify for each (a) its exact proved scope and (b) its exact first unsupported step or explicit counterexample.

### 2.1 Candidate 1: Polarized Real Regulator Volume & Deligne Dual Metric (`CB40`, `CB46`, `CB100`)

- **Proved scope (`Brox reconstruction`, verified non-circular in frozen `studies/Real/Real.md:224-485`):** For every primitive positive triple $a+b=c$ and every even weight $k\ge 4$, with Legendre period ratio $Y = K(1-a/c)/K(a/c)\ge 1$ ($\pi Y = h_\infty + O(1)$), `CB46` (`brox/main/research/grh-comparison/27-all-weight-real-rank.md:7-142`) proves
  $$
  \log\|\eta_k\wedge\xi_a\wedge\xi_b\|_\infty = -h_\infty + O\bigl(k\log(2+k+Y)\bigr)
  $$
  via an exact parity expansion and certified interval partition over $(r, s=Y^2)$. Combined with `CB41`/`CB43` (`23-weight-four-real-quotient.md:137-175`; `24-growing-weight-real-rank.md:150-166`) and `CB100` (`95-real-deligne-compact-support-and-second-digit.md:9-48`), this yields the exact period norms $\log\|\bar z\|_{\rm CB41} = -h + O(E_k)$ and $\log\|\bar z^\vee\|_{\rm Deligne} = h + O(E_k)$, with **zero circularity** (no dependence on $R_*$, $I_k$, or any radical inequality).
- **Exact first unsupported step:** Passing from the exact period norm to a lower bound on $\log\operatorname{covol}(M_{{\rm line},k}) = \log R_* - h + O(E_k)$ or $\widehat{\deg}(D_{{\rm bdy},{\rm Deligne}}) = \log R_* - h - \log I_k + O(E_k)$. Both identities simply subtract the period height $h$ from the externally prescribed finite $\ell$-scaling $\log R_*$ (`CB41:178`; `CB98:134`; `CB100:50`). Two further structural barriers block lifting `CB100` to an independent lower bound:
  1. **Point-complex MHS obstruction (`CB100 §3`, `95-real-deligne-compact-support-and-second-digit.md:52-60`):** $\operatorname{Hom}_{{\rm MHS}_{\mathbb R}}(\mathbb R(0), D_{\rm MHS}) = 0$ for all $k\ge 2$, because $W_0 D_{\rm MHS} = \mathbb R(1)^2$ and $F^0 \mathbb R(1)_{\mathbb C} = 0$.
  2. **Boundary-index negative-degree obstruction (`rounds/025/Family.md:5-6,58-74`):** Conditional on the Round 24/25 local-order and `AP19–20`/`AP70`/`CB98` reconstruction hypotheses, on an unbounded squarefree-base family $A=(n-2)^D, B=F(n), C=n^D$ ($D=\ell-1\sim C_0 h^{1/5}$, $r=D/2-2$ weights),
     $$
     \log\prod_{4\le k\le C_0 h^{1/5}} I_k \ge h - O_{C_0}(h^{4/5}), \qquad
     \widehat{\deg}\Bigl(\bigoplus_{4\le k\le C_0 h^{1/5}} D_k^{\rm bdy}\Bigr) \le -\frac{5}{6}h + O_{C_0}(h^{4/5}),
     $$
     and per weight $\widehat{\deg}(D_k^{\rm bdy}) \le -\frac{5h}{3D} + O_{C_0}(D\log D) = -\frac{5}{3C_0}h^{4/5} + O_{C_0}(h^{2/5}\log h)$. Hence the unnormalized direct sum **cannot** satisfy $\widehat{\deg} \ge -(1-\theta)h - C$ for any $\theta > 1/6$ (nor $-\varepsilon h - C_\varepsilon$), and even a single weight $D_k^{\rm bdy}$ cannot satisfy an $o(h^{4/5})$ lower bound!

### 2.2 Candidate 2: Unconditional Positive Arithmetic Sources (`TN1` in `F0.5c-A` and `FL6` in `F0.5c-C/D`)

- **Proved scope (`Brox reconstruction`):**
  - `TN1` (`34-trace-norm-obstruction.md:17-28`, strengthening `KS2`, `30-kummer-codifferent-slopes.md:50-62`): for any rank-$N$ finite étale $F$-algebra $B$ with mean-square orbit norm and unnormalized trace dual $M = B^\vee$, $\mu_{\max}(B) \le \frac12\log N$ and $\mu_{\min}(M) \ge \frac12\log N$.
  - `FL6` (`69-relative-elliptic-and-entropy-tests.md:103-119`): for the scalar entropy Hessian $d^2G(u,v) = (bu-av)^2/(abc)$ with real norm $|f|/\sqrt{abc}$ and finite unit ball $p^{\lceil d_p/2\rceil}\mathbb Z_p$, $\log\operatorname{covol}(H_{\rm Hess}) = \frac12\log R_{\rm odd} \ge 0$ unconditionally (exact identity verified in `Positive.py` Check 3).
- **Exact obstructions (refuting direct transfer):**
  - `TN2` (`34-trace-norm-obstruction.md:42-78`): for any nonzero $\phi: M\to T$ into Ch. 18's target $T$, $\inf_{\phi\ne 0} L(\phi) = -\widehat{\deg}_{\rm norm} T + \frac12\log(N d_{\min}) = \log(c/R) + \log\eta + \frac12\log(N d_{\min}) + O(1)$. Raising the rank $N$ strictly **increases** the minimum comparison cost (`Positive.py` Check 3).
  - `A31`/`A33` (`brox/main/checkpoints/F0-5c-A6-dense-mixing.md:55-111`): for rank-$k$ maps $M_F\to (T_A)_F$, once $k/\ell^2 > \frac23 + \frac{1}{\ell}$, $L(\Phi) \ge [1 - 3\max(\frac{1}{\ell}, 1-\alpha_k)]h - O(\log\ell)$ unconditionally on every triple (linear height cost); `A32`'s dense mixing bound $L(\Phi_{\rm dense}) \le h - \min(r_a,r_b,r_c) + C_{F,\ell}$ is subpower only on balanced squarefree families where `abc` is already trivial.
  - `FL6` (`69-relative-elliptic-and-entropy-tests.md:113-119`): comparing $M_k \to H_{\rm Hess}$ incurs forward cost $\frac12\log(abc) + \frac12\log R_{\rm odd} - \log R_* + O(\log(2+h))$. On $(3\cdot 2^N, 5, 3\cdot 2^N+5)$, the squared finite-ball ratio $(abc\cdot R_{\rm odd})/R_*^2 \ge 2^{N-2}$ grows exponentially in $N$ (`Positive.py` Check 3), imposing linear cost $\ge \frac{N}{2}\log 2$.

### 2.3 Candidate 3: Full-Size Real Lower Bounds in `F0.5c-H` (`AHE14–15`, `110-hodge`, `AHE30`, `AHE33`)

- **Proved scope (`Brox reconstruction` + classical inputs `BK I` and `Cais`):**
  - Exact semistable extension and size formula (`AHE1–2`, `brox/main/research/arithmetic-hodge-extension/01-integral-weierstrass-lift-and-certified-size.md:37-56`; `BK I` eq. (3.44) p. 42, Thm. 3.7.3 eq. (3.63) p. 48, Ex. 4.1.2 p. 53; `Cais` Prop. 5.7 p. 18, Thm. 6.3 p. 26): $e^{s(U)} = \frac{A}{\pi}\min_{m\equiv r\,(N)}|\alpha+m|$ and $2h_F + s(U) \le \log N - \log(2\pi)$ over $\mathbb Q$.
  - Fixed-field semistable Frey transfer (`AHE5`, `brox/3185b14c/research/arithmetic-hodge-extension/02-full-size-obstructions-and-frey-bridge.md:38-71`): a single fixed Galois number field $K$ (independent of $(A,B,C)$) renders all Frey curves $E_{a,b,c}$ everywhere semistable (handling $1\le v_2(b)\le 3$ via $\mathbb Q_2(E[3])$ and Krasner), with $2h_F(E) \ge \log H - O(\log(2+\log H))$ and $2h_F + s(U_{E/K}) \le \log\operatorname{rad}(ABC) + \log\operatorname{rd}(K) - \log(2\pi)$.
  - Discriminant-charged base-change stability (`AHE30`, `brox/fe71dd9a/research/arithmetic-hodge-extension/17-base-change-discriminant-and-counterexample.md:5-59`): $S_{\mathbb Q}/\operatorname{rd}(K)^2 \le S_K \le S_{\mathbb Q}$ (exponent $1$ for Galois $K$).
  - Compact near-CM full-conductor detector (`AHE33`, `brox/fe71dd9a/research/arithmetic-hodge-extension/19-compact-cm-all-conductor-detector.md:44-99`): near $j=54000$ ($t\in I=[1/16, 3/40]$), the exact quadratic identity $J_3^2 - K_3 = 12(3u^2-4Lu-Hu+2LH) \in 12g\mathbb Z$ ($g=\gcd(L,u)\gcd(R,H-u)\gcd(H,u)$, $M=4N\mid g$) plus proved equality-branch exclusion ($J_3^2\ne K_3$ for $u>2L$) yields $S_{\rm lift}\ge \frac{\pi}{40}\frac{\sqrt g}{H}\ge \frac{\pi}{40\sqrt{HQ}}$ whenever $|K_3|\le g$ (verified on all `AHE15` triples and the infinite Pell family $(2+\sqrt{3})^{32m}$ in `Positive.py` Check 6).
- **Exact first unsupported steps & obstructions:**
  2. *Compact & shadow-denominator gap in `AHE33`:* `(33.2)` holds only on $t\in [1/16, 3/40]$ with $|K_3|\le g$, and gives $\delta < 2$ only under an additional hypothesis $M\ge H^\beta$ (already a radical bound) or $Q\le H^{1-\varepsilon}$ (unproved for actual minimizers; a power-small lift $S_{\rm lift}\le H^{-1+\eta}$ forces $Q\gg H^{1-2\eta}$, `AHE33:99`).
  3. *`BK I` Thm. 3.7.3 is strictly an upper bound:* `papers/pdf/bost-kunnemann-geometry.pdf`, p. 48 eq. (3.63), bounds $s(E)$ **from above** by $\mu_{\max}(F) - \mu_{\min}(G) + \log|\Delta_K|/[K:\mathbb Q] + \log(\operatorname{rk}F\operatorname{rk}G/2)$; it supplies no lower bound on $s(E)$.
  4. *Near-CM dualizing obstruction (`AHE3`, `02-full-size-obstructions-and-frey-bridge.md:7-21`):* On $E_n: y^2+y=x^3-nx$ ($3\nmid n$), $s(L)\le -6h_F(E_n)+O(1)$, falsifying any conductor-free lower bound with $\delta < 6$.
  5. *Unrestricted varying-field counterexample (`AHE31`, `brox/fe71dd9a/research/arithmetic-hodge-extension/17-base-change-discriminant-and-counterexample.md:61-87`; `CP-H06:9`):* Over CRT/Eisenstein splitting fields $K_n$ for $E_n$, the true minimum satisfies $s(U_{E_n/K_n}) = -2h_F(E_n) - \log\pi + O(1/n)$ (with $\operatorname{rd}(K_n)\ge N_n/(2+2/n)$, $\log\operatorname{rd}(K_n)\ge 4h_F+O(1)$ on an infinite prime subfamily), disproving field-independent $\delta < 2$ without root-discriminant charge.
  6. *Base Atiyah / Bott–Chern energy obstruction (`AHE4`, `02-full-size-obstructions-and-frey-bridge.md:31-36`; `papers/excerpts/bost-kunnemann-atiyah-p019.pdf`, p. 19):* $\Omega^1_{\mathbb Z/\mathbb Z}=0$ kills the ordinary base arithmetic Atiyah class, and Bott–Chern energy $\frac12\log(1+d^2)$ vanishes smoothly as $d\to 0$.

### 2.4 Candidate 4: Capacitary Leaves (`F0.5c-B`, Chs. 42, 45, 50, 57, 62, `B10`, `B12`)

- **Proved scope & exact obstructions:** Every tested germ hits Bost–Chambert-Loir's neutral ceiling $\widehat{\deg}(V_{\rm cap}) = \sum_v \log\rho_v \le 0$ (`F0-5c-B-capacitary-leaf.md:83-94`): single rational lemniscates give $\le 0$ (`B4–5`); $\log(N/D)$ fails $A$-analyticity (`B6`); finite-order mirror differences $U_r$ and arbitrary finite integer weight vectors cannot cross inner (`MS4`, `42-mirror-finite-differences.md:76`) or outer (`DM4`, `50-all-order-outer-residues.md:64-66`) boundaries at $p\ge 5\mid c$, capping the radius at $p^{k/3}$; rational iteration $G(t)=t+G(P(t))$ crosses bad unit Gauss points (`RI2`, `57-rational-iteration-capacity.md:22`) with iterated total degree $-\log(4A)/d^n\to 0^-$ (`NC1`, `62-iteration-neutral-capacity.md:11-30`) and exact local suprema $\rho_{p,*}=|A|_p^{-1/(d-1)}$, $\rho_{\infty,*}=A^{-1/(d-1)}$ summing identically to $0$ (`NC2`, `62-iteration-neutral-capacity.md:32-43`; verified in `Positive.py` Check 4); multi-profile selection `B61` (`F0-5c-B10:9-23`) forces $E_a+E_b+E_c \ge (2h-\log 2)/d$; and variable-exponent scalarization `B66` (`F0-5c-B12:13-48`) forces constant combined exponents.

### 2.5 Candidate 5: Higher-Rank Motion Lattices & Moving-Plane Transfer (Chs. 51, 53, 55, 58) and Auxiliary Pencils / Uncoupled Selmer (`BT-D1`, `CB17`, `CB23`, `CB30`, `CB50`, `BP1/BP1b`)

- **Higher-rank motion counterexample (`PQ1–2`, `55-parallel-motion-counterexample.md:11-39,59-61`):** On $(0,1,N,N+1)$ with $N=2^k$, the quotient lattice $T_{\rm mot} = L/\mathcal O_K x$ admits the linear functional $\ell(y)=(y_1-y_0)-(y_3-y_2)$ with $\|\ell\|_\infty^2 < 2$ and $\ell(L) = q_N\mathbb Z = 2^{k-1}\mathbb Z$ (`Positive.py` Check 2 computes the exact $2\times 2$ rational quotient Gram matrix $G$ and verifies $0<\|\ell\|^2<2$ and $\operatorname{covol}(T_{\rm mot})^2 \ge N^2/(6\operatorname{rad}(N)^4)$ for $k=2,\dots,12$). Thus $\mu_{\min}(T_{\rm mot})\le -(k-1)\log 2 + \frac12\log 2 \to -\infty$ and $\widehat{\deg}(T_{\rm mot}) \le -(k-2)\log 2 + \frac12\log 6 \to -\infty$, refuting blanket higher-rank quotient-slope and determinant lower bounds. Moving-plane Plücker transfer `MP1–2` (`58-moving-plane-transfer.md:9-29`) is explicitly conditional on rank-1 `abc` and an unproved sublinear enclosing-plane height $H_U = o(h_{\rm diff})$.
- **Auxiliary balanced $\mathbb P^1$-pencil (`BT-D1`, `103-marked-pencil-and-tate-hodge-interface.md:52-69`):** For any metrized rank-1 detector line $D$ with generator length $u = e^{-\widehat{\deg} D}$, every integral balanced Hankel cup matrix $\delta_e$ satisfies $\|\delta_e\|_{\rm op} \ge u^2$, attained by the antidiagonal permutation matrix (`Positive.py` Check 5), so $\inf_{e\text{ int., bal.}}\|\delta_e\| = u^2 = e^{-2\widehat{\deg} D}$ for all $m\ge 1$.
- **Additional structural no-go results ruling out shortcut classes:**
  - `CB17` (`10-exterior-selection-rigidity.md:45-54`): pure $G_{\mathbb Q}$-stable lattice homothety cannot realize selective collision enlargement on $(p, p+1, 2p+1)$, $p>163$.
  - `CB23` (`14-fixed-detector-marked-descent.md:5-19`): any fixed nonzero rational bundle map $L\to\mathcal O_X^N$ pays $\ge mh - O(1)$ at a fixed odd prime on balanced triples.
  - `CB30` (`17-finite-moment-filtration.md:97-118`): ordinary full-class maps on growing-rank $J=\bigoplus J_k$ pay $\frac{1}{w}\log\|\det F_p\|\ge (1-1/D)h - o(h)$ on $(p^D, p^D+1, 2p^D+1)$.
  - `CB50` (`29-mixed-extension-lower-bound-test.md:52-87`): varying $\kappa_N = Nb_1-b_2$ inside a fixed ambient 3-top extension gives $\log\operatorname{covol}(R_* Q_N^0) = -\log N + O(1)\to -\infty$ (unmarked mixed coefficient cannot imply a lower bound).
  - `BP1`/`BP1b` (`brox/20a5fcbc/checkpoints/CP-F01-unified-shtukas-and-bottlenecks.md:23-24`): the fake-relation family $(\tilde a_m,\tilde b_m,\tilde c_m) = (a_0^{E_m}, b_0^{E_m}, \tilde a_m+\tilde b_m)$ achieves $O_k(1)$ two-sided active-place costs and uniform single-prime $\ell$-adic Selmer lifts while $\log\operatorname{covol}(\tilde M_{k,m}) = -E_m\log b_0 + O(1)\to -\infty$.

---

## 3. Unified Obstruction Theorem and Six-Tier Negative-Tail Hierarchy

**Theorem O1 (Metric-Invariance Conservation & Failure Hierarchy — `local conditional deduction`).**
Let $\overline L_{\rm target}$ be any rank-1 metrized $\mathbb Z$-lattice over $\mathbb Q$ whose Arakelov degree satisfies
$$
\widehat{\deg}(\overline L_{\rm target}) = \log R_* - h - \log I^{\rm extra} + \mathcal E(a,b,c), \qquad I^{\rm extra} \ge 1,
$$
covering M1 ($T$), M3a (Ch. 18 $T$, $I^{\rm extra}=\eta$), M6 ($M_{{\rm line},k}^\vee$, $I^{\rm extra}=1$), and M7a ($D_{{\rm bdy},k,{\rm Deligne}}$, $I^{\rm extra}=I_k$).

1. **(O1a — Product-Formula Metric-Invariance Wall):** Under any rational basis change $e\mapsto\lambda e$ ($\lambda\in\mathbb Q^\times$) or any Arakelov-valid metric rescaling $\|\cdot\|_v\mapsto\alpha_v\|\cdot\|_v$ ($\prod_v\alpha_v = 1$), $\widehat{\deg}(\overline L_{\rm target})$ is invariant. For any nonzero $\mathbb Q$-linear comparison $\phi: \overline S\to \overline L_{\rm target}$ from a rank-$r$ Hermitian lattice $\overline S$ (equipped with quotient norm on $\overline S' = \overline S/\ker\phi$), the signed total logarithmic operator norm $L(\phi) := \sum_{v\le\infty}\log\|\phi\|_v$ satisfies the exact conservation inequality
   $$
   L(\phi) = \widehat{\deg}(\overline S') - \widehat{\deg}(\overline L_{\rm target})
   \ge \mu_{\min}(\overline S) - \widehat{\deg}(\overline L_{\rm target})
   = h - \log R_* + \log I^{\rm extra} + \mu_{\min}(\overline S) - \mathcal E(a,b,c).
   $$
   Dually, for any nonzero $\psi: \overline L_{\rm target}^\vee \to \overline N$ into a rank-$r$ Hermitian lattice $\overline N$ (equipped with subspace norm on $\overline N' = \overline N\cap\psi(\overline L_{{\rm target},\mathbb Q}^\vee)$),
   $$
   L(\psi) = \widehat{\deg}(\overline L_{\rm target}^\vee) - \widehat{\deg}(\overline N')
   \ge -\widehat{\deg}(\overline L_{\rm target}) - \mu_{\max}(\overline N)
   = h - \log R_* + \log I^{\rm extra} - \mu_{\max}(\overline N) - \mathcal E(a,b,c).
   $$
   *Proof:* Let $q: \overline S \to \overline S'$ be the quotient map onto the saturated rank-1 quotient $\overline S' = \overline S/\ker\phi$, so $\phi = \bar\phi\circ q$ with $\bar\phi: \overline S'\otimes\mathbb Q \xrightarrow{\sim} \overline L_{\rm target}\otimes\mathbb Q$. At every place $v$ (finite and Archimedean), by definition of the quotient norm $\|q(x)\|_{\overline S',v} = \inf_{y\in\ker\phi_v}\|x+y\|_{\overline S,v}$, one has $\|\phi\|_v = \sup_{x\notin\ker\phi_v}\frac{\|\bar\phi(q(x))\|_v}{\|x\|_v} = \sup_{u\ne 0}\frac{\|\bar\phi(u)\|_v}{\|u\|_{\overline S',v}} = \|\bar\phi\|_v$ with exact equality. Choosing primitive generators $e_{S'}$ of $\overline S'$ and $e_L$ of $\overline L_{\rm target}$ with $\bar\phi(e_{S'}) = \frac{p}{q_0} e_L$ ($\gcd(p,q_0)=1$, $p,q_0\in\mathbb Z_{>0}$), we have $\prod_{\ell<\infty}\|\bar\phi\|_\ell = \prod_{\ell<\infty}|p/q_0|_\ell = q_0/p$ and $\|\bar\phi\|_\infty = \frac{p}{q_0}\frac{\|e_L\|_\infty}{\|e_{S'}\|_\infty}$. Multiplying over all places cancels $p/q_0$ identically by the product formula:
   $$
   \exp\bigl(L(\phi)\bigr) = \frac{\|e_L\|_\infty}{\|e_{S'}\|_\infty}
   = \exp\bigl(\widehat{\deg}(\overline S') - \widehat{\deg}(\overline L_{\rm target})\bigr).
   $$
   Since $\widehat{\deg}(\overline S') \ge \mu_{\min}(\overline S)$ by definition of $\mu_{\min}$, taking logarithms gives the first inequality (`Positive.py` Check 7). The dual inequality for $\psi: \overline L_{\rm target}^\vee \to \overline N$ follows identically using the induced subspace norm on $\overline N'$ and $\widehat{\deg}(\overline N') \le \mu_{\max}(\overline N)$ (cf. `BK I` Prop. 3.4.1 p. 40; `TN2`, `34-trace-norm-obstruction.md:54-60`). In particular, making $\mu_{\min}(\overline S)$ strictly positive (as in `TN1`) or $\mu_{\max}(\overline N)$ strictly negative (as in `FL6`) **strictly increases** the lower bound on $L(\phi)$ or $L(\psi)$ by that exact amount. $\square$

2. **(O1b — Six-Tier Negative-Tail Failure Hierarchy):** Any proposed independent real lower bound across `F0.5c` is strictly constrained by the following six proved negative-tail floors, ordered from sharpest to strongest collapse:

| Tier | Object / Metric | Proved Negative-Tail Upper Bound on Degree / Size | Exact Source | Bounds Falsified |
|---|---|---|---|---|
| **1** | Rank-1 `M_line^\vee`, Ch. 18 $T$, fixed-field $U_{E/\mathbb Q}$ | $\delta := h - \log R_* \ge (4\sqrt{e}-o(1))\sqrt{h}/\log h$ infinitely often | `CB55–56` (`32-logistic-exterior-benchmarks.md:57-97`) | Any $\widehat{\deg} \ge -a(h)$ with $a(h)=o(\sqrt{h}/\log h)$; forces $\liminf_{\varepsilon\to 0}\varepsilon\log^2(1/\varepsilon)C_\varepsilon\ge e$ |
| **2** | Single-weight $D_k^{\rm bdy}$ (`CB98`/`CB100`) | $\widehat{\deg}(D_k^{\rm bdy}) \le -\frac{5}{3C_0}h^{4/5} + O_{C_0}(h^{2/5}\log h)$ (conditional on Round 24/25 hypotheses) | `rounds/025/Family.md:64-65` | Any single-weight $D_k^{\rm bdy}$ bound with error $o(h^{4/5})$ |
| **3** | Unnormalized direct sum $\bigoplus_{4\le k\le C_0 h^{1/5}} D_k^{\rm bdy}$ | $\widehat{\deg}(\bigoplus_k D_k^{\rm bdy}) \le -\frac56 h + O_{C_0}(h^{4/5})$ (conditional on Round 24/25 hypotheses) | `rounds/025/Family.md:5-6,69-74` | Any $\widehat{\deg}\ge -(1-\theta)h - C$ for $\theta > 1/6$; falsifies $-\varepsilon h - C_\varepsilon$ (`Positive.py` NC-C1) |
| **4** | Higher-rank motion bundle $T_{\rm mot}$ ($m\ge 4$) | $\mu_{\min}(T_{\rm mot})\le -(k-1)\log 2+\frac12\log 2$, $\widehat{\deg}(T_{\rm mot})\le -(k-2)\log 2+\frac12\log 6$ on $(0,1,2^k,2^k+1)$ | `PQ1–2` (`55-parallel-motion-counterexample.md:11-61`) | Any $\widehat{\deg}(T_{\rm mot}) \ge -(1-\theta)h - C$ for **every** $\theta > 0$ (`Positive.py` Check 2 & NC-B1) |
| **5** | Uncharged varying-field Hodge extension $U_{E/K}$ | $s(U_{E_n/K_n}) = -2h_F(E_n) - \log\pi + O(1/n)$ on splitting fields ($\log\operatorname{rd}(K_n)\ge 4h_F+O(1)$) | `AHE31` (`brox/fe71dd9a/research/arithmetic-hodge-extension/17-base-change-discriminant-and-counterexample.md:61-87`; `brox/fe71dd9a/checkpoints/CP-H06-base-change-obstruction-and-cm-detector.md:9`) | Any field-independent $s(U)\ge -\delta h_F - C$ for **every** $\delta < 2$ (`Positive.py` NC-B3) |
| **6** | Dualizing extension $L$ (conductor dropped) | $s(L) \le -6h_F(E_n) + O(1)$ on $y^2+y=x^3-nx$ ($3\nmid n$) | `AHE3` (`brox/3185b14c/research/arithmetic-hodge-extension/02-full-size-obstructions-and-frey-bridge.md:7-21`) | Any conductor-free $s(L)\ge -\delta h_F - C$ for **every** $\delta < 6$ (`Positive.py` NC-B2) |

---

## 4. Strictly Weaker Sufficient Lemmas with Exact Hypotheses

The obstruction hierarchy in §3 shows why all-triple, all-weight, full-rank, unnormalized-sum, uncharged-field, and $o(\sqrt{h}/\log h)$ real bounds fail. Conversely, `brox/main/MASTER_PLAN.md:97` requires for `P0` exit "at least a nontrivial new arithmetic inequality" (e.g., an explicit polynomial `abc` bound $c \le C R_*^{1/\theta'}$ for some single $\theta'\in(0,1]$, rather than sharp $1+\varepsilon$ immediately). We now prove two **strictly weaker** sufficient lemmas — one for `F0.5c-A/C/D` (and rank-1 metric targets) and one for `F0.5c-H` — that evade every obstruction in §2–§3 while remaining strong enough to imply an unconditional polynomial `abc` inequality (and sharp `abc` when quantified over $\theta\to 1^-$).

### 4.1 Lemma W1 — Large-Deficit, Fixed-Slope, Single-Channel Real-Comparison Sufficiency (`F0.5c-A/C/D`)

**Lemma W1 (`local conditional deduction`).**
Fix two slope parameters $0 < \theta_1 \le \theta_0 \le 1$ (in particular one may take $\theta_1 = \theta_0 = \theta \in (0,1)$, or $\theta_0 < \theta_1 \le 1$ for the sharper finite-locus variant below), constants $C_0, C_2, C_3 \ge 0$, $h_0 \ge 2$, and an admissible sublinear weight cap $K_*(h)\ge 4$ satisfying $K_*(h)\log(2+K_*(h)+h) = o(h)$ as $h\to\infty$. Define the **large-deficit primitive locus**
$$
\mathcal X_{\theta_0}(C_0) := \Bigl\{(a,b,c)\in\mathbb Z_{>0}^3 : \gcd(a,b,c)=1,\ a+b=c,\ \log R_*(a,b,c) < \theta_0 \log c - C_0\Bigr\},
\qquad h := \log c.
$$
For each $(a,b,c)\in\mathcal X_{\theta_0}(C_0)$ and even weight $k\in [4, K_*(h)]$, let $\overline L_k$ be a rank-1 metrized target line over $\mathbb Q$ satisfying the pinned degree identity
$$
\widehat{\deg}(\overline L_k) = \log R_* - h - \log I_k^{\rm extra} + \mathcal E_k(a,b,c),
\qquad I_k^{\rm extra} \ge 1,
\qquad |\mathcal E_k(a,b,c)| \le C_2\, k\log(2+k+h)
\tag{W1.1}
$$
(covering Ch. 18 $T$ with $k=4, I^{\rm extra}=\eta$; `CB41`/`CB46` $M_{{\rm line},k}^\vee$ with $I_k^{\rm extra}=1$ under `AP19–20`/`AP70`; and `CB98`/`CB100` $D_{{\rm bdy},k,{\rm Deligne}}$ with $I_k^{\rm extra}=I_k\ge 1$ and **no upper bound assumed on $I_k$**).

**Hypothesis ($\mathrm{WeakPos}(\theta_0,\theta_1)$):** Assume that for every $(a,b,c)\in\mathcal X_{\theta_0}(C_0)$ with $h\ge h_0$, there exists a nonempty set of even weights $W \subset [4, K_*(h)]$ (in particular, a single weight $|W|=1$ suffices) such that the Cesàro average obeys **at least one** of:
1. *(Direct average lower bound):* $\displaystyle \frac{1}{|W|}\sum_{k\in W}\widehat{\deg}(\overline L_k) \ge -(1-\theta_1) h - C_3$; **or**
2. *(Primal rank-1 signed-norm comparison):* for each $k\in W$, there exist a rank-$r_k$ Hermitian lattice $\overline S_k$ and a nonzero $\mathbb Q$-linear map $\phi_k: \overline S_k\to\overline L_k$ (both allowed to depend on $(a,b,c)$ and $k$) with
   $$
   \frac{1}{|W|}\sum_{k\in W}\bigl(L(\phi_k) - \mu_{\min}(\overline S_k)\bigr) \le (1-\theta_1) h + C_3;
   \tag{W1.2}
   $$
3. *(Dual rank-1 signed-norm comparison):* for each $k\in W$, there exist a rank-$r_k$ Hermitian lattice $\overline N_k$ and a nonzero $\mathbb Q$-linear map $\psi_k: \overline L_k^\vee \to \overline N_k$ with
   $$
   \frac{1}{|W|}\sum_{k\in W}\bigl(L(\psi_k) + \mu_{\max}(\overline N_k)\bigr) \le (1-\theta_1) h + C_3.
   \tag{W1.3}
   $$

**Conclusion:**
- *(Case A: $0 < \theta_1 \le \theta_0 \le 1$.)* For **every** $\theta' \in (0, \theta_1)$, there exists an explicit constant $C_4(\theta') \ge 0$ such that **every** primitive positive triple $a+b=c$ satisfies
  $$
  \theta'\log c \le \log R_*(a,b,c) + C_4(\theta'), \qquad\text{i.e.}\qquad
  c \le e^{C_4(\theta')/\theta'}\,R_*(a,b,c)^{1/\theta'}.
  \tag{W1.4}
  $$
- *(Case B: $0 < \theta_0 < \theta_1 \le 1$.)* The locus $\mathcal X_{\theta_0}(C_0)$ is **finite** ($h \le H_{\max}$ for an explicit $H_{\max}$), and every primitive positive triple $a+b=c$ satisfies $\theta_0\log c \le \log R_*(a,b,c) + \max(C_0, \theta_0 H_{\max})$ with **no** exponent loss.
- *(Sharp limit.)* If $\mathrm{WeakPos}(\theta,\theta)$ holds for a sequence $\theta_n \to 1^-$, then the sharp `abc` inequality (`library/Waterloo-statements.pdf`, p. 5 eq. (10)) holds for every $\varepsilon > 0$.

**Proof (`local conditional deduction`).**
By Theorem O1(O1a), condition (2) gives $\widehat{\deg}(\overline L_k) \ge \mu_{\min}(\overline S_k) - L(\phi_k)$ for every $k\in W$, and condition (3) gives $\widehat{\deg}(\overline L_k) \ge -\mu_{\max}(\overline N_k) - L(\psi_k)$ for every $k\in W$. Averaging over $k\in W$, either (2) or (3) implies condition (1): $\frac{1}{|W|}\sum_{k\in W}\widehat{\deg}(\overline L_k) \ge -(1-\theta_1)h - C_3$.

Now let $(a,b,c)\in\mathcal X_{\theta_0}(C_0)$ with $h\ge h_0$. Averaging (W1.1) over $k\in W$, using $\log I_k^{\rm extra} \ge 0$ (which enters with a negative sign!) and $k\le K_*(h)$:
$$
-(1-\theta_1) h - C_3
\le \frac{1}{|W|}\sum_{k\in W}\widehat{\deg}(\overline L_k)
= \log R_* - h - \frac{1}{|W|}\sum_{k\in W}\log I_k^{\rm extra} + \frac{1}{|W|}\sum_{k\in W}\mathcal E_k
\le \log R_* - h + C_2\, K_*(h)\log\bigl(2+K_*(h)+h\bigr).
$$
Adding $h$ to both sides yields
$$
\theta_1 h \le \log R_* + C_3 + C_2\, K_*(h)\log\bigl(2+K_*(h)+h\bigr).
\tag{W1.5}
$$
- *In Case A ($\theta_1\le\theta_0$):* For any $\theta'\in(0,\theta_1)$, since $K_*(h)\log(2+K_*(h)+h)=o(h)$, choose $h_1(\theta')\ge h_0$ so that $C_2 K_*(h)\log(2+K_*(h)+h) \le (\theta_1-\theta')h$ for all $h\ge h_1(\theta')$. Then:
  - If $(a,b,c)\notin\mathcal X_{\theta_0}(C_0)$, by definition $\log R_* \ge \theta_0 h - C_0 \ge \theta' h - C_0$.
  - If $(a,b,c)\in\mathcal X_{\theta_0}(C_0)$ and $h\ge h_1(\theta')$, (W1.5) gives $\theta' h \le \log R_* + C_3$.
  - If $h < h_1(\theta')$, trivially $\theta' h \le \log R_* + \theta' h_1(\theta')$.
  Setting $C_4(\theta') := \max(C_0, C_3, \theta' h_1(\theta'))$ gives (W1.4) for all primitive triples.
- *In Case B ($\theta_0 < \theta_1$):* For $(a,b,c)\in\mathcal X_{\theta_0}(C_0)$ with $h\ge h_0$, combining (W1.5) with $\log R_* < \theta_0 h - C_0$ gives $(\theta_1-\theta_0)h < (C_3 - C_0) + C_2 K_*(h)\log(2+K_*(h)+h) = o(h) + (C_3-C_0)$, forcing $h \le H_{\max}$ for an explicit finite $H_{\max}$. Hence every triple with $h>H_{\max}$ lies outside $\mathcal X_{\theta_0}(C_0)$ and satisfies $\theta_0 h \le \log R_* + C_0$.
- *Sharp limit:* Given $\varepsilon\in(0,1)$, choose $\theta_n > 1 - \varepsilon/2$ and apply Case A with $\theta' = 1-\varepsilon < \theta_n$. $\square$

#### Proof of Strict Weakness and Obstruction Immunity of Lemma W1

Lemma W1 is **strictly weaker** than the standard `F0.5c` target ($\forall\varepsilon>0$, all triples, all weights, $B^+(\phi_k)\le\varepsilon h+C_\varepsilon$) in five independent respects, each verified against the obstructions of §2–§3:

1. **Fixed slope $\theta_1 < 1$ vs. all $\varepsilon > 0$:** Permits linear negative degree $-(1-\theta_1)h$; completely compatible with `CB55–56`'s $\sqrt{h}/\log h$ logistic deficit (Tier 1) and with `rounds/025/Family.md`'s per-weight $-\frac{5}{3C_0}h^{4/5}$ loss (Tier 2).
2. **Large-deficit locus $\mathcal X_{\theta_0}(C_0)$ only vs. all triples:** Excludes balanced squarefree triples and typical `CB23`/`CB30` test triples with $R_* \ge e^{-C_0} c^{\theta_0}$.
3. **Existential nonempty weight set $W$ / Cesàro average vs. all weights or unnormalized sum:** Avoids single-weight vanishing bad primes (`CB56:107`) and avoids `rounds/025/Family.md`'s $-5h/6$ obstruction on the unnormalized sum $\bigoplus_k D_k^{\rm bdy}$ (Tier 3; dividing by $|W|=r=D/2-2$ turns $-5h/6$ into $-\frac{5}{3C_0}h^{4/5} = o(h)$!).
4. **Signed total log-norm $L(\phi_k)$ vs. positive-part norm $B^+(\phi_k) = \sum_v \max(0,\log\|\phi_k\|_v)$:** Strictly smaller whenever finite-place integrality gives $\sum_p \log\|\phi_k\|_p < 0$ canceling Archimedean expansion.
5. **Triple-dependent rank-1 map into a rank-1 target vs. fixed / full-rank / higher-rank targets:** Evades `CB23` (fixed map), `CB30` (all-weight ordinary full-class), `A33` (high-rank $k/\ell^2 > 2/3+1/\ell$), `PQ1–2` ($m\ge 4$ $T_{\rm mot}$, Tier 4), and `CB50`/`BP1` (restricted to genuinely coupled primitive additive triples $a+b=c$). Furthermore, **no upper bound on $I_k$ is needed** because $-\log I_k\le 0$ acts in the favorable direction in (W1.5).

### 4.2 Lemma W2 — Discriminant-Charged Large-Deficit & Shadow-Denominator Sufficiency (`F0.5c-H`)

**Lemma W2 (`local conditional deduction`).**
Let $K_0$ be the single fixed finite Galois number field of `AHE5` (`brox/3185b14c/research/arithmetic-hodge-extension/02-full-size-obstructions-and-frey-bridge.md:51`) rendering every primitive Frey curve $E_{a,b,c}: y^2=x(x-a)(x+b)$ ($a+b=c$, $b$ even, $H=\max(|a|,|b|,|c|)$) everywhere semistable over $\mathcal O_{K_0}$.

1. **(W2a — Discriminant-charged large-deficit lower size):** Fix constants $\delta \ge 0$, $\eta_K \ge 0$ with $\delta + \eta_K < 2$, set $\theta := 1 - (\delta+\eta_K)/2 \in (0, 1]$, and fix $C_0, C_H, C_{\rm rd}\ge 0$. Suppose that for every primitive positive triple $A+B=C$ ($H=C$) in the large-deficit locus $\mathcal X_\theta(C_0)$ (i.e. $\log\operatorname{rad}(ABC) < \theta\log H - C_0$), there exists a number field $K$ (which may be $K_0$, or may vary with $(A,B,C)$) over which $E_{a,b,c}$ is everywhere semistable and satisfies simultaneously
   $$
   \log\operatorname{rd}(K) \le \eta_K\, h_F(E) + C_{\rm rd}
   \qquad\text{and}\qquad
   s(U_{E/K}) \ge -\delta\, h_F(E) - C_H.
   \tag{W2.1}
   $$
   Then for every $\theta'\in(0,\theta)$ there exists $C'(\theta')\ge 0$ such that every primitive positive triple $A+B=C$ satisfies $\theta'\log C \le \log\operatorname{rad}(ABC) + C'(\theta')$ (and in fact $\theta\log C \le \log\operatorname{rad}(ABC) + O(\log(2+\log C))$).
2. **(W2b — Uniform-shape high-dyadic shadow-denominator reduction):** Restrict to the high-dyadic stratum $v_2(b)\ge 4$ over $\mathbb Q$ ($L+R=H$, $t=L/H$, effective radical moduli $d_L, d_R, d_H$ with $d_Ld_Rd_H = 4N_E$, $D=H/d_H$, `AHE14:7-28`). Fix a single $\gamma \in (0,1)$ and $c_1 > 0$. Suppose that for every triple in $\mathcal X_\gamma(C_0)$ that possesses an interior admissible lift (triples with no interior lift already satisfy $s(U_{\mathbb Q}) > 0$ unconditionally by `AHE14:30-35`), the elliptic-integral splitting function $f(t) = 1 - E(t)/K(t) + \frac{\pi}{4K(t)K(1-t)}$ satisfies
   $$
   \min_{\substack{0 < P < Q,\ \gcd(P,Q)=1 \\ Q\mid H/d_H,\ d_L\mid P,\ d_R\mid Q-P}} \left|f\!\left(\frac{L}{H}\right) - \frac{P}{Q}\right| \ge c_1 H^{-(1-\gamma)}.
   \tag{W2.2}
   $$
   Then $\gamma\log H \le \log\operatorname{rad}(LRH) + O(\log(2+\log H))$ for all high-dyadic primitive triples $L+R=H$ (**uniformly across all shapes $t\in(0,1)$, including the cusp $t\to 0$, with no upper bound on $h_F$ required**). Moreover, inside `AHE33`'s compact near-$j=54000$ locus ($t\in [1/16, 3/40]$, $|K_3|\le g$), `(33.2)` (`AHE33:86-93`) shows that (W2.2) is implied by the purely arithmetic shadow-denominator bound $Q \le H^{1-2\gamma}$ on the actual minimizing interior lift.

**Proof (`local conditional deduction`).**
- *Part (W2a):* By `BK I` Thm. 3.7.3 eq. (3.63) (`papers/pdf/bost-kunnemann-geometry.pdf`, p. 48) and `AHE5:58-62`, since $\sum_{\mathfrak P\mid p} f_{\mathfrak P}\le [K:\mathbb Q]$ at every prime $p$, the semistable conductor ideal $I$ satisfies $\frac{\log N_{K/\mathbb Q}I}{[K:\mathbb Q]} \le \log\operatorname{rad}(ABC)$, so
  $$
  2h_F(E) + s(U_{E/K}) \le \log\operatorname{rad}(ABC) + \log\operatorname{rd}(K) - \log(2\pi).
  \tag{W2.3}
  $$
  Substituting (W2.1) yields $(2-\delta-\eta_K)h_F(E) \le \log\operatorname{rad}(ABC) + C_H + C_{\rm rd} - \log(2\pi)$. Since $2-\delta-\eta_K = 2\theta > 0$ and `AHE5:66-67` gives $h_F(E) \ge \frac12\log H - C_K^{(0)}\log(2+\log H)$ (independent of $K$ because $h_F$ is the stable Faltings height of the original $\mathbb Q$-curve $E$, `AHE5:64`), multiplying by $2\theta$ gives
  $$
  \theta\log H \le \log\operatorname{rad}(ABC) + C_H + C_{\rm rd} - \log(2\pi) + 2\theta C_K^{(0)}\log(2+\log H)
  $$
  on $\mathcal X_\theta(C_0)$. Outside $\mathcal X_\theta(C_0)$ one already has $\theta\log H \le \log\operatorname{rad}(ABC) + C_0$. Absorbing the $\log(2+\log H)$ term yields $\theta'\log C \le \log\operatorname{rad}(ABC) + C'(\theta')$ for every $\theta'\in(0,\theta)$. (Verified algebraically in `Positive.py` Check 7.) Notice that `AHE31`'s counterexample has $\eta_K \ge 4$ (`CP-H06:9`), violating $\delta+\eta_K < 2$ and thus excluded cleanly.
- *Part (W2b):* Since $K(t), K(1-t) \ge \pi/2$ for all $t\in(0,1)$ (`AHE14:35`), the exact formula `AHE14:23-27` gives
  $$
  e^{s(U_{\mathbb Q})} = \frac{4K(t)K(1-t)}{\pi}\min_{P/Q\text{ adm.}}\left|f(t) - \frac{P}{Q}\right| \ge \pi\cdot c_1 H^{-(1-\gamma)},
  $$
  hence $s(U_{\mathbb Q}) \ge -(1-\gamma)\log H + \log(\pi c_1)$. Inserting this and the uniform lower bound $2h_F(E) \ge \log H - O(\log(2+\log H))$ (`AHE5:67`) directly into $2h_F(E) + s(U_{\mathbb Q}) \le \log N_E - \log(2\pi) \le \log\operatorname{rad}(LRH) - \log(2\pi)$ (`AHE2:48`) cancels $\log H$ on the left and produces $\gamma\log H \le \log\operatorname{rad}(LRH) + O(\log(2+\log H))$ with no upper bound on $h_F$ needed. Inside `AHE33`'s compact locus, `(33.2)` gives $S_{\rm lift} \ge \frac{\pi}{40}(HQ)^{-1/2}$; if $Q\le H^{1-2\gamma}$, then $(HQ)^{-1/2}\ge H^{-(1-\gamma)}$, giving the exact same bound $s(U_{\mathbb Q}) \ge -(1-\gamma)\log H - \log(40/\pi)$. $\square$

### 4.3 Six-Gate Non-Circularity Acceptance Checklist for Any Future `F0.5c` Real-Bound Proposal

Any candidate mechanism purporting to prove Lemma W1 or Lemma W2 (or a stronger real bound) must pass all six tests before claiming progress:
1. **Arakelov product-formula audit:** Explicit table of finite balls, infinite norm, and verification $\prod_v\alpha_v = 1$ (no hidden $c/R$ or $Ne^{-2h_F}$ rescaling, `Positive.py` NC-A).
2. **Higher-rank & conductor-dropping control:** Must not imply a uniform $\theta>0$ bound on $T_{\rm mot}$ ($m\ge 4$, `PQ1–2`) or a $\delta<6$ bound on conductor-free $L$ (`AHE3`).
3. **Varying-field discriminant-charge control:** Must track $\log\operatorname{rd}(K)$ explicitly and respect $\delta+\eta_K < 2$ (`AHE30–31`).
4. **Boundary-index & band-sum control:** If operating on $D_k^{\rm bdy}$, must work per-weight / Cesàro-averaged with fixed $\theta<1$ (or compensate $I_k$), never claiming $\theta>1/6$ on $\bigoplus_k D_k^{\rm bdy}$ (`rounds/025/Family.md`).
5. **Logistic deficit & sparse-locus control:** Must allow error $\gg \sqrt{h}/\log h$ (or fixed $\theta<1$, `CB55–56`) and must apply to the sparse locus $\mathcal X_\theta(C_0)$, not merely density-one sets (`110-hodge:34`).
6. **Coupled-relation control:** Must use genuine global primitive coupling $a+b=c$ across all places, failing on unmarked mixed extensions (`CB50`) and fake-relation single-prime Selmer lifts (`BP1`/`BP1b`).

---

## 6. Complete `the source notes` Citation Index

- `degree/result.md:11-38` — rank-1 log-cotangent $L$, $M=r^{-1}\mathbb Z$, exact minimum norm $c/r$.
- `library/Waterloo-statements.pdf`, pp. 3, 5–8, 11 — target height/radical definitions (eqs. (2)–(3)), `AbcInequalityRationals` (10), `AbcInequalityFields` (11)–(13), `SzpiroConjecture` (17)–(18), `SzpiroConjectureSharp` (19)–(20), `HeightConjecture` (21) with Faltings height convention, `SharpMordellConjecture` (35).
- `papers/pdf/bost-kunnemann-geometry.pdf`, pp. 6, 31–32, 34–38, 40–48, 53–56, 63–68 — slope formalism (eqs. 3.1–3.6, Props. 3.2.1–3.3.1, Prop. 3.4.1 eq. 3.39), logarithmic extension size (§3.5.1 eq. 3.44, Ex. 4.1.2 eq. 4.1), upper bound Thm. 3.7.3 eq. (3.63), base-change Prop. 5.4.2 / Thm. 5.4.4 / Cor. 5.4.7.
- `papers/excerpts/bost-kunnemann-atiyah-p019.pdf`, p. 19 — arithmetic Atiyah class §2.1.
- `papers/excerpts/cais-integral-derham-p018.pdf`, p. 18 (Def. 5.6, Prop. 5.7 eq. 5.6) & `papers/excerpts/cais-integral-derham-p026.pdf`, p. 26 (Thm. 6.2 Bloch, Thm. 6.3 Liu–Saito).
- `brox/main/MASTER_PLAN.md:95-102` — P0 exit criteria ("at least a nontrivial new arithmetic inequality").
- `brox/main/manuscript/03-global-comparison.md:39-54` — rank-1 comparison conservation.
- `brox/main/manuscript/13-intrinsic-disc-metric.md:57-63,83-89,118-148` — Wolpert / embedded-disc metric (S3–S5).
- `brox/main/manuscript/14-controlled-descent.md:67-103` — genus-0 difference height `DSR3`.
- `brox/main/manuscript/16-global-cornerstone.md:16-25,76-85` — global cornerstone normalization.
- `brox/main/manuscript/18-arithmetic-differential-lattice.md:56-118` — Euclidean quotient `AD2–4`, exact minimum $c/R$.
- `brox/main/manuscript/23-coupled-jet-lattice.md:100-125` — prime-separated Hardy/$\ell^2$ jets `MJ4`.
- `brox/main/manuscript/24-number-field-quotients.md:18-74,113-119` — number-field quotient degree `NF1–2`.
- `brox/main/manuscript/29-higher-layers-and-defects.md:55-135` — higher layers `HL2`, Witt defects `WD1–2`, coherent defects `CD2`.
- `brox/main/manuscript/30-kummer-codifferent-slopes.md:15-62` — mean-square orbit norm & `KS2`.
- `brox/main/manuscript/34-trace-norm-obstruction.md:9-91` — `TN1` ($\mu_{\min}(M)\ge\frac12\log N$) & `TN2` ($\inf L(\phi) = -\widehat{\deg}_{\rm norm} T + \frac12\log(Nd_{\min})$).
- `brox/main/manuscript/42-mirror-finite-differences.md:5-94` & `50-all-order-outer-residues.md:5-70` — mirror difference inner/outer obstructions `MS4`, `DM4` ($p^{k/3}$ cap).
- `brox/main/manuscript/51-configuration-motion-lattice.md:10-48`, `53-log-tangent-modification.md:55-70`, `55-parallel-motion-counterexample.md:11-86`, `58-moving-plane-transfer.md:9-29` — higher-rank motion lattice, `PQ1–4` counterexample, `MP1–2` transfer.
- `brox/main/manuscript/57-rational-iteration-capacity.md:5-57` & `62-iteration-neutral-capacity.md:11-43` — rational iteration `RI1–3` & neutral ceilings `NC1–2`.
- `brox/main/checkpoints/F0-5c-A6-dense-mixing.md:9-111` — rank bottleneck `A31–33`.
- `brox/main/checkpoints/F0-5c-B-capacitary-leaf.md:7-25,83-118`, `brox/3c21ca74/checkpoints/F0-5c-B10-local-parameter-selection.md:7-24`, `brox/3c21ca74/checkpoints/F0-5c-B12-variable-cancellation.md:5-48` — capacitary leaf `B4–6`, `B61`, `B66`.
- `brox/main/checkpoints/CP-HM1-reviewed-semistable-hodge-extension.md:1-10`, `brox/main/research/arithmetic-hodge-extension/00-semistable-integral-lattice-and-size.md:30-65`, `01-integral-weierstrass-lift-and-certified-size.md:37-56`, `HANDOFF.md:40-46`, `PROMOTION.md:15-72`.
- `brox/3185b14c/research/arithmetic-hodge-extension/02-full-size-obstructions-and-frey-bridge.md:5-75` (`AHE3–5`), `07-frey-shadow-grid-and-certified-density.md:5-97` (`AHE14–15`).
- `brox/fe71dd9a/checkpoints/CP-H06-base-change-obstruction-and-cm-detector.md:9-13`, `brox/fe71dd9a/research/arithmetic-hodge-extension/17-base-change-discriminant-and-counterexample.md:5-87` (`AHE30–31`), `19-compact-cm-all-conductor-detector.md:1-117` (`AHE33`).
- `brox/20a5fcbc/checkpoints/CP-F01-unified-shtukas-and-bottlenecks.md:19-24,51` (`BP1`/`BP1b`).
- `rounds/025/Family.md:1-74` — squarefree growing-band boundary-index obstruction ($\log\prod_k I_k \ge h - O(h^{4/5})$, $\widehat{\deg}\bigoplus_k D_k^{\rm bdy} \le -5h/6 + O(h^{4/5})$).
