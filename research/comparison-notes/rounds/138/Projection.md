# Boundary budgets for matching

[Guide](Studies.md) · [Finite examples](Projection.py)

The offset estimates hold with the stated budget. Evaluated packet control alone does not give the formal matches.

The estimates below require an explicit matched boundary budget. They apply to the models of [`rounds/128/Offsets.md`](../../rounds/128/Offsets.md), [`rounds/129/Stages.md`](../../rounds/129/Stages.md) and [`rounds/130/Reverse.md`](../../rounds/130/Reverse.md) under the hypotheses stated in each case. See [`brox/63679bc2/research/independent/79a-uniform-transport.md:145-271`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L145-L271) for the upstream packet conditions.

---

## 1. Exact Definitions and Formal Setup

Fix integers $s \ge 2$ and $u \ge 1$, and work in $G = \mathrm{UT}_{s+1}(\mathbb{Q}[X_1,\dots,X_u])$ with elementary moves $e_i(a) = I + a E_{i,i+1}$ ($1 \le i \le s$) ([`brox/63679bc2/research/independent/79a-uniform-transport.md:16-21`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L16-L21), [`rounds/128/Offsets.md:9-15`](../../rounds/128/Offsets.md)). An entry at $(r, c)$ with $c > r$ has step $w = c - r \in \{1, \dots, s\}$.

1. **Step-degree-$\le w$ submonoid and first-order projection** ([`rounds/129/Stages.md:7,27-39`](../../rounds/129/Stages.md); [`rounds/130/Reverse.md:24-28`](../../rounds/130/Reverse.md)).
   Let $G_{\le 1} \subset G$ be the set of matrices whose step-$w$ entries have total degree $\le w$. For $g \in G_{\le 1}$, substituting $f \mapsto z^w f(X/z)$ on each step-$w$ entry yields a polynomial matrix in $\mathbb{Q}[X, z]$; reducing modulo $z^2$ gives a multiplicative homomorphism $g \mapsto g_0 + z g_1$ where $g_0 \in G$ is homogeneous of degree $w$ on step $w$ and $g_1$ lies in the strictly upper triangular space $V$ homogeneous of degree $w-1$ on step $w$. Its dimension is
   $$
   D = D(u, s) = \sum_{w=1}^s (s + 1 - w)\binom{u + w - 2}{w - 1}.
   $$
   Define $Z(g) = g_1 g_0^{-1} \in V$, $Y(g) = g_0^{-1} g_1 \in V$, and the left affine action $g \cdot x = Z(g) + g_0 x g_0^{-1}$ on $V$. Since $(gh)_0 = g_0 h_0$ and $(gh)_1 = g_0 h_1 + g_1 h_0$, we have $Z(gh) = Z(g) + g_0 Z(h) g_0^{-1}$ and $(gh) \cdot x = g \cdot (h \cdot x)$. For an affine-linear move $e_i(a_0 + a_1(X))$ ($a_0 \in \mathbb{Q}$, $a_1$ homogeneous linear), $Z(e_i(a)) = a_0 E_{i,i+1}$ because $E_{i,i+1}^2 = 0$; hence for a word $U = \prod_r e_{i_r}(a_r)$ with prefixes $F^{(r)}$,
   $$
   Z(U) = \sum_{a_{r,0} \ne 0} a_{r,0}\, F_0^{(r)} E_{i_r, i_r+1} (F_0^{(r)})^{-1}.
   $$
   Conjugating a nonzero rational scalar offset $e_i(j)$ ($j \in \mathbb{Q}^\times$) by $F \in G_{\le 1}$ yields $H = F e_i(j) F^{-1}$ with $H_0 = I$ and $H_1 = j F_0 E_{i,i+1} F_0^{-1} = j v$, so right multiplication by $H$ fixes $g_0$, translates $Y(g) \mapsto Y(g) + j v$, and translates $g \cdot x \mapsto (g \cdot x) + j g_0 v g_0^{-1}$ ([`rounds/129/Stages.md:35-39`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:42`](../../rounds/130/Reverse.md)).

2. **Affine concentration parameter $p(\mathscr A)$** ([`rounds/130/Reverse.md:28`](../../rounds/130/Reverse.md)).
   For a nonempty finite uniform list $\mathscr A$ in $G_{\le 1}$ (repetitions allowed), define
   $$
   p(\mathscr A) = \sup_{x \in V,\; S \subsetneq V\text{ affine}} \Pr_{g \sim \mathscr A}[g \cdot x \in S].
   $$
   If $\mathscr A$ has step-$w$ degree-$(w-1)$ coefficients independent uniform on integer intervals of width $\ge q \ge 2$ conditional on $g_0$, then $g_1 \mapsto g_1 g_0^{-1} + g_0 x g_0^{-1}$ is an invertible affine map of $V$ for each fixed $(g_0, x)$, so any proper affine subspace fixes at least one coordinate linearly given the others, yielding $p(\mathscr A) \le 1/q$.

3. **S04 exterior alphabets and scales** ([`brox/63679bc2/research/independent/79a-uniform-transport.md:16-30,40-56`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L16-L30)).
   With $V_0 = (1+u)^{s-1}$, $L_- = D_0 V_0$, $B = C_1 V_0 L_-$, $C_2 B \le L_+ < r_0 C_2 B$ ($r_0 = 1 + \frac{1}{8s}$), $C_{\mathrm{mask}} = r_0 C_1 C_2 V_0$, and $\lambda = c_1 / (C_1 V_0)$, the exterior lists $\mu_{\mathrm{out}}(L_\pm)$ consist of all formal masks in $\mathrm{UT}_{s+1}(\mathbb{Z}[X_1,\dots,X_u])$ of step-$w$ total degree $\le w-1$ and integer coefficients in $[-\lfloor e^{w L_\pm}\rfloor, \lfloor e^{w L_\pm}\rfloor]$, of distinct sizes $m_\pm$ satisfying $\log m_- \le B$ and $\log m_+ \le C_{\mathrm{mask}} B$. The Hermite node count is $M_{\mathrm{node}} = \lceil 3 L_0 / \sigma^2 \rceil$ with $L_0 = 4s^2$ and $\sigma \le 1/4$, so $M_{\mathrm{node}} \ge 192 s^2 \ge 768$ ([`brox/63679bc2/research/independent/79a-uniform-transport.md:27,153-159`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L27)).

---

## 2. Regime-by-Regime Audit of Rounds 128–130 Against S04 §§3–5

| S04 Regime ([`brox/63679bc2/research/independent/79a-uniform-transport.md`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md)) | Offset Rule & Moves in S04 | Final Matching & Target Law | Round 128 (`Offsets.md`) | Round 129 (`Stages.md`) | Round 130 (`Reverse.md`) |
| --- | --- | --- | --- | --- | --- |
| **R1.** Outside-to-full step $\mu_{\mathrm{out}}(L) \to \mu_{\mathrm{full}}(r_0 L)$ ([`brox/63679bc2/research/independent/79a-uniform-transport.md:200,204-227,235,237`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L200)) | Pure monomial moves ($\deg \le 1$); ordinary scalar offsets $P e_a(j) P^{-1}$ for $j=0,\dots,M_{\mathrm{node}}-1$ | Formal left match $U \mapsto gU$ on $\mu_{\mathrm{full}}(r_0 L)$; box width $q = 2\lfloor e^{r_0 L}\rfloor + 1 \ge 5$ | **HOLDS** (every last-root move has scalar offset) | **HOLDS** | **HOLDS** (forward step) |
| **R2.** Fixed full-degree expansion $\mu_{\mathrm{full}}(L) \to \mu_{\mathrm{full}}(r_0 L)$ ([`brox/63679bc2/research/independent/79a-uniform-transport.md:176,204,210,227,235-243`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L176)) | Pure monomial moves: deg-0 ($a_0 \ne 0$) uses scalar $P e_a(j) P^{-1}$; deg-1 ($a_0 = 0$) uses scaled monomial $P e_a(j X_b) P^{-1}$ | Formal left match $U \mapsto gU$ on $\mu_{\mathrm{full}}(r_0 L)$; step-$w$ $\deg \le w$ preserved | **FAILS** (last-root deg-1 moves use nonscalar offset $j X_b$) | **HOLDS** ($a_0 \ne 0$ moves all use scalar offsets; $a_0=0$ moves skipped) | **HOLDS** (forward step; [`rounds/130/Reverse.md:58`](../../rounds/130/Reverse.md) confirmed) |
| **R3.** Reverse outside-to-full at end of $P_0$: $\mu_{\mathrm{full}}(r_0 L_+) \to \mu_{\mathrm{out}}(L_+)$ ([`brox/63679bc2/research/independent/79a-uniform-transport.md:210,235`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L210)) | Matrix inverse of R1; only the inverse final left matching $U \mapsto g^{-1}U$ on $\mu_{\mathrm{full}}(r_0 L_+)$ is needed | Partial bijection inverse has identical missed fraction $\rho$; terminal $\mu_{\mathrm{out}}(L_+)$ has $g_0 \equiv I$, width $q_+ \ge 5$ | **N/A** (terminal $\mu_{\mathrm{out}}(L_+)$ has zero deg-$s$ entries) | **FAILS** (reverse step not covered) | **HOLDS** (covers entire $P_0$ end-to-end) |
| **R4.** Balanced ([`brox/63679bc2/research/independent/79a-uniform-transport.md:201,245-253`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L201)), rectangular ([`brox/63679bc2/research/independent/79a-uniform-transport.md:202,245-253`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L202)), ring change ([`brox/63679bc2/research/independent/79a-uniform-transport.md:255-270`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L255-L270)), & Lemma U packet-only ([`brox/63679bc2/research/independent/79a-uniform-transport.md:103-113,186`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L103-L113)) | Balanced ($a_j \ge 2$) & rectangular ($\deg_i \le wM$) use $\deg > 1$ moves; ring change uses $1 + (C(j P E_{a,a+1} P^{-1}))_{\mathrm{strict}}$ in $O_F$; Lemma U (U7) states evaluated packet rank only | Balanced/rect break $\deg \le w$ and $z$-polynomiality; ring change and Lemma U (U7) evaluate via $\phi : A \to O_F$ | **FAILS** (Counterexamples 1 & 2) | **FAILS** (Counterexamples 1 & 2; $z$-pole $-1$) | **FAILS** (Counterexamples 1, 2, & 3 if $U_0$ unfixed) |

### Two Structural Reconciliations Between S04 §3 and Rounds 128–130

1. **Equal-fiber common refinement ([`brox/63679bc2/research/independent/79a-uniform-transport.md:182-184`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L182-L184), `brox/63679bc2/computations/CP-S04/check_transport_refinement.js:27-33`) $\implies$ entropy bounds distinct alphabet size $m_-$, not refined length $D$.**
   S04 repeats every stage's list equally to a $T$-dependent common length $D$ ($\log D \le C_{\mathrm{inst}}(1+\log(2T))$, eq. (U6)). Rounds 128–130 state $\log M \ge \dots$ for list length $M$ ([`rounds/128/Offsets.md:19`](../../rounds/128/Offsets.md), [`rounds/129/Stages.md:21`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:18`](../../rounds/130/Reverse.md)), which would become vacuous if $M$ were read as $D$. However, in all three proofs the orbit coordinates $(O, Z_1, \dots, Z_b)$ are deterministic functions of the **formal mask value** $g_I$ (via $g_I$ in Round 128, $Y(g_I)$ in Round 129 and forward-start Round 130, and $Z(U_I)$ in reverse-start Round 130). Hence
   $$
   b \log(1/\delta) \le H(O, Z_1, \dots, Z_b) \le H(g_I) \le \log(\#\mathrm{supp}(\mathscr A)) \le \log M.
   $$
   Repeating every index $k$ times leaves both the empirical law of $g_I$ (hence $H(g_I)$ and $\#\mathrm{supp}(\mathscr A) = m_-$) and every partial-matching missed fraction $\delta$ strictly unchanged (scaling line counts $n_r \mapsto k n_r$ scales both $\sum \min(n_r, n_{r+1})$ and $\sum n_r$ by $k$). Thus all three rounds lower-bound $\log m_-$ directly.

2. **Hermite node-average mismatch ([`brox/63679bc2/research/independent/79a-uniform-transport.md:155-159,182,212-221`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L155-L159)) $\implies$ single nonzero rational scalar $j_r(U)$.**
   At each move, S04 averages offset mismatch over $M_{\mathrm{node}}$ nodes $j \in \{0, 1, \dots, M_{\mathrm{node}}-1\}$ (where $j = 0$ is the identity and has $\delta_0 = 0$) and charges both insertion and removal ($2 \bar\delta$). In S04 §4 (U13)–(U14), the boundary strip bound holds uniformly for every $j \in \{1, \dots, M_{\mathrm{node}}-1\}$ (in particular $j = 1$). Even from the node average $\bar\delta(U, r) = \frac{1}{M_{\mathrm{node}}} \sum_{j=0}^{M_{\mathrm{node}}-1} \delta(U, r, j)$ alone, picking $j_r(U) \in \arg\min_{1 \le j < M_{\mathrm{node}}} \delta(U, r, j)$ gives
   $$
   \delta(U, r, j_r(U)) \le \frac{1}{M_{\mathrm{node}} - 1} \sum_{j=1}^{M_{\mathrm{node}}-1} \delta(U, r, j) = \frac{M_{\mathrm{node}}}{M_{\mathrm{node}} - 1} \bar\delta(U, r).
   $$
   Since S04 enforces $M_{\mathrm{node}} = \lceil 3 L_0/\sigma^2 \rceil \ge 192 s^2 \ge 768$, the factor is at most $\frac{768}{767}$, and against total insertion+removal mismatch $\Lambda_{\mathrm{off}} = 2\bar\eta$ we obtain $\eta_{\mathrm{eff}} \le \frac{M_{\mathrm{node}}}{2(M_{\mathrm{node}}-1)} \Lambda_{\mathrm{off}} \le \frac{384}{767} \Lambda_{\mathrm{off}} < \Lambda_{\mathrm{off}}$.

---

## 3. Unified Mixed-Path Theorem and Strongest Direct S04 Corollaries

**Theorem (Unified mixed-path entropy bound with exact constants).**
Let $A_0, A_1, \dots, A_N$ ($N \ge 1$) be nonempty finite uniform lists in $G_{\le 1} \subset \mathrm{UT}_{s+1}(\mathbb{Q}[X_1,\dots,X_u])$ such that:
- $p(A_N) \le 1/q$ for some integer $q \ge 2$ (e.g., terminal step-$w$ degree-$(w-1)$ coefficients independent uniform on integer intervals of width $\ge q$ conditional on $g_0$);
- each forward step $A_{k-1} \to A_k$ uses affine-linear words with formal scalar-offset matchings on moves having $a_0 \ne 0$ and expected missed-fraction sum $\le \eta_*$;
- each consecutive run of reverse steps $A_{k-1} \to A_k$ uses formal left matchings $U \mapsto gU$ on $A_{k-1}$ whose expected missed fractions sum over the run to at most $\rho_* \in [0, 1 - 1/q)$;
- there exists $p_* \in [1/q, 1 - \rho_*)$ satisfying $\eta_* \le p_*(1 - \rho_* - p_*)$;
- the first step $A_0 \to A_1$ has expected loss $\varepsilon \in (0, 1 - p_1)$ where $p_1 = p(A_1) \le p_* + \rho_*$ (and if step $1$ is reverse, $A_0$ has a fixed top homogeneous part $U_0$).

Then every list $A_k$ satisfies $p(A_k) \le p_* + \rho_*$ (with $p(A_k) \le p_*$ whenever $k = N$ or step $k+1$ is forward), and the distinct alphabet size $m_0 = \#\mathrm{supp}(A_0)$ satisfies
$$
\log m_0 \ge H(g_{A_0}) \ge D \log\!\left(\frac{1 - p_1}{\varepsilon}\right) \ge D \log\!\left(\frac{1 - p_* - \rho_*}{\varepsilon}\right).
$$

**Proof (local conditional deduction).**
By [`rounds/130/Reverse.md:30-44`](../../rounds/130/Reverse.md) (whose finite double-count and line-telescoping inequalities are checked in `formal/OffsetSlice.lean:7-29`, `formal/ReverseMask.lean:6-17`), every reverse step satisfies $p(B) \le p(A) + \rho$ and every forward step satisfies $p(A)(1 - p(B)) \le \eta$. Reading backwards from $p(A_N) \le 1/q \le p_*$: a consecutive reverse run raises $p$ to at most $p_* + \rho_* < 1$, and any preceding forward step resets $p \le \eta_* / (1 - (p_* + \rho_*)) \le p_*$. For any $\delta \in (\varepsilon / (1 - p_1), 1)$, Markov's inequality yields $\Pr[\text{loss} \le \delta] \ge 1 - \varepsilon/\delta > p_1 \ge p(A_1)$, so the good $Z$-vectors cannot lie in any proper linear subspace of $V$ and hence span $V$. On $Y(g)$ (forward start) or $Z(U)$ (reverse start with $g_0 U_0 = U_0 \implies g_0 = I$ for every nonempty match), the $D$ independent commuting translations act freely on $V$; line telescoping plus Jensen's inequality and the chain rule ([`rounds/128/Offsets.md:37-45`](../../rounds/128/Offsets.md)) give $H(g_{A_0}) \ge D \log(1/\delta)$. Letting $\delta \downarrow \varepsilon / (1 - p_1)$ yields the bound. $\square$

### Exact Constant Specializations and Direct Corollaries for S04 §§3–5

1. **Optimal threshold dichotomy on $(q, \rho_*)$.**
   Maximizing $p_*(1 - \rho_* - p_*)$ over $p_* \in [1/q, 1 - \rho_*)$ splits into two sharp cases:
   - *Binary case* ($\frac{1}{q} \ge \frac{1 - \rho_*}{2}$, e.g. $q = 2$ for any $\rho_* \in [0, 1/2)$): maximum is at $p_* = 1/q$, giving $\eta_* \le \frac{1}{q}(1 - \rho_* - \frac{1}{q})$. At $(q, \rho_*) = (2, \frac{1}{8})$ this gives $\eta_* = \frac{3}{16}$ and $1 - p_1 \ge \frac{3}{8}$, proving that [`rounds/130/Reverse.md:11-18`](../../rounds/130/Reverse.md) is **already optimal** for binary boxes at $\rho_* = 1/8$.
   - *S04 integer-box case* ($\frac{1}{q} < \frac{1 - \rho_*}{2}$, which holds for all $q \ge 3$ at $\rho_* = 1/8$, and always in S04 since $q = 2\lfloor e^L \rfloor + 1 \ge 5$ for $L \ge 1$): maximum is at $p_* = \frac{1 - \rho_*}{2}$, strictly sharpening both threshold and constant to $\eta_* \le \frac{(1 - \rho_*)^2}{4}$ and $1 - p_1 \ge \frac{1 - \rho_*}{2}$. At $\rho_* = 1/8$: $\eta_* = \frac{49}{256} > \frac{3}{16}$ and $1 - p_1 \ge \frac{7}{16} > \frac{3}{8}$.

2. **Corollary 1 (S04 common first path $P_0$ and forced $\lambda$-ceiling, [`brox/63679bc2/research/independent/79a-uniform-transport.md:43-54,235`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L43-L54)).**
   On $P_0 : \mu_{\mathrm{out}}(L_-) \xrightarrow{F_1} \mu_{\mathrm{full}}(r_0 L_-) \xrightarrow{F_2} \dots \xrightarrow{F_t} \mu_{\mathrm{full}}(r_0 L_+) \xrightarrow{R} \mu_{\mathrm{out}}(L_+)$, Regimes R1–R3 verify all hypotheses of the Theorem for S04's formal matchings, with $q_+ = 2\lfloor e^{L_+}\rfloor + 1 \ge 5$, $\varepsilon_1 \le \eta_1^{\mathrm{bdry}} \le e^{-\lambda B}$ (or $\varepsilon_1 \le \frac{768}{767}\bar\eta_1$ from node averages), and every step's formal mismatch $\le \tau \le e^{-\lambda B}$. Thus:
   $$
   \log m_- \ge D \log\!\left(\frac{1 - p_1}{\varepsilon_1}\right) \ge D \log\!\left(\frac{7}{16 \varepsilon_1}\right) > D \log\!\left(\frac{3}{8 \varepsilon_1}\right),
   $$
   where in S04's explicit $P_0$ (with $p_1 \le \min(1/q_-, \max(1/q_+, 2\tau) + \tau) \le 1/5$ for $\tau \le 1/16$ and $q_- = 2\lfloor e^{r_0 L_-}\rfloor + 1 \ge 5$) we have $1 - p_1 \ge 1 - 1/q_- \ge 4/5$. Combining $\log m_- \le B$ ([`brox/63679bc2/research/independent/79a-uniform-transport.md:54`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L54)) with $\varepsilon_1 \le e^{-\lambda B}$ yields
   $$
   \lambda \le \frac{1}{D} + \frac{\log(1/(1 - p_1))}{B} \le \frac{1}{D} + \frac{\log(16/7)}{B},
   $$
   and using $D \ge \binom{u+s-2}{s-1} \ge \frac{u^{s-1}}{(s-1)!}$ directly forces $\lambda = O_s(u^{-(s-1)})$ whenever $B \ge 2 D \log(16/7)$, explaining S04's scaling $\lambda = c_1 / (C_1 V_0)$ ([`brox/63679bc2/research/independent/79a-uniform-transport.md:46`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L46), [`brox/63679bc2/research/independent/79b-transport-review.md:77-87`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79b-transport-review.md#L77-L87)).

3. **Corollary 2 (S04 post-$P_0$ fixed-degree prefix and forced $C_{\mathrm{mask}}$ floor, [`brox/63679bc2/research/independent/79a-uniform-transport.md:45,54,237-243`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L45)).**
   On $\mu_{\mathrm{out}}(L_+) \xrightarrow{F} \mu_{\mathrm{full}}(r_0 L_+) \xrightarrow{F} \dots \xrightarrow{F} \mu_{\mathrm{full}}(L_*)$, Regimes R1–R2 verify all hypotheses of Round 129 ($\rho_* = 0$, $p_+ \le 1/2$, in fact $p_+ \le 1/q_+ \le 1/5$). With formal loss $\varepsilon_+ \le e^{-(\kappa+6)B}$ and $\log m_+ \le C_{\mathrm{mask}} B$,
   $$
   C_{\mathrm{mask}} \ge (\kappa + 6) D - \frac{D \log(1/(1 - p_+))}{B} \ge (\kappa + 6) D - \frac{D \log 2}{B},
   $$
   forcing S04's scaling $C_{\mathrm{mask}} = \Omega_s(\kappa V_0)$.

4. **Corollary 3 (Round 128 sharpened on $F_1$ and strict dominance of $D$).**
   On $F_1$ alone, replacing [`rounds/128/Offsets.md:21`](../../rounds/128/Offsets.md)'s $\delta = 3\eta$ ($\eta < 1/3$) by $\delta \downarrow \frac{q_s}{q_s - 1}\eta$ (for box width $q_s = 2\lfloor e^{s r_0 L_-}\rfloor + 1 \ge 2$, $\eta < 1 - 1/q_s$) yields $\log m_- \ge \frac{\binom{u+s-1}{s}}{u} \log\!\left(\frac{q_s - 1}{q_s \varepsilon_1}\right) \ge \frac{\binom{u+s-1}{s}}{u} \log\!\left(\frac{1}{2\varepsilon_1}\right)$. Furthermore, for every $s \ge 2, u \ge 1$, the exact identity $s u \binom{u+s-2}{s-1} - s \binom{u+s-1}{s} = (s-1)(u-1)\binom{u+s-2}{s-1} \ge 0$ plus the positive $w < s$ terms proves $D(u, s) > \frac{1}{u}\binom{u+s-1}{s}$ strictly, with asymptotic gain factor $s$ as $u \to \infty$.

---

## 4. Explicit Counterexamples for Missing / Dropped Hypotheses

Every hypothesis outside Regimes R1–R3 is genuinely required, witnessed by exact integer/rational counterexamples verified in [`rounds/138/Projection.py`](../../rounds/138/Projection.py):

1. **Counterexample 1 — Dropping formal matching for evaluated matching (exposing the gap between Lemma U eq. (U7) and S04 §4's formal proof).**
   Fix $s = 2$, $u = 6$ ($D = 8$), and evaluation $\phi(X_k) = 1 \in \mathbb{Z}$ for all $1 \le k \le 6$. Take the constant-matrix initial list $A_m = \{I + a E_{12} + b E_{23} + c E_{13} : 0 \le a, b < m,\; 0 \le c < m^2\}$ of size $M = m^4$ (independent of $u$). On the standard S04 commutator word for any binary destination $U \in \mathrm{UT}_3(\mathbb{Z}[X_1,\dots,X_6])$ (entries in $\{0,1\}$ on all degree-$\le 2$ monomials), there are at most $2 + 2u = 14$ moves with $a_0 \ne 0$, and at every such move the evaluated prefix satisfies $|\phi(F_{12})| \le 2$ (and $\phi(F_{23}) = 0$ on $e_1$-moves). Under right multiplication on $A_m$, each evaluated offset $I + E_{23} + \alpha E_{13}$ ($0 \le \alpha \le 2$) misses fraction $\le (2m + \alpha)/m^2$, so the total evaluated missed-fraction sum is $\varepsilon_{\mathrm{eval}} \le 14(2m + 2)/m^2$. At $m = 20000$, $M = 160000000000000000$, $\varepsilon_{\mathrm{eval}} = \frac{140007}{100000000} < \frac{3}{16}$, and exact integer arithmetic verifies $M \cdot (8 \cdot 140007)^8 < (3 \cdot 100000000)^8$, refuting $\log M \ge D \log(3/(8\varepsilon_{\mathrm{eval}}))$. Thus packet-level / evaluated leakage in S04 Lemma U (U7) ([`brox/63679bc2/research/independent/79a-uniform-transport.md:106-113,186`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L106-L113)) does not imply any $u$-growing lower bound on $m_-$ without the formal-polynomial matching hypothesis.

2. **Counterexample 2 — Dropping affine-linear moves / step-degree $\deg \le w$ (S04 balanced & rectangular regimes, [`brox/63679bc2/research/independent/79a-uniform-transport.md:201-202,245-253`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L201-L202)).**
   For $s = 2$, move degree $h = 2$, and arbitrary $u \ge 2$, any degree-2 polynomial $P(X_1,\dots,X_u)$ satisfies $I + P(X) E_{13} = e_1(1) e_2(P) e_1(-1) e_2(-P)$. Its only two last-root ($i = 2$) scalar offset conjugates are the constant matrices $I + j(E_{23} + E_{13})$ and $I + j E_{23}$, independent of $P$ and $u$. Taking $A_m = \{I + b E_{23} + c E_{13} : 0 \le b, c < m\}$ ($M = m^2$, independent of $u$) yields exact missed-fraction sum $\eta = \frac{3m - 1}{m^2}$ for every destination. At $u = 6$ (where Round 128's exponent is $\binom{7}{2}/6 = 7/2$) and $m = 1000$, $M = 1000000$, $\eta = \frac{2999}{1000000}$, and exact integer arithmetic verifies $M^2 (2 \cdot 2999)^7 < 1000000^7$, refuting Round 128 ([`rounds/128/Offsets.md:19,49`](../../rounds/128/Offsets.md)). Simultaneously, at S04's very first balanced step ($a_1 = 2$, step $w = 1$, entry $X_1^2$), the $z$-substitution $z^1 (X_1/z)^2 = z^{-1} X_1^2$ has negative $z$-exponent $-1$, breaking the $z$-projection of Rounds 129–130 ([`rounds/129/Stages.md:27`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:24`](../../rounds/130/Reverse.md)).

3. **Counterexample 3 — Dropping fixed top part $U_0$ on a reverse start ([`rounds/130/Reverse.md:14,52`](../../rounds/130/Reverse.md)).**
   Work in $G_{\le 1} \subset \mathrm{UT}_3(\mathbb{Z}[X_1, X_2, X_3])$ ($s = 2, u = 3, D = 5$). Set
   $$
   g_1 = I + (X_1 + 1)E_{12} + (2X_1 + X_2 + 1)E_{23},\qquad
   g_2 = I + (X_2 + 1)E_{12} + (X_3 + 2)E_{23},\qquad
   c = [g_1, g_2].
   $$
   Then $c = I + ((X_1+1)(X_3+2) - (X_2+1)(2X_1+X_2+1))E_{13}$ is central, nontrivial, and has degree $2$, so $\Gamma = \langle g_1, g_2 \rangle \cong H_3(\mathbb{Z})$ lies entirely inside $G_{\le 1}$ with group law $(g_1^{n_1} g_2^{n_2})(g_1^{m_1} g_2^{m_2} c^{m_3}) = g_1^{n_1+m_1} g_2^{n_2+m_2} c^{m_3 - n_2 m_1}$. Take $A = \{g_1^{n_1} g_2^{n_2} : n_1, n_2 \in \{-1, 0, 1, 2\}\}$ ($|A| = 16$). Exact expansion gives
   $$
   Z(g_1^{n_1} g_2^{n_2}) = \left(n_1 + n_2,\; n_1 + 2 n_2,\; -\tfrac{n_1^2+3n_1}{2},\; -\tfrac{n_1^2+n_1}{2} - n_1 n_2 + n_2^2 - n_2,\; -\tfrac{n_2^2+n_2}{2}\right) \in \mathbb{Q}^5.
   $$
   Because $(g_1^{n_1} g_2^{n_2})_0 x (g_1^{n_1} g_2^{n_2})_0^{-1}$ is purely linear in $(n_1, n_2)$ for every $x \in V$, the quadratic matrix in $(n_1^2, n_1 n_2, n_2^2)$ of the last three coordinates is $x$-independent of rank $3$, and the linear matrix in $(n_1, n_2)$ of the first two coordinates has determinant $1$ (rank $2$). Hence for every $x \in V$ and every proper affine hyperplane $\langle \alpha, z \rangle = \beta$ ($\alpha \ne 0$), $\langle \alpha, g(n_1, n_2) \cdot x \rangle - \beta$ is a nonzero degree-$\le 2$ polynomial in $(n_1, n_2)$, which by two-variable degree-2 Schwartz–Zippel has at most $2 \cdot 4 = 8$ zeros on $\{-1,0,1,2\}^2$; thus $p(A) \le 8/16 = 1/2$ unconditionally on all of $V$. Taking $B_L = \{g_1^{m_1} g_2^{m_2} c^{m_3} : 0 \le m_1, m_2 < L,\; 0 \le m_3 < L^2\}$ ($M = L^4$, non-fixed $U_0$), left multiplication by $A$ has exact closed-form expected missed fraction $\varepsilon_L = \Theta(1/L)$, so $\log M / \log(1/\varepsilon_L) \to 4 < 5 = D$. At $L = 14000$, $M = 38416000000000000$, $\varepsilon_{14000} = \frac{13718824080497}{76832000000000000} < \frac{1}{8}$, and exact integer arithmetic confirms $M \cdot (8 \cdot 13718824080497)^5 < (3 \cdot 76832000000000000)^5$, proving that $p(A) \le 1/2$ alone cannot force $\log M \ge D \log(3/(8\varepsilon))$ on a reverse start without fixed $U_0$.

---

## 5. CP-S05 Upstream Delta (`brox/f43f023d`, `the CP-S05 revision`)

**Delta verdict: NO MATERIAL CHANGE.**
1. Direct comparison of [`brox/63679bc2/research/independent/79a-uniform-transport.md:145-271`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L145-L271) (CP-S04) with [`brox/f43f023d/research/independent/79a-uniform-transport.md:145-271`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md#L145-L271) (CP-S05) shows zero mathematical, parameter, or constant edits: the only 7 non-delimiter diffs in the entire 462-line file rewrite relative links to pinned GitHub URLs.
2. [`brox/f43f023d/checkpoints/CP-S05-IR77-79-reviewed-transfer.md:9,12,19-20,26-30`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/checkpoints/CP-S05-IR77-79-reviewed-transfer.md#L9) integrates `IR77`/`IR77-U` with CP-S04's fixes and `R77-A–C` unchanged, and [`brox/f43f023d/research/independent/81c-review-and-refinements.md:122`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81c-review-and-refinements.md#L122) confirms that `IR79b` invokes the exact same standalone `IR77-U` transport construction ("The proof of the common refinement, ring change, cleared reverse matrices and buffered congruences is unchanged") with variable tolerance $\sigma = U^{-2}$.
3. Accordingly, every regime classification (R1–R4), sharpened corollary (Corollaries 1–3), and counterexample (Counterexamples 1–3) of this audit holds verbatim under CP-S05; external December theorems, polylogarithmic field cost, BN-01, BN-11, and P0 remain open ([`brox/f43f023d/checkpoints/CP-S05-IR77-79-reviewed-transfer.md:26-30`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/checkpoints/CP-S05-IR77-79-reviewed-transfer.md#L26-L30), [`brox/f43f023d/research/independent/81c-review-and-refinements.md:142`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81c-review-and-refinements.md#L142)).

---
