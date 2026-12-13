# Why the initial leading matrix matters

[Guide](Studies.md) · [Finite examples](Inverse.py)

Allowing the leading matrix to vary admits quadratic spread in the Heisenberg example.

- **Verdict**: `counterexample` (removing the fixed leading-matrix restriction of [`rounds/130/Reverse.md:14,52`](../../rounds/130/Reverse.md) is **refuted** by explicit finite-list counterexamples both in the mod-$z^2$ projected group $G_{\mathrm{proj}} = G_0 \ltimes_{\operatorname{Ad}} V$ at $s=2, u=1$ ($Q=2 < 3=D$) and in the **exact formal matrix group** $U_3(\mathbb{Q}[X_1,\dots,X_u])$ with degree $\le w$ everywhere, at $s=2, u=1$ single-block ($Q=1 < 2=b$), $s=2, u=3$ full-$D$ ($Q=4 < 5=D$), and $s=2, u=4$ full-$D$ ($Q=4 < 6=D$); conversely, at $s=2, u=1$ in exact $U_3(\mathbb{Q}[X])$, nonvanishing constant commutators recover the full exponent $D=3$ via $\log M \ge 3\log(3/(8\varepsilon)) - \log 32$)
- **Scope**: Local algebraic/entropy audit of formal reverse-start list matchings in [`rounds/130/Reverse.md`](../../rounds/130/Reverse.md) ([`rounds/130/check.py`](../../rounds/130/check.py), [`rounds/129/Stages.md`](../../rounds/129/Stages.md), [`rounds/128/Offsets.md`](../../rounds/128/Offsets.md)). Uses no Diophantine target (`abc`/Vojta/P0) and claims no P0 proof or independent P0 review.

---

## 1. Pinned Statement and Exact Role of the Fixed Leading Matrix

In [`rounds/130/Reverse.md:9-18,24-28,48-54`](../../rounds/130/Reverse.md), every matrix $g$ in every list lies in $U_{s+1}(\mathbb{Q}[X_1,\dots,X_u])$ with step-$w$ total degree $\le w$, projecting mod $z^2$ to $\Phi_z(g) = g_0 + z g_1$ with $Z(g) = g_1 g_0^{-1} \in V$ ($\dim V = D = \sum_{w=1}^s (s+1-w)\binom{u+w-2}{w-1}$, [`rounds/129/Stages.md:17`](../../rounds/129/Stages.md)). Backwards propagation ([`rounds/130/Reverse.md:30-44`](../../rounds/130/Reverse.md)) shows $p(A) \le 5/8$ for every list $A$ after the first step, without any restriction on leading matrices.

For a **reverse start** $B \to A$ with expected left-matching loss $\mathbb{E}_{g\sim A}[\mathrm{miss}_B(L_g)] \le \varepsilon$ ([`rounds/130/Reverse.md:12,14`](../../rounds/130/Reverse.md)), Markov's inequality yields a good set $\mathcal{G} = \{g \in A : \mathrm{miss}_B(L_g) \le \delta\}$ with $\Pr_A[\mathcal{G}] > 5/8 \ge p(A)$ for every $\delta \in (8\varepsilon/3, 1)$ ([`rounds/130/Reverse.md:48`](../../rounds/130/Reverse.md)). To deduce
$$\log M \ge D \log\left(\frac{3}{8\varepsilon}\right) \qquad (M = |B|) \tag{1}$$
in [`rounds/130/Reverse.md:18,52-54`](../../rounds/130/Reverse.md), the proof assumes **the top homogeneous part $U_0$ of $B$ is fixed**: every $g \in \mathcal{G}$ has a nonempty match $g U = U'$, forcing $g_0 U_0 = U_0$ hence $g_0 = I$, so $L_g$ acts on $Z$-coordinates by **pure translation** $Z(U) \mapsto Z(U) + Z(g)$, and $D$ independent translations give $\log M \ge D \log(1/\delta)$ via the line entropy inequality ([`rounds/128/Offsets.md:37-45`](../../rounds/128/Offsets.md)).

**Question (Inverse):** If we **remove** the assumption that $U_0$ is fixed on $B$, does (1) (or even an exponent-$D$ bound $\log M \ge D\log(1/\varepsilon) - O(1)$) still hold for a reverse start $B \to A$ with $p(A) \le 1/2$ (stronger than $p(A) \le 5/8$)?

**Answer:** **No.** Removing fixed $U_0$ allows $g_0 \ne I$ to conjugate $Z(U)$ nonlinearly: along powers $h_1^K h_2^L z^M$ in a low-dimensional unipotent subgroup $H$, the cocycle $Z(h_1^K h_2^L z^M)$ becomes a **quadratic** (at $s=2$, and degree-$s$ in general) polynomial map of $(K, L, M)$, so a 3-dimensional Heisenberg group $H_3(\mathbb{Z})$ of Bass–Guivarc'h homogeneous dimension $Q(H_3) = 4$ spreads uniformly ($p(A) \le 1/2$) across up to **$D = 6$** linear dimensions of $V$, refuting (1) in exact formal matrices by two full exponents ($4 \log N$ vs. $6 \log N$).

---

## 2. Explicit Counterexamples Refuting Removal of the Fixed-$U_0$ Restriction

### 2.1 Mod-$z^2$ Projected Group $G_{\mathrm{proj}} = G_0 \ltimes_{\operatorname{Ad}} V$ ($s = 2, u = 1, D = 3$ vs. $Q = 2$)

In $G_{\mathrm{proj}} = G_0 \ltimes_{\operatorname{Ad}} V$ at $s = 2, u = 1$ ($D = 3$, basis $E_{12}, E_{23}, X E_{13}$), multiplication is $(g_0, Z(g))\cdot(U_0, Z(U)) = (g_0 U_0,\; Z(g) + g_0 Z(U) g_0^{-1})$ and the affine action is $g\cdot(x_1, x_2, x_3) = (a + x_1,\; b + x_2,\; c + x_3 + p x_2 - q x_1)$.

Set $h_1 = (I + X E_{12},\; E_{23})$ and $h_2 = (I,\; E_{12})$. In $G_{\mathrm{proj}}$, $h_1$ and $h_2$ **commute** ($h_1 h_2 = h_2 h_1 = (I + X E_{12}, E_{12} + E_{23})$), generating $\mathbb{Z}^2$ ($Q = 2$), with
$$(h_1^k h_2^\ell)\cdot(x_1, x_2, x_3) = \left(\ell + x_1,\;\; k + x_2,\;\; \binom{k}{2} + k x_2 + x_3\right).$$
- **Multiplier list $A$:** $A = \{h_1^k h_2^\ell : k \in \{0,1,2,3\},\, \ell \in \{0,1\}\}$ ($|A| = 8$). For any fixed $x \in V$ and proper plane $\alpha y_1 + \beta y_2 + \gamma y_3 = \lambda$: if $\alpha \ne 0$, at most $1$ of $2$ values of $\ell$ works per $k$ ($\le 4/8$); if $\alpha = 0$, a nonzero quadratic in $k$ has at most $2$ of $4$ roots ($\le 4/8$). Hence **$p(A) = 1/2$**.
- **Initial list $B_m$:** $B_m = \{h_1^K h_2^L : 0 \le K, L < m\}$ ($M = m^2$, non-fixed $U_0 = I + K X E_{12}$). Exact expected left-matching loss:
  $$\varepsilon_m = \frac{1}{8}\sum_{k=0}^3 \sum_{\ell=0}^1 \left(1 - \frac{(m-k)(m-\ell)}{m^2}\right) = \frac{8m - 3}{4 m^2}.$$
- **Refutation:** For every $m \ge 152$, $M = m^2 < (3/(8\varepsilon_m))^3$ (at $m = 200$: $\varepsilon_{200} = 1597/160000$, $M = 40000 < (3/(8\varepsilon_{200}))^3 \approx 53035.5$; asymptotic gap $2\log m$ vs. $3\log m$).

### 2.2 Exact Formal Matrix Group $U_3(\mathbb{Q}[X])$: Single-Block Counterexample ($s = 2, u = 1, b = 2$ vs. $Q = 1$)

For the block-size-$b$ formulation ([`rounds/129/Stages.md:23`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:9`](../../rounds/130/Reverse.md)), take $h_1 = I + X E_{12} + E_{23} \in U_3(\mathbb{Q}[X])$ and block $V' = \operatorname{span}\{E_{23}, X E_{13}\}$ ($b = 2$). Then $h_1^K = I + K X E_{12} + K E_{23} + \binom{K}{2} X E_{13}$ satisfies $\deg \le w$ for all $K \in \mathbb{Z}$, $A = \{h_1^k : 0 \le k \le 3\}$ has $p_{V'}(A) = 1/2$, and $B_m = \{h_1^K : 0 \le K < m\}$ ($M = m$) has exact formal-matrix loss $\varepsilon_m = 3/(2m)$, refuting $M \ge (3/(8\varepsilon_m))^2 = m^2/16$ for every $m \ge 17$ (at $m = 20$: $\varepsilon_{20} = 3/40$, $M = 20 < 25$).

### 2.3 Exact Formal Matrix Group $U_3(\mathbb{Q}[X_1, X_2, X_3])$: Full-$D$ Counterexample ($s = 2, u = 3, D = 5$ vs. $Q = 4$)

At $s = 2, u = 3$, $V$ has basis $E_{12}, E_{23}, X_1 E_{13}, X_2 E_{13}, X_3 E_{13}$ and dimension **$D = 5$**. Define two formal matrices in $U_3(\mathbb{Q}[X_1, X_2, X_3])$:
$$h_1 = \begin{pmatrix} 1 & X_1 & 0 \\ 0 & 1 & 1 + X_3 \\ 0 & 0 & 1 \end{pmatrix}, \qquad h_2 = \begin{pmatrix} 1 & 1 & 0 \\ 0 & 1 & X_2 \\ 0 & 0 & 1 \end{pmatrix}.$$
Their exact commutator is central in $U_3(\mathbb{Q}[X_1, X_2, X_3])$:
$$z := [h_1, h_2] = h_1 h_2 h_1^{-1} h_2^{-1} = \begin{pmatrix} 1 & 0 & X_1 X_2 - X_3 - 1 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}.$$
Thus $H = \langle h_1, h_2 \rangle = \{U(K, L, M) := h_1^K h_2^L z^M : K, L, M \in \mathbb{Z}\} \cong H_3(\mathbb{Z})$ with exact left multiplication $U(k,\ell,0)\cdot U(K,L,M) = U(K+k, L+\ell, M - K\ell)$, and **every** element $U(K, L, M)$ satisfies $\deg_{\mathrm{tot}} \le w$ on every step $w \in \{1, 2\}$.

The exact affine action of $g = U(k, \ell, 0)$ on any $x = (x_1, x_2, y_1, y_2, y_3) \in V \cong \mathbb{Q}^5$ is
$$U(k, \ell, 0)\cdot x = \left(\ell + x_1,\;\; k + x_2,\;\; \binom{k}{2} + k x_2 + y_1,\;\; -\binom{\ell+1}{2} - \ell x_1 + y_2,\;\; -k\ell - k x_1 + y_3\right).$$
- **Proof that $p(A) \le 1/2$ for $A = \{U(k, \ell, 0) : k, \ell \in \{-1, 0, 1, 2\}\}$ ($|A| = 16$):** Any proper affine hyperplane $\sum_{i=1}^2 c_i v_i + \sum_{j=1}^3 d_j w_j = \lambda$ with $(c_1,c_2,d_1,d_2,d_3) \ne 0$ restricts to a bivariate polynomial $P(k, \ell) = 0$ of total degree $\le 2$ whose coefficients of $(k^2, \ell^2, k\ell, k, \ell)$ are $(d_1/2,\, -d_2/2,\, -d_3,\, c_2 + d_1(x_2 - 1/2) - d_3 x_1,\, c_1 - d_2(x_1 + 1/2))$. This triangular system is invertible, so $P(k, \ell)$ is nonconstant. By the bivariate Schwartz–Zippel lemma on the $4 \times 4$ grid $\{-1,0,1,2\}^2$, $P(k,\ell) = 0$ has at most $2 \cdot 4 = 8$ roots out of $16$, so **$p(A) \le 8/16 = 1/2$** for **every** $x \in V$ and **every** proper affine hyperplane $S \subsetneq V$. $\square$
- **Heisenberg Følner box $B_{N, N^2}$:** Set $B_{N, N^2} = \{U(K, L, M) : 0 \le K, L < N,\, 0 \le M < N^2\}$, of cardinality **$M_{\mathrm{list}} = N^4$**. Under $U \mapsto U(k,\ell,0)\, U$, the coordinate shift is $(K, L, M) \mapsto (K+k, L+\ell, M - K\ell)$, yielding exact expected formal-matrix missed fraction $\varepsilon_N \le 5/(2N)$ (for $N \ge 4$, $\mathbb{E}[|k|] = \mathbb{E}[|\ell|] = 1$ and $\mathbb{E}[K|\ell|/N^2] \le 1/(2N)$).
- **Refutation:** $M_{\mathrm{list}} = N^4 < (3/(8\varepsilon_N))^5 \sim (3N/20)^5$ for all $N \ge 15000$ (exact verification in `Inverse.py` at $N = 15000$: $\varepsilon_{15000} = 1874850009583/11250000000000000$, $15000^4 < (3/(8\varepsilon_{15000}))^5$, and at $N = 100000$; asymptotic exponent **$4 < 5 = D$**).

### 2.4 Exact Formal Matrix Group $U_3(\mathbb{Q}[X_1, X_2, X_3, X_4])$: Full-$D$ Counterexample ($s = 2, u = 4, D = 6$ vs. $Q = 4$)

At $s = 2, u = 4$, **$D = 6$**. Define:
$$h_1 = \begin{pmatrix} 1 & X_1 & 0 \\ 0 & 1 & 1 + X_3 \\ 0 & 0 & 1 \end{pmatrix}, \qquad h_2 = \begin{pmatrix} 1 & 1 + X_4 & 0 \\ 0 & 1 & X_2 \\ 0 & 0 & 1 \end{pmatrix}, \qquad z = [h_1, h_2] = I + (X_1 X_2 - X_3 X_4 - X_3 - X_4 - 1) E_{13}.$$
Still $H = \langle h_1, h_2 \rangle \cong H_3(\mathbb{Z})$ ($Q(H) = 4$), every $U(K, L, M) = h_1^K h_2^L z^M$ has $\deg \le w$, and left multiplication is $U(k,\ell,m)\cdot U(K,L,M) = U(K+k, L+\ell, M + m - K\ell)$. The affine action on $V \cong \mathbb{Q}^6$ is
$$U(k,\ell,m)\cdot x = \left(\ell + x_1,\;\; k + x_2,\;\; \binom{k}{2} + k x_2 + y_1,\;\; -\binom{\ell+1}{2} - \ell x_1 + y_2,\;\; -k\ell - m - k x_1 + y_3,\;\; -m + \ell x_2 + y_4\right).$$
- **Proof that $p(A) \le 1/2$ for $A = \{U(k, \ell, m) : k, \ell \in \{-1,0,1,2\},\, m \in \{0,1\}\}$ ($|A| = 32$):** In any proper affine hyperplane $\sum_{i=1}^2 c_i v_i + \sum_{j=1}^4 d_j w_j = \lambda$:
  - If $d_3 + d_4 \ne 0$, the coefficient of $m$ is $-(d_3 + d_4) \ne 0$, fixing at most $1$ of $2$ values of $m$ per $(k,\ell)$ ($\le 16/32 = 1/2$).
  - If $d_3 + d_4 = 0$ ($d_4 = -d_3$), $m$ drops out and the remaining degree-$\le 2$ polynomial $P(k,\ell)$ has coefficients $(d_1/2,\, -d_2/2,\, -d_3,\, c_2 + d_1(x_2 - 1/2) - d_3 x_1,\, c_1 - d_2(x_1 + 1/2) - d_3 x_2)$ for $(k^2, \ell^2, k\ell, k, \ell)$, which cannot all vanish without $c_1=c_2=d_1=d_2=d_3=d_4=0$. By Schwartz–Zippel on $\{-1,0,1,2\}^2$, at most $8$ of $16$ pairs $(k,\ell)$ work, giving $\le 16/32 = 1/2$. $\square$
- **Refutation already at $N = 400$:** For $B_{N, N^2}$ ($|B_{N, N^2}| = N^4$), exact verification in `Inverse.py` gives $\varepsilon_{400} = 2552342363/409600000000$ and $400^4 < (3/(8\varepsilon_{400}))^6$ (and at $N = 1000$, $\varepsilon_{1000} = 39952055963/16000000000000$, beating $1000^4$ by over two orders of magnitude; asymptotic gap **$4 \log N$ vs. $6 \log N$**).

---

## 3. Entropy on Noncommuting Unipotent Orbits: Positive Contrast at $s = 2, u = 1$ and Commutator Shear

Why did $s = 2, u = 1$ ($D = 3$) resist a full-$D$ counterexample in exact $U_3(\mathbb{Q}[X])$ while breaking in $G_{\mathrm{proj}}$ (mod $z^2$) and at $u \ge 3$?

**Theorem (Exact Commutator Entropy Lower Bound at $s = 2, u = 1$ without Fixed $U_0$).** Let $A, B \subset U_3(\mathbb{Q}[X])$ be finite uniform lists (degree $\le w$, **no** fixed-$U_0$ restriction) with $p(A) \le 5/8$ and $\mathbb{E}_{g \sim A}[\mathrm{miss}_B(L_g)] \le \varepsilon$. Then
$$\log |B| \ge 3 \log\left(\frac{3}{8\varepsilon}\right) - \log 32.$$
*Proof:* Fix $\delta \in (8\varepsilon/3, 1)$, so $\mathcal{G} = \{g \in A : \mathrm{miss}_B(L_g) \le \delta\}$ has $\Pr_A[\mathcal{G}] > 5/8 \ge p(A)$. Hence the constant step-1 projection $\pi_1(\mathcal{G}) = \{(a(g), b(g)) : g \in \mathcal{G}\} \subset \mathbb{Q}^2$ is not contained in any affine line. Pick $g_*, g_1, g_2 \in \mathcal{G}$ such that $h_i := g_*^{-1} g_i$ ($i = 1, 2$) have linearly independent $(a(h_1), b(h_1)), (a(h_2), b(h_2)) \in \mathbb{Q}^2$. By partial-permutation subadditivity, $\mathrm{miss}_B(L_{h_i}) \le 2\delta$. Their commutator $c := [h_1, h_2] = I + (u_1 v_2 - u_2 v_1) E_{13}$ has constant term $a(h_1) b(h_2) - a(h_2) b(h_1) \ne 0$ (hence $c \ne I$ in exact $U_3(\mathbb{Q}[X])$, even though this weight-2 term vanishes mod $z^2$), fixes $(U_{12}, U_{23})$, translates $U_{13}$ freely, and satisfies $\mathrm{miss}_B(L_c) \le 2\mathrm{miss}_B(L_{h_1}) + 2\mathrm{miss}_B(L_{h_2}) \le 8\delta$. Applying the line entropy telescoping bound ([`rounds/128/Offsets.md:37-45`](../../rounds/128/Offsets.md)) along the two independent step-1 translations $h_1, h_2$ and along the central translation $c$ conditional on $(U_{12}, U_{23})$ gives
$$\log |B| \ge H(U_{12}, U_{23}) + H(U_{13} \mid U_{12}, U_{23}) \ge 2\log\left(\frac{1}{2\delta}\right) + \log\left(\frac{1}{8\delta}\right) = 3\log\left(\frac{1}{\delta}\right) - \log 32.$$
Letting $\delta \downarrow 8\varepsilon/3$ proves the claim. $\square$

**Commutator Shear and Homogeneous Dimension $Q(H_3) = 4$:** On a Heisenberg box $B_{N, T} = \{h_1^K h_2^L z^M : 0 \le K, L < N,\, 0 \le M < T\}$, left multiplication by $h_2$ shears the central coordinate by $M \mapsto M - K$. Trying to keep cubic volume $T = N$ ($|B| = N^3$) gives exact match count $(N-1)\sum_{K=0}^{N-1}(N-K) = (N-1)N(N+1)/2$, hence exact missed fraction
$$\mathrm{miss}_{B_{N, N}}(L_{h_2}) = \frac{N^2 + 1}{2 N^2} > \frac{1}{2} \qquad \forall\, N \ge 2,$$
which never tends to $0$. Achieving loss $\le \varepsilon$ forces $T \gg N/\varepsilon \sim 1/\varepsilon^2$, yielding Bass–Guivarc'h homogeneous dimension $Q(H_3) = r_1 + 2 r_2 = 2 + 2(1) = 4$. Thus:
- At $s = 2, u = 1$: $Q(H_3) = 4 > 3 = D$, and the constant commutator preserves the full exponent $D = 3$ in exact $U_3(\mathbb{Q}[X])$.
- At $s = 2, u \ge 3$: the quadratic polynomial image of $H_3(\mathbb{Z})$ under $Z$ spans up to $D = 6$ dimensions of $V$, while $Q(H_3) = 4$ stays fixed — strictly below $D = 5$ ($u = 3$) and $D = 6$ ($u = 4$). More generally, the exact evaluation-at-zero commutator argument in $U_{s+1}(\mathbb{Q}[X_1,\dots,X_u])$ only controls $\dim U_{s+1}(\mathbb{Q}) = \binom{s+1}{2}$ (independent of $u$), not $D = \Theta_s(u^{s-1})$.

---
