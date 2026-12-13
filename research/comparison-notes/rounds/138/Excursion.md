# Offsets in higher degrees

[Guide](Studies.md) · [Finite examples](Excursion.py)

Higher degrees preserve the affine bounds. A nonzero offset can retain a shear and prevent pure translation.

- **Verdict**: `counterexample` (the affine action, reverse concentration inequality, terminal spread, and word prefix formula extend verbatim to arbitrary polynomial degree via weighted Euler differentiation, but offset shifts **do not** remain pure translations for any $s \ge 2$, and the forward concentration inequality $p_b(A)(1-p_b(B)) \le \eta$ is **explicitly refuted** by finite-list counterexamples under both standard and all-move scalar-offset rules; scalar and scaled offsets separate cleanly by the exact matching-degree law $d = a_i - 1$ in $\Phi_z^{\mathbf{a}} \bmod z^2$)
- **Scope**: Local algebraic audit of formal list matchings over $\mathbb{Q}[X_1,\dots,X_u]$ extending [`rounds/128/Offsets.md`](../../rounds/128/Offsets.md), [`rounds/129/Stages.md`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md`](../../rounds/130/Reverse.md), and [`rounds/131/Evaluation.md`](../../rounds/131/Evaluation.md) toward the higher-degree polynomial profiles of IR54 §5 and IR77-U §4. Uses no Diophantine target (`abc`/Vojta/P0) and claims no P0 proof or independent P0 review.

---

## 1. Pinned Context and Problem Statement

In [`rounds/128/Offsets.md:9-19,25-33`](../../rounds/128/Offsets.md), [`rounds/129/Stages.md:7-21,27-39`](../../rounds/129/Stages.md), and [`rounds/130/Reverse.md:9-18,24-44`](../../rounds/130/Reverse.md), the lower bound $\log M \gg_s u^{s-1}\log(1/\varepsilon)$ on the first exterior mask list of IR77 ([`brox/63679bc2/research/independent/79-growing-degree.md:38-47,81,246`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79-growing-degree.md#L38-L47); [`brox/63679bc2/research/independent/79a-uniform-transport.md:198-216`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L198-L216)) works inside the upper unitriangular group $G = U_{s+1}(R)$ over $R = \mathbb{Q}[X_1,\dots,X_u]$ ($s \ge 2, u \ge 1$) under two structural restrictions:

1. **Step-degree ceiling**: every matrix $g$ in every list satisfies $\deg_{\mathrm{tot}}(g_{pq}) \le q - p$ on step $w = q - p$ ([`rounds/129/Stages.md:7`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:9`](../../rounds/130/Reverse.md), [`rounds/131/Evaluation.md:25`](../../rounds/131/Evaluation.md)).
2. **Scalar offset rule**: every move $I + a E_{i,i+1}$ with nonzero constant term is matched on the starting list by right multiplication $g \mapsto g F(I + j E_{i,i+1})F^{-1}$ with a nonzero rational **scalar** $j \in \mathbb{Q}^\times$ ([`rounds/128/Offsets.md:11-15`](../../rounds/128/Offsets.md), [`rounds/129/Stages.md:9-13`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:11`](../../rounds/130/Reverse.md), [`brox/6f2e1535/research/independent/56-polynomial-masks.md:130-140`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/6f2e1535782ffedb626be25ac1f018493b3d4adf/research/independent/56-polynomial-masks.md#L130-L140)).

Both [`rounds/129/Stages.md:65`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:58`](../../rounds/130/Reverse.md), and [`rounds/131/Evaluation.md:27`](../../rounds/131/Evaluation.md) explicitly leave **polynomial excursions of higher degree** ($\deg_{\mathrm{tot}}(g_{pq}) > q - p$ or higher-degree moves $\deg(a) \ge 2$) and **nonscalar (scaled) offsets** ($c \in R \setminus \mathbb{Q}$, such as the monomial offsets $j X_b$ in [`brox/63679bc2/research/independent/79a-uniform-transport.md:204,210`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L204)) outside the scope of the $z=0$ truncated affine proof. Meanwhile, [`brox/ffcbb5ce/BOTTLENECKS.md:23,25-50,213-236`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/ffcbb5ce06dc9b6d677cad3ab1ce781c38e8ea96/BOTTLENECKS.md#L23), [`brox/270534f7/research/independent/78-linear-degree.md:3,41,148`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/270534f7fbd422b7e55f006fb1e8a28285e9fc56/research/independent/78-linear-degree.md#L3), and [`brox/f43f023d/MASTER_PLAN.md:7-24,97`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/MASTER_PLAN.md#L7-L24) keep BN-01 (`F0.5c`), BN-11 (`F0.5d`/`F0.6`), and the P0 exit gate open.

**Question (Excursion):** Replace the $z=0$ truncation $\Phi_z(g) \bmod z^2$ (which develops poles at $z=0$ under excursions) by **weighted Euler differentiation** at $z=1$ (and test arbitrary weighted $z=0$ truncations and order-$K$ jets). Determine exactly:
- which parts of the `Rounds 129–130` affine action extend to arbitrary polynomial degree,
- whether prefix-conjugated offset shifts $g \mapsto g F(I + c E_{i,i+1})F^{-1}$ remain pure translations or produce an explicit algebraic obstruction, and
- how **scalar** offsets ($c = j \in \mathbb{Q}^\times$) separate from **scaled** offsets ($c \in R \setminus \mathbb{Q}$).

---

## 2. Exact Extension of the Affine Action via Weighted Euler Differentiation

### 2.1 Definition of the Weighted Euler Matrix Derivation

Fix $s \ge 2$, $u \ge 1$, root weights $\mathbf{a} = (a_1,\dots,a_s) \in \mathbb{Q}^s$, and variable weights $\mathbf{w} = (w_1,\dots,w_u) \in \mathbb{Q}^u$. Set cumulative heights $h_1 = 0$, $h_j = \sum_{r=1}^{j-1} a_r$ ($1 \le j \le s+1$), $H_{\mathbf{a}} = \operatorname{diag}(h_1,\dots,h_{s+1})$, and the weighted Euler derivation on $R = \mathbb{Q}[X_1,\dots,X_u]$:
$$E_{\mathbf{w}} := \sum_{k=1}^u w_k X_k \frac{\partial}{\partial X_k}, \qquad E_{\mathbf{w}}(X^\alpha) = (\mathbf{w}\cdot\alpha)\, X^\alpha.$$
Define $\mathcal{D}_{\mathbf{a},\mathbf{w}} : M_{s+1}(R) \to M_{s+1}(R)$ by
$$\mathcal{D}_{\mathbf{a},\mathbf{w}}(A) := [A, H_{\mathbf{a}}] - E_{\mathbf{w}}(A), \qquad\text{i.e.,}\qquad \mathcal{D}_{\mathbf{a},\mathbf{w}}(A)_{pq} = \big((h_q - h_p) - E_{\mathbf{w}}\big) A_{pq}.$$
In **standard weights** ($a_r = 1$ for all $r$, $w_k = 1$ for all $k$), $h_q - h_p = q - p = w$ is the superdiagonal step and $\mathcal{D}(X^\alpha E_{pq}) = ((q - p) - |\alpha|)\, X^\alpha E_{pq}$.

For integer weights $(\mathbf{a}, \mathbf{w})$, define the weighted homogenization homomorphism $\Phi_z^{\mathbf{a},\mathbf{w}} : G \to U_{s+1}(R[z, z^{-1}])$ by
$$\Phi_z^{\mathbf{a},\mathbf{w}}(g)_{pq} := z^{h_q - h_p}\, g_{pq}(X_1 z^{-w_1}, \dots, X_u z^{-w_u}) = \big(z^{-H_{\mathbf{a}}}\, \sigma_z(g)\, z^{H_{\mathbf{a}}}\big)_{pq}.$$
For **arbitrary** $g \in G = U_{s+1}(R)$ (even when $\Phi_z^{\mathbf{a},\mathbf{w}}(g)$ has negative powers of $z$, i.e., a pole at $z=0$ from a higher-degree excursion):
$$\mathcal{D}_{\mathbf{a},\mathbf{w}}(g) = \left.\frac{d}{dz}\Phi_z^{\mathbf{a},\mathbf{w}}(g)\right|_{z=1}.$$

### 2.2 Theorem 1 (Exact Arbitrary-Degree Extension — Positive Part)

Let $\mathfrak{n} = \mathfrak{n}_{s+1}(R)$ be the Lie algebra of strictly upper triangular $(s+1)\times(s+1)$ matrices over $R$. For **all** $g, h \in G = U_{s+1}(R)$ (no degree bound) and all $x \in \mathfrak{n}$:

1. **Derivation:** $\mathcal{D}_{\mathbf{a},\mathbf{w}}(AB) = \mathcal{D}_{\mathbf{a},\mathbf{w}}(A)B + A\,\mathcal{D}_{\mathbf{a},\mathbf{w}}(B)$ (sum of the inner derivation $[\cdot, H_{\mathbf{a}}]$ and entrywise ring derivation $-E_{\mathbf{w}}$), $\mathcal{D}_{\mathbf{a},\mathbf{w}}(I) = 0$, and $\mathcal{D}_{\mathbf{a},\mathbf{w}}(g) \in \mathfrak{n}$.
2. **Exact 1-cocycles:** Setting $Z(g) := \mathcal{D}_{\mathbf{a},\mathbf{w}}(g)\, g^{-1} \in \mathfrak{n}$ and $Y(g) := g^{-1}\mathcal{D}_{\mathbf{a},\mathbf{w}}(g) = g^{-1} Z(g) g \in \mathfrak{n}$ gives
   $$Z(gh) = Z(g) + g\, Z(h)\, g^{-1}, \qquad Y(gh) = h^{-1} Y(g) h + Y(h), \qquad Z(g^{-1}) = -Y(g), \qquad Y(g^{-1}) = -Z(g).$$
3. **Exact affine (gauge) action:** Defining $g \cdot x := Z(g) + g x g^{-1}$ gives an exact left action of $G$ on $\mathfrak{n}$,
   $$(gh)\cdot x = g\cdot(h\cdot x), \qquad I\cdot x = x,$$
   identical to the gauge action $g\circ(\mathcal{D}_{\mathbf{a},\mathbf{w}} - L_x)\circ g^{-1} = \mathcal{D}_{\mathbf{a},\mathbf{w}} - L_{g\cdot x}$ on matrix connections.
4. **Compatibility with `Rounds 129–130`:** Whenever $\deg_{\mathbf{w}}(g_{pq}) \le h_q - h_p$ (in standard weights, $\deg_{\mathrm{tot}}(g_{pq}) \le q - p$), $\Phi_z^{\mathbf{a},\mathbf{w}}(g) = g_0 + z g_1 + O(z^2)$ has no negative $z$-powers, and the weight-$1$ homogeneous projection of $Z(g)$ (resp. $Y(g)$) equals $Z_0(g) = g_1 g_0^{-1}$ (resp. $Y_0(g) = g_0^{-1} g_1$) of [`rounds/129/Stages.md:27-33`](../../rounds/129/Stages.md) and [`rounds/130/Reverse.md:24-28`](../../rounds/130/Reverse.md).
5. **Exact word prefix formula for arbitrary-degree moves:** For any word $U = \prod_{t=1}^m (I + a_t E_{i_t, i_t+1})$ ($a_t \in R$ of arbitrary degree) with prefixes $F_t = \prod_{r=1}^{t-1}(I + a_r E_{i_r, i_r+1})$ and $N_t := F_t E_{i_t,i_t+1} F_t^{-1}$,
   $$Z(U) = \sum_{t=1}^m \big((a_{i_t} - E_{\mathbf{w}})(a_t)\big)\, N_t.$$
   *Proof:* Induction on $m$ using item 2 and $Z(I + a_t E_{i_t,i_t+1}) = \mathcal{D}_{\mathbf{a},\mathbf{w}}(a_t E_{i_t,i_t+1})(I - a_t E_{i_t,i_t+1}) = ((a_{i_t} - E_{\mathbf{w}})(a_t)) E_{i_t,i_t+1}$ since $E_{i_t,i_t+1}^2 = 0$. $\square$

### 2.3 Theorem 2 (Exact Extension of Reverse Concentration & Terminal Spread)

Because $\mathfrak{n}$ is infinite-dimensional, replace codimension-$1$ subspaces of $V$ ([`rounds/130/Reverse.md:28`](../../rounds/130/Reverse.md)) by affine subspaces of dimension $< b$:
$$p_b(A) := \sup_{\substack{x \in \mathfrak{n},\; S \subset \mathfrak{n}\text{ affine}\\ \dim_{\mathbb{Q}} S < b}} \Pr_{g \sim A}[g \cdot x \in S].$$

1. **Reverse inequality (arbitrary degrees):** If $B \to A$ is a reverse step where left multiplication $U \mapsto g U$ matches $B$ to itself with expected missed fraction $\le \rho$ over independent $g \sim A$ ([`rounds/130/Reverse.md:12,30-34`](../../rounds/130/Reverse.md)), then for every $b \ge 1$,
   $$p_b(B) \le p_b(A) + \rho.$$
   *Proof:* Fix $x \in \mathfrak{n}$ and affine $S \subset \mathfrak{n}$ with $\dim S < b$. Averaging the partial-matching bound over $g \sim A$ and using $(gU)\cdot x = g\cdot(U\cdot x)$ gives $\Pr_U[U\cdot x \in S] \le \mathbb{E}_U[\Pr_g[g\cdot(U\cdot x)\in S]] + \rho \le p_b(A) + \rho$. $\square$
2. **Terminal spread at arbitrary-degree basepoints:** Under standard weights and the terminal hypothesis of [`rounds/129/Stages.md:15-17`](../../rounds/129/Stages.md) (entries have $\deg_{\mathrm{tot}}(g_{pq}) \le q - p$, with the $D = \sum_{w=1}^s (s+1-w)\binom{u+w-2}{w-1}$ coefficients $g_1$ in degree $w-1$ on step $w$ independent uniform on boxes of size $\ge 2$ conditional on $g_0$ and lower degrees), $p_D(A_{\mathrm{term}}) \le 1/2$ holds for **every** $x \in \mathfrak{n}$ of arbitrary polynomial degree.
   *Proof:* Let $\pi_V : \mathfrak{n} \to V$ project onto the degree-$(w-1)$ component on each step $w$. If $\dim S < D$, then $\pi_V(S) \subsetneq V$ lies in a hyperplane $\sum_{w=1}^s \ell_w(y_w) = \gamma$ with largest nonzero step $w_*$. In $(g\cdot x)_{pq} = \sum_{k=p}^q \mathcal{D}(g)_{pk}(g^{-1})_{kq} + \sum_{p \le a < b \le q} g_{pa} x_{ab} (g^{-1})_{bq}$ on step $w = q - p$, the **only** term involving a step-$w$ entry of $g_1$ is $\mathcal{D}(g_{1,pq})(g^{-1})_{qq} = g_{1,pq}$ (all other products involve strictly smaller steps $< w$). Conditioning on $g_0$, lower-degree terms, and all step-$< w_*$ coordinates of $g_1$ reduces $\pi_V(g\cdot x) \in \pi_V(S)$ to a nontrivial linear equation $\ell_{w_*}(g_{1,\text{step } w_*}) = \text{const}$, which holds with probability $\le 1/2$. $\square$

---

## 3. Exact Offset-Shift Analysis and First Algebraic Obstructions

Fix a prefix $F \in G$, simple root $E = E_{i,i+1}$, nilpotent conjugate $N := F E F^{-1} \in \mathfrak{n}$, and nonzero polynomial offset scale $c \in R \setminus \{0\}$. Set
$$T := F(I + c E)F^{-1} = I + c N.$$

### 3.1 Lemma 3 (Nilpotent Order-2 Identity and Straight-Line Orbits)

For every $A \in \mathfrak{n}$ we have $N^2 = 0$ and $N A N = 0$. Consequently, $T^k = I + k c N$ for all $k \in \mathbb{Z}$, and:
$$Z(T) = Y(T) = \mathcal{D}_{\mathbf{a},\mathbf{w}}(c N) = \big((a_i - E_{\mathbf{w}})(c)\big)\, N + c\, [Z(F), N].$$
Moreover, every 1-parameter offset orbit $\{g T^k : k \in \mathbb{Z}\}$ is an exact **straight line** in both $Y$-coordinates and affine-action coordinates:
$$Y(g T^k) = Y(g) + k\Big(\mathcal{D}_{\mathbf{a},\mathbf{w}}(c N) + c\,[Y(g), N]\Big) = Y(g) + k\Big(\big((a_i - E_{\mathbf{w}})(c)\big) N + c\,[Y(g) + Z(F),\, N]\Big),$$
$$(g T^k)\cdot x = g\cdot x + k\, g\Big(\big((a_i - E_{\mathbf{w}})(c)\big) N + c\,[Z(F) - x,\, N]\Big) g^{-1}.$$

*Proof:* Since $F \in G$ preserves $\mathfrak{n}$ under conjugation, $B := F^{-1} A F \in \mathfrak{n}$ has $B_{i+1, i} = 0$, hence $(EBE)_{pq} = \delta_{p,i} B_{i+1,i} \delta_{q,i+1} = 0$ and $NAN = F(EBE)F^{-1} = 0$. Next, $\mathcal{D}_{\mathbf{a},\mathbf{w}}(N) = \mathcal{D}(F) E F^{-1} + F(a_i E)F^{-1} - F E F^{-1}\mathcal{D}(F)F^{-1} = a_i N + [Z(F), N]$, so $\mathcal{D}(cN) = (-E_{\mathbf{w}}(c))N + c\,\mathcal{D}(N) = ((a_i - E_{\mathbf{w}})(c))N + c[Z(F), N]$. Right-multiplying by $T^{-1} = I - cN$ kills $N^2$ and $[Z(F),N]N = Z(F)N^2 - NZ(F)N = 0$, giving $Z(T) = \mathcal{D}(cN)$; conjugating by $T^{-1}$ gives $Y(T) = Z(T)$ because $[[Z(F),N],N] = 0$. Finally, $T^{-k} Y(g) T^k = (I - kcN)Y(g)(I + kcN) = Y(g) + kc[Y(g), N]$ and $T^k x T^{-k} = x - kc[x, N]$ because $N Y(g) N = N x N = 0$. $\square$

### 3.2 Obstruction I: Non-Translation Unipotent Shear (All $s \ge 2$, Both Scalar and Scaled)

**Theorem 4 (No Pure-Translation Offset Shifts for $s \ge 2$).** For every $s \ge 2$, every $F \in G$, every simple root $i \in \{1,\dots,s\}$, and every nonzero $c \in R$ (**whether scalar or scaled**), neither $y \mapsto T^{-1} y T + Y(T)$ nor $x \mapsto T\cdot x$ is a pure translation on $\mathfrak{n}_{s+1}(R)$. Both carry a strictly nonzero nilpotent-order-2 linear shear $\pm c\,\operatorname{ad}(N)$.

*Proof:* The linear part is the identity iff $[A, N] = 0$ for all $A \in \mathfrak{n}$, iff $E_{i,i+1} \in Z(\mathfrak{n}_{s+1}(R))$. For $s \ge 2$, the center of $\mathfrak{n}_{s+1}(R)$ is $R\cdot E_{1,s+1}$ (step $s \ge 2$), whereas $E_{i,i+1}$ has step $1$: choosing $A = F E_{i+1,i+2} F^{-1}$ (if $i < s$) or $A = F E_{i-1,i} F^{-1}$ (if $i = s$) gives $[A, N] = \mp F E_{\text{step } 2} F^{-1} \ne 0$. $\square$

**Explicit $s=2$ witnesses (checked in `Excursion.py`):**
- **Non-translation in $Y$ (scalar $c=1$):** For $g = I + E_{23}$ and $T = I + E_{12}$, $Y(gT) - Y(g) = E_{12} - E_{13} \ne E_{12} = Z(T)$ (shear $-E_{13}$).
- **Non-commutativity of scalar offsets in $Y$:** For $T_1 = I + j_1 E_{12}$ and $T_2 = I + j_2 E_{23}$,
  $$Y(T_1 T_2) - Y(T_2 T_1) = 2 j_1 j_2 E_{13} \ne 0,$$
  contrasting with the mod-$z^2$ commutativity of [`rounds/129/Stages.md:39`](../../rounds/129/Stages.md) and [`rounds/129/check.py:34-35`](../../rounds/129/check.py).

### 3.3 Obstruction II: Prefix-Commutator / Weight-Mismatch Drift ($w - d$ Law) and Subspace Traps

Compare the move-$t$ summand of the word cocycle $Z(U) = \sum_t ((1 - E_X)(a_t)) N_t$ with the offset cocycle $Z(T_t) = \mathcal{D}(c_t N_t)$ in standard weights ($a_r = 1, w_k = 1$). On a degree-$d$ monomial of $(N_t)_{pq}$ at step $w = q - p$:
- The word summand weights $(N_t)_{pq}^{(d)}$ by $(1 - \deg a_t)$, independent of $w$ and $d$.
- The scalar offset cocycle $Z(T_t) = j\,\mathcal{D}(N_t)$ weights $(N_t)_{pq}^{(d)}$ by **$w - d$**.

These match **if and only if $d = w - 1$** (the exact Rounds 129–130 top-degree boundary). On the 1-parameter family $F_2 = I + \alpha X^d E_{23}$, $E_2 = E_{12}$, scalar $c = j$ ($w = 2$):
$$N_2 = E_{12} - \alpha X^d E_{13}, \qquad Z(T_2) = j\big(E_{12} + (d - 2)\alpha X^d E_{13}\big).$$
- $d = 0$: **factor-of-2 drift** ($E_{12} - 2\alpha E_{13}$ vs $E_{12} - \alpha E_{13}$).
- $d = 1$: **exact match** ($E_{12} - \alpha X E_{13} = N_2$).
- $d = 2$ (degree-2 excursion): **total cancellation** ($2 - 2 = 0$), so $Z(T_2) = j E_{12}$ is completely blind to $\alpha X^2 E_{13}$.
- $d \ge 3$ (higher excursion): **sign reversal** ($+(d-2)\alpha X^d E_{13}$ vs $-\alpha X^d E_{13}$).

**Explicit Subspace Traps (breaking the escape step of [`rounds/130/Reverse.md:42`](../../rounds/130/Reverse.md)):**
1. *At $x = 0$, $s = 2$:* Let $U = (I + E_{23})(I + E_{12})$ and $W = \operatorname{span}\{E_{23}, E_{12} - 2E_{13}\} \subsetneq \mathfrak{n}_3(\mathbb{Q})$. Then $Z(U) = E_{12} + E_{23} - E_{13} \notin W$, yet **both** scalar offset shifts $\Delta_{T_1}(I,0) = j_1 E_{23}$ and $\Delta_{T_2}(I,0) = j_2(E_{12} - 2E_{13})$ lie in $W$.
2. *At $x = E_{23}$, $s = 2$:* Let $U = I + E_{12}$ and $W = \operatorname{span}\{E_{12} + E_{13}, E_{23}\}$. Then $Z(U) = E_{12} \notin W$, yet $(T^k)\cdot x = x + k j(E_{12} + E_{13}) \in x + W$ for all $k \in \mathbb{Z}$.
3. *Polynomial-coefficient mismatch ($\deg a_t \ge 2$):* For $U = I + X^2 E_{12}$, $(1 - E_X)(X^2) = -X^2 \notin \mathbb{Q}$, so $Z(U) = -X^2 E_{12} \notin \mathbb{Q}\cdot E_{12} = \operatorname{span}_{\mathbb{Q}}\{Z(I + j E_{12})\}$.

### 3.4 Obstruction III: Finite-List Counterexamples Refuting the Forward Inequality $p_b(A)(1 - p_b(B)) \le \eta$

The **first unsupported step** of extending [`rounds/129/Stages.md:45-55`](../../rounds/129/Stages.md) and [`rounds/130/Reverse.md:38-44`](../../rounds/130/Reverse.md) via weighted Euler differentiation is the forward concentration inequality $p_b(A)(1 - p_b(B)) \le \eta$. It is **explicitly refuted** on finite lists under both matching conventions:

- **Counterexample 5A (Standard rule: zero-constant-term moves unmatched, [`rounds/129/Stages.md:9`](../../rounds/129/Stages.md), [`rounds/130/Reverse.md:11`](../../rounds/130/Reverse.md); $s = 2, u = 1, b = 2$):**
  - Destination list $B$: $U(\alpha,\beta) = (I + \alpha X^2 E_{23})(I + \beta E_{12})$ for $(\alpha,\beta) \in \{0,1\}^2$ ($|B| = 4$). Since $Z(U)_{12} = \beta$ and $Z(U)_{23} = -\alpha X^2$, the 2-coordinate projection $(\beta, -\alpha)$ is uniform on $\{0,1\}^2$, so $p_2(B) = 1/2$.
  - Starting list $A_m$ ($m \ge 2$, $|A_m| = m^2$): $g(p,q) = I + p E_{12} + q X^2 E_{13}$ for $0 \le p, q < m$. Because $\mathcal{D}(q X^2 E_{13}) = (2 - 2) q X^2 E_{13} = 0$, every $g \in A_m$ satisfies $g\cdot 0 = Z(g) = p E_{12}$ (1-dimensional image; in fact $g\cdot x = x + p(E_{12} + x_{23} E_{13})$ is 1-dimensional for **every** $x \in \mathfrak{n}_3$), so **$p_2(A_m) = 1$**.
  - Move 1 ($I + \alpha X^2 E_{23}$) has zero constant term. Move 2 ($I + \beta E_{12}$, when $\beta = 1$) has scalar offset $T_2 = I + E_{12} - \alpha X^2 E_{13}$, which shifts $(p,q) \mapsto (p+1, q-\alpha)$. Exact expected missed fraction:
    $$\eta_m = \frac{3m - 1}{4 m^2} \longrightarrow 0 \qquad (m \to \infty).$$
  - For every $m \ge 2$: $p_2(A_m)(1 - p_2(B)) = \mathbf{1/2} > \eta_m$ (e.g., $\eta_2 = 5/16$, $\eta_5 = 7/50$, $\eta_8 = 23/256$).

- **Counterexample 5B (Strengthened rule: EVERY move with $(1-E_X)(a_t) \ne 0$ matched by a scalar offset; $s = 2, u = 3, b = 4$):**
  - Destination list $B$: $U(\boldsymbol{\alpha},\beta) = \big(I + (\sum_{r=0}^2 \alpha_r X_r^2)E_{23}\big)(I + \beta E_{12})$ for $(\alpha_0,\alpha_1,\alpha_2,\beta) \in \{0,1\}^4$ ($|B| = 16$). The 4-coordinate projection $(\beta, -\alpha_0, -\alpha_1, -\alpha_2)$ is uniform on $\{0,1\}^4$, so $p_4(B) = 1/2$.
  - Starting list $A_{m,T}$: $g(p,r,t,\mathbf{q}) = I + p E_{12} + r E_{23} + (t + \sum_{r=0}^2 q_r X_r^2) E_{13}$ for $0 \le p, r, q_0, q_1, q_2 < m$ and $0 \le t < T$. Every $g \in A_{m,T}$ has $Z(g) = p E_{12} + r E_{23} + (2t - pr) E_{13} \in \mathfrak{n}_3(\mathbb{Q})$, a fixed **3-dimensional** subspace ($3 < 4 = b$), hence **$p_4(A_{m,T}) = 1$**.
  - **Both** moves are matched with scalar offsets ($j = 1$):
    - Move 1 (nonzero on $7/8$ of $B$): $T_1 = I + E_{23}$ shifts $(p,r,t,\mathbf{q}) \mapsto (p, r+1, t+p, \mathbf{q})$.
    - Move 2 (nonzero on $1/2$ of $B$): $T_2 = I + E_{12} - (\sum_r \alpha_r X_r^2) E_{13}$ shifts $(p,r,t,\mathbf{q}) \mapsto (p+1, r, t, \mathbf{q} - \boldsymbol{\alpha})$ (with $Z(T_2) = E_{12}$ by total cancellation!).
  - Exact expected sum of missed fractions over both moves:
    $$\eta_{m,T} = \frac{7}{8}\left(1 - \frac{m-1}{m}\left(1 - \frac{m-1}{2T}\right)\right) + \frac{1}{2}\left(1 - \frac{m-1}{m}\left(\frac{2m-1}{2m}\right)^3\right) \longrightarrow 0 \quad (m, T/m \to \infty).$$
  - Exact values verified in `Excursion.py`: $\eta_{5,25} = 2197/5000 < 1/2$, $\eta_{6,36} = 7787/20736 < 1/2$, $\eta_{8,64} = 19055/65536 < 1/2$, all strictly refuting $p_4(A)(1 - p_4(B)) = 1/2 \le \eta$.

---

## 4. Clean Separation of Scalar vs. Scaled Offsets and Truncation / Higher-Jet Obstructions

### 4.1 Exact Matching-Degree Law in $\Phi_z^{\mathbf{a}} \bmod z^2$ (Separating Scalar from Scaled Offsets)

Restrict to the balanced simple-root submonoid $\mathcal{M}(\mathbf{a}) = \{g \in G : \deg_{\mathrm{tot}}(g_{pq}) \le h_q - h_p = \sum_{r=p}^{q-1} a_r\}$ of [`brox/63679bc2/research/independent/79a-uniform-transport.md:201-210`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63679bc25af7ac9bec56a34cf0945f17eefb551d/research/independent/79a-uniform-transport.md#L201-L210) with positive integer allowances $\mathbf{a} = (a_1,\dots,a_s) \in \mathbb{Z}_{\ge 1}^s$ ($w_k = 1$). Here $\Phi_z^{\mathbf{a}}(g) = g_0^{[\mathbf{a}]} + z g_1^{[\mathbf{a}]} + O(z^2)$ is regular at $z = 0$ and defines the truncated affine action on $V(\mathbf{a}) = \bigoplus_{p<q} R_{h_q - h_p - 1} E_{pq}$. For a prefix $F \in \mathcal{M}(\mathbf{a})$, root $i$, and offset $T = F(I + c E_{i,i+1})F^{-1}$ with homogeneous nonzero $c \in R_d$:

| Offset class | Degree $d$ vs. $a_i$ | $z$-exponent $a_i - d$ in $\Phi_z^{\mathbf{a}}$ | Action on $\Phi_z^{\mathbf{a}} \bmod z^2$ (and on untruncated $\mathcal{D}$ at $z=1$) |
|---|---|---|---|
| **Scalar** ($c = j \in \mathbb{Q}^\times$) at $a_i = 1$ | $d = 0 = a_i - 1$ | $z^1$ | **$\bmod z^2$: PURE TRANSLATION** ($T_0 = I$, preserves $g_0$-fibres, commutes, $Y_0(gT) = Y_0(g) + j N_0$). **At $z=1$:** non-translation shear $+j[Y(g), N]$ + drift $+j[Z(F), N]$. |
| **Scalar** ($c = j \in \mathbb{Q}^\times$) at $a_i \ge 2$ | $d = 0 \le a_i - 2$ | $z^{a_i} \equiv 0$ | **$\bmod z^2$: INVISIBLE / TRIVIAL** ($T_0 = I$, $Z_0^{[\mathbf{a}]}(T) = 0$, $Y_0^{[\mathbf{a}]}(gT) = Y_0^{[\mathbf{a}]}(g)$). Covers IR77-U balanced ($a_i \ge 2$) and rectangular ($M' \ge 2$) steps. |
| **Matching scaled** ($c = j X^\nu$) at $a_i \ge 2$ | $d = a_i - 1 \ge 1$ | $z^1$ | **$\bmod z^2$: PURE TRANSLATION** ($T_0^{[\mathbf{a}]} = I$, preserves $g_0^{[\mathbf{a}]}$-fibres, $Y_0^{[\mathbf{a}]}(gT) = Y_0^{[\mathbf{a}]}(g) + c N_0^{[\mathbf{a}]}$). Unique pure-translation degree for allowance $a_i$. |
| **Linear scaled** ($c = j X_b$, IR77-U §4) at $a_i = 1$ | $d = 1 = a_i$ | $z^0$ | **$\bmod z^2$ AND at $z=1$: NON-TRANSLATION SHEAR + FIBRE MIXING.** $T_0 = I + c N_0 \ne I$ moves $g_0$-fibres; $(1 - E_X)(c) = 0$ annihilates the $N_0$ term, leaving pure commutator $Z_0(T) = c[Z_0(F), N_0]$ (vanishes at $F_1 = 0$) and shear $c[Y_0(g), N_0]$. |
| **Affine / mixed scaled** ($c = j_0 + j_1 X_b$, $j_0,j_1 \ne 0$) at $a_i = 1$ | $d \in \{0, 1\}$ | $z^0 + z^1$ | **Inside the `Rounds 129–130` space $V$ (zero excursion!):** $T_0 = I + j_1 X_b N_0 \ne I$ moves $g_0$-fibres; non-commuting in $Y_0$ ($Y_0(T_1 T_2) - Y_0(T_2 T_1) = 2 j_0 j_1 X_b E_{13} \ne 0$ in $V$); traps $(T^k)\cdot_0 E_{23}$ inside $\operatorname{span}\{E_{12} + X_b E_{13}, E_{23}\} \subsetneq V$ even though $Z_0(I + E_{12}) = E_{12} \notin W$. |
| **Higher-degree scaled** ($c = j X^\nu$) | $d > a_i$ | $z^{a_i - d}$ (pole) | **$\bmod z^2$: UNDEFINED (pole at $z=0$).** **At $z=1$:** $(a_i - E_X)(c) = -(d - a_i) c$ (sign flip + factor $(d-a_i)$), plus shear $c[Y(g), N]$ and drift $c[Z(F), N]$. |

### 4.2 Weight-Uniqueness No-Go, Order-$K$ 2-Jet Obstructions, and Last-Column Collapse

1. **Weight-uniqueness no-go for mod-$z^2$ excursions:** Requiring (i) every scalar simple-root offset $I + j E_{i,i+1}$ has the same positive weight $\lambda > 0$ forces $a_1 = \dots = a_s = \lambda$; requiring (ii) the terminal $V$-monomials $X_k^{w-1} E_{1, w+1}$ (for some step $w \ge 2$) also lie at weight $\lambda$ forces $w\lambda - (w-1)w_k = \lambda$, hence $w_k = \lambda$ for all $k = 1,\dots,u$. Consequently, **every** excursion monomial $X^\alpha E_{pq}$ with $|\alpha| > q - p$ has strictly negative weight $\lambda((q-p) - |\alpha|) < 0$ (a pole at $z=0$). No reweighting of $\Phi_z^{\mathbf{a},\mathbf{w}} \bmod z^2$ can retain both scalar offsets and the terminal layer $V$ across an excursion.
2. **Order-$K$ jet obstruction ($K = 2$, $\Phi_{z,2} \bmod z^3$):** Rescaling to $a_r = 2$ and keeping $\Phi_{z,2}(g) = g_0 + z g_1 + z^2 g_2 \bmod z^3$ yields an exact 2-jet affine action on $V_1 \times V_2$,
   $$g\cdot(x_1, x_2) = \big(Z_1(g) + g_0 x_1 g_0^{-1},\; Z_2(g) + Z_1(g)(g_0 x_1 g_0^{-1}) + g_0 x_2 g_0^{-1}\big),$$
   in which scalar offsets $T = F(I + j E)F^{-1}$ **do** fix $(g_0, g_1)$ and act as pure translations on $Y_2 = g_0^{-1} g_2$ and $Z_2 = g_2 g_0^{-1}$. However, this still fails to bound excursions for three exact reasons:
   - *Quadratic degree-1 cross terms:* $Z_2(U) = \sum_t a_t^{(0)} N_{t,0} + \sum_t Z_1(F_t)(a_t^{(1)} N_{t,0})$. Explicit witness: $U = (I + X E_{12})(I + X E_{23})$ has $a_1^{(0)} = a_2^{(0)} = 0$ (zero scalar offsets needed), yet $Z_2(U) = X^2 E_{13} \ne 0$.
   - *Terminal blindness:* The $z^K$ layer has degree $K(w-1)$ on step $w$, which strictly exceeds $w$ whenever $K = 2, w \ge 3$ or $K \ge 3, w \ge 2$; at $s = 3, K = 2$, the step-3 entry of $g_2$ and $Z_2$ vanishes identically on every degree-$\le w$ terminal matrix.
   - *Linear-scaled shear on $Z_2$:* A linear scaled offset $T = I + X E_{23}$ translates $Z_1$, but shifts $Z_2(g)$ by $Z_1(g)(g_0 X E_{23} g_0^{-1}) \ne 0$ (dependent on $Z_1(g)$).
3. **Abelianization and last-column excursion collapse:** Projecting $\mathfrak{n} \to \mathfrak{n}/[\mathfrak{n},\mathfrak{n}]$ kills all commutators and restores pure translations on step $w=1$, but collapses the visible dimension from $D = \Theta_s(u^{s-1})$ to $s$ (independent of $u$). Likewise, in the last-column argument ([`rounds/128/Offsets.md:25-33,49`](../../rounds/128/Offsets.md)), allowing degree-$s$ moves lets $F = \prod_{r=1}^{s-1}(I + E_{r,r+1})$ (constant, $F_{1s} = 1$) realize every degree-$s$ polynomial $P(X)$ via $U = F(I + P(X) E_{s,s+1})F^{-1}$ with a **1-dimensional** scalar offset span ($b = 1$, verified for $s \in \{2,3,4\}$, $u = 2$).

---

## 5. CP-S05 Upstream Delta Check (`brox/f43f023d`)

Inspecting [`brox/f43f023d/checkpoints/CP-S05-IR77-79-reviewed-transfer.md:9,12,26,28,30`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/checkpoints/CP-S05-IR77-79-reviewed-transfer.md#L9), [`brox/f43f023d/research/independent/81c-review-and-refinements.md:122,142`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/81c-review-and-refinements.md#L122), and [`brox/f43f023d/research/independent/79a-uniform-transport.md:194-216`](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/f43f023d7e28fac7ca46112830302574c2914845/research/independent/79a-uniform-transport.md#L194-L216) yields **no material change** to any Excursion conclusion:
- CP-S05 selectively integrates IR77 and IR77-U (retaining CP-S04 fixes and R77-A–C) and invokes IR77-U inside IR79b with the explicit statement that the common refinement, formal mask transport, ring change, and cleared reverse constructions are unchanged (`81c-review-and-refinements.md:122`; `CP-S05-IR77-79-reviewed-transfer.md:9,12`).
- Section 4 of `79a-uniform-transport.md` (`194-216`) is mathematically identical between `brox/63679bc2` and `brox/f43f023d` (only LaTeX delimiter formatting and URL normalization differ), preserving the exact scalar vs. monomial offset rules and balanced/rectangular degree profiles analyzed above.
- CP-S05 explicitly confirms that IR77/IR79 remain conditional, BN-11 remains open, and obtaining polylogarithmic field cost still requires a genuinely new transport or small-chart mechanism (`CP-S05-IR77-79-reviewed-transfer.md:26,28,30`; `81c-review-and-refinements.md:142`).

---
