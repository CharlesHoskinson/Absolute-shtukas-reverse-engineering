# Analysis of IR54 (Polynomial Masks for Fixed $u$)

**Target source:** `brox/6f2e1535/research/independent/56-polynomial-masks.md:1-325` (IR54)
**Companion sources:** `brox/6f2e1535/checkpoints/CP-IR54-polynomial-masks.md:1-20`, `brox/6f2e1535/computations/CP-IR54/check_masks.py:1-159`, `brox/8eafcc4e/research/independent/55-uniform-obstruction.md:1-378` (IR53), `brox/438fe509/research/independent/54-field-interpolation.md:1-170` (IR52), `brox/1c52b099/checkpoints/CP-IR51-december-audit.md:1-39`, `rounds/080/Status.md:1-9`, `rounds/080/Hint.md:1-11`, `rounds/080/Contact.md:1-33`, `rounds/080/Lattice.md:1-50`, `rounds/080/Split.md:1-60`.
**Pinned external supplements (SHA-256 verified against `brox/1c52b099/checkpoints/CP-IR51-december-audit.md:12-18`):**
- `[V]`: `supplement/vojta-2026.pdf` (SHA-256 `b99aba8023154463ba36b3dbecee71ec1e15b29153bfe9ed57015be5e3622e7a`)
- `[W]`: `supplement/abc-2026.pdf` (SHA-256 `6397398788d164cf8f11348445afe31452e764741f75aa04069867f339f36dbf`)
- `[ACH]`: `supplement/ach-2026.pdf` (SHA-256 `aba24566c27884a0f6a8759927da9ba260f192465ff43f74e4b3d2bd9ab4b7d9`)

---

## Main claim

We audited every step of IR54 (`brox/6f2e1535/research/independent/56-polynomial-masks.md:1-325`): the arithmetic setup (§2), Witt-unit decoding and scaled algebraic-line Hermite interpolation (§3), bounded polynomial words (§4), uniform expansion steps (§5), common fixed-degree and degree-growth expansions (§6), large scales, Taylor correction after evaluation, polynomial repair, and shared input kernel (§7), target/helper joint row-sum heights and list lengths (§8), separate-degree field presentations (§9), and passage to Theorem IR54.1 and error bounds (A)–(B) (§1, §10).

**Core finding:** For **fixed** variable count $u \ge 1$ and fixed Witt length $s \ge 2$, the internal deduction of Proposition IR54.2 (`56-polynomial-masks.md:75`), the separate-degree field presentation (§9, `56-polynomial-masks.md:269-306`), and the conditional deduction of Theorem IR54.1 / (A)–(B) (`56-polynomial-masks.md:15-48,308-324`) are **internally sound** subject to the explicitly isolated external inputs (`[W]` §§5–7, `[V]` §§4–5, IR53 §9 / `[ACH]` Theorem A.1(1)–(3), and IR47–IR49 / IR52 / IR53 §§1–8). Every quantifier order can be closed acyclically, every degree and height inequality checks out by exact arithmetic, and the shared input kernel, polynomial repair divisibility, and Taylor-corrected Hermite congruence modulo $\ell^{b_s}$ survive stress-testing.

Four minor expository clarifications were identified (Section 10):
1. Ordering of the threshold on $c_+$ (`56-polynomial-masks.md:208` vs. `:173`) so that $c_+$ is fixed strictly before $B$ and $C_{\mathrm{mask}}$;
2. Making the lower bound $C_{s,B} \ge \max(L_+, 144 s^2 A_s (B+1))$ explicit in §6 (`56-polynomial-masks.md:175-187`);
3. Explicitly absorbing the channel factor $n$ when summing the $b_s \log \ell_{\max}$ term in (3) across $n$ channels (`56-polynomial-masks.md:230,254`);
4. Minor local letter reuse of $u, j$ for Taylor/derivative indices in §7 (`56-polynomial-masks.md:224-228`).

None of these four points invalidates any fixed-$u$ deduction. Conversely, our exact negative controls confirm that IR54's argument **genuinely depends** on fixed $u$ (as IR54 itself warns at `56-polynomial-masks.md:323`), on the $W^2$ term in $L^\sharp$, on keeping scaled monomial offsets restricted to fixed-degree chains, on monomial block splitting and $\ell^s$-congruence in polynomial repair, on $\ell > b$ for Hermite integrality, on the shared label-independent input transport $P_0$, and on $m_i \ge 1$ in §1 (`56-polynomial-masks.md:25`).

All algebraic identities, inequalities, matrix factorizations, and mutated negative controls are verified in exact integer/rational/finite-field arithmetic (zero floats, stdlib-only) in `studies/Uniform/Uniform.py` (364 positive checks, 9 triggered negative controls).

---

## 2. Acyclic Quantifier & Parameter Dependency Audit

A primary failure mode in multi-scale transport arguments is hidden circularity between the small-alphabet scale $B$, the mask expansion factor $C_{\mathrm{mask}}$, the step-size factor $C_{s,B}$, the number of channels $n$, and the field/height data $(F, \boldsymbol{m}, H, T)$. We checked every dependency edge in IR54 (`56-polynomial-masks.md:51-77,81-94,163-267`) against IR53 (`55-uniform-obstruction.md:40-42,318-336`) and `[V]` §§4–5 (`supplement/vojta-2026.pdf` pp. 18, 28). The dependency DAG is strictly acyclic in the following order:

| Stage | Quantities fixed | Depends ONLY on | Exact source citations |
| --- | --- | --- | --- |
| 1 | $u \ge 1$, $s \ge 2$, $b_0 \ge 2$, $C_* \ge 1$, $\rho > 0$, $0 < \zeta \le 1$, polarization constant $c > 0$ | Problem setup (in §1/§9: $u = a + t$ chosen from $\eta$ before the proof) | `56-polynomial-masks.md:25,51,83,323`; `55-uniform-obstruction.md:40`; `[W]` Lemma 5.1 (p. 23) |
| 2 | $\gamma = \min(1, c/(4 C_*))$, $a_0 = \frac{1}{4}\min(1, \rho\gamma)$, $L_0 = 4s^2$, $W_0 = \binom{s+2}{3}$, $\beta = a_0/L_0$, $C_{\mathrm{dim}} = (2L_0/a_0)^{W_0}$, $C_a = 2 + 8W_0/a_0$, $J = 1000$, $\kappa = 10J/\beta$ | Stage 1 | `56-polynomial-masks.md:83-90,96,114,173`; `[V]` (4.1) (p. 18) |
| 3 | $M_0 = 32s$, $r = 1 + 1/(8s)$, $C_s^\circ = \sum_{w=1}^s (s+1-w)(w M_0 + 1)^u (w+2)$, $\epsilon_s = 1/(1000s)$, $\lambda = \epsilon_s/(4 C_s^\circ)$ | Stages 1–2 (critically **fixed $u$**) | `56-polynomial-masks.md:57,132,163-173` |
| 4 | Integer $j_+ \ge 0$, $c_+ = r^{j_+}/(2 C_s^\circ)$, $C_{\mathrm{mask}} = \max(1, C_s^\circ c_+)$ chosen so fixed-degree chains from $L_+$ and §7 chains with $\sigma_L$ anchored at $L_+$ have leakage $\le e^{-(\kappa+3)B}$ (resp. $e^{-(\kappa+2)B}$) for large $B$ | Stages 1–3 (constants of geometric sums depend only on $u, s, a_0$, **not** on $B$; see Section 10.1) | `56-polynomial-masks.md:166-173,208` |
| 5 | Four-point geometry constants of `[V]` §5.2 ($\lambda_h, G_0, c_0, t, e_{\mathrm{gap}}$), then large $B$ (absorbing Stage 1–4 constants, $B \ge 2 C_s^\circ$ so $L_- \ge 1$), then $L_- = B/(2 C_s^\circ)$, $L_+ = c_+ B = r^{j_+} L_-$, then $C_{s,B} \ge \max(L_+, 144 s^2 A_s (B+1))$ | Stages 1–4 | `56-polynomial-masks.md:163-179,187`; `55-uniform-obstruction.md:40,327`; `[V]` §5.2 (p. 28) |
| 6 | Large $k = k(B, \zeta, s, u)$, power-of-two $Q \ge 2$, large $n$ divisible by $Q^2$ ($X_0 = n B$ absorbs $O_s(X_0 e^{-X_0})$ and $e^{-369 X_0}$ against $e^{-200 X_0}$) | Stages 1–5 | `56-polynomial-masks.md:208,251-256`; `55-uniform-obstruction.md:40` |
| 7 | Varying sequence $(F, \boldsymbol{m}, \xi, \tau, H, T)$ with $H/\mathfrak{C} \to \infty$ and $T \ge H V_{\boldsymbol{m}}$; derived scales $L^\sharp, L_A, L_{\mathrm{sk}}, L_b, L_{\mathrm{end}}$; then $p \to \infty$ completely split in $F(i)$ for each fixed index | Stages 1–6 (and certificate limit $p \to \infty$ runs **per fixed index** before $H/\mathfrak{C} \to \infty$) | `56-polynomial-masks.md:75,175,199,257-267`; `55-uniform-obstruction.md:40,374` |

**Key check (no feedback from $F, \boldsymbol{m}, H, T$ to Stages 1–6):** Every constant in IR53 §9 (`55-uniform-obstruction.md:327-336`) — namely $B, C_{\mathrm{mask}}, C_{\mathrm{dim}}, \lambda, \kappa, k, Q, n$ — is fixed in Stages 1–6. Only $D$, the internal mask box scales $L^\sharp, L_A, L_{\mathrm{sk}}, L_b, L_{\mathrm{end}}$, and the Hermite multiplicities depend on $(F, \boldsymbol{m}, H, T)$, which matches the exact freedom allowed by IR53 §9 (`55-uniform-obstruction.md:322,327`).

---

## 3. Section-by-Section Audit: §2 Arithmetic Input & Evaluation Bound

**Source:** `brox/6f2e1535/research/independent/56-polynomial-masks.md:49-78`.

- **Ring and parameters (`:51-71`):** $A = \mathbf{Z}[X_1, \ldots, X_u]$, $\phi : A \to \mathcal{O}_F$ evaluating $X_\ell \mapsto \xi_\ell \in \mathcal{O}_F$, separate degree bounds $m_\ell \ge M_0 = 32s$, box volume $V_{\boldsymbol{m}} = \prod_{\ell=1}^u (1 + m_\ell)$, $W = 1 + \log V_{\boldsymbol{m}}$, $\mathcal{L}_F = 1 + \delta_F + \log(2d)$,
  $$K_1 = K_0 + \mathcal{L}_F + W + \sum_{\ell=1}^u m_\ell h_\square(\xi_\ell), \qquad \mathfrak{C} = (K_1 + W^2) W^2.$$
- **Evaluation bound (`:73`):** For any $P \in A$ of separate degree $\le \boldsymbol{m}$:
  $$|\phi(P)|_\square \le \sum_{0 \le \nu \le \boldsymbol{m}} |P_\nu| \prod_{\ell=1}^u |\xi_\ell|_\square^{\nu_\ell} \le V_{\boldsymbol{m}} |P|_c \prod_{\ell=1}^u \max(1, |\xi_\ell|_\square)^{m_\ell} = V_{\boldsymbol{m}} |P|_c \exp\!\left(\sum_{\ell=1}^u m_\ell h_\square(\xi_\ell)\right).$$
  Since $K_0 \ge 1$, $\mathcal{L}_F \ge 1$, and $W = 1 + \log V_{\boldsymbol{m}} > \log V_{\boldsymbol{m}}$, we have $\log V_{\boldsymbol{m}} + \sum_\ell m_\ell h_\square(\xi_\ell) < K_1$, so $|\phi(P)|_\square \le e^{K_1} |P|_c$ holds strictly.
- **Encoding map $C : \mathcal{O}_F \to A$ (`:61-63`):** Additive, separate degree $\le \boldsymbol{m}$, $\phi(C(y)) = \tau y$ with nonzero $\tau \in \mathcal{O}_F$, and coefficient norm bound $|C(y)|_c \le e^{K_0} |y|_\square$. Because $C$ is $\mathbf{Z}$-additive and $\tau \in \mathcal{O}_F \setminus \{0\}$, $C(\ell^s \mathcal{O}_F) \subseteq \ell^s A$ for every rational prime $\ell$. This is exact without assuming $\ell$ splits in $F$.

---

## 4. Section-by-Section Audit: §3 Packets, Witt Scalar Division, and Scaled Lines

**Source:** `brox/6f2e1535/research/independent/56-polynomial-masks.md:79-117`; cross-checked against `[W]` §§2, 5–7 (`supplement/abc-2026.pdf` pp. 11, 22–36) and `[V]` §§4.1–4.3 (`supplement/vojta-2026.pdf` pp. 18–23).

### 4.1 Polarization and Decoding Constants (`:83-90,98`)
With $\gamma = \min(1, c/(4C_*))$, $a_0 = \frac{1}{4}\min(1, \rho\gamma)$, $L_0 = 4s^2$, $W_0 = \binom{s+2}{3}$, $\beta = a_0/L_0$, and channel range $\gamma n q \le T \le 2\gamma n q$:
- Polarization condition of `[W]` Lemma 5.1 (`supplement/abc-2026.pdf` p. 23): $C_* T P \le 2 C_* \gamma n q P \le \frac{1}{2} c n q P < c n q P$.
- Increment-weight decoding condition of `[W]` Lemma 6.3 (`supplement/abc-2026.pdf` p. 31):
  $$(a_0 + \beta L_0) n q P = 2 a_0 n q P \le \tfrac{1}{2}\rho\gamma n q P \le \tfrac{1}{2}\rho T P < \rho T P.$$
- Dimension ratio (`:96`): $\dim V / b_{\mathrm{pkt}} \le C_{\mathrm{dim}} = (2L_0/a_0)^{W_0}$ matches `[V]` §4.1 (`supplement/vojta-2026.pdf` p. 18) and `[W]` Lemma 6.2 (statement p. 29, proof ends p. 30). Verified algebraically in `Uniform.py` Suite 3.

### 4.2 Witt Scalar Division by $\tau$ (`:98`)
At a completely split degree-one place $\mathfrak{p} \mid p$ with $p \nmid N_{F/\mathbf{Q}}(\tau)$ (excluding only finitely many rational primes for each fixed index $(F, \tau)$ in the $p \to \infty$ limit), the reduction $\bar{\tau} \in \mathcal{O}_F/\mathfrak{p}^s \cong \mathbf{Z}/p^s\mathbf{Z} \cong W_s(\mathbf{F}_p)$ is a Witt unit: its $0$-th Witt component $\bar{\tau}_0 \in \mathbf{F}_p^\times$ is nonzero, so $\bar{\tau}^{-1} = (c_0, c_1, \ldots, c_{s-1}) \in W_s(\mathbf{F}_p)^\times$ exists uniquely.

IR54 asserts (`:98`): *"Multiplication by a Witt scalar is separately homogeneous of weight $p^a$ in slot $a$ of the product as a polynomial of the other operand, by the ghost identities. Thus both the maximum degree and the minimum order in the increment alone are preserved in the required directions."*

**Verification:** By `[W]` §2.3 (`supplement/abc-2026.pdf` pp. 9–11, display (2.3) p. 11), the Witt multiplication polynomial $P_a(X_0, \ldots, X_a; Y_0, \ldots, Y_a)$ is bihomogeneous of weighted degree $p^a$ separately in $X$ and $Y$ when $\operatorname{wt}(X_i) = \operatorname{wt}(Y_i) = p^i$. Equivalently, writing a constant Witt vector $c = \sum_{j=0}^{s-1} V^j[c_j]$ and variable $Z = \sum_{i=0}^{s-1} V^i[Z_i]$ via $V^j[c_j] \cdot V^i[Z_i] = V^{i+j}[c_j^{p^i} Z_i^{p^j}]$:
- Every monomial in slot $a$ of $c \cdot Z$ has the form $\prod_{i=0}^a Z_i^{e_i}$ with $\sum_{i=0}^a e_i p^i = p^a$ (a single constant $c$-tuple substitutes into the $X$-variables without altering the $Y$-weighted degree!).
- Setting $Z_i = \tilde{y}_i + \Delta_i$ where $\tilde{y}_i \in \mathbf{F}_p$ are constants (Carnot/increment weight $0$) and $\Delta_i$ is the central increment slot of weight $p^i$ (Carnot weight $s p^i$):
  - **Max Carnot degree** of slot $a$ of $\bar{\tau}^{-1} \cdot \Delta_{\mathrm{cen}}$ is at most $s \sum_i e_i p^i = s p^a$.
  - **Exact decomposition with nonzero center $y$:** At the desired center, the central entry is $\bar{\tau} y_{ij} +_{\mathrm{Witt}} \Delta_{j,\mathrm{cen}}$ (since $\phi(C(y_{ij})) = \tau y_{ij}$). By distributivity in $W_s(\mathbf{F}_p)$,
    $$\bar{\tau}^{-1} \cdot \bigl(\bar{\tau} y_{ij} +_{\mathrm{Witt}} \Delta_{j,\mathrm{cen}}\bigr) = y_{ij} +_{\mathrm{Witt}} U, \qquad U := \bar{\tau}^{-1} \cdot \Delta_{j,\mathrm{cen}}.$$
    Every slot $a$ of $U = \bar{\tau}^{-1}\cdot \Delta_{j,\mathrm{cen}}$ is a homogeneous polynomial of exact increment weight $p^a$ (and zero constant term, since $\Delta_{j,\mathrm{cen}} = 0 \implies U = 0$) and Carnot degree $\le s p^a$ in the slots of $\Delta_{j,\mathrm{cen}}$. Therefore $y_{ij} +_{\mathrm{Witt}} U$ has the identical Witt-addition structure of constant label plus increment as $y_{ij} +_{\mathrm{Witt}} \Delta_{j,\mathrm{cen}}$ in `[V]` §4 (`supplement/vojta-2026.pdf` p. 19), preserving both the upper Carnot degree bound and the lower increment-weight vanishing order term-by-term.
- Verified explicitly in `Uniform.py` Suite 5b: symbolic multiplication-polynomial $Z$-weight homogeneity $p^a$ over $W_2(\mathbf{F}_p)$ for $p \in \{3, 5, 7, 11\}$ and $W_3(\mathbf{F}_p)$ for $p \in \{3, 5\}$, plus exact Witt-ring distributivity $\bar{\tau}^{-1}(\bar{\tau}\bar{y} +_{\mathrm{Witt}} \Delta) = \bar{y} +_{\mathrm{Witt}} \bar{\tau}^{-1}\Delta$ and leading-zero preservation over $W_s(\mathbf{F}_p)$ for all $s \in \{2, 3\}$ and $p \in \{3, 5, 7, 11\}$.

### 4.3 Scaled Line Interpolation $g e_i(v x)$ and Hermite Denominators (`:102-116`)
- **Scaled line (`:104`):** Let $v \in A$ and $x$ vary over nodes $0, \ldots, b-1$. At a certificate prime $\mathfrak{p} \mid p$, put $\bar{v} = \phi(v) \bmod \mathfrak{p} \in \mathbf{F}_p$.
  - If $\bar{v} = 0$, every mask $g e_i(\bar{v} x)$ has identical base reduction to $g$, so all packets along the line coincide with $\mathcal{B}_g$ and the discrepancy along the line is identically $0$.
  - If $\bar{v} \ne 0$, let $w(X)$ be an interpolating section of degree $\le L_0 q$ from `[W]` Lemma 7.2 (`supplement/abc-2026.pdf` p. 33) for the unscaled line $x \mapsto g e_i(x)$. Set $\tilde{w}(X) = w(\bar{v} X)$. Then $\deg \tilde{w} = \deg w \le L_0 q$, and for every $h \ge 0$, $[u^h]\tilde{w}(x + u) = \bar{v}^h ([u^h] w)(\bar{v} x + u)$ is a scalar multiple of the Taylor coefficient of $w$ at $\bar{v} x$, hence lies in the exact same vector space $\mathcal{B}_{\phi(g) e_i(\bar{v} x)}(a_0 + (h+1)/q)$!
  - Crucially, for $t \in \mathbf{Z}$ and parameter $t X^\nu$ with node offsets $j X^\nu$, the Hermite transport matrix $R_t$ depends **only on the rational integer $t$**, NOT on $\phi(X^\nu)$. Thus its row height has **no $K_1$ dependence** — essential for keeping the fixed-degree chain $L_- \to L_+$ completely independent of $F$ and $\xi$!
- **Hermite denominators (`:102,114`, `[W]` Lemma 7.3 pp. 34–35, `[V]` (4.9) pp. 21–22):** In Hermite interpolation at nodes $0, \ldots, b-1$ of multiplicity $\nu$, each cardinal polynomial $L_{m,r}(x)$ is built from $\prod_{m' \ne m} ((x - m')/(m - m'))^\nu$ and truncated power series of $(1 + (x-m)/(m-m'))^{-\nu}$, so every prime dividing the denominator of $R_t$ divides $(b-1)!$ (and the common denominator divides $((b-1)!)^{2\nu} \mid (b!)^{2\nu}$). In particular, $R_t$ is integral at every place over any prime $\ell > b$ **even when $\nu \ge \ell$** (verified explicitly in `Uniform.py` Suite 4, and falsified for $\ell \le b-1$ in Negative Control `NC5b`).
- **Hermite leakage constant $C_a = 2 + 8 W_0 / a_0$ (`:106-114`):** By `[W]` §7.3 (`supplement/abc-2026.pdf` pp. 35–36), reserving $\lceil L_0 q / \nu \rceil$ nodes gives relative rank loss at most $\lceil L_0 q / \nu \rceil / b + (1 + 2\sigma/a_0)^{W_0} - 1$. IR54 (`:106`) chooses $\nu = \lfloor \sigma q \rfloor$ and $b = \lceil L_0 q / (\sigma \nu) \rceil$ under $W_0/q \le \sigma \le 1/4$ and $2 W_0 \sigma / a_0 \le 1$. Since $W_0 = \binom{s+2}{3} \ge 4$, $\sigma q \ge 4$ implies $\nu = \lfloor \sigma q \rfloor \ge \frac{3}{4}\sigma q$, giving $b \ll_s \sigma^{-2}$, $L_0 q / (b\nu) \le \sigma$, and $1/b \le \sigma \nu / (L_0 q) \le \sigma^2 / L_0 < \sigma$, so $\lceil L_0 q / \nu \rceil / b \le \sigma + 1/b \le 2\sigma$. Together with $(1 + 2\sigma/a_0)^{W_0} - 1 \le 4 W_0 \sigma / a_0$ for $2 W_0 \sigma / a_0 \le 1$ (using $(1+x)^m - 1 \le 2mx$ for $0 \le mx \le 1$, verified exactly in `Uniform.py` Suite 3), this yields total leakage $\le (2 + 8 W_0/a_0)\sigma = C_a \sigma$.
- **Row-sum height (`:106-112`):** Local-degree weights $n_v = [F_v : \mathbf{Q}_v]/[F:\mathbf{Q}]$ satisfy $\sum_{v \mid \infty} n_v = 1$ and $\sum_{v \mid p} n_v = 1$ for every rational prime $p$. Taking the max over a parallel family of layers sharing common $(b, \nu)$ gives subadditivity of the joint row-sum height across compositions (`55-uniform-obstruction.md:322,327`), with zero $[F:\mathbf{Q}]$-factor loss.

---

## 5. Section-by-Section Audit: §4 Bounded Word for a Polynomial Entry

**Source:** `brox/6f2e1535/research/independent/56-polynomial-masks.md:118-129`; cross-checked against `brox/6f2e1535/computations/CP-IR54/check_masks.py:16-86`.

Let $\boldsymbol{M} \ge M_0$ coordinatewise, $L \ge 1$, $1 \le w \le s$, and let $P \in A$ have separate degree $\le w\boldsymbol{M}$ and $|P|_c \le e^{wL}$.

1. **Monomial block splitting (`:120-126`):** For each exponent $0 \le i_\ell \le w M_\ell$, assign block index $j_\ell = \min(\lfloor i_\ell / M_\ell \rfloor, w - 1) \in \{0, \ldots, w-1\}$ and remainder $r_\ell = i_\ell - j_\ell M_\ell \in [0, M_\ell]$. Notice that at the top index $i_\ell = w M_\ell$, $j_\ell = w-1$ and $r_\ell = M_\ell$, which still satisfies $r_\ell \le M_\ell$! Thus every monomial $X^{\boldsymbol{i}}$ factors uniquely as
   $$X^{\boldsymbol{i}} = \left(\prod_{\ell=1}^u X_\ell^{M_\ell}\right)^{j_\ell\text{ factors}} \cdots = \left(\prod_{t=1}^{w-1} \prod_{\ell : j_\ell \ge t} X_\ell^{M_\ell}\right) \cdot \left(\prod_{\ell=1}^u X_\ell^{r_\ell}\right),$$
   a product of $w$ monomials each of separate degree $\le \boldsymbol{M}$! There are $w^u$ block tuples $\boldsymbol{j} \in \{0, \ldots, w-1\}^u$.
2. **Signed base-$b_L$ digit splitting (`:120-126`):** Set $b_L = \lceil e^L \rceil$. Since $L \ge 1$, $e^L > 2.718$, so $b_L < e^L + 1 < 2 e^L$. Any integer $c$ with $|c| \le \lfloor e^{wL} \rfloor \le b_L^w$ has a signed base-$b_L$ expansion $c = \sum_{a=0}^{w-1} d_a b_L^a$ with $|d_a| \le b_L - 1$ for $0 \le a \le w-2$ and $|d_{w-1}| \le b_L$ (equality $|d_{w-1}| = b_L$ occurs precisely at $|c| = b_L^w$). Putting $a$ copies of the constant $b_L$ onto the first $a$ monomial factors (each of coefficient norm $b_L < 2 e^L$), $1$ onto the remaining $w - 1 - a$ monomial factors, and $d_a$ onto the remainder polynomial $\sum_{\boldsymbol{r}} d_{a,\boldsymbol{r}} X^{\boldsymbol{r}}$ (which has separate degree $\le \boldsymbol{M}$ and $|d_a| \le b_L < 2 e^L$) decomposes $P$ into at most $w^{u+1}$ products of $w$ polynomials of degree $\le \boldsymbol{M}$ and coefficient norm $\le b_L < 2 e^L$.
3. **Decreasing row order & nested commutators (`:128`):**
   - For $1 \le i_1 < j_1 \le s+1$ and $1 \le i_2 < j_2 \le s+1$ with $i_1 \ge i_2$: we have $j_1 > i_1 \ge i_2$, so $j_1 \ne i_2$, hence $E_{i_1 j_1} E_{i_2 j_2} = 0$. Therefore, inserting elementary matrices $I + P_{ij} E_{ij}$ in decreasing order of row $i = s, s-1, \ldots, 1$ (and any order within row $i$) yields **zero cross terms**:
     $$\prod_{i=s}^1 \prod_{j=i+1}^{s+1} (I + P_{ij} E_{ij}) = I + \sum_{1 \le i < j \le s+1} P_{ij} E_{ij}.$$
   - For a product $P = f_1 f_2 \cdots f_w$ on superdiagonal $w$ at entry $(i, i+w)$: using the exact group commutator $[I + x E_{ab}, I + y E_{bc}] = I + xy E_{ac}$ for $a < b < c$ (because $E_{bc} E_{ab} = 0$, $E_{ab}^2 = E_{bc}^2 = 0$), building $I + (f_1 \cdots f_w) E_{i, i+w}$ recursively from $I + (f_1 \cdots f_{w-1}) E_{i, i+w-1}$ and $I + f_w E_{i+w-1, i+w}$ takes $l_w$ first-superdiagonal moves where $l_1 = 1$ and $l_w = 2 l_{w-1} + 2$, solving exactly to
     $$l_w = 3 \cdot 2^{w-1} - 2.$$
   - Total first-superdiagonal moves for an arbitrary mask in $\mu(\boldsymbol{M}, L)$:
     $$U_{s,u} = \sum_{w=1}^s (s + 1 - w) w^{u+1} (3 \cdot 2^{w-1} - 2) = O_{s,u}(1).$$
   - At $\boldsymbol{M} = \boldsymbol{M}_0 = (M_0, \ldots, M_0)$, splitting each first-step polynomial into single monomials multiplies the word length by at most $(M_0 + 1)^u = (32s + 1)^u$, giving $U_{s,u}^{\mathrm{mon}} = (M_0 + 1)^u U_{s,u} = O_{s,u}(1)$ moves.
- **Note on $u$-dependence:** Both $U_{s,u}$ and $U_{s,u}^{\mathrm{mon}}$ grow exponentially in $u$ (`w^{u+1}` and `(32s+1)^u`), which is strictly $O_{s,u}(1)$ for **fixed $u$** as claimed in Proposition IR54.2 (`56-polynomial-masks.md:75`), and is the exact obstruction IR54 flags for growing $u$ (`56-polynomial-masks.md:323`; `rounds/080/Hint.md:7-11`).
- **Verification:** Exact word construction, commutator lengths $l_w$, boundary case $|c| = b_L^w$, and full matrix reconstruction verified over $\mathbf{Z}[X_1, \ldots, X_u]$ in `Uniform.py` Suite 1 (19 checks) and independently replayed via Brox's `check_masks.py` (144 reconstructions, 53,407 products).

---

## 6. Section-by-Section Audit: §5 Formal Mask Boxes & Uniform Expansion Step

**Source:** `brox/6f2e1535/research/independent/56-polynomial-masks.md:130-160`.

Let $r = 1 + 1/(8s)$, $\boldsymbol{M} \le \boldsymbol{M}' \le r \boldsymbol{M}$, $L < L' \le rL$, and take independent uniform masks $g \sim \mu(\boldsymbol{M}, L)$ and $u' \sim \mu(\boldsymbol{M}', L')$. Write the §4 word for $u'$ as $F_1 m_k F_2$, where $m_k = e_i(t_k)$ is the $k$-th first-step move.

### 6.1 Offset Commutation and Prefix Conjugation (`:134-142`)
- **Commutation:** For a first-step move $e_i(t)$ and offset $e_i(j)$ on the same superdiagonal entry $(i, i+1)$, $e_i(j) e_i(t) = e_i(t) e_i(j)$, so inserting $e_i(j)$ right before $e_i(t)$ at prefix $F_1$ transforms $g F_1 \mapsto g F_1 e_i(j) = (g C_j) F_1$, where $C_j = F_1 e_i(j) F_1^{-1}$, and removing $e_i(j)$ after $e_i(t)$ applies the exact inverse $C_j^{-1}$ on $g$. Thus the **same** partial permutation of $g$ (completed arbitrarily on the unmatched boundary) matches at start and end!
- **Degree of $C_j = F_1 e_i(j) F_1^{-1}$ (`:134-142`):** Expanding $F_1$ and $F_1^{-1}$ as fixed-length products of at most $U_{s,u}$ first-step moves $e_{a}(p)$ with $\deg p \le \boldsymbol{M}'$ and $|p|_c \le 2 e^{L'}$: every term contributing to superdiagonal $w \ge 2$ of $C_j$ is a product of $j$ (degree $0$) and **at most $w - 1$** first-step parameters (since $e_i(j) - I$ already consumes $1$ superdiagonal step!). Thus for $1 \le w \le s$:
  $$\deg(C_j)_{a, a+w} \le (w - 1)\boldsymbol{M}' \le (w - 1) r \boldsymbol{M} = \left(w - 1 + \frac{w-1}{8s}\right)\boldsymbol{M} < w\boldsymbol{M},$$
  since $(w - 1)/(8s) < 1/8 < 1$. Hence $g \mapsto g C_j$ **strictly preserves** the step-$w$ degree bound $\le w\boldsymbol{M}$ of $\mu(\boldsymbol{M}, L)$!
- **Scaled monomial offsets $e_i(j X^\nu)$ (`:140,159`):** Here $j X^\nu$ has degree $\nu \le \boldsymbol{M}_0$, so the step-$w$ degree of $C_j$ is $(w-1)\boldsymbol{M}' + \nu$. When $\boldsymbol{M} = \boldsymbol{M}' = \boldsymbol{M}_0$, this equals $w \boldsymbol{M}_0$, which fits inside $\mu(\boldsymbol{M}_0, L)$! If instead $\boldsymbol{M} < \boldsymbol{M}'$, $(w-1)\boldsymbol{M}' + \boldsymbol{M}' = w\boldsymbol{M}' > w\boldsymbol{M}$ **overflows** $\mu(\boldsymbol{M}, L)$ (verified as failing Negative Control `NC3` in `Uniform.py`). IR54 explicitly restricts monomial moves to the fixed-degree $\boldsymbol{M}_0$ chains (`56-polynomial-masks.md:159,166,199`).

### 6.2 Coefficient Displacement, Convolution Factor, and Strip Bound (`:144-156`)
- **Entrywise displacement in $g C_j - g$ (`:144-146`):** For a superdiagonal-$w$ entry of $g C_j - g$:
  $$(g C_j - g)_{a, a+w} = \sum_{j'=1}^w g_{a, a+w-j'} (C_j)_{a+w-j', a+w}$$
  (with $g_{a,a} = 1$). The factor $g_{a, a+w-j'}$ has degree $\le (w-j')\boldsymbol{M}$ and $|g_{a,a+w-j'}|_c \le e^{(w-j')L}$, while $(C_j)_{a+w-j', a+w}$ is a bounded sum of products of $j$ and $j'-1$ first-step factors of degree $\le \boldsymbol{M}'$ and coeff norm $\le 2 e^{L'}$. Multiplying $j'-1$ first-step factors of degrees $\le \boldsymbol{M}'$ and one entry of $g$ of degree $\le (w-j')\boldsymbol{M}$ accumulates a convolution factor of at most $O_{s,u}(V_{\boldsymbol{M}}^{j'-1}) \le O_{s,u}(V_{\boldsymbol{M}}^{s-1}) \le V_{\boldsymbol{M}}^{C_s}$, matching IR54's display $C_s b V_{\boldsymbol{M}}^{C_s}\exp(wL - (1 - (s-1)/(8s))L)$ at `:145-146` (with $e^{-3L/4}$ entering in (1) at `:154`). Checking the exponent:
  $$(w - j') L + (j' - 1) L' \le (w - j') L + (j' - 1) r L = w L - L + \frac{j'-1}{8s} L \le w L - \left(1 - \frac{s-1}{8s}\right) L = w L - \frac{7s+1}{8s} L.$$
  Since $\frac{7s+1}{8s} > \frac{7}{8} > \frac{3}{4}$ for every $s \ge 1$, the exponent is strictly $\le w L - \frac{7}{8} L < w L - \frac{3}{4} L$!
- **Boundary strip and union bound (`:146-156`):** A shift of magnitude $\le \Delta_w$ on a single coordinate in $[-\lfloor e^{wL}\rfloor, \lfloor e^{wL}\rfloor]$ leaves at most $2 \Delta_w / (2\lfloor e^{wL}\rfloor + 1) \le 2 \Delta_w e^{-wL}$ unmatched. Summing over all $\le \sum_{w=1}^s (s+1-w) \prod_\ell (w M_\ell + 1) = O_{s,u}(V_{\boldsymbol{M}})$ coordinates of $g$ multiplies by one additional $V_{\boldsymbol{M}}$ factor, giving unmatched fraction $O_{s,u}(b V_{\boldsymbol{M}}^{s+1} e^{-3L/4})$. This strictly confirms IR54's $V_{\boldsymbol{M}}^{C_s}$ in `:145,154` with explicit exponent $C_s = s + 1$.
  - For the final matching $g u' \leftrightarrow u'$ (`:149`):
    $$(g u' - u')_{a, a+w} = \sum_{j'=1}^w g_{a, a+j'} u'_{a+j', a+w}.$$
    Each term has degree $\le j'\boldsymbol{M} + (w-j')\boldsymbol{M}' \le w\boldsymbol{M}'$ (preserving $\mu(\boldsymbol{M}', L')$!) and coefficient norm bounded by:
    $$V_{j'\boldsymbol{M}} \cdot e^{j' L} \cdot e^{(w-j') L'} \le s^u V_{\boldsymbol{M}} \cdot e^{w L' - j'(L' - L)} \le s^u V_{\boldsymbol{M}} e^{w L' - (L' - L)},$$
    because $j' \ge 1$ and $L' > L$. Union bound over all $O_{s,u}(V_{\boldsymbol{M}'}) = O_{s,u}(V_{\boldsymbol{M}})$ coefficients (since $\boldsymbol{M}' \le r\boldsymbol{M} \implies V_{\boldsymbol{M}'} \le 2^u V_{\boldsymbol{M}}$) yields unmatched fraction $O_{s,u}(V_{\boldsymbol{M}}^2 e^{-(L'-L)})$, again strictly sharper than $V_{\boldsymbol{M}}^{C_s}$ for $C_s = s+1$.
- **Exact match with IR54 Equation (1) (`56-polynomial-masks.md:152-157`):**
  $$\mathrm{leakage} \le C_s\!\left(\sigma + V_{\boldsymbol{M}}^{C_s}\bigl(b e^{-3L/4} + e^{-(L'-L)}\bigr)\right), \qquad h_{\mathrm{row}} \le C_s\frac{q}{\sigma}\bigl(L' + \log(2+b) + K_1\bigr)$$
  (with explicit $C_s = s + 1$ in the volume exponent, and omitting $K_1$ on fixed-degree monomial chains using rational $R_t$).
- **Verification:** Exact multivariate symbolic verification of $C_j$, degree bounds, scaled monomial bounds, coefficient convolution factors, and final matching displacements in `Uniform.py` Suite 2 (230 checks); exceeding $r = 1 + 1/(8s)$ breaks both degree bound and displacement decay (`NC6a`).

---

## 7. Section-by-Section Audit: §6 Common Expansions & Degree Growth

**Source:** `brox/6f2e1535/research/independent/56-polynomial-masks.md:161-196`.

### 7.1 Initial Alphabet Cardinality and $L_-, L_+$ Alignment (`:163-173`)
- Each step-$w$ entry of $\mu(\boldsymbol{M}_0, L)$ has $\prod_{\ell=1}^u (w M_0 + 1) = (w M_0 + 1)^u$ integer coefficients in $[-\lfloor e^{wL}\rfloor, \lfloor e^{wL}\rfloor]$. For $L \ge 1$, $2\lfloor e^{wL}\rfloor + 1 \le 3 e^{wL} < e^{(w+2)L}$, so
  $$\log \#\mu(\boldsymbol{M}_0, L) \le \sum_{w=1}^s (s+1-w)(w M_0 + 1)^u (w + 2) L = C_s^\circ L.$$
  Note that $C_s^\circ$ grows like $M_0^u = (32s)^u$, hence is $O_{s,u}(1)$ ONLY for **fixed $u$** (falsified for growing $u$ in `NC2a`).
- Setting $L_- = B / (2 C_s^\circ)$ (requiring $B \ge 2 C_s^\circ$ so $L_- \ge 1$) gives $\log \#\mu(\boldsymbol{M}_0, L_-) \le B/2 < B$.
- Setting $L_+ = c_+ B = r^{j_+} L_-$ with $c_+ = r^{j_+}/(2 C_s^\circ)$ makes $L_+$ an exact grid point of $L_- r^j$, and $\log \#\mu(\boldsymbol{M}_0, L_+) \le C_s^\circ c_+ B \le C_{\mathrm{mask}} B$.
- With $\sigma_L = e^{-\epsilon_s L} + e^{-\epsilon_s L_1} \sqrt{L / L_{\mathrm{end}}}$ ($\epsilon_s = 1/(1000s)$), we have $b = \lceil L_0 q / (\sigma_L \lfloor \sigma_L q \rfloor) \rceil \ll_s \sigma_L^{-2} \ll_s e^{2\epsilon_s L}$. Along the geometric chain $L = L_1 r^j \le L_{\mathrm{end}}$:
  - $\sum \sigma_L = \sum e^{-\epsilon_s L_1 r^j} + e^{-\epsilon_s L_1} \sum \sqrt{L / L_{\mathrm{end}}} \ll_{s,u} e^{-\epsilon_s L_1}$ because $r^{-1/2} < 1$ makes the square-root sum geometric!
  - Strip terms: $b e^{-3L/4} \ll_s e^{-(3/4 - 2\epsilon_s)L} \le e^{-L/2}$, and $e^{-(L'-L)} = e^{-L/(8s)}$, both decaying faster than $e^{-\epsilon_s L}$ since $\epsilon_s = 1/(1000s) \ll 1/(8s)$.
  - Row-sum height: $L' / \sigma_L \le L' / (e^{-\epsilon_s L_1}\sqrt{L/L_{\mathrm{end}}}) = r e^{\epsilon_s L_1} \sqrt{L L_{\mathrm{end}}}$, whose geometric sum over $L \le L_{\mathrm{end}}$ is $\ll_s e^{\epsilon_s L_1} L_{\mathrm{end}}$! Thus total row height is $\le C_s e^{\epsilon_s L_1} q L_{\mathrm{end}}$ (`:173`), independent of $K_1$ on fixed-degree monomial chains.
  - Choosing $\lambda = \epsilon_s / (4 C_s^\circ)$ gives $e^{-\epsilon_s L_-} = e^{-2\lambda B}$, so the leakage of $P_0$ ($L_- \to L_+$) is $\le C_{s,u} e^{-2\lambda B} \le e^{-\lambda B}$ for large $B$. Choosing $j_+$ so that $\epsilon_s c_+ = \epsilon_s r^{j_+}/(2 C_s^\circ) \ge \kappa + 4$ gives leakage $\le e^{-(\kappa+3)B}$ from $L_+$ for large $B$.

### 7.2 Degree Growth Schedule and Why $W^2$ in $L^\sharp$ Is Essential (`:175-196`)
- Starting from $\boldsymbol{M}_0 = (M_0, \ldots, M_0)$ at scale $L^\sharp = C_{s,B}(K_1 + W^2)$ (first reached from $L_+$ via a fixed-degree monomial chain at cost $O_B(q L^\sharp)$, since $e^{\epsilon_s L_+} = O_B(1)$), update $M_\ell \mapsto \min(m_\ell, \lfloor r M_\ell \rfloor)$ until $\boldsymbol{M}_l = \boldsymbol{m}$.
- **Step count $l$ (`:181,260`):** Since $M_\ell \ge M_0 = 32s$, every non-final step satisfies $\lfloor r M_\ell \rfloor > r M_\ell - 1 = M_\ell + M_\ell/(8s) - 1$. Using $M_\ell \ge 32s$:
  $$\frac{1 + \lfloor r M_\ell \rfloor}{1 + M_\ell} \ge \frac{M_\ell + M_\ell/(8s)}{1 + M_\ell} = 1 + \frac{M_\ell/(8s) - 1}{1 + M_\ell} \ge 1 + \frac{3}{32s + 1} > 1 + \frac{1}{16s},$$
  and in fact strictly $> 1 + 1/(16s)$ for all $s \ge 1$! (Note: $32s/(8s) - 1 = 3$, and $3/(32s+1) > 1/(16s) \iff 48s > 32s + 1 \iff 16s > 1$, always true!)
  Since $\log(1 + 1/(16s)) > 1/(17s)$ for $s \ge 2$ (exact check: $(1 + 1/(16s))^{17s} > e$ verified in `Uniform.py` Suite 3), we have $l \le 17s \log V_{\boldsymbol{m}} < 17s W$, and the box volumes sum geometrically:
  $$\sum_{j=0}^l V_{\boldsymbol{M}_j} \le V_{\boldsymbol{m}} \sum_{k=0}^\infty \left(1 + \frac{1}{16s}\right)^{-k} + V_{\boldsymbol{m}} = (16s + 2) V_{\boldsymbol{m}}.$$
- **Scale increments (`:177,187`):** Set $L_j = L^\sharp + \frac{j}{8s(l+1)} L^\sharp$ for $0 \le j \le l$. Then $L_l < r L^\sharp$, so $L_{j+1} \le r L_j$ at every step, and
  $$L_{j+1} - L_j = \frac{L^\sharp}{8s(l+1)} = \frac{C_{s,B}(K_1 + W^2)}{8s(l+1)} \ge \frac{C_{s,B} W^2}{8s(17s W + 1)} \ge \frac{C_{s,B}}{144 s^2} W.$$
  With $C_{s,B} \ge \max(L_+, 144 s^2 A_s (B+1))$ (Clarification 10.2), we get $L_{j+1} - L_j \ge A_s (B+1) W \ge A_s (B + W)$ uniformly for $B, W \ge 1$, cleanly dominating the $V_{\boldsymbol{M}}^2 = e^{2(W-1)}$ strip factor in (1)!
  - **Why $W^2$ cannot be dropped:** If one replaced $L^\sharp$ by $C_{s,B}(K_1 + W)$ when $K_1 \asymp W$, then $L_{j+1} - L_j \asymp C_{s,B} W / (s^2 W) = O_{s,B}(1)$ stays bounded as $W \to \infty$, failing to absorb $V_{\boldsymbol{M}}^2 = e^{2W-2}$! Confirmed by Negative Control `NC2b` in `Uniform.py`.
- **Height (2) (`:184,191-196`):** With $\sigma_{\mathrm{deg}} = (C_s'(l+1))^{-1} e^{-(\kappa+4)B}$ (`:184`), each of the $l$ steps has $1/\sigma_{\mathrm{deg}} = O_B(l+1)$ and step height $O_B(q (l+1)(L^\sharp + B + \log(2+l) + K_1)) = O_B(q (l+1) L^\sharp)$. Summing over $l$ steps gives
  $$h_{\mathrm{row}} \le O_B\!\bigl(q L^\sharp (l+1)^2\bigr) = O_B\!\bigl(q (K_1 + W^2) W^2\bigr) = O_B(q \mathfrak{C}).$$
  Hermite admissibility requires $\sigma_{\mathrm{deg}} q \ge 1$; since $q \ge H/(2\gamma n)$ and $l + 1 \ll_s W \le \mathfrak{C}^{1/4} = o(H)$, $q/W \to \infty$ holds with vast margin.

---

## 8. Section-by-Section Audit: §7 Large Scales, Taylor Correction, Repair, Shared Kernel

**Source:** `brox/6f2e1535/research/independent/56-polynomial-masks.md:197-242`; cross-checked against `[V]` Lemma 4.2 & (4.5)–(4.9) (`supplement/vojta-2026.pdf` pp. 19–22), `[W]` Lemma 7.3 (`supplement/abc-2026.pdf` pp. 34–35), and IR53 §3 & §9 (`55-uniform-obstruction.md:75-83,327-336`).

### 8.1 Large Scales and Encoded Labels (`:199-218`)
- $L_A = L_l < r L^\sharp = O_{s,B}(K_1 + W^2) = o(H)$ since $H/\mathfrak{C} \to \infty$ and $\mathfrak{C} \ge K_1 + W^2$.
- On the fresh geometric grid $L_A r^j$ (`:199`), $L_{\mathrm{sk}}, L_b, L_{\mathrm{end}}$ are the first grid points at least $e^{-388 X_0} H$, $e^{-300 X_0} H$, and $10 H/k$ respectively, giving $L_A < L_{\mathrm{sk}} \le L_b/2 < L_{\mathrm{end}}$ for large $H/\mathfrak{C}$ (with $L_{\mathrm{end}}/L_{\mathrm{sk}} \le r (10/k) e^{388 X_0} \le e^{500 X_0}$ as used in `:208`).
- **Anchor $L_+$ in $\sigma_L$ (`:208`):** Using $\sigma_L = e^{-\epsilon_s L} + e^{-\epsilon_s L_+}\sqrt{L/L_{\mathrm{end,path}}}$ (with $L_+$, NOT $L_A$ or $L_{\mathrm{sk}}$!) keeps the height prefactor $e^{\epsilon_s L_+} = O_B(1)$, while the strip terms start at $L \ge L_A \gg_{s,B} K_1 + W$, absorbing all $V_{\boldsymbol{m}}^{C_s}$ factors. Adding $e^{-X_0}$ on the skeleton only costs $O_s(X_0 e^{-X_0})$ because $L_{\mathrm{end}}/L_{\mathrm{sk}} \le e^{500 X_0}$ bounds the skeleton step count by $\log_r(e^{500 X_0}) = O_s(X_0)$.
- **Node count $b$ independent of $T$ (`:106,208`):** At any scale $L$ on a path ending at $L_{\mathrm{end,path}}$, the second term of $\sigma_L$ guarantees $\sigma_L \ge e^{-\epsilon_s L_+} \sqrt{L_A / L_{\mathrm{end}}} \gg_{s,B} H^{-1/2}$ (since $L_A \ge 1$ and $L_{\mathrm{end}} \ll H$). Thus $\sigma_L$ never decays exponentially in $L$; instead $\nu = \lfloor \sigma_L q \rfloor \ge \frac{3}{4} \sigma_L q$ and $b = \lceil L_0 q / (\sigma_L \nu) \rceil \ll_s \sigma_L^{-2} \ll_{s,B} H$, so $\log b = O_{s,B}(1 + \log H)$, **strictly independent of $T$**. Every simulation prime $\ell \in [e^{-400 X_0} H, e^{-399 X_0} H]$ satisfies $\log \ell \ge e^{-400 X_0} H \gg O_{s,B}(1 + \log H) = \log b$ for large $H$, so $\ell > b$ holds unconditionally no matter how large $T$ is.
- **Encoded labels (`:201-206`):** From IR53 §2 (`55-uniform-obstruction.md:44-48`), target $|y_{*j}|_\square \le e^{2H/k}$ and helper $|y_{ij}|_\square \le \exp(e^{-390 X_0} H)$ give $\log^+ |C(y_{*j})|_c \le K_0 + 2H/k \le 3H/k$ and $\log^+ |C(y_{ij})|_c \le K_0 + e^{-390 X_0} H \le e^{-389 X_0} H$ (since $K_0 \le K_1 = o(H)$). Because $y_{ij} \equiv y_{*j} \pmod{\ell^s \mathcal{O}_F}$ and $C$ is $\mathbf{Z}$-additive, $C(y_{ij}) \equiv C(y_{*j}) \pmod{\ell^s A}$ holds coefficientwise.
- **Target central shift (`:210`):** Shift size $\le e^{3H/k}$ inside step-$s$ box $\mu(\boldsymbol{m}, L_{\mathrm{end}})$ of radius $\ge e^{10 s H/k}$ gives boundary loss $C V_{\boldsymbol{m}} \exp(3H/k - s L_{\mathrm{end}}) \le C V_{\boldsymbol{m}} \exp((3 - 10s)H/k) \le C V_{\boldsymbol{m}} e^{-17 H/k} = o(1)$ (since $s \ge 2$ and $W = o(H)$).

### 8.2 Taylor Correction After Evaluation (`:220-234`)
- For a helper move $t \in A$ congruent to $t_0 \in A$ modulo $\ell A$, set $\delta = \phi(t_0 - t) \in \ell \mathcal{O}_F$ and $b_s = \lfloor e^{-10 X_0} T \rfloor$ (`:220`).
- Apply IR53 §3 (`55-uniform-obstruction.md:75-83`, balanced representatives modulo $\ell^{b_s}$ in $\mathcal{O}_F$) to $\delta^u \in \ell^u \mathcal{O}_F$ for $0 \le u < b_s$: take $c_0 = 1$, and for $1 \le u < b_s$ take $c_u \in \mathcal{O}_F$ with $c_u \equiv \delta^u \pmod{\ell^{b_s} \mathcal{O}_F}$ and $|c_u|_\square \le d^2 e^{5\delta_F/2} \ell^{b_s}$.
- Define $\widetilde{R}_t = \sum_{u < b_s} c_u [Z^u] R_{\phi(t) + Z}$ (`:223`), replacing $(j + \phi(t) + U)^k$ by $\sum_{u=0}^{b_s - 1} \binom{k}{u} c_u (j + \phi(t) + U)^{k-u}$.
  - **Unitriangularity (`:226`):** Because $c_0 = 1$, the map $U^k \mapsto \sum_{u=0}^{\min(k, b_s-1)} \binom{k}{u} c_u U^{k-u}$ is upper-triangular with $1$'s on the diagonal in monomial coordinates ($\det \widetilde{R}_t = \det R_{\phi(t)} = 1$, invertible over $F$ and over $\mathcal{O}_{F,(\ell)}$ for $\ell > b$).
  - **Congruence mod $\ell^{b_s}$ (`:226`):** Since $c_u \equiv \delta^u \pmod{\ell^{b_s}}$ for $0 \le u < b_s$ and $\delta^u \in \ell^{b_s} \mathcal{O}_F$ for $u \ge b_s$ (because $\ell \mid \delta$), we have
    $$\sum_{u=0}^{b_s-1} \binom{k}{u} c_u (j + \phi(t) + U)^{k-u} \equiv \sum_{u=0}^k \binom{k}{u} \delta^u (j + \phi(t) + U)^{k-u} = (j + \phi(t_0) + U)^k \pmod{\ell^{b_s}\mathcal{O}_F}.$$
    Applying the $\mathcal{O}_{F,(\ell)}$-integral matrix $\Phi^{-1}$ (valid since $\ell > b$) yields $\widetilde{R}_t \equiv R_{\phi(t_0)} \pmod{\ell^{b_s} \mathcal{O}_{F,(\ell)}}$ at **every** place above $\ell$.
  - **Row identity and rank bound (`:226`, `[V]` Lemma 4.2 p. 22):** Using
    $$\frac{1}{j!} \frac{d^j}{dU^j} \sum_{u=0}^{b_s-1} \binom{k}{u} c_u (j_0 + \phi(t) + U)^{k-u} = \sum_{u=0}^{b_s-1} c_u \binom{j+u}{u} \frac{1}{(j+u)!}\frac{d^{j+u}}{dU^{j+u}} (j_0 + \phi(t) + U)^k,$$
    for every $0 \le j < \nu - b_s$, row $(j_0, j)$ of $\widetilde{R}_t$ equals $\sum_{u=0}^{b_s-1} c_u \binom{j+u}{u} \cdot \mathrm{row}(R_{\phi(t)}, (j_0, j+u))$. Because the output packet section $F^+_{j_0}$ is constant across multiplicity rows $0 \le j < \nu$ within node $j_0$, the identical linear relation holds on the discrepancy rows. Only the last $b_s$ rows at each node can add rank, contributing relative leakage at most
    $$C_{\mathrm{dim}} \frac{b_s}{\nu} \le C_{\mathrm{dim}} \frac{e^{-10 X_0} T}{\frac{3}{4} e^{-X_0} q} \le \frac{8}{3} C_{\mathrm{dim}} \gamma n e^{-9 X_0} \le e^{-8 X_0}$$
    for large $n$ (using $\nu = \lfloor \sigma q \rfloor \ge \frac{3}{4}\sigma q \ge \frac{3}{4} e^{-X_0} q$ and $T \le 2\gamma n q$; $q$ and $T$ cancel completely!).
  - **Joint row height (3) (`:106,228-234`):** Equation (3) reads
    $$O_s\!\left((q/\sigma)\bigl(\log(2+b) + K_1 + \log^+\max|t|_c\bigr) + K_1 + b_s \log \ell_{\max}\right).$$
    Subtle check on $\log(b\nu)$ (`:233`): although $\nu = \lfloor \sigma q \rfloor$ grows with $T$, $\log(b\nu) = \log b + \log\nu \le \log b + \sigma q \le \log b + q/\sigma$ for all $q \ge 1, \sigma \le 1$, so $\log(b\nu)$ is unconditionally absorbed into $O((q/\sigma)\log(2+b))$ for arbitrarily large $T$. Also $\log|\phi(t)|_\square \le K_1 + \log^+|t|_c$, and $\log|c_u|_\square \le \frac{5}{2}\delta_F + 2\log d + b_s \log \ell_{\max} \le O(K_1) + b_s \log \ell_{\max}$ enters additively (not multiplied by $q/\sigma$).
- **Verification:** Exact quadratic-field Hermite matrix $\Phi^{-1}$, $R_t$, $R_{t_0}$, $\widetilde{R}_t$, unitriangularity ($\det = 1$), congruence $\widetilde{R}_t \equiv R_{t_0} \pmod{\ell^{b_s}}$, and exact row identities for $j + b_s \le \nu$ verified in `Uniform.py` Suite 4 (and independently replayed via Brox's `check_masks.py`: 9,600 Taylor congruences, 7,200 row identities).

### 8.3 Polynomial Repair with Original Degree Limits (`:235-240`)
- Given $u_0 \equiv v_0 \pmod{\ell^s A}$ in the skeleton box $\mu(\boldsymbol{m}, L_{\mathrm{sk}})$, the quotient $u_0^{-1} v_0 \equiv I \pmod{\ell^s A}$ has step-$w$ entries of degree $\le w\boldsymbol{m}$ divisible coefficientwise by $\ell^s$.
- Dividing a step-$w$ entry by $\ell^{w-1}$ leaves a polynomial $Q$ of degree $\le w\boldsymbol{m}$ still divisible by $\ell^{s - w + 1}$, hence divisible by $\ell$ (since $w \le s$).
- **Why monomial block splitting is mandatory here (unlike over $\mathbf{Z}$):** Over $\mathbf{Z}$, $Q$ has degree $0$, so one product $(\ell, \ldots, \ell, Q)$ suffices. Over $A = \mathbf{Z}[X_1, \ldots, X_u]$, $Q$ has degree $\le w\boldsymbol{m}$, exceeding the first-step limit $\boldsymbol{m}$ (`NC4` fails). Splitting $Q$ into $w^u$ monomial blocks as in §4 (without base-$b_L$ digit splitting!) writes $Q$ as a sum of $w^u$ products $f_1 \cdots f_w$ with $\deg f_r \le \boldsymbol{m}$ and $\ell \mid f_w$; multiplying each of $f_1, \ldots, f_{w-1}$ by $\ell$ produces $w^u$ products of $w$ polynomials **all** of degree $\le \boldsymbol{m}$ and **all** divisible by $\ell$!
- **Why $\ell^s$ cannot be weakened to $\ell^{s-1}$:** For $w = s$, dividing by $\ell^{s-1}$ leaves a quotient not divisible by $\ell$ (`NC5a` fails), breaking the Taylor-correction requirement $t \equiv 0 \pmod{\ell A}$.
- **Intermediate sizes & buffer conjugation (`:235-239`):** Total repair moves $\le U_{s,u}^{\mathrm{rep}} = \sum_{w=1}^s (s+1-w) w^u (3\cdot 2^{w-1} - 2) = O_{s,u}(1)$. Since $L_{\mathrm{sk}} \le r e^{-388 X_0} H$ and $\log \ell \le e^{-399 X_0} H$, the replaced endpoint masks have log coeff sizes $\le e^{-380 X_0} H$ (`:235`) and all intermediate masks $u'$ and shifts have log coeff norm $\le e^{-370 X_0} H \ll L_b/2$ (since $L_b \ge e^{-300 X_0} H$). Inserting and removing $e_i(j)$ inside the buffer $\mu(\boldsymbol{m}, L_b)$ via $h' \mapsto h' u' e_i(j) (u')^{-1}$ preserves degree $\le w\boldsymbol{m}$ (since $\deg u' \le w\boldsymbol{m}$ and $\deg e_i(j) = 0$) and has log coeff displacement $< L_b/2$, giving unmatched fraction $O_{s,u}(\exp(C_s W - L_b/2)) = o(1)$.
- **Exact congruence on the unmatched boundary (`:239`):** Completing the partial permutation to an arbitrary bijection $\Pi$ and applying $\Pi^{-1}$ at removal gives $\Pi^{-1} \widetilde{R}_t \Pi$. Since $\widetilde{R}_t \equiv R_0 = I \pmod{\ell^{b_s}}$, conjugation by **any** permutation matrix $\Pi$ satisfies $\Pi^{-1} \widetilde{R}_t \Pi \equiv \Pi^{-1} I \Pi = I \pmod{\ell^{b_s}}$, preserving congruence even on unmatched indices! Verified in `Uniform.py` Suite 4.

### 8.4 Shared Input Kernel & 9-Piece Leakage Budget (`:241`)
- Every label-channel transport factors as $R_{ij} = Q_{ij} P_0$, where $P_0 \in \mathrm{GL}_D(\mathbf{Q})$ is the common fixed-degree expansion from $L_-$ to $L_+$ (identical for all labels $i$ and all channels $j$ within a channel size class, or shared per channel; IR53 §9 requires a single shared kernel across labels $i$ for fixed channel $j$, `55-uniform-obstruction.md:330-332`).
- Following `[V]` (4.5)–(4.8) (`supplement/vojta-2026.pdf` pp. 19–21):
  $$\Delta_{z_{ij}, x}(Q_{ij} P_0) = \underbrace{(Q_{ij} \otimes I_V) \Delta_{y,x}(P_0)}_{E_{ij}} + \underbrace{\Delta_{z_{ij}, y}(Q_{ij}) (P_0 \otimes I_{b_{\mathrm{pkt}}})}_{E'_{ij}}.$$
  - Since $Q_{ij}$ is invertible (in fact unitriangular/invertible over $\mathbf{F}_p$ at good primes), $\ker E_{ij} = \ker \Delta_{y,x}(P_0)$ is **independent of $i$**, so $\bigcap_i \ker E_{ij} = \ker \Delta_{y,x}(P_0)$ has relative codimension $\le \operatorname{rank} \Delta_{y,x}(P_0)/(D b_{\mathrm{pkt}}) \le e^{-\lambda B}$. (Dropping the common $P_0$ breaks this immediately: `NC1` in `Uniform.py`.)
  - Since $P_0$ is invertible, $\operatorname{rank} E'_{ij} = \operatorname{rank} \Delta_{z_{ij}, y}(Q_{ij})$.
- **Exact 9-piece leakage sum for $Q_{ij}$ (`:213-218,241`):**
  - Common expansion after $P_0$: $L_+ \to L^\sharp$ ($\le e^{-(\kappa+3)B}$) and degree growth $L^\sharp \to L_A$ ($\le e^{-(\kappa+3)B}$).
  - Route (`:213-216`): $\mu_{L_A} \to \mu_{L_b}$ ($\le e^{-(\kappa+2)B}$); buffer matching $\mu_{L_b} \to \omega$ ($O_s(\exp(C_s W - L_b/2)) = o(1)$); middle block $\omega \to \tau_i \omega$ consisting of forward skeleton $\mu_{L_{\mathrm{sk}}} \to \mu_{L_{\mathrm{end}}}$ ($\le e^{-(\kappa+2)B} + O_s(X_0 e^{-X_0})$), target shift ($o(1)$), reverse skeleton $\mu_{L_{\mathrm{end}}} \to \mu_{L_{\mathrm{sk}}}$ ($\le e^{-(\kappa+2)B} + O_s(X_0 e^{-X_0})$), and on helpers the Taylor-corrected repair ($O_s(X_0 e^{-X_0}) + o(1)$); buffer unmatching $\tau_i\omega \to \tau_i\mu_{L_b}$ ($o(1)$); and $\tau_i\mu_{L_b} \to \tau_i\mu_{L_A}$ ($\le e^{-(\kappa+2)B}$).
  - Reversed translated common expansion (`:218`): degree shrink $\tau_i \mu_{L_A} \to \tau_i \mu_{L^\sharp}$ ($\le e^{-(\kappa+3)B}$) and fixed-degree shrink $\tau_i \mu_{L^\sharp} \to \tau_i \mu_{L_+}$ ($\le e^{-(\kappa+3)B}$).
  - Summing the 8 $B$-dependent paths gives
    $$4 e^{-(\kappa+3)B} + 4 e^{-(\kappa+2)B} = \bigl(4 e^{-3B} + 4 e^{-2B}\bigr) e^{-\kappa B}.$$
    For every $B \ge 1$, $4 e^{-3} + 4 e^{-2} < 0.741 < 1$ (and for $B \ge 2$, $< 0.084$); verified with exact rational Taylor bounds in `Uniform.py` Suite 3. For large $n$ and $H/\mathfrak{C}$, the remaining $O_s(X_0 e^{-X_0}) + o(1)$ fits easily inside the remaining $> 0.25 e^{-\kappa B}$ headroom (since $X_0 = n B \gg \kappa B$ once $n > 2\kappa$).

---

## 9. Section-by-Section Audit: §8 Heights and List Sizes, §9 Field Presentation, §1 & §10

### 9.1 §8 Heights and List Sizes (`56-polynomial-masks.md:243-267`)
- **Channel height summation:** Summing $q \le T / (\gamma n)$ across $n$ channels uses $\sum q \le T/\gamma = O_s(T)$.
- **Target joint height (`:247-251`):** Common path through $L_A$ costs $O_B(q \mathfrak{C})$; large-scale paths cost $O_B(q L_{\mathrm{end}}) = O_B(q H/k)$; buffer costs $O_B(q L_b)$. Summing over channels gives $O_B(T(\mathfrak{C} + L_b + H/k))$. Fixing $k$ large in terms of $(B, \zeta)$, then $n$ large (making $L_b \le r e^{-300 X_0} H \ll H/k$, matching `:199`), then $H/\mathfrak{C}$ large yields $\le \zeta T H / 4$, matching IR53 §9 (`55-uniform-obstruction.md:327`).
- **Helper joint height (`:251-256`):** Common paths through the buffer give $O_B(T(\mathfrak{C} + L_b))$. Middle layers (skeleton + repair, $O_s(X_0)$ layers) apply (3) (`:229-230`) with $\sigma \ge e^{-X_0}$, $\log(2+b) = O_s(1 + X_0)$, and $\log^+\max|t|_c \le e^{-370 X_0} H$. Because $b_s \log \ell_{\max}$ enters (3) additively (not multiplied by $q/\sigma$), summing (3) over $O_s(X_0)$ layers and $n$ channels gives $O_s(X_0 n b_s \log \ell_{\max}) + O_s(T X_0 e^{X_0} e^{-370 X_0} H) \le O_s(T X_0 n e^{-409 X_0} H) + O_s(T X_0 e^{-369 X_0} H)$ (using $b_s \le e^{-10 X_0} T$ and $\log \ell_{\max} \le e^{-399 X_0} H$). Since $n \le X_0 \ll e^{40 X_0}$ (Clarification 10.3), the total helper joint height is strictly $\le O_B(T(\mathfrak{C} + L_b)) + O_s(T X_0 e^{-369 X_0} H) \le e^{-200 X_0} T H$ for large $n$ and $H/\mathfrak{C}$.
- **List length $D$ (`:257-267`):**
  - Box sizes across all scales satisfy $\log \#\mu(\boldsymbol{M}, L) \ll_{s,u} V_{\boldsymbol{M}} L$. Because $V_{\boldsymbol{M}_j}$ sums geometrically to $\le (16s+2)V_{\boldsymbol{m}}$, the total log product of all distinct mask boxes across all scales is $O_{s,u,B}(V_{\boldsymbol{m}} H)$.
  - Hermite node-multiplicity repetitions across $O_s(1 + \log H + W)$ layers contribute $O_s((1 + \log H + W)\log(b\nu)) = O_{s,u,B,n}((1 + \log H + W)(1 + \log T + \log H))$ (because $\log b = O_{s,B}(1+\log H)$ and $\log \nu \le \log(q+1) \le \log(T+1)$).
  - Dividing by $TH$:
    $$\frac{\log D}{TH} \ll_{s,u,B,n} \frac{V_{\boldsymbol{m}} H}{TH} + \frac{(1 + \log H + W)(1 + \log T + \log H)}{TH} \le \frac{1}{H} + \frac{(1 + \log H + W)(1 + \log H)}{H} + \frac{(1+\log H+W)\log T}{TH} \to 0,$$
    using **both** $T \ge H V_{\boldsymbol{m}}$ (so $V_{\boldsymbol{m}}/T \le 1/H \to 0$) and $W = o(H)$ (since $\mathfrak{C} \ge W^4$ and $H/\mathfrak{C} \to \infty$ gives $W \le \mathfrak{C}^{1/4} = o(H^{1/4})$!). Also $\log T / T \to 0$ cleanly handles arbitrarily large $T$. Thus $\log(r D) = o(TH)$ holds as required by IR53 §9 (`55-uniform-obstruction.md:322`).

### 9.2 §9 Field Presentation with Separate Degree Bounds (`56-polynomial-masks.md:269-306`)
Let $F/K/\mathbf{Q}$ with $[F:K] = h$, $[K:\mathbf{Q}] = d_K$, $d = h d_K$, $K$ spanned over $\mathbf{Q}$ by $\prod_{i=1}^t \alpha_i^{I_i}$ ($0 \le I_i \le m_i$, $m_i \ge 1$, $\alpha_i \in \mathcal{O}_K$; $t=0, K=\mathbf{Q}$ for an empty list, `:25`), $B_K = \sum_{i=1}^t m_i h_\square(\alpha_i)$, $L = 1 + \log(2d) + \sum_{i=1}^t \log(1 + m_i)$ (`:28-29`), $b_i = m_i$, and $v = \lceil h^{1/a} \rceil$ (`:271`).

1. **Base-$(v+1)$ Vandermonde encoding (`:271-278`):**
   - Since $v = \lceil h^{1/a} \rceil \ge 1$, we always have $(v+1)^a > h$ (including at $h = 1$, where $v = 1$, $v+1 = 2$, and the single monomial $1$ already spans $F = K$; taking $\beta_i = 0$ also works trivially, verified in `Uniform.py` Suite 6 Case 2).
   - For general $h \ge 1$, the $h$ base-$(v+1)$ digit vectors of $0, \ldots, h-1$ give $h$ monomials of separate degree $\le v$ in $\beta_1, \ldots, \beta_a$. Evaluating at $x_{j,i} = j^{(v+1)^{i-1}}$ for $j = 0, \ldots, h-1$ evaluates the $m$-th monomial (with base-$(v+1)$ digits $d_0, \ldots, d_{a-1}$) to $\prod_i j^{d_i (v+1)^i} = j^m$, producing the $h \times h$ Vandermonde determinant $\prod_{0 \le r < s < h} (s - r) \ne 0$.
   - The determinant has degree $\le h v$ in each integer coordinate coefficient of the integral basis (house $\le d e^{2\delta_F}$, IR52 §2 `54-field-interpolation.md:20-35`). By multivariate polynomial nonvanishing on $\{0, \ldots, hv\}^d$, there exist $\beta_1, \ldots, \beta_a \in \mathcal{O}_F$ spanning $F/K$ via those $h$ monomials with
     $$|\beta_i|_\square \le d \cdot (hv) \cdot d e^{2\delta_F} \implies h_\square(\beta_i) \le 2\log d + \log(hv) + 2\delta_F \le 4\log(2d) + 2\delta_F$$
     (since $v = \lceil h^{1/a} \rceil \le h \le d$, so $hv \le d^2$). Verified explicitly in `Uniform.py` Suite 6.
2. **Separate-degree Minkowski relations & tangent test (`:280-293`):**
   - Set $u = t + a$, $\xi = (\alpha_1, \ldots, \alpha_t, \beta_1, \ldots, \beta_a)$, $\boldsymbol{b} = (b_1, \ldots, b_t, v, \ldots, v)$, and $\boldsymbol{D} = 2\boldsymbol{b} + \boldsymbol{1}$.
   - Note $N = \prod_{\ell=1}^u (1 + D_\ell) = \prod_{i=1}^t (2 b_i + 2) \cdot (2v + 2)^a \ge 2^u \prod_{i=1}^t (b_i + 1) \cdot (v+1)^a \ge 2^u d \ge 2d$ (strictly $> 2d$ since $(v+1)^a > h$ for $v = \lceil h^{1/a} \rceil \ge 1$).
   - Check $R = \sum_\ell D_\ell h_\square(\xi_\ell) \ll_{a,t} B_K + h^{1/a}\mathcal{L}_F$ (`:285-287`): for each $\alpha_i$, $D_i = 2 b_i + 1 = 2 m_i + 1 \le 3 m_i$ holds **critically because $m_i \ge 1$** (`56-polynomial-masks.md:25`)! If $m_i = 0$ were permitted with large $h_\square(\alpha_i)$, $B_K$ would vanish while $m_\ell = \max(M_0, u D_\ell) \ge M_0$ would inject $32s \cdot h_\square(\alpha_i)$ into $K_1$. Confirmed by Negative Control `NC6b` in `Uniform.py`.
   - Minkowski central section (`:290`, IR52 (4) `54-field-interpolation.md:62-92`): $N - d$ successive minima of the integer kernel of $\phi$ on $\mathbf{Z}^N$ have product $\le M^d$ where $M = \sqrt{2} N e^R$. Since every nonzero integer vector has sup-norm $\ge 1$, fewer than $d$ minima exceed $M$, so the kernel vectors of sup-norm $\le M$ span a subspace of codimension $< 2d$ in $\mathbf{Q}^N$.
   - Tangent test (`:292`): Because the monomials in $\boldsymbol{b}$ span $F$, for each embedding $\sigma : F \hookrightarrow \mathbf{C}$ there is a cardinal polynomial $L_\sigma$ of separate degree $\le \boldsymbol{b}$ with $L_\sigma(\sigma(\xi)) = 1$ and $L_\sigma(\sigma'(\xi)) = 0$ ($\sigma' \ne \sigma$). For any nonzero tangent direction $v_\sigma \in \mathbf{C}^u$, let $\Lambda_\sigma(X)$ be a linear form vanishing at $\sigma(\xi)$ with directional derivative $1$ along $v_\sigma$. Both $L_\sigma^2$ and $L_\sigma^2 \Lambda_\sigma$ have separate degree $\le 2\boldsymbol{b} + \boldsymbol{1} = \boldsymbol{D}$, vanish to order $2$ at all $\sigma'(\xi)$ ($\sigma' \ne \sigma$), and give independent values and directional derivatives at $\sigma(\xi)$ (subtracting $2(\nabla L_\sigma(\sigma(\xi)) \cdot v_\sigma) L_\sigma^2 \Lambda_\sigma$ from $L_\sigma^2$ gives pure value $1$ and directional derivative $0$). Hence the evaluation + directional-derivative map $\mathbf{C}^N \to \mathbf{C}^{2d}$ is surjective of rank $2d$, so its kernel has codimension $2d$ and cannot contain the space of small relations (codimension $< 2d$). Therefore gradients of relations with $|P|_c \le M$ span $F^u$ at $\xi$, yielding $u$ relations $P_1, \ldots, P_u$ with nonzero Jacobian determinant $\tau = \det(\partial_{X_j} P_i(\xi)) \in \mathcal{O}_F \setminus \{0\}$.
3. **Divided-difference determinant $B(X, Y)$ and encoding $C(y)$ (`:294-306`):**
   - Write $P_i(X) - P_i(Y) = \sum_{j=1}^u (X_j - Y_j) Q_{ij}(X, Y)$ with $\deg_X Q_{ij}, \deg_Y Q_{ij} \le \boldsymbol{D}$ and $Q_{ij}(X, X) = \partial_{X_j} P_i(X)$. Put $B(X, Y) = \det(Q_{ij}(X, Y))$, of joint degree $\le u \boldsymbol{D}$ in $(X_\ell, Y_\ell)$.
   - For distinct conjugates $\sigma(\xi) \ne \xi$, $(Q_{ij}(\sigma(\xi), \xi))(\sigma(\xi) - \xi) = 0$ forces $B(\sigma(\xi), \xi) = 0$, while $B(\xi, \xi) = \tau \ne 0$.
   - Thus $C(y) = \mathrm{Tr}_{F/\mathbf{Q}}(y B(X, \xi)) \in A$ has $\deg C(y) \le u\boldsymbol{D}$, is $\mathbf{Z}$-additive in $y \in \mathcal{O}_F$, and satisfies $\phi(C(y)) = \sum_\sigma \sigma(y) B(\xi, \sigma(\xi)) = \tau y$.
   - Coefficient norm bound (`:300-304`): Each divided-difference entry $Q_{ij}(X, Y)$ has coefficient sum at most $D_{\max} N M$ before evaluating $Y = \xi$, and evaluation adds at most $e^R$. Taking the $u \times u$ determinant and the trace over $d$ embeddings gives the exact bound $|C(y)|_c \le d\, u!\, (D_{\max} N M)^u e^{uR} |y|_\square$ (`:303`), so $K_0 = \log(d\, u!\, (D_{\max} N M)^u e^{uR}) \ll_{a,t} B_K + h^{1/a}\mathcal{L}_F + L$.
   - Taking $m_\ell = \max(M_0, u D_\ell)$ (`:306`) gives $W = 1 + \log V_{\boldsymbol{m}} \ll_{s,a,t} L$, $K_1 \ll_{s,a,t} B_K + h^{1/a}\mathcal{L}_F + L$, and $\mathfrak{C} = (K_1 + W^2) W^2 \ll_{s,a,t} (B_K + h^{1/a}\mathcal{L}_F + L^2) L^2$, matching (B) (`56-polynomial-masks.md:35-38`).
   - Verified on concrete biquadratic $\mathbf{Q}(\sqrt{2}, \sqrt{3})$ and edge-case $h=1$ fields in `Uniform.py` Suite 6.

### 9.3 §1 & §10 Applications and Passage to Theorem IR54.1 (`56-polynomial-masks.md:15-48,308-324`)
- **General fields (A) (`:21,38`):** Taking $t = 0$ (empty list, $K = \mathbf{Q}$, $u = a$, $B_K = 0$), $h = d$, and fixed $a > 1/\eta$ gives $h^{1/a}\mathcal{L}_F L^2 + L^4 \ll_\eta d^\eta (1 + \delta_F)$ (absorbing fixed powers of $\log(2d)$ into $d^{\eta - 1/a}$).
- **Cyclotomic fields (`:42`):** $K = \mathbf{Q}(\zeta_m)$, $m_1 = m$, $\alpha_1 = \zeta_m$ gives $B_K = 0$. Checking $m \le 2 \varphi(m)^2$: write $m = \prod p^e$; for $p = 2, e \ge 1$, $2^e / (2^{e-1})^2 = 2^{2-e} \le 2$ (equality at $e=1$, i.e. $m=2$); for odd prime $p \ge 3, e \ge 1$, $p^e / ((p-1)p^{e-1})^2 = p / ((p-1)^2 p^{e-1}) \le p/(p-1)^2 \le 3/4 < 1$. Multiplying over primes yields $m/\varphi(m)^2 \le 2$ for ALL $m \ge 1$, verified for $m = 1, \ldots, 5000$ in `Uniform.py` Suite 6! And $\delta_K = \frac{\log|\Delta_K|}{\varphi(m)} \le \log m$ (from $|\Delta_K| = m^{\varphi(m)} \prod_{p \mid m} p^{-\varphi(m)/(p-1)} \le m^{\varphi(m)}$), giving error $O(l_d^4)$ for $F = K$.
- **Pure radical fields (`:43`):** $K = \mathbf{Q}(\alpha)$, $\alpha^m = u$ ($|u| \ge 2$ squarefree, $m \ge 2$). At every prime $p \mid u$, $X^m - u$ is Eisenstein, so $[K:\mathbf{Q}] = m$, $p$ is totally ramified ($e_p = m$), and the local different exponent is $\ge m - 1$ (exact for $p \nmid m$, strictly larger for $p \mid m$). Thus $v_p(\Delta_K) \ge m - 1$, giving
  $$\delta_K = \frac{\log|\Delta_K|}{m} \ge \frac{m-1}{m}\log|u| \ge \frac{1}{2}\log|u| = \frac{1}{2} B_K \implies B_K \le 2\delta_K \le 2\delta_F$$
  (transitivity of the different: $\delta_K \le \delta_F$). Verified via Eisenstein criterion and exact integer discriminant inequalities $|\Delta_K|^2 \ge |u|^m$ on 13 squarefree $(m, u)$ pairs in `Uniform.py` Suite 6a2.
- **§10 Passage to the logarithmic determinant (`:308-321`):** Uses IR48 Theorem IR48.2 (degree-8 extension $F'/F$ with $\delta_{F'} \le \delta_F + O(1)$). Since $K \subset F \subset F'$, the **same** subfield $K$ and monomial spanning list remain valid inside $F'$ with $[F':K] \le 8 [F:K]$, scaling $h^{1/a}$ by at most $8^{1/a} \le 8$ and $\mathcal{L}_{F'}$ by $O(1)$ without requiring $F'$ itself to be cyclotomic or radical. Subject to the external IR47–IR49 / IR53 chain, Theorem IR54.1 follows cleanly.

---

## 10. Four Minor Expository Clarifications (Non-Fatal for Fixed $u$)

1. **Ordering of $c_+$ before $B$ (`56-polynomial-masks.md:208` vs. `:173`):** Line 208 remarks *"increasing $c_+$ if necessary"* to ensure the §7 geometric sums from $L_A$ and $L_{\mathrm{sk}}$ stay below $e^{-(\kappa+2)B}$. Literally increasing $c_+$ *after* choosing $B$ would alter $C_{\mathrm{mask}} = C_s^\circ c_+$ and feed back into $B$. However, the §7 geometric-sum prefactor depends ONLY on $(u, s, a_0)$ (specifically $e^{-\epsilon_s L_+}$ times a geometric sum in $r^{-1/2}$), not on $B$. Collecting the §7 threshold on $c_+$ in Stage 4 alongside the §6 threshold — strictly before fixing $B$ and $C_{\mathrm{mask}}$ — closes the DAG cleanly without changing any bound.
2. **Explicit lower bound on $C_{s,B}$ (`56-polynomial-masks.md:175-187`):** Line 175 sets $L^\sharp = C_{s,B}(K_1 + W^2)$ and line 187 observes that $L_{j+1} - L_j = L^\sharp / (8s(l+1))$ is a large multiple of $B + W$. To guarantee both $L^\sharp \ge L_+$ (for the chain $L_+ \to L^\sharp$) and $L_{j+1} - L_j \ge A_s (B + W)$ uniformly over all $B, W \ge 1$, $C_{s,B}$ should explicitly satisfy $C_{s,B} \ge \max(L_+, 144 s^2 A_s (B+1))$.
3. **Channel factor $n$ in $b_s \log \ell_{\max}$ (`56-polynomial-masks.md:230,254`):** Summing the $b_s \log \ell_{\max}$ term in (3) across $O_s(X_0)$ layers and $n$ channels gives $O_s(X_0 n b_s \log \ell_{\max}) \le O_s(T X_0 n e^{-409 X_0} H)$ (since $b_s \le e^{-10 X_0} T$ and $\log \ell_{\max} \le e^{-399 X_0} H$). Because $n \le X_0 \ll e^{40 X_0}$, this is strictly absorbed into $O_s(T X_0 e^{-369 X_0} H)$ in `:254`.
4. **Local notation reuse in §7 (`56-polynomial-masks.md:224-228`):** The Taylor correction paragraph temporarily reuses $u$ for Taylor order $0 \le u < b_s$ (not the variable count) and $j$ for derivative order $0 \le j < \nu$ (matching `[V]` Lemma 4.2 p. 22). No mathematical ambiguity arises.

---

## 11. Relation to Growing-$u$ Obstructions in `rounds/080/`

IR54 explicitly delimits its scope at `56-polynomial-masks.md:323` (*"Remaining gap"*): the variable count $u = a + t$ must be fixed **before** the proof. The round-80 obstruction notes quantify exactly why:
- **`rounds/080/Hint.md:7-11` (free-polynomial capacity):** Representing every polynomial of degree $\le w\boldsymbol{M}$ as a sum of $k$ products of $w$ polynomials of degree $\le \boldsymbol{M}$ forces $k \ge ((wM+1)/(M+1))^u (1 - o(1))$, exponential in $u$ for $M \ge 1, w \ge 2$ (matching IR54's $w^{u+1}$ word length and `NC2a`).
- **`rounds/080/Contact.md:23-33` (differential obstruction):** Formal mask paths starting from transcendence degree $< u$ cannot reach a formal box with $u$ independent variables without large mismatch; as `Contact.md:33` notes, IR54 includes all $u$ fixed variables in its initial alphabet $\mu(\boldsymbol{M}_0, L_-)$, so IR54 does not violate `Contact.md` (1).
- **`rounds/080/Lattice.md:18-50` & `Split.md:7-60`:** Moving the large-scale transport into the evaluated integral-basis lattice removes the $u$-exponential word length after scale $L_A$, reducing the all-degree problem to two small-alphabet comparisons at $L_A$, which `Split.md:17,44` obstructs for $p$-integral Hermite lines when $d > p^{eM}$ while explicitly leaving IR54's fixed-$u$ deduction intact (`Split.md:44`).

---
