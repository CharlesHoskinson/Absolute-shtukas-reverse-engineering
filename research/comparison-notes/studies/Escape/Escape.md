# Integral-to-Localized Comparisons at Heisenberg Step $s = 2$

---

## Main claim

At Heisenberg step $s = 2$ ($\mathrm{UT}_3$, dimension $e = s(s+1)/2 = 3$), `rounds/080/Split.md:43` observes that the split-prime obstruction `(S)` (`rounds/080/Split.md:17`) vanishes on a single block if one localizes at $p$ (e.g., $v = p$, $t = 1/p$), while explicitly noting that this observation "does not construct the missing comparison." We resolve both directions of this localized-escape question under strict joint denominator charging across all places (non-archimedean and archimedean) and strict simulation integrality at all simulation primes (`IR53 §9:318,322-323,327`, `IR54 §3:102-116`, `rounds/080/Lattice.md:35,41`):

1. **Exact joint Hermite denominator accounting (§2, Lemmas 2.1–2.4)**: For any first-superdiagonal Hermite transport $R_t = \Phi \tau_t \Phi^{-1}$ on $m \ge 2$ nodes of multiplicity $\nu \ge 1$ ($N = m\nu$), the $(0, \nu-1)$ cardinal polynomial entry $C_{0,\nu-1}(t)$ enforces an **unconditional** finite-place lower bound $\|R_t\|_w \ge |t|_w^{m\nu-1}$ at every finite place $w$ with $v_w(t) < 0$ (no $p > m$ condition required), matched by the `[W] Lemma 7.3` upper bound. Consequently, any pole above a simulation prime $\ell \in \mathcal{P}_{\mathrm{sim}}$ immediately violates simulation integrality, and every pole at any split prime $p$ must be charged at weight $n_w (m\nu - 1) \log p$ in $h_{\mathrm{row}}(R^{(l)})$.
2. **Characteristic-zero Galois obstruction (§3, Theorem 1)**: If the initial alphabet $\mathcal{A}_-$ lies in $\mathrm{UT}_3(K)$ for any proper subfield $K \subsetneq F$ (e.g., rational masks $K = \mathbb{Q}$), then no localized first-superdiagonal Hermite-line + permutation path over $F$ can reach $\mu_L(\mathcal{O}_F)$ with small mismatch, even with arbitrary denominators and zero height constraints. Any escape must therefore start from masks generating $F/\mathbb{Q}$.
3. **Explicit verified 7-layer integral-to-localized escape at a single split prime $p$ (§4, Theorem 2)**: Starting from the $A$-scaled integral box $\mu_{L_1}^{(A)} \subset \mathrm{UT}_3(A\mathcal{O}_F, A\mathcal{O}_F, A^2\mathcal{O}_F)$ (for $A = p$ splitting completely, where 100% of initial masks reduce to $I \pmod p$, so $b_{\mathrm{in}} = 0$), an exact 7-move word with integral node step $v = A^2$ and localized shifts $t_l = w_l / A^2 \in \mathcal{O}_F[1/A]$ preserves conjugate-offset closure inside $\mu_{L_1}^{(A)}$, keeps 100% of input and output masks integral in $\mathrm{UT}_3(\mathcal{O}_F)$, reaches the full uniform integral basis box $\mu_{L_2}(\mathcal{O}_F)$ ($L_2 = \frac{3}{2}L_1$, $b_{\mathrm{out}} \to 1$) with exponentially small leakage, satisfies simulation integrality at all $\ell > \max(m, p)$, and fits $O_B(qC)$ for the single-prime test of `rounds/080/Split.md:37` ($\log p \asymp \sqrt{\log d} \ll C$). We also exhibit an asymmetric single-place escape ($v = 1+\sqrt{6}$, $t = 1/(1+\sqrt{6})$ in $\mathbb{Q}(\sqrt{6})$ at $p = 5$) with half the rational pole weight, showing that any sharp lower bound must charge the place average $\overline{\Delta}_p = \frac{1}{d}\sum_{w \mid p} \Delta_w$. However, $\log \#\mu_{L_1}^{(A)} = \Theta(d L_1)$ grows linearly in $d$, failing the $d$-independent alphabet bound $\log M \le B$ of `rounds/080/Lattice.md:41,50`.
4. **Sharp scoped obstruction blocking small-alphabet localized escapes (§5, Theorem 3A–3D)**: For any $K$-layer localized first-superdiagonal Hermite-line + permutation path from $M$ $p$-integral masks to $\mu_L(\mathcal{O}_F)$:
   - A $p$-adic valuation-drop lemma plus Markov weighted pigeonhole over split places forces
     $$\overline{\Delta}_p \log p \;\ge\; \frac{1}{4}\max\!\left(0,\; \frac{\log(d/2)}{3M} - \log p\right)$$
     at every completely split prime $p$ where `(S)` fails (Theorem 3A).
   - Summing Lemma 2.2 over any set $\mathcal{S}$ of such split primes forces a mandatory joint layer row-height lower bound $H_{\mathrm{layers}}(R) \ge \frac{N_{\min}}{4} \sum_{p \in \mathcal{S}} \max(0, \frac{\log(d/2)}{3M} - \log p)$ with $N_{\min} = \min_l(m_l \nu_l - 1) \gg_s q$ (Theorem 3B).
   - Constructing explicit multi-split multiquadratic fields $F_r = \mathbb{Q}(\sqrt{a_1}, \dots, \sqrt{a_r})$ of degree $d_r = 2^r$ via an $\mathbb{F}_2$-kernel of Legendre symbols (with all ramified primes $q_j \equiv 1 \pmod 4$, giving tame ramification and exact root-discriminant bound $\delta_{F_r} \le \frac{1}{2}\sum_{j=1}^{s+r}\log q_j$) forces
     $$\frac{H_{\mathrm{layers}}(R)}{q \cdot C_\alpha(F_r)} \;=\; \Omega_{s,M}\!\left(\frac{\log d_r}{\log\log d_r}\right) \;\longrightarrow\; \infty$$
     for every additive field cost $C_\alpha(F) = 1 + \delta_F + \log^\alpha(2d)$ ($\alpha \ge 1$), in particular breaking the $O_B(q C(F))$ budget ($\alpha = 2$) of `rounds/080/Lattice.md:7,41` whenever $K \le \frac{1}{32}(d/2)^{1/(6M)}$ (Theorem 3C).
   - We separate the asymptotic `IR53` regime ($H/\Lambda_F \to \infty$, where split primes obstructing `(S)` lie below $\mathcal{P}_{\mathrm{sim}}$ and joint denominator charging is the active obstruction) from the finite-scale regime ($3M e^{-400X}H < \log(d/2)$, where simulation integrality directly forces $\Delta_w = 0$ at split primes in $\mathcal{P}_{\mathrm{sim}}$) (Theorem 3D).

Every algebraic identity, Hermite matrix bound, 7-layer escape trace, multi-split field witness, exact integer/rational height inequality, and 6 deliberate failing negative controls (`NC1–NC6`) are verified with zero floating-point arithmetic in `studies/Escape/Escape.py` (5,872 positive checks, 6/6 negative controls caught, exit code 0).

---

## 1. Setup, Notation, and Source Anchors

### 1.1 Heisenberg Group $\mathrm{UT}_3$ and First-Superdiagonal Hermite Lines

At Witt length $s = 2$, $e = s(s+1)/2 = 3$. For any commutative ring $R$, parametrize $\mathrm{UT}_3(R)$ by
$$g(x, y, z) := \begin{pmatrix} 1 & x & z \\ 0 & 1 & y \\ 0 & 0 & 1 \end{pmatrix}, \qquad x, y, z \in R,$$
with multiplication $g(x_1, y_1, z_1) g(x_2, y_2, z_2) = g(x_1 + x_2,\, y_1 + y_2,\, z_1 + z_2 + x_1 y_2)$ and inverse $g(x, y, z)^{-1} = g(-x, -y, -z + xy)$. Denote the two first-superdiagonal one-parameter subgroups and the center by
$$e_1(x) := g(x, 0, 0) = I + x E_{12}, \qquad e_2(y) := g(0, y, 0) = I + y E_{23}, \qquad \iota(z) := g(0, 0, z) = I + z E_{13},$$
satisfying $[e_1(x), e_2(y)] = e_1(x)e_2(y)e_1(-x)e_2(-y) = \iota(xy)$.

Following `rounds/080/Split.md:11-15,43`, `IR54 §3:102-116` (`brox/6f2e1535/research/independent/56-polynomial-masks.md`), `[V] §4.3 pp. 21-22` (`supplement/vojta-2026.pdf`), and `[W] §7.3 pp. 34-35` (`supplement/abc-2026.pdf`), a **localized first-superdiagonal Hermite-line move** on a block of $m \ge 2$ nodes repeated $\nu \ge 1$ times ($N = m\nu$) acts on masks by
$$g(I + (u + jv)E) \;\longrightarrow\; g(I + (u + (j + t)v)E), \qquad 0 \le j < m, \tag{1.1}$$
where $E \in \{E_{12}, E_{23}\}$ is a **first-superdiagonal** matrix unit, $g \in \mathrm{UT}_3(F)$, $u, v \in F$, and the shift multiplier $t \in F$ is allowed to have finite-place poles (localization). The linear transport matrix on the $N = m\nu$ Taylor-jet coordinates at the integer nodes $0, 1, \dots, m-1$ is the Hermite translation matrix $R_t = \Phi \tau_t \Phi^{-1} \in \mathrm{GL}_N(F)$ (`[V] §4.3 pp. 21-22`, `[W] §7.3 pp. 34-35`, `IR54 §3:102`).

A **$K$-layer localized comparison path** interleaves:
- **Line layers** $l \in \{1, \dots, K\}$: parallel block-diagonal matrices $R^{(l)} = \bigoplus_{b} R_{t_b}$ acting on partitioned sublists of masks via (1.1), where blocks in layer $l$ share common $(m_l, \nu_l)$ (`rounds/080/Lattice.md:37`, `IR54 §3:116`) so that denominator accounting applies uniformly across the layer (inert identity blocks $t_b = 0$ have $R_0 = I$ and zero cost).
- **Uniform repetition and reordering**: free (do not change mask fractions or leakage, `rounds/080/Split.md:11`, `IR54 §3:100`).
- **Permutation layers**: bijections between finite uniform lists matching actual masks except on a mismatch fraction $\varepsilon_l$ (`rounds/080/Split.md:11`, `rounds/080/Contact.md:7`, `IR54 §3:100`).

### 1.2 Integral Basis, Field Cost, and Uniform Box $\mu_L(\mathcal{O}_F)$

Let $F/\mathbb{Q}$ be a number field of degree $d = [F:\mathbb{Q}]$ with log root discriminant $\delta_F := \frac{1}{d}\log |\operatorname{disc}(F)|$. Using the LLL-reduced integral basis $\omega_1 = 1, \omega_2, \dots, \omega_d$ of `rounds/078/Basis.md:3-44` and `rounds/080/Lattice.md:7-14`, define the additive field cost
$$C(F) := 1 + \delta_F + \log^2(2d), \qquad C_\alpha(F) := 1 + \delta_F + \log^\alpha(2d) \quad (\alpha \ge 1). \tag{1.2}$$
For $x = \sum_{i=1}^d x_i \omega_i \in \mathcal{O}_F$, write $|x|_c := \max_i |x_i|$ and $|x|_\square := \max_{\sigma : F \hookrightarrow \mathbb{C}} |\sigma(x)|$. By `rounds/080/Lattice.md:9-10`, there is an absolute constant $c > 0$ such that
$$|x|_\square \le e^{c C(F)} |x|_c, \qquad |x|_c \le e^{c C(F)} |x|_\square, \qquad |xy|_c \le e^{3 c C(F)} |x|_c |y|_c. \tag{1.3}$$
At scale $L > 0$, the uniform integral basis box $\mu_L(\mathcal{O}_F) \subset \mathrm{UT}_3(\mathcal{O}_F)$ (`rounds/080/Lattice.md:14`, `rounds/080/Split.md:15`) consists of all $g(x, y, z) \in \mathrm{UT}_3(\mathcal{O}_F)$ with $|x|_c, |y|_c \le \lfloor e^L \rfloor$ and $|z|_c \le R := \lfloor e^{2L} \rfloor$.

### 1.3 Joint Place-by-Place Height and Simulation Integrality

For each place $v$ of $F$ lying over a place $v_0$ of $\mathbb{Q}$, let $n_v := [F_v : \mathbb{Q}_{v_0}] / [F : \mathbb{Q}]$ be the normalized local degree weight (`IR53 §9:318`), with $|\cdot|_v$ normalized so that $|q|_v = q^{-1}$ when $v \mid q$ is finite (equivalently $|x|_v = q^{-v_w(x)/e_w}$ where $v_w$ is the normalized discrete valuation and $e_w$ is the ramification index) and $|\cdot|_v$ is the usual complex absolute value when $v \mid \infty$. Then $\sum_{v \mid v_0} n_v = 1$ and $\sum_v n_v \log |x|_v = 0$ for every $x \in F^\times$.

For any matrix $M$ over $F$, define $\|M\|_v := \max_{r,c} |M_{r,c}|_v$ at finite $v$ and $\|M\|_{v,\mathrm{row}} := \max_r \sum_c |M_{r,c}|_v$ at $v \mid \infty$. Following `IR53 §9:322,327`, `IR54 §3:116`, and `rounds/080/Lattice.md:35,41`, the **joint row-sum height** of a layer $R^{(l)} = \bigoplus_b R_{t_b}$ takes the maximum over all blocks in the layer *before* summing across places:
$$h_{\mathrm{row}}(R^{(l)}) := \sum_{v \nmid \infty} n_v \log^+ \|R^{(l)}\|_v + \sum_{v \mid \infty} n_v \log^+ \|R^{(l)}\|_{v,\mathrm{row}}, \qquad H_{\mathrm{layers}}(R) := \sum_{l=1}^K h_{\mathrm{row}}(R^{(l)}). \tag{1.4}$$
This upper-bounds the channel height in `IR53 §9:327` by subadditivity (`IR54 §3:116`). In `rounds/080/Lattice.md:41`, the initial comparison to $\mu_{L_A}$ ($L_A = A_{s,B} C(F)$) requires:
- $H_{\mathrm{layers}}(R) = O_B(q C(F))$ per channel (where $q = \lfloor T/(\gamma n)\rfloor$ and in `IR54 §3:106-111` each Hermite layer has $m_l \nu_l \asymp_s q/\sigma_l$ with $\sigma_l \le 1/4$, so $m_l \nu_l - 1 \gg_s q$), and
- **Simulation integrality** (`IR53 §9:323`, `[V] Lemma 5.1 pp. 27-28`, `rounds/080/Lattice.md:41`): for every rational simulation prime $\ell \in \mathcal{P}_{\mathrm{sim}}$ ($\#\mathcal{P}_{\mathrm{sim}} \ge e^{900X}$, $\log \ell \ge e^{-400X} H$) and every place $w \mid \ell$ of $F$, $\|R^{(l)}\|_w \le 1$.

---

## 2. Exact Joint Denominator and Height Bounds for Localized Hermite Matrices $R_t$

For $m \ge 2$ and $\nu \ge 1$ ($N = m\nu$), let $\{C_{a,h}(X)\}_{0 \le a < m,\, 0 \le h < \nu}$ be the Hermite cardinal basis of polynomials of degree $< N$ defined by $\frac{1}{r!} C_{a,h}^{(r)}(b) = \delta_{a,b}\delta_{h,r}$ for $0 \le b < m$, $0 \le r < \nu$ (`[W] §7.3 pp. 34-35`, `[V] §4.3 pp. 21-22`). In Taylor-jet coordinates ordered by pairs $(a, h)$, the translation matrix $R_t = \Phi \tau_t \Phi^{-1}$ has entries
$$(R_t)_{(b,r),(a,h)} = \frac{1}{r!} C_{a,h}^{(r)}(b + t). \tag{2.1}$$

### Lemma 2.1 (Closed-Form Extremal Cardinal Entry)
For every $m \ge 2$, $\nu \ge 1$, and $t \in F$,
$$C_{0,\nu-1}(X) = \frac{(-1)^{(m-1)\nu}}{((m-1)!)^\nu} X^{\nu-1} \prod_{a=1}^{m-1} (X - a)^\nu, \qquad (R_t)_{(0,0),(0,\nu-1)} = C_{0,\nu-1}(t). \tag{2.2}$$

*Proof.* The right-hand side of (2.2) is a polynomial $P(X)$ of degree $(\nu - 1) + (m - 1)\nu = m\nu - 1 < N$. It vanishes to order $\ge \nu$ at each $b \in \{1, \dots, m-1\}$, and to order $\nu - 1$ at $b = 0$, so $\frac{1}{r!}P^{(r)}(b) = 0$ for all $(b, r) \neq (0, \nu - 1)$. At $(0, \nu - 1)$,
$$\frac{1}{(\nu-1)!} P^{(\nu-1)}(0) = \frac{(-1)^{(m-1)\nu}}{((m-1)!)^\nu} \prod_{a=1}^{m-1} (-a)^\nu = \frac{(-1)^{(m-1)\nu} \cdot (-1)^{(m-1)\nu} ((m-1)!)^\nu}{((m-1)!)^\nu} = 1.$$
By uniqueness of Hermite interpolation (`[W] §7.3 p. 34`), $P = C_{0,\nu-1}$, and (2.1) at $(b,r) = (0,0)$ yields $(R_t)_{(0,0),(0,\nu-1)} = C_{0,\nu-1}(t)$. $\square$

### Lemma 2.2 (Unconditional Finite-Place Lower Bound)
Let $w$ be **any** finite place of $F$ lying over a rational prime $q$ (with **no** assumption $q > m$). If $v_w(t) < 0$, then
$$\|R_t\|_w \;\ge\; |(R_t)_{(0,0),(0,\nu-1)}|_w \;=\; \frac{|t|_w^{m\nu-1}}{|(m-1)!|_w^\nu} \;\ge\; |t|_w^{m\nu-1}. \tag{2.3}$$

*Proof.* Since $v_w(t) < 0$, we have $|t|_w > 1$. For every integer $a \in \{1, \dots, m-1\}$, $|a|_w \le 1 < |t|_w$, so the strict ultrametric triangle inequality yields $|t - a|_w = |t|_w$. Taking $|\cdot|_w$ in (2.2) gives
$$|C_{0,\nu-1}(t)|_w = \frac{|t|_w^{\nu-1} \prod_{a=1}^{m-1} |t|_w^\nu}{|(m-1)!|_w^\nu} = \frac{|t|_w^{m\nu-1}}{|(m-1)!|_w^\nu}.$$
Since $(m-1)! \in \mathbb{Z}_{>0}$, $|(m-1)!|_w \le 1$, yielding (2.3). $\square$

*Remark.* Requiring $v_w(t) < 0$ (rather than $q \le m$) is essential: at $t = 0$, $R_0 = I$ is integral at every prime $q \le m$. Lemma 2.2 shows that *any* pole of $t$ at *any* finite place $w$ unconditionally produces a pole in $R_t$ of exponent at least $(m\nu - 1)\log |t|_w$.

### Lemma 2.3 (Matching Upper Bounds and Joint Layer Height Sandwich)
For all $m \ge 2$, $\nu \ge 1$ ($N = m\nu$), and $t \in F$:
1. At every finite place $w$ of $F$:
   $$\|R_t\|_w \;\le\; \frac{\max(1, |t|_w)^{N - 1}}{|(m!)^{2\nu}|_w}. \tag{2.4}$$
2. At every archimedean place $v \mid \infty$ of $F$:
   $$\|R_t\|_{v,\mathrm{row}} \;\le\; N (m+1)^{(m+1)\nu} 4^{N} (1 + m + |t|_v)^{N}. \tag{2.5}$$
3. For any block-diagonal layer $R^{(l)} = \bigoplus_b R_{t_b}$ with common $(m_l, \nu_l)$ ($N_l = m_l \nu_l$):
   $$(N_l - 1) \sum_{v \nmid \infty} n_v \max_b \log^+ |t_b|_v \;\le\; h_{\mathrm{row}}(R^{(l)}) \;\le\; 10 N_l \log(2 + m_l) + N_l \, h_{\mathrm{joint}}(\{t_b\}), \tag{2.6}$$
   where $h_{\mathrm{joint}}(\{t_b\}) := \sum_{v \nmid \infty} n_v \max_b \log^+ |t_b|_v + \sum_{v \mid \infty} n_v \max_b \log^+ |t_b|_v$.

*Proof.* Write $C_{a,h}(a + U) = U^h Q_a(a+U) \cdot [Q_a(a+U)^{-1} \bmod U^{\nu-h}]$ where $Q_a(X) = \prod_{c \neq a} \left(\frac{X-c}{a-c}\right)^\nu$. The leading value $Q_a(a) = 1$, and every denominator $(a-c)$ divides $(m-1)!$, so the coefficients of $Q_a(a+U)$ and of its power-series inverse modulo $U^{\nu-h}$ have denominators dividing $(m!)^{2\nu}$ (`[W] Lemma 7.3 pp. 34-35`, `IR54 §3:102`). Since $\deg C_{a,h} \le N - 1$ and $\frac{1}{r!} C_{a,h}^{(r)}(b + t)$ is a $\mathbb{Z}$-linear combination of the coefficients of $C_{a,h}$ times powers of $t$ of degree $\le N - 1$, the ultrametric inequality yields (2.4). At $v \mid \infty$, `[W] Lemma 7.3 pp. 34-35` bounds the sum of absolute values of coefficients of $C_{a,h}(X)$ by $(m+1)^{(m+1)\nu} 2^{N}$; substituting $X = b + t + U$ ($0 \le b < m$) and summing over $N$ columns yields (2.5) (verified directly against exact row sums in `Escape.py` Section 2). Taking $\max_b \log^+$ at each place and summing with weights $n_v$ gives the upper bound in (2.6) since $2\nu \log(m!) + \log N + (m+1)\nu\log(m+1) + N\log 4 + N\log(2+m) \le 10 N \log(2+m)$ for all $m \ge 2, \nu \ge 1$. The lower bound in (2.6) follows immediately from Lemma 2.2 applied at every finite place where $\max_b |t_b|_v > 1$. $\square$

### Lemma 2.4 (Exact Simulation-Integrality Criterion)
Let $\ell \in \mathcal{P}_{\mathrm{sim}}$ be a rational simulation prime.
1. If there exists *any* block $b$ in layer $l$ and *any* place $w \mid \ell$ of $F$ with $v_w(t_b) < 0$, then $\|R^{(l)}\|_w \ge \ell^{(m_l\nu_l - 1)/e_w} > 1$, so simulation integrality fails at $w \mid \ell$.
2. Conversely, if $\ell > m_l$ and $v_w(t_b) \ge 0$ for every block $b$ and every $w \mid \ell$, then $|(m_l!)^{2\nu_l}|_w = 1$ and (2.4) yields $\|R^{(l)}\|_w \le 1$, so layer $l$ is strictly simulation-integral above $\ell$.

*Proof.* Immediate from (2.3) and (2.4). $\square$

---

## 3. Theorem 1: Characteristic-Zero Galois Embedding Obstruction

Before attempting any localized construction, we prove that localization *cannot* lift masks out of a proper subfield $K \subsetneq F$.

### Theorem 1 (Characteristic-Zero Subfield Obstruction)
Let $K \subsetneq F$ be a proper subfield of the number field $F$ (for instance $K = \mathbb{Q}$). Suppose every mask in the initial alphabet $\mathcal{A}_-$ belongs to $\mathrm{UT}_3(K)$. Consider any $K_{\mathrm{lay}}$-layer path of first-superdiagonal Hermite lines (1.1) ($E \in \{E_{12}, E_{23}\}$, $m_l \ge 2$, arbitrary $g, u, v, t \in F$ with **no** integrality or height restrictions), uniform repetitions, and permutation matchings with mismatch fractions $\varepsilon_l$. If the terminal list is $\mu_L(\mathcal{O}_F)$ ($R = \lfloor e^{2L} \rfloor$), then
$$1 - \frac{1}{2R + 1} \;\le\; \left(\sum_{l=1}^{K_{\mathrm{lay}}} \varepsilon_l\right) \prod_{l=1}^{K_{\mathrm{lay}}} \left(1 - \frac{1}{m_l}\right)^{-1}. \tag{3.1}$$

*Proof.* Since $K \subsetneq F$ in characteristic zero, there exist two distinct field embeddings $\sigma \neq \tau : F \hookrightarrow \overline{\mathbb{Q}}$ satisfying $\sigma|_K = \tau|_K$. For each mask $h = g(x, y, z) \in \mathrm{UT}_3(F)$, define the relative matrix
$$G_{\mathrm{Gal}}(h) := \sigma(h)^{-1} \tau(h) \in \mathrm{UT}_3(\overline{\mathbb{Q}}), \qquad G_{\mathrm{Gal}}(h)_{13} = (\tau(z) - \sigma(z)) - \sigma(x)(\tau(y) - \sigma(y)). \tag{3.2}$$
Call $h$ **bad** if $G_{\mathrm{Gal}}(h)_{13} \neq 0$, and **good** otherwise. Since $\mathcal{A}_- \subset \mathrm{UT}_3(K)$ and $\sigma|_K = \tau|_K$, every initial mask has $G_{\mathrm{Gal}}(h) = I$, so $b_0 = 0$.

Now consider any first-superdiagonal line $h_{\mathrm{in}}(j) = g(I + (u + jv)E) \to h_{\mathrm{out}}(j) = g(I + (u + (j+t)v)E)$ ($0 \le j < m_l$) with $g = g(x, y, z) \in \mathrm{UT}_3(F)$ and $u, v, t \in F$. Direct evaluation of (3.2) (equivalently `rounds/080/Split.md:27-29`, $(I - \sigma(w)E)G_{\mathrm{Gal}}(g)(I + \tau(w)E) = G_{\mathrm{Gal}}(g) + \tau(w)G_{\mathrm{Gal}}(g)E - \sigma(w)E G_{\mathrm{Gal}}(g)$) gives:
- For $E = E_{12}$: $G_{\mathrm{Gal}}(g e_1(w))_{13} = G_{\mathrm{Gal}}(g)_{13} - \sigma(w)(\tau(y) - \sigma(y))$.
- For $E = E_{23}$: $G_{\mathrm{Gal}}(g e_2(w))_{13} = G_{\mathrm{Gal}}(g)_{13} + (\tau(x) - \sigma(x))\tau(w)$.

Because $\sigma, \tau$ are $\mathbb{Q}$-linear and $j \in \mathbb{Z}$, in both cases there exist $A, B \in \overline{\mathbb{Q}}$ and $\lambda \in \{\sigma, \tau\}$ such that
$$G_{\mathrm{Gal}}(h_{\mathrm{in}}(j))_{13} = A + B j, \qquad G_{\mathrm{Gal}}(h_{\mathrm{out}}(j))_{13} = A + B(j + \lambda(t)), \qquad 0 \le j < m_l. \tag{3.3}$$
If at least two distinct input nodes $j_1 \neq j_2 \in \{0, \dots, m_l - 1\}$ are good, then $j_1 - j_2 \neq 0$ in the characteristic-zero field $\overline{\mathbb{Q}}$, so `MaskBox.contact` (`formal/MaskBox.lean:34-40`) forces $A = B = 0$; hence $G_{\mathrm{Gal}}(h_{\mathrm{out}}(j))_{13} = 0$ for *every* $j$ and *every* $t \in F$ (regardless of denominators in $g, u, v, t$). By `MaskBox.block` (`formal/MaskBox.lean:43-48`), $(m_l - 1) y_{\mathrm{bad}} \le m_l x_{\mathrm{bad}}$ on every block, so a line layer multiplies the bad fraction by at most $(1 - 1/m_l)^{-1}$. Uniform repetition preserves the bad fraction and permutation mismatch $\varepsilon_l$ increases it by at most $\varepsilon_l$. Inducting from $b_0 = 0$ gives $b_{\mathrm{final}} \le \left(\sum_l \varepsilon_l\right)\prod_l (1 - 1/m_l)^{-1}$.

On the terminal box $\mu_L(\mathcal{O}_F)$, since $\sigma \neq \tau$ on $F$ and $\omega_1, \dots, \omega_d$ span $F$ over $\mathbb{Q}$, there exists an integral basis vector $\omega_\star$ with $\tau(\omega_\star) - \sigma(\omega_\star) \neq 0$. Fixing $x, y$ and all other coordinates of $z$, varying the $\omega_\star$-coordinate $z_\star \in \{-R, \dots, R\}$ adds $z_\star(\tau(\omega_\star) - \sigma(\omega_\star))$ to $G_{\mathrm{Gal}}(g)_{13}$ by centrality. Because $\tau(\omega_\star) - \sigma(\omega_\star) \neq 0$ in $\overline{\mathbb{Q}}$, at most one of the $2R+1$ choices vanishes. Averaging over the remaining coordinates gives $b_{\mathrm{final}} \ge 1 - \frac{1}{2R+1}$, proving (3.1). $\square$

*Sharpness (`NC6`)*: The restriction to first-superdiagonal $E \in \{E_{12}, E_{23}\}$ (`rounds/080/Split.md:15`) is sharp. If a central move $E = E_{13}$ were allowed, then $G_{\mathrm{Gal}}(I \cdot \iota(j))_{13} = 0$ for all $j \in \mathbb{Z}$, whereas $G_{\mathrm{Gal}}(I \cdot \iota(j + \sqrt{6}))_{13} = -2\sqrt{6} \neq 0$, escaping in one step (`Escape.py`, `NC6`).

---

## 4. Theorem 2: Explicit Verified 7-Layer Integral-to-Localized Escape at a Single Split Prime

We now show that once the initial masks generate $F/\mathbb{Q}$ — specifically, starting from an $A$-scaled integral box $\mu_{L_1}^{(A)}$ whose masks reduce to $I \pmod p$ — there **does** exist an explicit 7-layer localized comparison defeating `rounds/080/Split.md:17` `(S)` with 100% integral intermediate masks, strict joint height accounting, and strict simulation integrality.

### Lemma 4.1 (Exact 7-Move Bounded Word Identity in $\mathrm{UT}_3$)
For any commutative ring $R$, any $a, b, c_0, c_1 \in R$, and any integer $B_0 \in \mathbb{Z}$,
$$e_2(b)\, e_1(a + c_0)\, e_2(1)\, e_1(c_1 - c_0)\, e_2(B_0)\, e_1(-c_1)\, e_2(-(B_0 + 1)) \;=\; g(a,\, b,\, c_0 + B_0 c_1). \tag{4.1}$$

*Proof.* Multiplying from left to right in $\mathrm{UT}_3(R)$:
$$\begin{aligned}
e_2(b)\, e_1(a + c_0) &= g(a + c_0,\, b,\, 0), \\
\cdot\, e_2(1) &= g(a + c_0,\, b + 1,\, a + c_0), \\
\cdot\, e_1(c_1 - c_0) &= g(a + c_1,\, b + 1,\, a + c_0), \\
\cdot\, e_2(B_0) &= g(a + c_1,\, b + B_0 + 1,\, a + c_0 + B_0(a + c_1)), \\
\cdot\, e_1(-c_1) &= g(a,\, b + B_0 + 1,\, a + c_0 + B_0 a + B_0 c_1), \\
\cdot\, e_2(-(B_0 + 1)) &= g(a,\, b,\, (a + c_0 + B_0 a + B_0 c_1) - a(B_0 + 1)) = g(a,\, b,\, c_0 + B_0 c_1). \quad \square
\end{aligned}$$

### Theorem 2 (Explicit 7-Layer Localized Escape $\mu_{L_1}^{(A)} \to \mu_{L_2}(\mathcal{O}_F)$)
Let $F/\mathbb{Q}$ be a degree-$d$ number field with integral basis as in §1.2, and let $A \in \mathbb{Z}_{>0}$ be any positive integer (in particular, $A = p$ for a completely split prime $p$). Define the $A$-scaled integral box at scale $L_1 > 0$:
$$\mu_{L_1}^{(A)} := \left\{g(Ax, Ay, A^2 z) \in \mathrm{UT}_3(\mathcal{O}_F) : |x|_c, |y|_c \le \lfloor e^{L_1}\rfloor,\; |z|_c \le \lfloor e^{2L_1}\rfloor\right\}. \tag{4.2}$$
Set $L_2 := \frac{3}{2} L_1$, $B_0 := \lceil e^{L_2} \rceil$, and fix Hermite parameters $m \ge 2$, $\nu \ge 1$ ($N = m\nu$). Then there is an explicit **7-layer** localized first-superdiagonal Hermite-line + permutation comparison from $\mu_{L_1}^{(A)}$ to $\mu_{L_2}(\mathcal{O}_F)$ with the following exact properties:

1. **Exact mask integrality and conjugate-offset closure**: Every input mask and every output mask across all 7 layers lies in $\mathrm{UT}_3(\mathcal{O}_F)$, and every node-offset reindexing stays inside the scaled lattice $A\mathcal{O}_F \times A\mathcal{O}_F \times A^2\mathcal{O}_F$.
2. **Defeat of `Split.md` `(S)` when $A = p$ splits completely**: Every $g \in \mu_{L_1}^{(p)}$ satisfies $g \equiv I \pmod p$, so its `Split.md:23` bad fraction is $b_{\mathrm{in}} = 0$. At the terminal box $\mu_{L_2}(\mathcal{O}_F)$ ($R = \lfloor e^{2L_2} \rfloor$), $b_{\mathrm{out}} \ge 1 - \frac{\lceil (2R+1)/p \rceil}{2R+1}$. Meanwhile the total permutation mismatch across all 7 offset reindexings and the final matching $gu \leftrightarrow u$ satisfies
   $$\sum \varepsilon_l \;\le\; O\!\left(\exp\!\left(O(C(F)) + \log(A m) - \tfrac{1}{2} L_1\right)\right), \tag{4.3}$$
   which violates `(S)` whenever $L_1 \ge C_0(\log(pm) + C(F))$ and $m$ is large enough that $(1 - \lceil m/p \rceil/m)^{-7} \sum \varepsilon_l < 1 - \frac{\lceil(2R+1)/p\rceil}{2R+1}$.
3. **Exact joint height across all places**: Every layer uses integral node step $v = A^2$ and localized shifts $t_l = w_l / A^2 \in \mathcal{O}_F[1/A]$ with $|w_l|_c \le 2 B_0 + 1$. By Lemma 2.3, the total joint layer row height is
   $$H_{\mathrm{layers}}(R) = \sum_{l=1}^7 h_{\mathrm{row}}(R^{(l)}) \;\le\; 7 N \left(10 \log(2 + m) + 2 \log A + \max(0,\, L_2 - 2\log A + O(C(F)))\right). \tag{4.4}$$
   In particular, for the single-prime test of `rounds/080/Split.md:37` ($A = p$ with $\log p \asymp \sqrt{\log d} \ll C(F)$) and $L_1 \asymp C(F) + \log(pm)$, $H_{\mathrm{layers}}(R) = O_B(q C(F))$ fits `rounds/080/Lattice.md:41`.
4. **Strict simulation integrality**: By Lemma 2.4(2), every layer is strictly integral at every place above every simulation prime $\ell > \max(m, A)$ (in fact, every $\ell > m$ with $\ell \nmid A$).

*Proof.* Take independent uniform $(g, u) \in \mu_{L_1}^{(A)} \times \mu_{L_2}(\mathcal{O}_F)$. Write $u = g(a, b, c)$ with $|a|_c, |b|_c \le B_0$ and $|c|_c \le B_0^2$. Expanding each coordinate of $c$ in signed base $B_0$ gives $c = c_0 + B_0 c_1$ with $|c_0|_c, |c_1|_c \le B_0$. By Lemma 4.1, $u = \prod_{l=1}^7 e_{k_l}(w_l)$ with move parameters $(k_l, w_l)$ given by (4.1), each satisfying $w_l \in \mathcal{O}_F$ and $|w_l|_c \le 2 B_0 + 1$.

Let $F_{l-1} := \prod_{r=1}^{l-1} e_{k_r}(w_r) = g(x_{l-1}, y_{l-1}, z_{l-1}) \in \mathrm{UT}_3(\mathcal{O}_F)$ ($F_0 = I$, $F_7 = u$). At layer $l \in \{1, \dots, 7\}$, apply the localized Hermite line (1.1) with base $g F_{l-1}$, $u_0 = 0$, integral step $v = A^2$, and localized shift $t_l = w_l / A^2$:
$$(g F_{l-1})\, e_{k_l}(A^2 j) \;\longrightarrow\; (g F_{l-1})\, e_{k_l}\!\left(A^2\left(j + \frac{w_l}{A^2}\right)\right) = (g F_l)\, e_{k_l}(A^2 j), \qquad 0 \le j < m. \tag{4.5}$$
Note that $e_{k_l}(A^2 j)$ commutes with $e_{k_l}(w_l)$, and for every $j \in \{0, \dots, m-1\}$ the conjugate offset $C_{l,j} := F_{l-1} e_{k_l}(A^2 j) F_{l-1}^{-1}$ is
$$F_{l-1} e_1(A^2 j) F_{l-1}^{-1} = g(A^2 j,\, 0,\, -A^2 j y_{l-1}), \qquad F_{l-1} e_2(A^2 j) F_{l-1}^{-1} = g(0,\, A^2 j,\, A^2 j x_{l-1}). \tag{4.6}$$
For $g = g(Ax, Ay, A^2 z) \in \mu_{L_1}^{(A)}$, we compute
$$g \cdot C_{l,j} = \begin{cases} g\big(A(x + Aj),\; Ay,\; A^2(z - j y_{l-1})\big) & (k_l = 1), \\ g\big(Ax,\; A(y + Aj),\; A^2(z + j x_{l-1} + A j x)\big) & (k_l = 2). \end{cases} \tag{4.7}$$
Hence $g \cdot C_{l,j}$ remains inside $A\mathcal{O}_F \times A\mathcal{O}_F \times A^2\mathcal{O}_F$! Because $(g F_{l-1}) e_{k_l}(A^2 j) = (g C_{l,j}) F_{l-1}$ and $(g F_l) e_{k_l}(A^2 j) = (g C_{l,j}) F_l$, every input and output mask is integral in $\mathrm{UT}_3(\mathcal{O}_F)$, and inserting/removing the node offset $e_{k_l}(A^2 j)$ is achieved by matching $g \leftrightarrow g C_{l,j}$ inside $\mu_{L_1}^{(A)}$ (fixing $u$ and $j$).

By (4.1), $|x_{l-1}|_c, |y_{l-1}|_c \le 3 B_0 + 2 = O(e^{L_2})$. Using (1.3) and $L_2 = \frac{3}{2} L_1$, the coordinate displacements in (4.7) are bounded by:
- step-1 coordinates ($x$ or $y$): $|\Delta|_c \le A m$, strip fraction $\le \frac{2 A m}{\lfloor e^{L_1} \rfloor} = O(A m e^{-L_1})$;
- step-2 coordinate ($z$): $|\Delta|_c \le m(|x_{l-1}|_c + |y_{l-1}|_c) + A m |x|_c e^{3cC} = O(m e^{3cC}(e^{L_2} + A e^{L_1}))$, strip fraction $\le O(m e^{3cC}(e^{-L_1/2} + A e^{-L_1}))$.

After layer 7, the list is uniform on $\{gu : g \in \mu_{L_1}^{(A)},\, u \in \mu_{L_2}(\mathcal{O}_F)\}$. Matching $gu = g(a + Ax,\, b + Ay,\, c + A^2 z + A x b)$ to $u = g(a, b, c) \in \mu_{L_2}(\mathcal{O}_F)$ (conditional on $g$, this map is injective) incurs displacements:
- step-1 ($a, b$): $|Ax|_c, |Ay|_c \le A e^{L_1}$, strip fraction $\le O(A e^{L_1 - L_2}) = O(A e^{-L_1/2})$;
- step-2 ($c$): $|A^2 z + A x b|_c \le A^2 e^{2L_1} + A e^{L_1 + L_2 + 3cC}$, strip fraction $\le O(A^2 e^{-L_1} + A e^{3cC - L_1/2})$.

Union-bounding over $3d$ coordinates across 7 layers (both offset insertion and removal) plus the final matching, and absorbing $d \le e^{O(C(F))}$, yields (4.3).

For the joint height (4.4): every shift $t_l = w_l / A^2$ has finite-place poles only at primes dividing $A$, with $\max_b \log^+ |t_b|_w \le 2 v_q(A) \log q$ at each $w \mid q$, so $\sum_{v \nmid \infty} n_v \max_b \log^+ |t_b|_v \le 2 \log A$. At infinity, $|t_l|_\square \le A^{-2} e^{cC} (2B_0 + 1) \le e^{L_2 - 2\log A + O(C)}$, so $\sum_{v \mid \infty} n_v \max_b \log^+ |t_b|_v \le \max(0, L_2 - 2\log A + O(C))$. Substituting into Lemma 2.3 (2.6) and summing over $l = 1, \dots, 7$ gives (4.4). Simulation integrality for $\ell > m$, $\ell \nmid A$ follows immediately from Lemma 2.4(2). $\square$

### Remark 4.2 (Asymmetric Single-Place Escape and the Need for Place-Averaged Charging)
In $F = \mathbb{Q}(\sqrt{6})$ at the split prime $p = 5$ ($\sqrt{6} \equiv +1 \bmod \mathfrak{p}_+$, $\sqrt{6} \equiv -1 \bmod \mathfrak{p}_-$), take $g_0 = g(\sqrt{6}, 0, 0)$, $E = E_{23}$, integral offset $v = 1 + \sqrt{6} \in \mathcal{O}_F$ ($v \in \mathfrak{p}_- \setminus \mathfrak{p}_+$), and localized shift $t = 1/(1 + \sqrt{6}) = (-1 + \sqrt{6})/5$. Then $v_{\mathfrak{p}_+}(t) = 0$ (integral at $\mathfrak{p}_+$!) and $v_{\mathfrak{p}_-}(t) = -1$ (simple pole at $\mathfrak{p}_-$ only). For every $j \in \{0, \dots, m-1\}$:
- Input mask $g_0 e_2(j v) \in \mathrm{UT}_3(\mathbb{Z}[\sqrt{6}])$ has $G(g_0 e_2(j v))_{13} \equiv 0 \pmod 5$ (0/$m$ bad inputs);
- Output mask $g_0 e_2((j + t)v) = g_0 e_2(jv + 1) \in \mathrm{UT}_3(\mathbb{Z}[\sqrt{6}])$ has $G(g_0 e_2(jv + 1))_{13} \equiv -2 \not\equiv 0 \pmod 5$ ($m$/$m$ bad outputs!).

Its exact finite-place contribution at $p = 5$ in $h_{\mathrm{row}}(R_t)$ is $n_{\mathfrak{p}_+} \cdot 0 + n_{\mathfrak{p}_-} (m\nu - 1) \log 5 = \frac{1}{2}(m\nu - 1)\log 5$ — **half** the cost of a rational shift $t = 1/5$ (verified in `Escape.py` Sections 2 & 4 and `NC4`). This proves that any sound lower bound MUST charge the **average** pole depth $\overline{\Delta}_p = \frac{1}{d}\sum_{w \mid p}\Delta_w$ rather than $\max_{w \mid p} \Delta_w$.

### Remark 4.3 (Why Theorem 2 Does Not Solve `Lattice.md:41,50`)
Although Theorem 2 defeats `rounds/080/Split.md:17` `(S)` under strict joint height and simulation integrality at a single split prime, its starting alphabet has size $\log \#\mu_{L_1}^{(A)} = \Theta(d L_1)$, growing linearly with $d = [F:\mathbb{Q}]$. As already flagged in `rounds/080/Lattice.md:50` ("Merely setting the exterior lists to $\mu_{L_A}$ fails by their cardinality"), the target input requires a **$d$-independent** exterior alphabet $\log M \le B$ (`rounds/080/Lattice.md:41`, `IR53 §9:327`). We now prove that this small-alphabet requirement triggers a sharp joint-denominator obstruction.

---

## 5. Theorem 3: Sharp Scoped Obstruction Blocking Small-Alphabet Localized Escape

### Theorem 3A ($p$-Adic Valuation-Drop Lemma and Markov Weighted Pigeonhole)
Let $p$ be a rational prime that splits completely in a degree-$d$ number field $F$, with $d$ distinct embeddings $\sigma : F \hookrightarrow \mathbb{Q}_p$. Consider any $K$-layer localized first-superdiagonal Hermite-line + permutation path starting from an alphabet $\mathcal{A}_-$ of at most $M$ masks, all $p$-integral (i.e., $\mathcal{A}_- \subset \mathrm{UT}_3(\mathcal{O}_{F,(p)})$), and ending at the uniform integral basis box $\mu_L(\mathcal{O}_F)$ ($R = \lfloor e^{2L} \rfloor$). For each layer $l \in \{1, \dots, K\}$ and each place $w \mid p$, define the per-layer pole depth, total per-place pole depth, and average pole depth above $p$:
$$\delta_{l,w} := \max_{b \in \text{layer } l} \max(0, -v_w(t_b)) \in \mathbb{Z}_{\ge 0}, \qquad \Delta_w := \sum_{l=1}^K \delta_{l,w}, \qquad \overline{\Delta}_p := \frac{1}{d} \sum_{w \mid p} \Delta_w. \tag{5.1}$$
Put $\rho_l := \max_{b \in \text{layer } l} \lceil m_b / p \rceil / m_b$ ($m_b \ge 2$). If the path violates the `Split.md:17` bound `(S)`,
$$1 - \frac{\lceil (2R+1)/p \rceil}{2R + 1} \;>\; \left(\sum_{l=1}^K \varepsilon_l\right) \prod_{l=1}^K (1 - \rho_l)^{-1}, \tag{5.2}$$
then the average pole depth above $p$ must satisfy
$$\overline{\Delta}_p \log p \;\ge\; \frac{1}{4}\max\!\left(0,\; \frac{\log(d/2)}{3 M} - \log p\right). \tag{5.3}$$

*Proof.* We establish the contrapositive in three steps.

**Step 1 ($p$-adic valuation-drop lemma).** Fix any two distinct embeddings $\sigma \neq \tau : F \hookrightarrow \mathbb{Q}_p$, and write $G(h) := \sigma(h)^{-1}\tau(h) \in \mathrm{UT}_3(\mathbb{Q}_p)$ for $h \in \mathrm{UT}_3(F)$. For any integer $N \ge 1$, call $h$ **$N$-good** if $G(h)_{13} \in p^N \mathbb{Z}_p$ (equivalently $v_p(G(h)_{13}) \ge N$, with **no** $p$-integrality assumption on $h$ itself), and **$N$-bad** otherwise.

Consider a single first-superdiagonal block $h_{\mathrm{in}}(j) = g(I + (u+jv)E) \to h_{\mathrm{out}}(j) = g(I + (u+(j+t)v)E)$ ($0 \le j < m$, $E \in \{E_{12}, E_{23}\}$, arbitrary $g, u, v, t \in F$), and put $\alpha := \max(0, -v_p(\sigma(t)), -v_p(\tau(t))) \in \mathbb{Z}_{\ge 0}$. Exactly as in (3.3) over the field $\mathbb{Q}_p$, there exist $A, B \in \mathbb{Q}_p$ and $\lambda \in \{\sigma, \tau\}$ such that
$$G(h_{\mathrm{in}}(j))_{13} = A + B j, \qquad G(h_{\mathrm{out}}(j))_{13} = A + B(j + \lambda(t)), \qquad 0 \le j < m. \tag{5.4}$$
Suppose $N > \alpha$ and at least two input nodes $j_1, j_2 \in \{0, \dots, m-1\}$ with $j_1 \not\equiv j_2 \pmod p$ are $N$-good: $A + B j_1 \in p^N \mathbb{Z}_p$ and $A + B j_2 \in p^N \mathbb{Z}_p$. Subtracting gives $B(j_1 - j_2) \in p^N \mathbb{Z}_p$. Because $j_1 - j_2 \in \mathbb{Z}_p^\times$ is a $p$-adic unit (cf. `MaskBox.contactUnit`, `formal/MaskBox.lean:56-63`), we deduce $B \in p^N \mathbb{Z}_p$ and hence $A = (A + B j_1) - B j_1 \in p^N \mathbb{Z}_p$. Since $v_p(\lambda(t)) \ge -\alpha$, we obtain $B \lambda(t) \in p^{N - \alpha}\mathbb{Z}_p$, and therefore for **every** $j \in \{0, \dots, m-1\}$:
$$G(h_{\mathrm{out}}(j))_{13} = (A + B j) + B \lambda(t) \in p^{N - \alpha}\mathbb{Z}_p,$$
meaning every output node is $(N - \alpha)$-good. Contrapositively, if even one output node is $(N - \alpha)$-bad, then all $N$-good input nodes lie in a single residue class modulo $p$, so at most $\lceil m/p \rceil$ input nodes are $N$-good, giving the exact counting bound
$$(m - \lceil m/p \rceil)\, y_{\mathrm{bad}}^{(N - \alpha)} \;\le\; m\, x_{\mathrm{bad}}^{(N)}. \tag{5.5}$$
Summing (5.5) over all blocks in layer $l$, with $\alpha_l(\sigma, \tau) := \max(\delta_{l,\sigma}, \delta_{l,\tau})$, yields $b_l^{(N - \alpha_l)} \le (1 - \rho_l)^{-1} b_{l-1}^{(N)}$ whenever $N > \alpha_l(\sigma, \tau)$.

**Step 2 (Markov weighted pigeonhole).** Define the low-pole place subset
$$W_p := \left\{w \mid p : \Delta_w \le 2 \overline{\Delta}_p\right\}. \tag{5.6}$$
We claim $|W_p| > d/2$ strictly in all cases. Indeed, if $\overline{\Delta}_p = 0$, then every $\Delta_w = 0$ and $|W_p| = d > d/2$. If $\overline{\Delta}_p > 0$ and the complement $W_p^c = \{w \mid p : \Delta_w > 2\overline{\Delta}_p\}$ is nonempty, then
$$|W_p^c| \cdot 2\overline{\Delta}_p \;<\; \sum_{w \in W_p^c} \Delta_w \;\le\; \sum_{w \mid p} \Delta_w = d \overline{\Delta}_p \quad \Longrightarrow \quad |W_p^c| < \frac{d}{2} \quad \Longrightarrow \quad |W_p| > \frac{d}{2}.$$
Set $N_0 := 1 + \lfloor 4\overline{\Delta}_p \rfloor \ge 1$. Suppose now that (5.3) fails (with strict inequality when $\overline{\Delta}_p > 0$, or even $\frac{\log(d/2)}{3M} - \log p \ge 4 \overline{\Delta}_p \log p$): specifically, suppose
$$\frac{d}{2} \;\ge\; p^{3 M N_0}. \tag{5.7}$$
Because $|W_p| > d/2 \ge p^{3 M N_0}$, and each embedding $w \in W_p$ maps the $M$ $p$-integral masks of $\mathcal{A}_-$ into $\mathrm{UT}_3(\mathbb{Z}/p^{N_0}\mathbb{Z})^M$ (which has cardinality $p^{3 M N_0}$ since $e = 3$), the pigeonhole principle produces two **distinct** embeddings $\sigma \neq \tau \in W_p$ agreeing modulo $p^{N_0}$ on every mask in $\mathcal{A}_-$.

**Step 3 (Induction to precision $N_K \ge 1$ and terminal lower bound).** For this pair $(\sigma, \tau) \in W_p^2$, the total valuation drop satisfies
$$\sum_{l=1}^K \alpha_l(\sigma, \tau) = \sum_{l=1}^K \max(\delta_{l,\sigma}, \delta_{l,\tau}) \;\le\; \sum_{l=1}^K (\delta_{l,\sigma} + \delta_{l,\tau}) = \Delta_\sigma + \Delta_\tau \;\le\; 4\overline{\Delta}_p \;\le\; N_0 - 1. \tag{5.8}$$
Define $N_l := N_0 - \sum_{r=1}^l \alpha_r(\sigma, \tau)$ ($0 \le l \le K$). Then $N_0 \ge N_1 \ge \dots \ge N_K \ge 1$. Initially every mask in $\mathcal{A}_-$ is $N_0$-good ($b_0^{(N_0)} = 0$). Applying Step 1 across all $K$ line layers and noting that each permutation layer increases the $N_l$-bad fraction by at most $\varepsilon_l$ gives
$$b_{\mathrm{final}}^{(N_K)} \;\le\; \left(\sum_{l=1}^K \varepsilon_l\right) \prod_{l=1}^K (1 - \rho_l)^{-1}. \tag{5.9}$$
On the terminal box $\mu_L(\mathcal{O}_F)$, because $p$ splits completely, the map $\mathcal{O}_F / p\mathcal{O}_F \to \mathbb{F}_p^d$ given by all $d$ reductions modulo $p$ is an isomorphism. In particular, the reductions of $\sigma$ and $\tau$ modulo $p$ are distinct $\mathbb{F}_p$-homomorphisms, so there exists an integral basis vector $\omega_\star$ with $\tau(\omega_\star) - \sigma(\omega_\star) \in \mathbb{Z}_p^\times$. Varying the $\omega_\star$-coordinate of the central entry over $\{-R, \dots, R\}$ adds that coordinate times a $p$-adic unit to $G(g)_{13}$, hitting $0 \pmod p$ (and *a fortiori* $0 \pmod{p^{N_K}}$, since $N_K \ge 1$) at most $\lceil (2R+1)/p \rceil$ times. Averaging over the remaining coordinates gives $b_{\mathrm{final}}^{(N_K)} \ge 1 - \frac{\lceil (2R+1)/p \rceil}{2R+1}$. Combining with (5.9) yields `(S)`, contradicting (5.2).

Therefore (5.7) must fail whenever (5.2) holds: $\log(d/2) < 3 M N_0 \log p \le 3 M (1 + 4\overline{\Delta}_p) \log p$. Rearranging gives (5.3). $\square$

### Theorem 3B (Joint Finite-Place Layer Height Lower Bound)
Under the hypotheses of Theorem 3A, let $\mathcal{S}$ be any finite set of rational primes that split completely in $F$ and at which (5.2) holds, and put $N_{\min} := \min_{1 \le l \le K} (m_l \nu_l - 1)$. Assume all $M$ initial masks in $\mathcal{A}_-$ are $p$-integral for every $p \in \mathcal{S}$ (automatic if $\mathcal{A}_- \subset \mathrm{UT}_3(\mathcal{O}_F)$). Then
$$H_{\mathrm{layers}}(R) = \sum_{l=1}^K h_{\mathrm{row}}(R^{(l)}) \;\ge\; \frac{N_{\min}}{4} \sum_{p \in \mathcal{S}} \max\!\left(0,\; \frac{\log(d/2)}{3 M} - \log p\right). \tag{5.10}$$

*Proof.* For each layer $l \in \{1, \dots, K\}$ and each $p \in \mathcal{S}$, every place $w \mid p$ has local degree weight $n_w = 1/d$ and ramification index $e_w = 1$. By Lemma 2.2 (2.3),
$$\sum_{w \mid p} n_w \log^+ \|R^{(l)}\|_w \;\ge\; (m_l \nu_l - 1) \left(\frac{1}{d} \sum_{w \mid p} \delta_{l,w}\right) \log p \;\ge\; N_{\min} \left(\frac{1}{d} \sum_{w \mid p} \delta_{l,w}\right) \log p.$$
Because the finite places above distinct primes $p \in \mathcal{S}$ are pairwise disjoint, summing over $p \in \mathcal{S}$ and $l = 1, \dots, K$ and applying Theorem 3A (5.3) gives
$$H_{\mathrm{layers}}(R) \;\ge\; \sum_{p \in \mathcal{S}} \sum_{l=1}^K \sum_{w \mid p} n_w \log^+ \|R^{(l)}\|_w \;\ge\; N_{\min} \sum_{p \in \mathcal{S}} \overline{\Delta}_p \log p \;\ge\; \frac{N_{\min}}{4} \sum_{p \in \mathcal{S}} \max\!\left(0,\; \frac{\log(d/2)}{3 M} - \log p\right). \quad \square$$

### Theorem 3C (Explicit Multi-Split Multiquadratic Family $F_r$ Breaking Additive Field-Cost Budgets)
Fix any integer $M \ge 1$ and any additive exponent $\alpha \ge 1$ (specifically $\alpha = 2$ for `rounds/080/Lattice.md:7,41` where $C(F) = 1 + \delta_F + \log^2(2d)$). Consider any comparison path from $M$ integral masks in $\mathrm{UT}_3(\mathcal{O}_F)$ to $\mu_L(\mathcal{O}_F)$ ($L \ge 1$) with error/depth parameters
$$\sum_{l=1}^K \varepsilon_l \le \frac{1}{4}, \qquad \sum_{l=1}^K \max_{b \in \text{layer } l} \frac{1}{m_b} \le \frac{1}{8}, \qquad K \le K_{\max}(d) := \frac{1}{32}\left(\frac{d}{2}\right)^{1/(6M)}. \tag{5.11}$$
There exists an explicit infinite family of totally real multiquadratic fields $\{F_r\}_{r \ge r_0(M,\alpha)}$ of degree $d_r = 2^r$ such that every such path over $F_r$ satisfies
$$H_{\mathrm{layers}}(R) \;\ge\; \Omega_{M,\alpha}\!\left(N_{\min} \cdot \frac{\log d_r}{\log\log d_r} \cdot C_\alpha(F_r)\right). \tag{5.12}$$
In particular, since `IR54 §3:106-111` has $N_{\min} \gg_s q$, the ratio $H_{\mathrm{layers}}(R) / (q C(F_r))$ diverges as $\Omega_{s,M}(\log d_r / \log\log d_r) \to \infty$, strictly breaking the $O_B(q C(F))$ budget of `rounds/080/Lattice.md:41`.

*Proof.* For each sufficiently large integer $r \ge r_0(M, \alpha)$, put $s := r^\alpha$ and $X_r := (2^{r-1})^{1/(6M)} = (d_r/2)^{1/(6M)}$.

1. **Choice of primes**: Let $q_1 < q_2 < \dots < q_{s+r}$ be the first $s + r$ rational primes satisfying $q_j \equiv 1 \pmod 4$. By Dirichlet's theorem on primes in arithmetic progressions, $q_{s+r} \sim 2(s+r)\log(s+r) = O(r^\alpha \log r) \ll X_r$ as $r \to \infty$. Let $P_{\min} := \max(q_{s+r},\, 8 K_{\max}(2^r)) = \max(q_{s+r},\, \frac{1}{4} X_r)$. By the Prime Number Theorem, the interval $(P_{\min}, X_r]$ contains $\sim \frac{3 X_r}{4 \log X_r} \gg r^\alpha = s$ odd primes for $r \ge r_0(M, \alpha)$. Let $\mathcal{S} = \{p_1, \dots, p_s\}$ be the first $s$ odd primes in $(P_{\min}, X_r]$.
2. **$\mathbb{F}_2$-kernel construction of $F_r$**: Define the $s \times (s + r)$ matrix $\Lambda$ over $\mathbb{F}_2$ by $\Lambda_{i,j} = 0$ if $\left(\frac{q_j}{p_i}\right) = +1$ and $\Lambda_{i,j} = 1$ if $\left(\frac{q_j}{p_i}\right) = -1$. By rank-nullity, $\dim_{\mathbb{F}_2} \ker \Lambda \ge (s + r) - s = r$. Choose $r$ $\mathbb{F}_2$-linearly independent vectors $v_1, \dots, v_r \in \ker \Lambda$, set
   $$a_k := \prod_{j : (v_k)_j = 1} q_j \in \mathbb{Z}_{>1} \qquad (1 \le k \le r), \qquad F_r := \mathbb{Q}(\sqrt{a_1}, \dots, \sqrt{a_r}). \tag{5.13}$$
3. **Degree and splitting**: Because $v_1, \dots, v_r$ are $\mathbb{F}_2$-linearly independent, every nonempty subset product $\prod_{k \in I} a_k$ has odd valuation at some prime $q_j$, hence is not a square in $\mathbb{Q}$. By Kummer theory, $d_r = [F_r : \mathbb{Q}] = 2^r$ and $\operatorname{Gal}(F_r/\mathbb{Q}) \cong (\mathbb{Z}/2\mathbb{Z})^r$. For every $p \in \mathcal{S}$ and every $k \in \{1, \dots, r\}$, since $p > q_{s+r}$ is odd and $v_k \in \ker \Lambda$,
   $$\left(\frac{a_k}{p}\right) = \prod_{j : (v_k)_j = 1} \left(\frac{q_j}{p}\right) = (-1)^{(\Lambda v_k)_p} = +1.$$
   By Hensel's lemma, each $a_k$ is a unit square in $\mathbb{Q}_p$, so every $p \in \mathcal{S}$ splits completely in $F_r$.
4. **Exact root-discriminant bound**: Since every $q_j \equiv 1 \pmod 4$, we have $a_k \equiv 1 \pmod 4$ for every $k$, so the prime $2$ is unramified in every quadratic subfield $\mathbb{Q}(\sqrt{a_k})$ and hence unramified in their compositum $F_r$. Every odd prime $q \notin \{q_1, \dots, q_{s+r}\}$ is likewise unramified in $F_r$. For each ramified odd prime $q_j$, the inertia subgroup $I_{q_j} \le \operatorname{Gal}(F_r/\mathbb{Q}) \cong (\mathbb{Z}/2\mathbb{Z})^r$ is cyclic (since ramification at odd $q_j$ in a $2$-extension is tame!), so $|I_{q_j}| \le 2$. Hence every prime ideal $\mathfrak{Q} \mid q_j$ of $\mathcal{O}_{F_r}$ has ramification index $e(\mathfrak{Q}/q_j) \le 2$ and tame different exponent $v_{\mathfrak{Q}}(\mathfrak{D}_{F_r/\mathbb{Q}}) = e(\mathfrak{Q}/q_j) - 1 \le 1$, yielding
   $$v_{q_j}(\operatorname{disc}(F_r)) = \sum_{\mathfrak{Q} \mid q_j} f(\mathfrak{Q}/q_j)(e(\mathfrak{Q}/q_j) - 1) \;\le\; \frac{d_r}{2} \quad \Longrightarrow \quad \delta_{F_r} \;\le\; \frac{1}{2} \sum_{j=1}^{s+r} \log q_j. \tag{5.14}$$
   Therefore $\delta_{F_r} \le \frac{1}{2}(s + r)\log q_{s+r} = O(r^\alpha \log r)$, while $\log^\alpha(2 d_r) = ((r+1)\log 2)^\alpha = O(r^\alpha)$, so
   $$C_\alpha(F_r) = 1 + \delta_{F_r} + \log^\alpha(2 d_r) \;=\; O_\alpha(r^\alpha \log r). \tag{5.15}$$
5. **Failure of `(S)` at every $p \in \mathcal{S}$ and comparison of bounds**: For every $p \in \mathcal{S}$, $p > 8 K$, so $\rho_l \le \frac{1}{p} + \max_b \frac{1}{m_b}$ implies $\sum_{l=1}^K \rho_l \le \frac{K}{p} + \frac{1}{8} < \frac{1}{4}$. Hence $\prod_{l=1}^K (1 - \rho_l) \ge 1 - \sum_{l=1}^K \rho_l > \frac{3}{4}$, so the right-hand side of `(S)` is strictly less than $\frac{1}{4} \cdot \frac{4}{3} = \frac{1}{3}$. Meanwhile $L \ge 1 \implies 2R+1 \ge 15$ and $p \ge 5$, so the left-hand side of `(S)` is at least $1 - \frac{1}{p} - \frac{1}{2R+1} \ge 1 - \frac{1}{5} - \frac{1}{15} = \frac{11}{15} > \frac{1}{3}$. Thus (5.2) holds at **every** $p \in \mathcal{S}$.

   Moreover, every $p \in \mathcal{S}$ satisfies $p \le X_r = (d_r/2)^{1/(6M)}$, i.e., $\log p \le \frac{\log(d_r/2)}{6M}$, so $\frac{\log(d_r/2)}{3M} - \log p \ge \frac{\log(d_r/2)}{6M} = \frac{(r-1)\log 2}{6M}$. By Theorem 3B (5.10),
   $$H_{\mathrm{layers}}(R) \;\ge\; \frac{N_{\min}}{4} \cdot s \cdot \frac{(r-1)\log 2}{6 M} \;=\; \frac{N_{\min} \log 2}{24 M} \, r^\alpha (r - 1). \tag{5.16}$$
   Dividing (5.16) by (5.15) yields (5.12), since $r = \log_2 d_r$. $\square$

*Exact certified finite witnesses in `Escape.py` Section 5C*:
- At $r = 240$, $s = 200$, $M = 1$ ($d = 2^{240}$), `Escape.py` explicitly builds the $200 \times 440$ Legendre matrix over $\mathbb{F}_2$, computes 240 linearly independent concrete squarefree generators $a_1, \dots, a_{240}$, verifies $a_k \equiv 1 \pmod 4$ and $\left(\frac{a_k}{p}\right) = +1$ for all $240 \times 200$ pairs, and certifies the exact integer inequality $(2^{239})^{200} > (\prod_{p \in \mathcal{S}} p)^3 (\prod_{j=1}^{440} q_j)^6$ (mandatory pole-depth sum strictly exceeds $\delta_{F_{240}}$).
- Against the full `rounds/080/Lattice.md:7` cost $C(F_r) = 1 + \delta_{F_r} + \log^2(2 d_r)$ at $M = 1$, `Escape.py` certifies using exact rational log-brackets (zero floats) that $\frac{1}{4}\sum_{p \in \mathcal{S}}(\frac{\log(d_r/2)}{3} - \log p) > C(F_r)$ at $(r, s) = (700, 30{,}000)$ and $> 2\, C(F_r)$ at $(r, s) = (1200, 90{,}000)$.

### Theorem 3D (Exact Separation of Joint-Denominator vs. Simulation-Integrality Regimes)
In the `IR53` parameter hierarchy (`IR53 §9:318,323`, `rounds/080/Lattice.md:41`), the simulation primes satisfy $\log \ell \ge e^{-400 X} H$ while the Split-obstructing primes satisfy $\log p < \frac{\log(d/2)}{3M}$. Two distinct regimes arise:

1. **Asymptotic `IR53` regime ($H / \Lambda_F \to \infty$, fixed $X = nB$, $\log d \le \Lambda_F$)**: Here $\frac{\log(d/2)}{3M} \ll e^{-400 X} H$, so $\mathcal{S}_{\mathrm{split}} \cap \mathcal{P}_{\mathrm{sim}} = \emptyset$ asymptotically. Simulation integrality alone does not forbid inverting split primes $p \in \mathcal{S}_{\mathrm{split}}$ (as Theorem 2 explicitly demonstrates for $\ell > \max(m, p)$). Instead, **joint finite-place denominator charging** (Lemma 2.2 + Theorem 3B–3C) across $p \in \mathcal{S}_{\mathrm{split}}$ is the exact mechanism blocking small-alphabet escape within $O_B(q C(F))$.
2. **Finite-scale / large-degree regime ($3 M e^{-400 X} H < \log(d/2)$)**: Whenever a completely split prime $\ell \in \mathcal{P}_{\mathrm{sim}}$ satisfies $\ell^{3M} < d/2$ (and $\ell > 8K$), Lemma 2.4(1) forces $\Delta_w = 0$ for every $w \mid \ell$ ($\overline{\Delta}_\ell = 0$), so Theorem 3A triggers immediately at $N_0 = 1$ with zero pole allowance: simulation integrality *alone* blocks escape at $\ell$ without invoking any height budget (directly tested in `NC2` and `NC4`).

---

## 6. Explicit Scope Boundaries and Non-Circularity Check

To avoid any over-claim, we state precisely what Theorems 1–3 **do not** rule out:

1. **Layer-by-layer height vs. cross-layer product-matrix cancellation**: Theorem 3B bounds the sum of per-layer joint heights $H_{\mathrm{layers}}(R) = \sum_{l=1}^K h_{\mathrm{row}}(R^{(l)})$, matching the subadditive layer-composition framework of `IR54 §3:114-116` and `rounds/080/Lattice.md:35,41`. It does *not* exclude a hypothetical construction where individual layers invert primes $p \in \mathcal{S}$ whose denominators cancel algebraically in the overall product matrix $R = \prod_l \Pi_l R^{(l)}$ (though any such construction would require a direct discrepancy proof for $R$ rather than layer-by-layer leakage bounds).
2. **Additive cost $C_\alpha(F) = 1 + \delta_F + \log^\alpha(2d)$ vs. multiplicative cost $(1 + \delta_F)\log^b(2d)$ (`IR53:376`)**: On our family $F_r$, $\delta_{F_r} \asymp r^\alpha \log r$ and $\log d_r \asymp r$, so the multiplicative cost $(1 + \delta_{F_r})\log d_r \asymp r^{\alpha+1}\log r$ exceeds our lower bound (5.16) $\Omega(r^{\alpha+1}/M)$ by a $\log r$ factor. Thus Theorem 3C decisively breaks `rounds/080/Lattice.md:7,41`'s additive $O_B(q C(F))$ (and every additive $O_B(q C_\alpha(F))$), while leaving open whether a multiplicative cost $\Lambda_F \ll (1 + \delta_F)\log^b(2d)$ ($b \ge 1$) of `IR53:376` could admit localized paths.
3. **Layer count and tolerance regime**: Theorem 3C assumes (5.11): $K \le \frac{1}{32}(d/2)^{1/(6M)}$, $\sum \varepsilon_l \le 1/4$, and $\sum_l \max_b(1/m_b) \le 1/8$. Paths with exponentially many layers ($K \gg d^{1/(6M)}$) or large $1/m_b$ fall outside this scope (cf. `rounds/080/Split.md:44`).
4. **First-superdiagonal line decompositions to full $\mu_L(\mathcal{O}_F)$**: Theorem 3 covers localized first-superdiagonal Hermite-line + permutation paths terminating at the full uniform integral basis box $\mu_L(\mathcal{O}_F)$. It does not cover non-line-decomposed linear comparisons (`rounds/080/Split.md:44`), central moves $E = E_{13}$ (`NC6`), or terminal proper suborders / non-basis lattices. (For an $A$-scaled terminal box $\mu_L^{(A)}$ with $A \in \mathbb{Z}_{>0}$, Theorem 3A extends verbatim by setting $N_0 = 1 + v_p(A) + \lfloor 4\overline{\Delta}_p \rfloor$, giving $(4\overline{\Delta}_p + v_p(A))\log p \ge \max(0, \frac{\log(d/2)}{3M} - \log p)$, unifying `rounds/080/Split.md:54-58` with localized shifts.)
5. **Non-circularity**: No target inequality (Vojta, $abc$, Bombieri–Lang, or P0) is assumed anywhere in §§2–5. No general claim is inferred from finite samples: all theorems are proved for arbitrary number fields $F$ and parameters, while `Escape.py` certifies concrete witnesses, exact arithmetic bounds, and negative controls.

---
