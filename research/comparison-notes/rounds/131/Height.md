# Distribution of prime exponents and the minimax cost

[Guide](Studies.md) · [Finite checks](Height.py) · Conditional deduction pending independent review.

## 1. Executive Summary & Constant Provenance

1. **Exact provenance of the constant $\frac{4}{3} + \frac{1}{\sqrt{6}}$:**
   - **IR43 alone** (`brox/63189622/research/independent/45-general-height.md:10-17,139-147`) uses **two** modulus legs $n \in \{b, c\}$ and proves (conditional on IR42 and Pasten's valuation-product bound)
     $$L := \log\log c \le \left(C_2 + o(1)\right)\sqrt{W\log W}, \qquad C_2 := \sqrt{\frac{8}{3}} + \frac{1}{2} = \frac{1}{2} + \frac{2}{3}\sqrt{6} \in (2.13299, 2.13300).$$
   - **IR44 §6** (`brox/1d7774d6/research/independent/46-number-fields.md:236-256`) adds the **third** modulus leg $n = a$ (via $z = c/b$ and the close-embedding archimedean overlap of IR44 §§2–3, `brox/1d7774d6/research/independent/46-number-fields.md:101-120`) and averages all three leg inequalities by concavity of $\sqrt{\cdot}$ to obtain
     $$L \le \left(C_3 + o(1)\right)\sqrt{W\log W}, \qquad C_3 := \frac{4}{3} + \frac{1}{\sqrt{6}} = \frac{4}{3} + \frac{1}{6}\sqrt{6} \in (1.74158, 1.74159).$$
   - Both constants lie in $\mathbb{Q}(\sqrt{6})$, with exact separation $C_2 - C_3 = \frac{3\sqrt{6} - 5}{6} > 0$ since $(3\sqrt{6})^2 = 54 > 25 = 5^2$. `brox/ffcbb5ce/BOTTLENECKS.md:36-41` and `brox/8967e6f0/checkpoints/CP-S03-independent-IR76-audit-and-strengthening.md:18` quote $C_3$ as the combined IR43+IR44 rational bound.
2. **Audit outcome (IR43 §§1–3 and IR44 §6):** No soundness defect is found in the counting, pigeonhole, chart/intersection algebra, triangular-area integral, or parameter optimization of IR43 §§1–3 or IR44 §6, **conditional on** (i) IR42/IR44's unreviewed arithmetic Bogomolov–Gieseker surface inequality (Moriwaki, `brox/63189622/research/independent/44-two-modifications.md:153-251`) and (ii) Pasten's valuation-product theorem (`supplement/pasten-shimura.pdf` pp. 8–9, 69–70). Minor technical refinements (exact $d = M = \lfloor \sqrt{W} \rfloor$ removing Pasten's (4) from IR43 (7), and factor-2 range slack on small exponents) are recorded in §2.
3. **Main mathematical verdict (Barrier + Distribution-Sensitive Sharpenings):**
   - **No uniform improvement** over $\sqrt{W\log W}$, or even over the exact leading constants $C_3 = \frac{4}{3} + \frac{1}{\sqrt{6}}$ (3-leg system) and $C_2 = \sqrt{\frac{8}{3}} + \frac{1}{2}$ (2-leg system), is possible within the IR42/IR43/IR44 inequality system with Pasten's input $P_{abc} \le (\frac{8}{3} + \varepsilon)W + O_\varepsilon(1)$. We prove exact simplex minimax theorems (with **unique** maximizers) and construct explicit **abstract** prime-exponent profile families $\mathcal{P}_3(W)$ and $\mathcal{P}_2(W)$ saturating every parameter choice $(d, M, \alpha, \beta, u, n)$, generalized moduli $Q = \prod p^{r_p}$, prime-size-adapted bin counts $M_p$, and arbitrary measurable partitions of the error torus $(\mathbb{R}/\mathbb{Z})^m$.
   - **Two proven strict distribution-sensitive sharpenings** improve IR43 (7) / IR44 §6 on non-extremal distributions: (a) replacing $W_n$ by the high-exponent radical $W_n^{(\ge K)}$ with $K = \lfloor H_n / W^3 \rfloor$, and (b) prime-size-adapted binning $M_p = \min(\max(2, \lceil \log p \rceil), \lfloor \sqrt{W} \rfloor)$, dropping the rounding term to $O(\sqrt{W\log\log W})$ when large-exponent primes have $\log p \le W^{o(1)}$.
   - **Strict separation of abstract profiles from realizable triples:** $\mathcal{P}_3(W)$ and $\mathcal{P}_2(W)$ do **not** impose $a + b = c$. We prove that any coprime triple satisfying $H = O(W)$ (as predicted by `abc`) has $P_{abc} = O(W \log\log W / \log W) = o(W)$, strictly incompatible with saturating Pasten's $\frac{8}{3} W$ budget.

---

## 2. Line-by-Line Audit of IR43 §§1–3, Pasten Input, and IR44 §6

Notation (`brox/63189622/research/independent/45-general-height.md:3-8`): coprime positive integers $a \le b$ with $a + b = c$; $H = \log c$, $L = \log H = \log\log c$, $W = \log\operatorname{rad}(abc)$, $W_n = \log\operatorname{rad}(n)$ ($W = W_a + W_b + W_c$), $P_{xy} = \sum_{p \mid xy} \log v_p(xy)$, $P_{abc} = P_a + P_b + P_c$.

### 2.1 Pasten's Valuation-Product Input (`brox/63189622/research/independent/45-general-height.md:21,107-113`)
- Checked directly in `supplement/pasten-shimura.pdf` pp. 8–9 (Theorems 1.10 and 1.11) and pp. 69–70 (Theorem 16.7, arXiv:1705.09251v4): for every $\varepsilon > 0$ there exists $K_\varepsilon > 0$ such that for all coprime positive $a + b = c$,
  $$\prod_{p \mid abc} v_p(abc) \le d(abc) < K_\varepsilon \operatorname{rad}(abc)^{8/3 + \varepsilon}.$$
  Taking natural logs gives IR43 (4) verbatim: $P_{abc} \le (8/3 + \varepsilon)W + O_\varepsilon(1)$.
- Note per `brox/8967e6f0/checkpoints/CP-S03-independent-IR76-audit-and-strengthening.md:18`: arXiv:1705.09251v4 numbering (`1.10`, `16.7`) should be distinguished from the published J. Number Theory 254 (2024) numbering; the mathematical dependency is the $8/3 + \varepsilon$ valuation-product inequality itself.
- In contrast, `supplement/pasten-residue.pdf` p. 1 (Theorem 1.1) and p. 5 (§5.1) use the weaker exponent $3$ ($\sum_{p \mid R} \log v_p(abc) \le 3W + O(1)$) and yield only $L \ll W / \log W$; IR43 imports only the common-residue pigeonhole idea (`brox/63189622/research/independent/45-general-height.md:21`) and replaces Pasten's determinant/arc step with IR42.

### 2.2 Section 1: Two Choices of Modulus Leg (`brox/63189622/research/independent/45-general-height.md:23-47`)
- **Case 1 ($n = c$):** $(x, y, z) = (a, b, -a/b)$, $|1 - z| = c/b = n/y$, $z < 0$, $H_c = H$. Since $K$ in (2) adds the positive final term $\frac{d-1}{2d}(\frac{\alpha^2}{\beta}\log 2 + \beta\log 4)$, $-K$ weakens IR42 (3) (`brox/63189622/research/independent/44-two-modifications.md:37-41`). Verified.
- **Case 2 ($n = b$):** $(x, y, z) = (c, a, c/a)$, $|1 - z| = b/a = n/y$, $z = 1 + b/a \ge 2$ (since $a \le b$), and $H - \log 2 \le H_b \le H$.
  - *Strict transform equation* (`brox/63189622/research/independent/45-general-height.md:46`): $U = (T - z)/(cb/a)$. At $p \mid c$: $v_p(cb/a) = v_p(c)$, matching $(T-z)/p^{v_p(c)}$. At $p \mid b$: $v_p(cb/a) = v_p(b)$, matching $(T-1-(z-1))/p^{v_p(b)}$. At $p \mid a$: $v_p(z) = -v_p(a)$; in $S = 1/T$, $T - z = -zT(S - 1/z)$ has $v_p(-zT) = -2v_p(a)$, so $(S - 1/z)/p^{v_p(a)} = \text{unit}\cdot (T-z)/p^{-v_p(a)} = \text{unit}\cdot (T-z)/(cb/a)$. Verified.
  - *Disjoint interiors of smooth cutoff disks* (`brox/63189622/research/independent/45-general-height.md:46`): radii $R_1 = 1/2$ around $1$ and $R_z = z/4$ around $z$. Distance $z - 1 \ge 1/2 + z/4 \iff \frac{3}{4}z \ge \frac{3}{2} \iff z \ge 2$. Since IR42 §5 (`brox/63189622/research/independent/44-two-modifications.md:165-171`) supports the metric modification inside $|T - w| \le R e^{-\delta/2} < R$, the closed modification supports are strictly disjoint even at $z = 2$. Verified.
  - *Normal-frame norms and intersections* (`brox/63189622/research/independent/45-general-height.md:46`): on $A$, $\|s_A/(T-1)\| = 1/R_1 = 2 \implies \bar{A}^2 \to -\log 2$; on $B$, $\|s_B/U\| = \frac{cb/a}{R_z} = \frac{cb/a}{c/(4a)} = 4b = 4n \implies \bar{B}^2 \to -\log n - \log 4$; mixed intersection $\bar{A}\cdot\bar{B} = \log|c - a| = \log b = \log n$ (zero archimedean cross term by disjoint supports). Substituting into Moriwaki's discriminant (`brox/63189622/research/independent/44-two-modifications.md:156-160,235-249`)
    $$0 \le \frac{\alpha}{2}\log d + \beta\mathcal{H} + \frac{1}{d}\bar{D}\bar{F} - \frac{d-1}{2d}(\bar{D}^2 + \bar{F}^2)$$
    and dividing by $\beta > 0$ reproduces $K$ in IR43 (2) (`brox/63189622/research/independent/45-general-height.md:37-40`) **identically** (checked symbolically in `Height.py` Group 2.1 and concretely on 159 Case-2 coprime tests in Group 2.5).

### 2.3 Section 2: Lemma IR43.2 Line-by-Line (`brox/63189622/research/independent/45-general-height.md:48-104`)
- **Labels and circular spacing (`brox/63189622/research/independent/45-general-height.md:73-80`):** For $M \ge 2$, $u \ge 0$, $\Delta = (\alpha+\beta)/d$, $\theta_j = j\Delta$ with $0 \le j \le J_{\max} := \lfloor 1/(2M e^u \Delta) \rfloor$ satisfies $\theta_j \in [0, 1/(2M)] \subseteq [0, 1/4]$. Thus pairwise circular distance equals linear distance $|j_1 - j_2|\Delta \ge \Delta$, satisfying IR42 (1) (`brox/63189622/research/independent/44-two-modifications.md:10`). Label count $J_{\max} + 1 > 1/(2M e^u \Delta)$ holds strictly for all positive reals.
- **Rounding boxes (`brox/63189622/research/independent/45-general-height.md:80`):** For $p \mid xy$ with $|e_p| \le e^u$, $|\theta_j e_p| \le 1/(2M) \le 1/4 < 1/2$, so $f_{jp} = 0$ is unique and $\epsilon_{jp} = -\theta_j e_p$ lies in $[-1/(2M), 0]$ or $[0, 1/(2M)]$ (range $\le 1/(2M) < 1/M$). *(Minor slack note: for $M \ge 3$, $\theta_j \le 1/(M e^u)$ already yields $f_{jp} = 0$ and same-sign range $\le 1/M$, saving at most $\log 2$ inside $\log(4M)$, which is $O(1)$.)* For the remaining $m(u)$ primes with $|e_p| > e^u$, partitioning $[-1/2, 1/2]$ into $M$ subintervals of length $1/M$ yields $M^{m(u)}$ boxes, each having error range $\le 1/M$ at every $p \mid xy$.
- **Distinctness mod $Q$ and nonunit residues (`brox/63189622/research/independent/45-general-height.md:82`):** Since $B_0 > 0$, $B_0 < G < \log Q$ implies $1 < Q e^{-G} < Q$. Hence $1 \le \rho \le \lfloor Q e^{-G} \rfloor < Q$, so for fixed $j$ the $\rho$'s are distinct mod $Q$. Since $x, y, n$ are pairwise coprime, $w_j = \prod_{p \mid xy} p^{f_{jp}} \in (\mathbb{Z}/Q\mathbb{Z})^\times$, preserving distinctness of $\rho w_j \bmod Q$. For any $d$ pairs in one class, $j_1, \dots, j_d$ are distinct; at every $p \nmid xy$, $\lambda_i = \rho_i w_{j_i}$ is $p$-integral ($v_p(\lambda_i) = v_p(\rho_i) \ge 0$), $v_p(\lambda_i - \lambda_1) \ge v_p(Q)$, and $v_p(\lambda_1) + \alpha v_p(n) \ge \lfloor \alpha v_p(n) \rfloor = v_p(Q)$, so $m_p \ge v_p(Q)$ even when the common residue shares a factor with $Q$. Verified.
- **Upper bound on $\mathcal{H}$ and pigeonhole (`brox/63189622/research/independent/45-general-height.md:84-97`):** Using $|z| = \prod_{p \mid xy} p^{e_p}$, $|\lambda_i||z|^{-\theta_{j_i}} = \rho_i \prod_{p \mid xy} p^{\epsilon_{j_i p}} \le Q e^{-G} \prod_{p \mid xy} p^{\max_k \epsilon_{j_k p}}$, while $m_p \ge \min_k \epsilon_{j_k p}$ at $p \mid xy$ and $m_p \ge v_p(Q)$ at $p \nmid xy$. Thus $\mathcal{H} \le \frac{1}{2}\log d - G + (W_x + W_y)/M < -K$, contradicting IR42 (2). Every class has $\le d - 1$ pairs. Since $\lfloor X \rfloor > X/2$ strictly for every real $X \ge 1$ (check: for $1 \le X < 2$, $\lfloor X \rfloor = 1 > X/2$; for $X \ge 2$, $\lfloor X \rfloor > X - 1 \ge X/2$), the pair count exceeds $\frac{Q e^{-G}}{4M e^u \Delta}$. Comparing with $(d-1)Q M^{m(u)}$, cancelling $Q$, substituting $\Delta = (\alpha+\beta)/d$, using $(d-1)/d < 1$, and taking $G \downarrow B_0$ yields the first inequality of IR43 (3). Verified.
- **Triangular-area integral (`brox/63189622/research/independent/45-general-height.md:96-103`):** Setting $J = \inf_{u \ge 0} (u + m(u)\log M)$, every $u \in [0, J]$ satisfies $m(u)\log M \ge J - u$. Integrating $u \in [0, J]$ gives
  $$\frac{J^2}{2} = \int_0^J (J - u)\,du \le \log M \int_0^\infty m(u)\,du = (\log M)\sum_{p \mid xy} \log|e_p| = P_{xy}\log M,$$
  since $|e_p| \ge 1$ for all $p \mid xy$. At $P_{xy} = 0$, every $|e_p| = 1$, so $m(0) = 0$ and $J = 0$. Verified.

### 2.4 Section 3: Parameter Optimization & Uniform Bound (`brox/63189622/research/independent/45-general-height.md:105-148`)
- **Bounded-$W$ reduction (`brox/63189622/research/independent/45-general-height.md:115`):** $H = \sum_{p \mid c} v_p(c)\log p \le (\max_{p \mid c} v_p(c)) W_c \le (\prod_{p \mid abc} v_p(abc)) W = W \exp(P_{abc})$ holds for all coprime $a + b = c \ge 2$ (equality at $1 + 1 = 2$). Verified.
- **Parameters (`brox/63189622/research/independent/45-general-height.md:117-126`):** For $H > W^4$, $S = \sqrt{W\log W}$, $d = M = \lceil \sqrt{W} \rceil$, $T = W_n + 4S$, $\alpha = T/H_n$, $r = \sqrt{T/\log d}$, $\beta = \alpha/r$: for large $W$, $r \gg (W/\log W)^{1/4} > 1$ and $0 < \beta < \alpha \ll W^{-3} < 1$. Approximating $\alpha$ from above by $\alpha' \in \mathbb{Q}$ and $\beta$ by $\beta' \in \mathbb{Q}_{>0}$ preserves $\log Q(\alpha') \ge \alpha' H_n - W_n \ge T - W_n = 4S$ uniformly while $B_0(\alpha', \beta')$ converges continuously to $B_0(\alpha, \beta)$.
- **Bound (6) on $B_0$ (`brox/63189622/research/independent/45-general-height.md:128-136`):**
  - $\frac{\alpha}{2\beta}\log d + \frac{d-1}{2d}\beta H_n = (1 - \frac{1}{2d})\sqrt{T\log d} \le \sqrt{T\log d}$;
  - $(W_x + W_y)/M \le \sqrt{W}$; $T/d \le \sqrt{W} + 4\sqrt{\log W}$; $\frac{1}{2}\log d = \frac{1}{4}\log W + O(W^{-1/2})$;
  - $\alpha r = T^{3/2}/(H_n\sqrt{\log d}) \ll W^{-5/2}(\log W)^{-1/2} = o(1)$;
  - $\sqrt{(W_n + 4S)\log d} \le \sqrt{W_n\log d} + 2\sqrt{S\log d}$ with $2\sqrt{S\log d} = O(W^{1/4}(\log W)^{3/4}) = o(\sqrt{W})$;
  - $\log d \le \frac{1}{2}\log W + W^{-1/2} \implies \sqrt{W_n\log d} \le \sqrt{\frac{1}{2} W_n\log W} + W^{1/4}$.
  Hence $B_0 \le \sqrt{\frac{1}{2} W_n\log W} + O(\sqrt{W}) \le (\frac{1}{\sqrt{2}} + o(1))S < 4S$ for large $W$. Also $\log\frac{1}{\alpha + \beta} = \log H_n - \log T - \log(1 + 1/r) = L - O(\log W)$. Verified.
- **Bound (7) and minor cleanup (`brox/63189622/research/independent/45-general-height.md:136-147`):** With $M = \lceil \sqrt{W} \rceil$, $2\log M \le \log W + 2 W^{-1/2}$, so $\sqrt{2 P_{xy}\log M} \le \sqrt{P_{xy}\log W} + \sqrt{2 P_{xy} W^{-1/2}}$; absorbing the second term into $O(\sqrt{W})$ uses $P_{xy} = O(W)$ from (4) with one fixed tolerance, exactly as noted on line 145. *(Cleanup: choosing $d = M = \lfloor \sqrt{W} \rfloor$ for $W \ge 4$ satisfies $2\log M \le \log W$ and $\log d \le \frac{1}{2}\log W$ identically, decoupling (7) from (4) while changing $(W_x + W_y)/M$ by $O(1)$.)* Finally, picking $n \in \{b, c\}$ with $W_n = \min(W_b, W_c) \le W/2$ and $P_{xy} \le P_{abc} \le (8/3 + \varepsilon)W + O_\varepsilon(1)$ yields IR43 (1) with constant $\sqrt{8/3} + 1/2$. Verified.

### 2.5 Audit of IR44 §6: The Third Leg $n = a$ (`brox/1d7774d6/research/independent/46-number-fields.md:236-256`)
- Setting $z = c/b = 1 + a/b \in (1, 2]$ gives $S_1 = \{p \mid a\}$, $B = \log a$, $W_1 = W_a$, $P_{xy} = P_{bc}$.
- At the real embedding: if $a/b \le 1/2$ (close), $J = \log(b/a)$ and $A = B + J = \log b \in [H - \log 2, H]$ (including $a = 1$); if $a/b > 1/2$ (nonclose), $J = 0$ and $c = a + b < 3a$, so $A = \log a \in (H - \log 3, H - \log 2]$. Thus $H - \log 3 < A \le H$ in all cases with $c > 2$.
- Over $\mathbb{Q}$ ($D = 1$, $r_1 = 1$, $r_2 = 0$, $\mathfrak{d} = 0$), IR44 Lemma 44.3 (`brox/1d7774d6/research/independent/46-number-fields.md:140-199`) yields the same asymptotic form $L \le \sqrt{P_{bc}\log W} + \sqrt{\frac{1}{2}W_a\log W} + O(\sqrt{W})$. Averaging across $n \in \{a, b, c\}$ and applying concavity of $\sqrt{\cdot}$ yields
  $$\frac{1}{3}\sum_{n \in \{a,b,c\}} \sqrt{P_{abc} - P_n} \le \sqrt{\frac{2}{3} P_{abc}} \le \left(\frac{4}{3} + o(1)\right)\sqrt{W}, \qquad \frac{1}{3}\sum_{n \in \{a,b,c\}} \sqrt{\frac{1}{2} W_n} \le \sqrt{\frac{1}{6} W} = \frac{1}{\sqrt{6}}\sqrt{W},$$
  proving IR44 (9) (`brox/1d7774d6/research/independent/46-number-fields.md:251-254`) with leading constant $C_3 = \frac{4}{3} + \frac{1}{\sqrt{6}}$. Verified.

---

## 3. Two Proven Distribution-Sensitive Sharpenings (Local Conditional Deductions)

Both sharpenings below use only the exact hypotheses of IR43 Lemma IR43.2 / IR44 Lemma 44.3 (no new external input).

### Proposition 3.1 (High-Exponent Modulus Radical $W_n \mapsto W_n^{(\ge K)}$)
For a leg $n \in \{a, b, c\}$ with $H_n > W^4$ (or $A_n > W^4$ in IR44 §6), set $K := \lfloor H_n / W^3 \rfloor$ and $W_n^{(\ge K)} := \sum_{p \mid n,\, v_p(n) \ge K} \log p \le W_n^{(\ge 2)} \le W_n$. Then (conditional on IR42/IR44 §§2–3)
$$L \le \sqrt{P_{xy}\log W} + \sqrt{\tfrac{1}{2} W_n^{(\ge K)}\log W} + O(\sqrt{W}).$$

*Proof.* Split $S_n = S_n^{< K} \sqcup S_n^{\ge K}$. For any $\alpha > 0$,
$$\log Q(\alpha) = \sum_{p \mid n} \lfloor \alpha v_p(n) \rfloor \log p \ge \sum_{p \in S_n^{\ge K}} (\alpha v_p(n) - 1)\log p = \alpha H_n - W_n^{(\ge K)} - \alpha \sum_{p \in S_n^{< K}} v_p(n)\log p.$$
Since $\sum_{p \in S_n^{< K}} v_p(n)\log p \le K W_n$, setting $T = W_n^{(\ge K)} + 4S$, $d = M = \lfloor \sqrt{W} \rfloor$, and $\alpha = T / H_n$ yields $\alpha K W_n \le T/W^2 = O(W^{-1}) = o(1)$. Hence for rational $\alpha' > \alpha$, $\log Q(\alpha') \ge 4S - o(1) > B_0$, while $B_0 \le \sqrt{\frac{1}{2} W_n^{(\ge K)}\log W} + O(\sqrt{W})$. (For $n = a$ in IR44 §6, the same inequality holds for $\nu + \alpha J = \log Q(\alpha) + \alpha J \ge \alpha(B + J) - W_a^{(\ge K)} - \alpha K W_a$.) $\square$

### Proposition 3.2 (Prime-Size-Adapted Binning)
In IR43 §2 with $d = M = \lfloor \sqrt{W} \rfloor$, partition $[-1/2, 1/2]$ for each prime $p \mid xy$ with $|e_p| > e^u$ into $M_p := \min(\max(2, \lceil \log p \rceil), M)$ intervals of length $1/M_p$ (leaving $|e_p| \le e^u$ unboxed). Put $c_p := \mathbf{1}_{\lceil \log p \rceil \le M} + \log M_p \le \frac{1}{2}\log W + 1$. Then (conditional on IR42 and Pasten's (4))
$$L \le \sqrt{2 \sum_{p \mid xy} c_p \log|e_p|} + \sqrt{\tfrac{1}{2} W_n^{(\ge K)}\log W} + O(\sqrt{W}).$$

*Proof.* For fixed $u \ge 0$, the box error satisfies
$$E_{\text{box}}(u) \le \sum_{|e_p| \le e^u} \frac{\log p}{2M} + \sum_{|e_p| > e^u} \frac{\log p}{M_p} \le \frac{W_{xy}}{M} + \sum_{|e_p| > e^u} \mathbf{1}_{\lceil \log p \rceil \le M},$$
because $M_p \ge \log p$ whenever $\lceil \log p \rceil \le M$. The log box count is $\sum_{|e_p| > e^u} \log M_p$, so $E_{\text{box}}(u) + \log N_{\text{box}}(u) \le W_{xy}/M + \widetilde{m}(u)$ where $\widetilde{m}(u) := \sum_{p \mid xy,\, |e_p| > e^u} c_p$. Put $\widetilde{J} := \inf_{u \ge 0}(u + \widetilde{m}(u))$. Integrating $\widetilde{m}(u) \ge \widetilde{J} - u$ over $[0, \widetilde{J}]$ yields $\widetilde{J}^2/2 \le \int_0^\infty \widetilde{m}(u)\,du = \sum_{p \mid xy} c_p \log|e_p| \le (\frac{1}{2}\log W + 1)P_{xy}$. Choosing $u^*$ with $u^* + \widetilde{m}(u^*) \le \widetilde{J} + 1$, every term $\mathbf{1}_{\lceil\log p\rceil \le M}$ is bounded by $c_p$ (since $\log M_p > 0$), so $\sum_{|e_p| > e^{u^*}} \mathbf{1}_{\lceil\log p\rceil \le M} \le \widetilde{m}(u^*) \le (\sqrt{8/3} + o(1))S < 2S$. Therefore at $u = u^*$, $B_0(u^*) \le (\frac{1}{\sqrt{2}} + 2 + o(1))S < 3S < 4S \le \log Q$, preserving strict feasibility and giving the stated bound. Whenever large-exponent primes satisfy $\log p \le W^{o(1)}$, $c_p = o(\log W)$ (specifically $O(\log\log W)$ for $\log p \le (\log W)^A$), strictly beating $\sqrt{W\log W}$ in the rounding term. $\square$

---

## 4. Exact Structural Barrier: Simplex Minimax & Optimizing Abstract Profiles

### 4.1 Exact Simplex Minimax Theorems
For normalized variables $w_a, w_b, w_c \ge 0$ with $w_a + w_b + w_c = 1$ and $p_a, p_b, p_c \ge 0$ with $p := p_a + p_b + p_c \le \kappa$ ($\kappa = 8/3$):

- **Theorem 4.1 (3-leg minimax, IR44 §6):**
  $$\max_{p, w} \min_{n \in \{a,b,c\}} \left(\sqrt{p - p_n} + \sqrt{\tfrac{1}{2} w_n}\right) = \sqrt{\frac{2\kappa}{3}} + \frac{1}{\sqrt{6}} \stackrel{\kappa=8/3}{=} \frac{4}{3} + \frac{1}{\sqrt{6}} = C_3,$$
  attained **uniquely** at $(p_a, p_b, p_c; w_a, w_b, w_c) = (\frac{\kappa}{3}, \frac{\kappa}{3}, \frac{\kappa}{3}; \frac{1}{3}, \frac{1}{3}, \frac{1}{3})$.
  *Proof.* Upper bound by unweighted averaging + strict concavity of $\sqrt{\cdot}$; equality in both Jensen steps holds iff $p - p_a = p - p_b = p - p_c$ and $w_a = w_b = w_c$, uniquely forcing the symmetric point, where all three legs equal $C_3$. $\square$

- **Theorem 4.2 (2-leg minimax, IR43):**
  $$\max_{p, w} \min_{n \in \{b,c\}} \left(\sqrt{p - p_n} + \sqrt{\tfrac{1}{2} w_n}\right) = \sqrt{\kappa} + \frac{1}{2} \stackrel{\kappa=8/3}{=} \sqrt{\frac{8}{3}} + \frac{1}{2} = C_2,$$
  attained **uniquely** at $(p_a, p_b, p_c; w_a, w_b, w_c) = (\kappa, 0, 0; 0, \frac{1}{2}, \frac{1}{2})$.
  *Proof.* Average the $b, c$ legs: $\min_{n \in \{b,c\}} \le \sqrt{\frac{p + p_a}{2}} + \sqrt{\frac{1 - w_a}{4}} \le \sqrt{\kappa} + \frac{1}{2}$; strict concavity + monotonicity force $p_a = p = \kappa$, $p_b = p_c = 0$, $w_a = 0$, $w_b = w_c = 1/2$. $\square$

### 4.2 Explicit Optimizing Abstract Prime-Exponent Profile Families $\mathcal{P}_3(W)$ and $\mathcal{P}_2(W)$

**Definition (Abstract prime-exponent profile — strictly non-triple).** Three pairwise disjoint finite prime sets $S_a, S_b, S_c$ with integer exponents $v_p \ge 1$ satisfying $W_a + W_b + W_c = W$, $H_n = \sum_{p \in S_n} v_p \log p \in [H - W, H]$ ($L = \log H$), and $P_{abc} = \sum_{p \in S_a \cup S_b \cup S_c} \log v_p < \frac{8}{3} W$, **without** imposing the additive equation $a + b = c$.

**Construction of $\mathcal{P}_3(W)$ (large $W$):** Set $M_0 := \lfloor \sqrt{W} \rfloor$, $\delta := 1/\lfloor \log W \rfloor$, $k := \lfloor \frac{4}{3}\sqrt{W/\log W} \rfloor - 2$, and $L_{\text{target}} := C_3 \sqrt{W\log W}$ ($H = e^{L_{\text{target}}}$). For each leg $n \in \{a, b, c\}$ take $S_n = \{q_n\} \sqcup S_n^{\text{stair}}$ (all primes distinct across $a, b, c$):
1. **Geometric staircase $S_n^{\text{stair}}$:** $k$ primes $p_{n,1}, \dots, p_{n,k}$ each of size $\log p_{n,r} = \frac{\delta W}{3k} + O(1) \sim \frac{\sqrt{W}}{4\sqrt{\log W}}$ (ample supply by PNT), with exact integer exponents $v_{p_{n,r}} := M_0^{2r}$ ($1 \le r \le k$). Then $W_n^{\text{stair}} = \frac{\delta}{3}W + O(k)$, $P_n^{\text{stair}} = k(k+1)\log M_0 = \frac{8}{9}W - \Theta(\sqrt{W\log W})$, and $\log H_n^{\text{stair}} \le 2k\log M_0 + \log W \le \frac{4}{3}\sqrt{W\log W} + O(\log W) \ll L_{\text{target}}$.
2. **Modulus-blocking bulk prime $q_n$:** one prime with $\log q_n = W_q := \frac{1-\delta}{3}W + O(1)$ and exponent $V_n := \lfloor (H - H_n^{\text{stair}})/\log q_n \rfloor$. Then $W_a + W_b + W_c = W$, $\log V_n < L_{\text{target}}$, and the $-2$ offset in $k$ gives $P_n = P_n^{\text{stair}} + \log V_n < \frac{8}{9}W$, hence $P_{abc} < \frac{8}{3}W$ strictly.

**Theorem 4.3 (Exact Structural Barrier on $\mathcal{P}_3(W)$).** On $\mathcal{P}_3(W)$, for **every** leg $n \in \{a, b, c\}$, **every** integer $d \ge 2$, **every** integer $M \ge 2$, **every** $\beta \in (0, 1]$, **every** feasible $\alpha \in (0, 1]$ with $\log Q_n(\alpha) > B_0$, and **every** $u \ge 0$, the exact finite IR43/IR44 upper-bound functional satisfies
$$B_0 + \log(4M) + u + m_n(u)\log M \ge \left(\frac{4}{3} + \frac{1}{\sqrt{6}}\right)\sqrt{W\log W} - O\!\left(\sqrt{\frac{W}{\log W}}\log\log W\right).$$

*Proof.*
1. **Exact $M$-block lower bound (all $M \ge 2$):** On $S_x^{\text{stair}} \cup S_y^{\text{stair}}$, for $u \in [2r\log M_0, 2(r+1)\log M_0)$ ($0 \le r \le k - 1$) we have $m_n(u) \ge 2(k - r)$, minimized at left endpoints $u = 2r\log M_0$:
   $$J_n(M) \ge \min_{0 \le r \le k} \left(2r\log M_0 + 2(k-r)\log M\right) = 2k \min(\log M_0, \log M).$$
   If $M \ge M_0$, $J_n(M) \ge 2k\log M_0$. If $2 \le M < M_0$, $g(M) := \frac{2W/3}{M} + 2k\log M$ has $g'(M) = (2kM - \frac{2}{3}W)/M^2 < 0$ for all $M < W/(3k)$; since $M_0 \sim \sqrt{W} \ll \frac{1}{4}\sqrt{W\log W} \sim W/(3k)$, $g(M) \ge g(M_0) > 2k\log M_0$. Thus for **all** $M \ge 2$,
   $$\frac{W_{xy}}{M} + J_n(M) \ge 2k\log M_0 = \frac{4}{3}\sqrt{W\log W} - O(\log W).$$
2. **Exact feasibility & $d$-block lower bound (all $d \ge 2$, $\beta$, feasible $\alpha$):** Since $L_{\text{target}} - \log W_q - 1 > 2k\log M_0$, we have $V_n > M_0^{2k} \ge v_p$ for all $p \in S_n^{\text{stair}}$. Hence for **every** $\alpha < 1/V_n$, $\lfloor \alpha v_p \rfloor = 0$ for every $p \in S_n$, giving $Q_n(\alpha) = 1$ and $\log Q_n(\alpha) = 0 \le B_0$ (infeasible). Therefore every feasible $\alpha$ satisfies $T := \alpha H_n \ge H_n/V_n \ge W_q$. By AM-GM in $s = \beta H_n > 0$,
   $$\frac{\alpha}{2\beta}\log d + \frac{d-1}{2d}\beta H_n + \frac{\alpha H_n}{d} \ge \sqrt{\frac{d-1}{d} T\log d} + \frac{T}{d} \ge \sqrt{\frac{d-1}{d} W_q\log d} + \frac{W_q}{d}.$$
   Splitting at $d_{\text{cut}} := \lfloor \sqrt{W_q}/\log W_q \rfloor$: for $d \le d_{\text{cut}}$, $W_q/d \ge \sqrt{W_q}\log W_q$; for $d > d_{\text{cut}}$, $\log d \ge \frac{1}{2}\log W_q - \log\log W_q$ and $(d-1)/d = 1 - O(W_q^{-1/2}\log W_q)$, giving $\sqrt{\frac{1}{2} W_q \log W_q} - O(\sqrt{W/\log W}\log\log W) = \frac{1}{\sqrt{6}}\sqrt{W\log W} - O(\sqrt{W/\log W}\log\log W)$.
3. Summing (1) and (2) completes the proof. $\square$

**Analogous 2-leg barrier $\mathcal{P}_2(W)$:** Place a single-leg staircase of $k = \lfloor \sqrt{\frac{32}{3} W/\log W} \rfloor - 6$ primes with $v_{a,r} = M_0^r$ on leg $a$ ($W_a = \delta W$, $P_a < \frac{8}{3}W$) and bulk primes $q_b, q_c$ of size $W_q = \frac{1-\delta}{2}W$ on legs $b, c$. The same argument gives $\ge (\sqrt{8/3} + 1/2)\sqrt{W\log W} - O(\sqrt{W/\log W}\log\log W)$ for both $n = b$ and $n = c$.

### 4.3 Robustness of the Barrier Against Four Natural Extensions
On $\mathcal{P}_3(W)$, the exact barrier $C_3\sqrt{W\log W}$ **survives unchanged** under all four natural extensions of the method:
1. **High-exponent modulus radical (Prop. 3.1):** Since $V_n \sim H / W_q \gg H / W^3 = K$, $q_n \in S_n^{(\ge K)}$, so $W_n^{(\ge K)} \ge W_q = (\frac{1}{3} - o(1))W$.
2. **Prime-size-adapted binning (Prop. 3.2):** Every staircase prime satisfies $\log p_{n,r} \sim \frac{\sqrt{W}}{4\sqrt{\log W}}$, hence $\log\log p_{n,r} = (\frac{1}{2} - o(1))\log W$, leaving $c_p = (\frac{1}{2} - o(1))\log W$.
3. **Generalized moduli $Q = \prod_{p \mid n} p^{r_p}$ with fractional $m_p = \min(\alpha v_p(n), r_p)$:** Setting $r_{q_n} = 1$ and $\alpha V_n = \tau \in (0, 1]$ gives $\log Q_{\text{eff}} = \tau W_q$ and modulus overpay $\log Q - \log Q_{\text{eff}} = (1 - \tau)W_q$. The combined cost $f(\tau) = (1 - \tau)W_q + \sqrt{\frac{1}{2}\tau W_q \log W}$ satisfies $f(\tau) - f(1) = (1 - \sqrt{\tau})[(1 + \sqrt{\tau})W_q - \sqrt{\frac{1}{2} W_q\log W}] > 0$ for all $\tau \in (0, 1)$ whenever $2 W_q > \log W$, so $\tau = 1$ (floor) is strictly optimal.
4. **Arbitrary measurable partitions of the error torus $(\mathbb{R}/\mathbb{Z})^m$:** Any measurable class $B$ whose actual IR42 finite error $\sup_{x \in B}\sum_{r=1}^m (x_r - \inf_{y \in B} y_r) w_r \le \eta$ is contained in the one-sided weighted simplex $\Delta(c(B), \eta)$ of volume $\frac{\eta^m}{m!\prod_{r=1}^m w_r}$. Therefore any covering of $[0, 1]^m$ by $N_{\text{classes}}$ such sets satisfies (using $m! \ge (m/e)^m$ and $w_r = W_1/m$ on equal-weight primes)
   $$\eta + \log N_{\text{classes}} \ge \eta + m\log\!\left(\frac{W_1}{e\eta}\right) = m\log\!\left(\frac{W_1}{m}\right) + m\left(\frac{\eta}{m} - 1 - \log\frac{\eta}{m}\right) \ge m\log\!\left(\frac{W_1}{m}\right).$$
   For $m \asymp \sqrt{W/\log W}$ and $W_1 = \frac{2\delta}{3}W$ ($\delta = 1/\log W$), $m\log(W_1/m) = (\frac{1}{2} - o(1))m\log W$, proving no torus partition beats the $\frac{1}{2}\log W$ entropy per prime.

### 4.4 Strict Separation from Arithmetically Realizable Coprime Triples $a + b = c$
**Proposition 4.4.** If a sequence of coprime positive triples $a + b = c$ satisfies $H \le C W$ for a constant $C > 0$ (in particular, under the $abc$ conjecture), then as $W \to \infty$,
$$P_{abc} = \sum_{p \mid abc} \log v_p(abc) \le (1 + o(1)) \frac{W \log\log W}{\log W} = o(W).$$

*Proof.* Put $k = \omega(abc)$. Since $\sum_{p \mid abc} v_p(abc)\log p = \log(abc) \le 3H \le 3CW$ and $\log v_p = \log(v_p\log p) - \log\log p \le \log(v_p\log p) - \log\log 2$, Jensen's inequality gives $P_{abc} \le k \log(\frac{3CW}{k\log 2})$. By the prime-counting bound (`brox/1d7774d6/research/independent/46-number-fields.md:228-232`), $k \le (1 + o(1))W/\log W$. Since $x \mapsto x\log(A/x)$ increases for $x \le A/e$, substituting $k$ yields $P_{abc} \le (1 + o(1))\frac{W\log\log W}{\log W}$. $\square$

Hence the optimizing profiles $\mathcal{P}_3(W), \mathcal{P}_2(W)$ (which have $P_{abc} \sim \frac{8}{3}W$ and $L \sim C_3\sqrt{W\log W}$) are **purely abstract limits of the inequality system** and must never be conflated with realized triples $a + b = c$. On the 7 concrete realizable coprime triples tested in `Height.py` Group 2.4 (including all five high-quality triples from `supplement/pasten-shimura.pdf` p. 9), $P_{abc}/W$ stays far below $8/3$.
