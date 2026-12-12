# Complex-Place Audit, Sharper Free-Set Exponents, and Exact Barriers

- **Primary targets:** `rounds/085/Packing.md` (lines 1–21), `rounds/086/Bound.md` (lines 1–39)
- **Companion targets:** `rounds/085/Energy.md`, `rounds/085/Bound.md`, `rounds/085/Quadratic.md`, `rounds/085/check.py`, `rounds/086/Projective.md`, `rounds/086/Tests.md`, `rounds/086/check.py`, `rounds/084/Packing.md`, `rounds/084/Moment.md`, `rounds/084/Norm.md`, `rounds/084/Gap.md`, `rounds/088/Status.md`, `formal/SelectivePacking.lean`, `brox/main/manuscript/24-number-field-quotients.md`, `brox/main/manuscript/34-trace-norm-obstruction.md`
- **Companion verifier:** `studies/Packing/Packing.py` (stdlib-only, zero floats, 8,741 exact checks, 7 deliberate failing negative controls)

---

## Main claim

We audited `rounds/085/Packing.md` and `rounds/086/Bound.md` (together with their counting inputs in `rounds/085/Energy.md`, `rounds/086/Projective.md`, and `rounds/084/Moment.md`) over number fields $F$ with complex places ($r_2 > 0$: imaginary quadratic, mixed signature, and totally complex CM fields), tested determinant normalization and Minkowski covolume factors ($2^{-r_2}$), audited every case of the prefix dichotomy, and systematically optimized alternative free sets and unweakened constraints.

**Main findings (all local conditional deductions / exact computations; no P0 exit and no pointwise $abc$ claim):**

1. **No signature-dependent failure in `rounds/085/Packing.md` or `rounds/086/Bound.md`:**
   - The product-formula identity, middle-magnitude triangle inequality (`rounds/085/Packing.md:3-7`), determinant divisibility and archimedean lower bound (`rounds/085/Packing.md:15-17`), disk/interval covering (`rounds/085/Packing.md:19`), Minkowski cylinder volume and class-number bounds (`rounds/085/Energy.md:23`, `rounds/086/Bound.md:12`), projective row counting (`rounds/086/Projective.md:5-42`), and all three prefix-dichotomy branches (`rounds/086/Bound.md:26-37`, `formal/SelectivePacking.lean:13-43`) hold uniformly over all signatures $(r_1, r_2)$ with $d = r_1 + 2 r_2$, including nonprincipal class groups.
   - **Four minor prose/edge-case clarifications identified and closed:**
     1. In `rounds/085/Packing.md:13`, over $\mathbb{C}$ all three magnitudes can tie (equilateral triangle $1 + \omega + \omega^2 = 0$ in $\mathbb{Q}(\omega)$, impossible over $\mathbb{R}$), so tie-breaking must explicitly pick *distinct* indices (e.g., smallest $\arg\max$, largest $\arg\min$); also one fixed representative embedding $\sigma_v$ is selected per complex place $v$.
     2. In `rounds/085/Energy.md:23`, the prose compares $\prod R_v^{d_v} = 2^d e^{d\delta/2}/NJ$ directly to $\operatorname{covol}_{\mathrm{std}}(J^{-1}) = 2^{-r_2}\sqrt{|\Delta_F|}/NJ$ without writing the intermediate body-volume vs. Minkowski factor $2^{r_1}\pi^{r_2}/2^d$; the exact volume ratio is $2^d(\pi/2)^{r_2} > 1$ (indeed even radius factor $c = 1$ gives $(\pi/2)^{r_2} \ge 1$).
     3. In `rounds/085/Energy.md:13`, the fixed-radical exponent-choice count above the cutoff $Y = \sqrt{H}$ is justified by compositions $\binom{S_2}{k_2} \le 2^{S_2}$ rather than by the divisor product $\prod(1+e_{\mathfrak{p}}) \le 2^{S_2}$; both give $\exp(O(dE))$.
     4. In `formal/SelectivePacking.lean:22-33`, the Lean file checks the three scalar elimination implications from hypothesized inequalities `(1)` and `(2)`, omitting the final $(h, R, \delta) \mapsto (H, \alpha H)$ elimination and the dominance $3\alpha/5 < (1+27\alpha)/45$.

2. **Strictly sharper exponents proved within the exact same round 85–86 machinery (uniform over all $F$, all $d = r_1 + 2r_2$, and all $\delta \ge 0$):**

| Method / Free-set regime | Linear bound (up to $+ O(E)$) | $C(\alpha)$ for $\alpha \in [0, 1]$ | At $\alpha = 1$ | Crossover with $2\alpha/3$ |
|---|---|---|---|---|
| `rounds/084/Norm.md:16-18` (pairs) | $3q \le 2R$ | $2\alpha/3$ | $2/3 \approx 0.666667$ | — |
| `rounds/085/Bound.md:7` (9 blocks, any $F$) | $71q \le 2H + 44\alpha H$ | $\min(2\alpha/3, (2+44\alpha)/71)$ | $46/71 \approx 0.647887$ | $\alpha = 3/5$ |
| `rounds/085/Bound.md:9` (9 blocks, $\mathbb{Q}$) | $105q \le 3H + 65\alpha H$ | $\min(2\alpha/3, (3+65\alpha)/105)$ | $68/105 \approx 0.647619$ | $\alpha = 3/5$ |
| `rounds/086/Bound.md:6` (fixed chain `A, B1, B2, B3`, weak $P$) | max of 3 branches | $\min(2\alpha/3, \max(\frac{1+27\alpha}{45}, \frac{3+5\alpha}{13}))$ | $28/45 \approx 0.622222$ | $\alpha = 9/11$ |
| **Weak-$P$ all subsets of $\{A_i, B_i\}$** (10 Farkas leaves) | $71q \le 15h + 29(R+\delta) + 71e$ | $\min(2\alpha/3, (15+29\alpha)/71)$ | **$44/71 \approx 0.619718$** | $\alpha = 9/11$ |
| **Weak-$P$ all subsets of $\{A_i, B_i, C_i\}$** (15 Farkas leaves) | $81q \le 18h + 32(R+\delta) + 81e$ | $\min(2\alpha/3, (18+32\alpha)/81)$ | **$50/81 \approx 0.617284$** | $\alpha = 9/11$ |
| **Theorem A:** Unweakened `Projective.md:7` + per-coord $h_i \le h$, **$K=5$, $k \in \{2,3\}$, same 4 prefixes** (10 Farkas leaves) | $13q \le 3h + 5R + \frac{3}{2}\delta + 13e$ | $\min(2\alpha/3, (3+5\alpha)/13)$ | **$8/13 \approx 0.615385$** | $\alpha = 9/11$ |
| **Theorem B:** Unweakened `Projective.md:7` + per-coord $h_i \le h$, **$K=7$, $k \in \{2,3,5\}$, adaptive free-set tree on $\{2,3,4,5\}$** (55 Farkas leaves) | $33q \le 3h + 17(R+\delta) + \frac{1027}{31}e$ | $\min(2\alpha/3, (3+17\alpha)/33)$ | **$20/33 \approx 0.606061$** | **$\alpha = 3/5$** |

3. **Exact barriers proved by explicit exact rational witnesses:**
   - **Universal all-$K$ discrete-block / single-prime barrier at $\alpha = 1$: $q = 20/33$.** An explicit 6-block profile (using multiplicities $1, 3, 4, 5$ and zero remainder) satisfies every inequality of `Packing.md`, `Energy.md`, and `Projective.md:7` for *all* $k \ge 2$ and survives *all* $2^6 = 64$ prime-power free subsets (as well as partial-exponent and multiplicity-1 fixing) at $q = 20/33$. If each block is a single prime ideal, even prime-norm splitting cannot subdivide it. Thus **Theorem B is exactly sharp at $\alpha = 1$ for the entire method across all $K \ge 7$**.
   - **Cutoff-specific discrete barriers:** $q = 8/13$ is exact for $k \in \{2,3\}$ (first unconstrained prime $p = 5$, even freeing $\{2,3,4\}$); for every prime cutoff $p \ge 5$, the lower-endpoint barrier is $\alpha_p = 9/(2p+1)$ with $q = 2\alpha_p/3 = 6/(2p+1)$ (matching $\alpha_5 = 9/11$ in Theorem A and $\alpha_7 = 3/5$ in Theorem B).
   - **Continuous-splitting barriers (hypothetical fractional splitting of prime blocks):** exact greedy LP duality gives $q = 3/5$ under weak $P = 2R + \delta/2 - 3q$ and $q = 7/12 \approx 0.583333$ under sharp `Projective.md:7`.

---

## 2. Complex-Place & Determinant Normalization Audit

Let $F$ be a number field of degree $d = r_1 + 2 r_2$ with discriminant $\Delta_F = \operatorname{disc}(F)$ and $\delta = (\log|\Delta_F|)/d$. Let $M_F^\infty$ be the set of $r = r_1 + r_2$ archimedean places, with local degrees $d_v = [F_v : \mathbb{R}] \in \{1, 2\}$, so $\sum_{v \in M_F^\infty} d_v = d$. At each $v \in M_F^\infty$, fix one embedding $\sigma_v: F \hookrightarrow \mathbb{C}$ (real for $d_v = 1$, one member of the conjugate pair $\{\sigma_v, \bar{\sigma}_v\}$ for $d_v = 2$) and equip $\mathbb{C}$ with the standard Euclidean modulus $|\cdot|$.

### 2.1 Weil Height, Product Formula, and Absence of $2^{-r_2}$ in `rounds/085/Packing.md:3-7, 15-17`

For a projective point $P = [a:b:c] \in \mathbb{P}^2(F)$ with $a + b = c$ and $abc \neq 0$, let $J = (a) + (b) + (c)$ be its common fractional ideal and $I_i = (x_i) J^{-1}$ ($x_1 = a, x_2 = b, x_3 = c$). At every finite prime $\mathfrak{p}$, $v_{\mathfrak{p}}(J) = \min_i v_{\mathfrak{p}}(x_i)$ is attained at least twice because $a + b = c$, so $I_1, I_2, I_3$ are pairwise coprime integral ideals (`rounds/085/Packing.md:3`; `brox/main/manuscript/24-number-field-quotients.md:12-15`).

With $M_v(P) = \max_i |\sigma_v(x_i)|$ and $m_v(P) = \min_i |\sigma_v(x_i)|$, the absolute logarithmic Weil max-height is
$$h(P) = \frac{1}{d}\sum_{v \in M_F^\infty} d_v \log M_v(P) - \frac{1}{d}\log N(J) = \frac{1}{d}\sum_{\sigma: F \hookrightarrow \mathbb{C}} \log M_\sigma(P) - \frac{1}{d}\log N(J).$$
Because every nonzero $x \in F^\times$ satisfies the product formula
$$\prod_{v \in M_F^\infty} |\sigma_v(x)|^{d_v} = \prod_{\sigma: F \hookrightarrow \mathbb{C}} |\sigma(x)| = |N_{F/\mathbb{Q}}(x)| = N((x))$$
with **no** factor of $2^{-r_2}$, we obtain for each $i \in \{1, 2, 3\}$:
$$\frac{1}{d}\sum_{\sigma} \log\frac{|\sigma(x_i)|}{M_\sigma} = \frac{\log N(I_i) + \log N(J)}{d} - \left(h(P) + \frac{\log N(J)}{d}\right) = h_i - h \le 0,$$
where $h_i = |I_i| = (\log N(I_i))/d$. Thus $h_i \le h$ holds for every signature $(r_1, r_2)$ and nonprincipal $J$. Note that mutating $d_v = 2 \to 1$ in the height formula over $\mathbb{Q}(\sqrt{-5})$ immediately breaks $h_i \le h$ (**Negative Control NC-1** in `Packing.py`).

At every embedding $\sigma$ (real or complex), the triangle inequality in $\mathbb{C}$ applied to $\sigma(a) + \sigma(b) = \sigma(c)$ forces $M_\sigma \le \operatorname{mid}_\sigma + m_\sigma \le 2\operatorname{mid}_\sigma$, hence
$$\frac{m_\sigma}{M_\sigma} \le 2 \frac{|\sigma(a)\sigma(b)\sigma(c)|}{M_\sigma^3}.$$
Averaging logarithms over all $d$ embeddings yields `rounds/085/Packing.md:5`:
$$\frac{1}{d}\sum_{\sigma} \log\frac{m_\sigma}{M_\sigma} \le \sum_{i=1}^3 h_i - 3h + \log 2.$$

For two distinct points $P = [a:b:c]$ and $P' = [a':b':c']$ sharing integral divisors $D_i \mid I_i$ and $D_i \mid I'_i$ ($i=1,2,3$), all six ordered $2 \times 2$ minors $x_i x'_j - x'_i x_j$ ($i \neq j$) equal $\pm\Delta$, where $\Delta = ab' - a'b \in F^\times$ (`rounds/085/Packing.md:15`). Since $I_1, I_2, I_3$ are pairwise coprime, $D_1, D_2, D_3$ are pairwise coprime; at every finite prime $\mathfrak{p}$ and every $i$, picking $j \neq i$ gives $v_{\mathfrak{p}}(\Delta) \ge v_{\mathfrak{p}}(D_i) + v_{\mathfrak{p}}(J) + v_{\mathfrak{p}}(J')$, hence $v_{\mathfrak{p}}(\Delta) \ge v_{\mathfrak{p}}(D_1 D_2 D_3 J J')$. Thus $(\Delta)(J J' D_1 D_2 D_3)^{-1}$ is a nonzero integral ideal, giving
$$\log N((\Delta)) \ge dS + \log N(J) + \log N(J'), \qquad S = \sum_{i=1}^3 |D_i|.$$
Within a fixed archimedean record assigning a pair $(j_v, k_v) = (\operatorname{idx}_{\min}(v), \operatorname{idx}_{\max}(v))$ ($j_v \neq k_v$) to each place $v \in M_F^\infty$, the affine coordinate $z_v(P) = \sigma_v(x_{j_v})/\sigma_v(x_{k_v})$ satisfies
$$|z_v(P) - z_v(P')| = \frac{|\sigma_v(\Delta)|}{M_v(P)\,M_v(P')},$$
even when different places $v$ choose different pairs $(j_v, k_v)$. Taking $d^{-1}\sum_{v \in M_F^\infty} d_v \log(\cdot)$, the $\log N(J)$ and $\log N(J')$ terms cancel identically and `rounds/085/Packing.md:17` follows with **no** $2^{-r_2}$ loss:
$$\frac{1}{d}\sum_{v \in M_F^\infty} d_v \log |z_v(P) - z_v(P')| \ge S - h(P) - h(P').$$

**Explicit exact verification across all complex-place signature types (`Packing.py`, Section 2):**
- **Imaginary quadratic, nonprincipal ($r_1=0, r_2=1, d=2, h_F=2$):** $F = \mathbb{Q}(\sqrt{-5})$, $G = (2, 1+\sqrt{-5})$ ($N(G)=2$), $D_1 = G^3$ ($N=8$), $D_2 = \mathfrak{p}_3$ ($N=3$), $D_3 = \mathcal{O}_F$, $N(D_1 D_2 D_3) = 24$, over all $\binom{20}{2} = 190$ pairs from $P_n = [4n^3 : 1+\sqrt{-5} : 4n^3+1+\sqrt{-5}]$ (`rounds/085/Quadratic.md:7-11`, `rounds/086/Tests.md:3`): exact identity $N((\Delta)) = 96(n^3 - m^3)^2 = N(D_1 D_2 D_3) N(G)^2 (n^3 - m^3)^2$, plus non-collinear triple $[2+\sqrt{-5} : 3-2\sqrt{-5} : 5-\sqrt{-5}]$.
- **Equilateral complex tie ($r_1=0, r_2=1, d=2$):** $F = \mathbb{Q}(\omega)$ ($\omega^2+\omega+1=0$), $P_0 = [1 : \omega : 1+\omega]$ and $P_1 = [1 : -1-\omega : -\omega]$, where $|a|=|b|=|c|=1$. Consistent distinct tie-breaking ($\operatorname{idx}_{\max} = 0, \operatorname{idx}_{\min} = 2$) gives $|z_v(P_0) - z_v(P_1)|^2 = 3 = N((\Delta)) \ge 1$. Non-distinct tie-breaking ($\operatorname{idx}_{\max} = \operatorname{idx}_{\min} = 0$) collapses $z_v \equiv 1$ (**Negative Control NC-4**).
- **Mixed signature ($r_1=1, r_2=1, d=3, \Delta_F=-108$):** $F = \mathbb{Q}(\theta)$ ($\theta^3=2$), $P = [3\theta^2 : -7 : 3\theta^2-7]$ and $P' = [2\theta+\theta^2 : -7 : 2\theta+\theta^2-7]$ sharing $D_1 = (\theta^2)$ ($N=4$) and $D_2 = (7)$ ($N=343$), $J=J'=\mathcal{O}_F$. The real place uses $(\max=1, \min=2)$ while the complex place uses $(\max=2, \min=0)$. Verified via the exact polynomial identity $|\sigma_2(x)|^2 \sigma_1(x) = N(x)$ in $\mathbb{Q}[\theta]/(\theta^3-2)$ and exact $10^{-12}$ rational cube-root brackets.
- **Totally complex quartic CM ($r_1=0, r_2=2, d=4, \Delta_F=400$):** $F = \mathbb{Q}(i, \sqrt{5})$, $\mathcal{O}_F = \mathbb{Z}[\phi, i]$ ($\phi = (1+\sqrt{5})/2$), $P = [6\phi+2i : -7 : 6\phi-7+2i]$ and $P' = [6\phi+4i : -7 : 6\phi-7+4i]$ sharing $D_1 = (2)$ ($N=16$) and $D_2 = (7)$ ($N=2401$). Place $v_1$ uses $(\max=0, \min=2)$ while place $v_2$ uses $(\max=2, \min=0)$; exact $\mathbb{Q}(\phi)$ norm-square identities certify sharp equality $N((\Delta)) = N(14i) = 38416 = N(D_1 D_2)$.

### 2.2 Where $2^{-r_2}$ Enters: Minkowski Covolume and Class-Number Bounds (`rounds/085/Energy.md:23`, `rounds/086/Bound.md:12`)

Under the standard $\mathbb{R}^d$-embedding $\iota_{\mathrm{std}}(x) = (\sigma_1(x), \dots, \sigma_{r_1}(x), \operatorname{Re}\tau_1(x), \operatorname{Im}\tau_1(x), \dots) \in \mathbb{R}^d$, replacing each complex conjugate pair $(\tau_m, \bar{\tau}_m)$ by $(\operatorname{Re}\tau_m, \operatorname{Im}\tau_m)$ multiplies the Jacobian determinant by $|\det\bigl(\begin{smallmatrix}1/2 & 1/2 \\ 1/(2i) & -1/(2i)\end{smallmatrix}\bigr)| = 1/2$, so for every fractional ideal $I$:
$$\operatorname{covol}_{\mathrm{std}}(I) = 2^{-r_2} \sqrt{|\Delta_F|}\, N(I).$$
`Packing.py` (Section 1.2) verifies $\operatorname{covol}_{\mathrm{std}}(\mathcal{O}_F)^2 = |\Delta_F|/4^{r_2}$ algebraically for $\mathbb{Q}(\sqrt{-5})$ ($20/4 = 5$), $\mathbb{Q}(\sqrt[3]{2})$ ($108/4 = 27$), and $\mathbb{Q}(i, \sqrt{5})$ (exact $4 \times 4$ determinant $|\det| = 5$, $5^2 = 400/16$).

1. **Audit of `rounds/085/Energy.md:23`:** For the centrally symmetric convex cylinder $K = \{|y_j| \le R_j,\ |z_m| \le R'_m\} \subset \mathbb{R}^d$ with radii $R_v = c\,e^{h + \delta/2} / M_v$, we have $\prod_{v} R_v^{d_v} = c^d \sqrt{|\Delta_F|}/N(J)$ and standard Euclidean volume $\operatorname{vol}_{\mathrm{std}}(K) = 2^{r_1} \pi^{r_2} \prod_v R_v^{d_v}$. Minkowski's convex body theorem requires $\operatorname{vol}_{\mathrm{std}}(K) \ge 2^d \operatorname{covol}_{\mathrm{std}}(J^{-1}) = 2^{r_1 + r_2} \sqrt{|\Delta_F|}/N(J)$, i.e.,
   $$\frac{\operatorname{vol}_{\mathrm{std}}(K)}{2^d \operatorname{covol}_{\mathrm{std}}(J^{-1})} = c^d \left(\frac{\pi}{2}\right)^{r_2} \ge 1.$$
   `rounds/085/Energy.md:23` uses $c = 2$ (giving ratio $2^d (\pi/2)^{r_2} \ge 2^d > 1$), which is sound — and in fact even $c = 1$ already satisfies $(\pi/2)^{r_2} \ge 1$ for all $(r_1, r_2)$ (verified in `Packing.py` for $d \le 20$ using Archimedes' bound $\pi > 223/71$). Reversing the sign of the exponent in the covolume to $2^{+r_2}\sqrt{|\Delta_F|}$ breaks Minkowski's condition at $r_2 = 2, c = 1$ (**Negative Control NC-3**).
2. **Audit of `rounds/086/Bound.md:12`:** By Minkowski's ideal bound, every ideal class in $\operatorname{Cl}(F)$ has an integral representative $I$ of norm at most $M_F = \frac{d!}{d^d}(4/\pi)^{r_2}\sqrt{|\Delta_F|}$. Since $\pi > 223/71 > 3$, the ratio $(d! / d^d)(4/3)^{d/2}$ equals $1$ at $d = 1$ and multiplies by $(d/(d+1))^d \sqrt{4/3} \le 1/\sqrt{3} < 1$ at each step $d \to d+1$, so $M_F \le \sqrt{|\Delta_F|}$ for all $d \ge 1, 0 \le r_2 \le d/2$ (verified up to $d = 40$ in `Packing.py`). Hence every class has a representative with $|I| \le \delta/2$. Combined with the uniform ideal count (`rounds/085/Energy.md:13`) at $\sigma = 1 + 1/(H+1)$ under $\delta \le H$,
   $$\frac{\log \#\operatorname{Cl}(F)}{d} \le \frac{\delta}{2}\left(1 + \frac{1}{H+1}\right) + \log(H+2) \le \frac{\delta}{2} + \frac{1}{2} + \log(H+2) = \frac{\delta}{2} + O(E).$$
   Completely sound for all $(r_1, r_2)$.

### 2.3 Record Counting, Disk Covering, and Contradiction Margin (`rounds/085/Packing.md:13, 19`)

- **Record count (`rounds/085/Packing.md:13`):** With $n_v = \lfloor\log(M_v/m_v)\rfloor \ge 0$, every term $\log(M_\sigma / |\sigma(x_i)|) \ge 0$, so
  $$\sum_{v \in M_F^\infty} d_v n_v \le \sum_{\sigma} \log\frac{M_\sigma}{m_\sigma} \le \sum_{i=1}^3 \sum_{\sigma} \log\frac{M_\sigma}{|\sigma(x_i)|} = d\left(3h - \sum_{i=1}^3 h_i\right) \le 3dH.$$
  Since $r = r_1 + r_2 \in [d/2, d]$ and $\sum_v n_v \le \sum_v d_v n_v \le \lfloor 3dH \rfloor$, stars and bars plus at most $6^r$ index-pair choices yields at most $6^r \binom{\lfloor 3dH\rfloor + r}{r} \le (36e(H+2))^d$ records.
- **Covering cells (`rounds/085/Packing.md:19`):** Since $e^{-n_v - 1} < |z_v(P)| \le e^{-n_v}$, each real interval $[-e^{-n_v}, e^{-n_v}]$ ($d_v = 1$) is covered by $\lceil 2e^L \rceil < 3 e^{d_v L}$ intervals of length $e^{-n_v - L}$ (for $L \ge 5$), and each complex disk $\{|z| \le e^{-n_v}\} \subset [-e^{-n_v}, e^{-n_v}]^2$ ($d_v = 2$) is covered by a square grid of side $e^{-n_v - L}/\sqrt{2}$ (Euclidean diameter $e^{-n_v - L}$) using $\lceil 2\sqrt{2} e^L \rceil^2 < 9 e^{2L} = 3^{d_v} e^{d_v L}$ cells. Multiplying across $v \in M_F^\infty$ gives $\le 3^{\sum d_v} e^{(\sum d_v)L} = 3^d e^{dL}$. Conversely, by the planar isodiametric inequality any cell of diameter $\le r e^{-L}$ has area $\le \frac{\pi}{4} r^2 e^{-2L}$, so covering a disk of area $\pi r^2$ requires at least $4 e^{2L}$ cells; dropping $d_v = 2 \to 1$ to claim $3 e^L$ cells fails (**Negative Control NC-2**).
- **Contradiction margin (`rounds/085/Packing.md:19`):** Partitioning $h \in [0, H]$ into unit intervals $[k, k+1)$ ensures $h(P') < h(P) + 1$ for $P, P'$ in the same shell, so the lower bound (`Packing.md:17`) gives $> S - 2h(P) - 1$. Meanwhile, $-n_v < \log(m_v/M_v) + 1$ implies $d^{-1}\sum_v d_v(-n_v) < \sum h_i(P) - 3h(P) + 1 + \log 2 \le B - 2h(P) + 1 + \log 2$. Two points in the same product cell have mean log distance $< B - 2h(P) + 1 + \log 2 - L$. With $L = \max(0, B-S) + 5$, the upper-minus-lower difference is $< (B-S) + 2 + \log 2 - L \le 2 + \log 2 - 5 < -23/10 < 0$ (verified via $\log 2 < 7/10$ in `Packing.py`). Hence at most one point lies in each product cell.

### 2.4 Uniform Counting, Unit Fibers, and Projective Rows (`Energy.md:13`, `Moment.md:23-29`, `Projective.md:5-42`)

- **Euler product and radical counts (`rounds/085/Energy.md:13`):** Above each rational prime $p$, $\sum_{\mathfrak{p}\mid p} e_{\mathfrak{p}} f_{\mathfrak{p}} = d$ implies $\prod_{\mathfrak{p}\mid p}(1 - p^{-f_{\mathfrak{p}}\sigma})^{-1} \le (1 - p^{-\sigma})^{-d}$, so $\zeta_F(\sigma) \le \zeta(\sigma)^d$. For a fixed radical $J$ and normalized log norm $\le C_0(H+1)$, splitting at $Y = \max(2, \sqrt{H})$ gives $\exp(O(d\sqrt{H}\log(H+2)))$ exponent choices on $N(\mathfrak{p}) \le Y$; on $N(\mathfrak{p}) > Y$, total exponent $S_2 = O(dE)$ bounds *both* fixed-radical exponent tuples via compositions $\binom{S_2}{k_2} \le 2^{S_2}$ (clarifying the prose in `Energy.md:13`) and divisor counts via $\prod(1+e_{\mathfrak{p}}) \le 2^{S_2}$.
- **Unit fibers (`rounds/084/Moment.md:23-29`):** Over any $F$ with $r_2 > 0$, $\#(\mathcal{O}_F/3\mathcal{O}_F) = 3^d$, and any $u \in \mathcal{O}_F^\times \setminus \{1\}$ with $u \equiv 1 \pmod{3\mathcal{O}_F}$ satisfies $3^d \le |N(u-1)| \le 2^d e^{dh(u)}$, hence $h(u) \ge \log(3/2)$, excluding all nontrivial roots of unity automatically (checked for $\mu_2, \mu_3, \mu_4, \mu_6, \mu_8, \mu_{12}$ in `Packing.py`). Ambient $\ell^1$ volume packing in $\mathbb{R}^d$ is signature-independent.
- **Projective rows (`rounds/086/Projective.md:5-42`):** For $t = a/b, s = c/b$ with $t+1=s$, $h(t), h(s) \le h(P) \le H$. For fixed $(Y, I_b)$, mapping $t \bmod (F^\times)^k \mapsto [X X_0^{-1}] \in \operatorname{Cl}(F)[k]$ has kernel $\mathcal{O}_F^\times / (\mathcal{O}_F^\times)^k$ of order $\gcd(k, w_F) k^{r_1 + r_2 - 1} \le k^{r_1 + r_2} \le k^d$ by Dirichlet's unit theorem (`Projective.md:12`). Off-diagonal reconstruction (`Projective.md:20-38`) is purely ideal-theoretic and works for nonprincipal $T = (u-1)X'$ and $Y$ (`rounds/086/Tests.md:3-5`), yielding the exact two-form inequalities (`Projective.md:7-8`):
  $$2q \le R - r_c - x + \tau_k + \max(q, 2r_c) + O_k(E), \qquad 2q \le R + M - x + \tau_k + O_k(E).$$

---

## 3. Audit of `rounds/086/Bound.md` Prefix Dichotomy

For triples with $h_2 \le H$ and $U = h_2 - R - \delta - \frac{1}{2}\log 3 \ge \varepsilon h_2$ ($\alpha = 1 - \varepsilon$, $0 \le \varepsilon \le 1$), `brox/main/manuscript/24-number-field-quotients.md:58-62` gives $h \le h_2 \le h + \frac{1}{2}\log 3$ (valid identically at complex places since $\max_i|\sigma_v(x_i)| \le (\sum_i |\sigma_v(x_i)|^2)^{1/2} \le \sqrt{3}\max_i|\sigma_v(x_i)|$). Hence $R + \delta \le \alpha H$, $R + \delta \le h$, and $h \le H$ hold with zero slack (`rounds/086/Bound.md:12`).

Working on a single nonempty unit bin with representative $P^*$ (recording $h, h_i, r_i, t, A_i, B_i, C_i, x_{i,\mathrm{even}}, x_{i,3\mid}$; $\le (3H+2)^{23} = \exp(O(\log(H+2)))$ bins), all linear parameter relations hold **exactly** on $P^*$ while unit bin-width differences are $O(1) \le O(E)$ uniformly in $d$. Writing $e = O(E)$ for a common upper bound on the counting slacks:
- Pair counting (`Energy.md:17`): $q \le R - M + e$, $3q \le 2R + 3e$.
- Aggregated block bound (`086/Bound.md:14-16`): $P := 2R + \delta/2 - 3q$ satisfies $A + C \le 3P + O(e)$ ($k = 2$ on all even multiplicities) and $B_i \le P + O(e)$ ($k = 3$ on all multiples of $3$).
- Multiplicity excess (`086/Bound.md:20`): $4t \le 3h - R + 3A + 2B + C \le 3h - R + 9P + 2A$.
- Selective packing (`086/Bound.md:26-28`): freeing $A$ and cube prefix mass $z \in \{0, B_1, B_1+B_2, B\}$ gives unfixed norm $\sum h_i - S = R - (t - A - z) + L$ with $L = A + 2z$; multiplying ideal count $\exp(d(t-A-z+e))$ by `Packing.md:11` $\exp(d(\max(0, R-(t-A-z)+L-h)+e))$ yields $q \le \max(t - A - z,\ R - h + L) + O(e)$.
- **All three dichotomy branches verified (`086/Bound.md:32-37`, `formal/SelectivePacking.lean:13-43`):**
  - *Case 0* ($z = 0$, second term pays): $10q \le 7R - h + \frac{3}{2}\delta + 4e \le 6\alpha H + 4e$, strictly dominated by $(1 + 27\alpha)/45$ since $3\alpha/5 = 27\alpha/45 < (1+27\alpha)/45$.
  - *Case 1* (first crossing at step $j \in \{1,2,3\}$): $45q \le h + 27R + \frac{13}{2}\delta + 19e \le (1 + 27\alpha)H + 19e$.
  - *Case 2* (never crosses): $13q \le 3h + 5R + \frac{3}{2}\delta + 7e \le (3 + 5\alpha)H + 7e$.
- **Crossovers and exact sharpness of $28/45$:** $(1+27\alpha)/45 = (3+5\alpha)/13$ at $\alpha = 61/63$; $(3+5\alpha)/13 = 2\alpha/3$ at $\alpha = 9/11$. At $\alpha = 1$ ($h = R = 1, \delta = 0$), the explicit profile $m_1 = 1/45$, $A = (6,6,4)/45$, $B = (6,6,6)/45$, $C = (0,0,2)/45$, $m_5 = 8/45$ ($t = 44/45, P = 2/15$) satisfies all hypotheses of `086/Bound.md` and attains $\max(t - A - z, R - h + A + 2z) \ge 28/45$ on all four prefixes (verified in `Packing.py`, Section 3; used in **Negative Control NC-6**). However, the single alternative subset $\{A_1, A_2, B_1\}$ already drops this witness to $\max(44/45 - 18/45,\ 24/45) = 26/45 < 28/45$.

---

## 4. Strictly Sharper Exponents via Unweakened `Projective.md:7`, Per-Coordinate Heights, and Alternative Free Sets

### 4.1 Unweakened Region A / Region B Formulation of `rounds/086/Projective.md:7`

Fix a nonempty unit bin with representative $P^*$, and relabel the three coordinates on this bin so that $r_1 \le r_2 \le r_3$ (exact on $P^*$). Let $m_{i,e} = d^{-1}\sum_{v_{\mathfrak{p}}(I_i)=e} \log N(\mathfrak{p}) \ge 0$ for $1 \le e < K$, and $\mathrm{rem}_i = \sum_{e \ge K} m_{i,e} \ge 0$, so $r_i = \sum_{e=1}^{K-1} m_{i,e} + \mathrm{rem}_i$, $R = r_1 + r_2 + r_3$, and $t = \sum_{i=1}^3(\sum_{e=2}^{K-1} m_{i,e} + \mathrm{rem}_i)$. By `rounds/085/Packing.md:3`, each coordinate satisfies the exact per-coordinate height bound
$$\sum_{e=1}^{K-1} e\,m_{i,e} + K\,\mathrm{rem}_i \le h_i \le h \qquad (i = 1, 2, 3).$$
Let $e = O_K(E)$ be a common upper bound on the counting slacks of `Energy.md:17`, `Projective.md:7` plus Minkowski's $\tau_k \le \delta/2 + O(E)$, and `Packing.md:11` (including unit bin widths). Then $q \le r_1 + r_2 + e$, and because $r_1 \le r_2$ we have $q \le 2r_2 + e$, hence $\max(q, 2r_2) \le 2r_2 + e$ unconditionally. Splitting **exactly** on the real numbers $q$ and $2r_1$ in `Projective.md:7` (choosing $c = 1$ for $i \in \{2,3\}$ and $c = 2$ for $i = 1$) yields, for every prime $k < K$ and $x_{i,k} = \sum_{2 \le e < K,\, k \mid e} m_{i,e}$:

- **Region A ($q \le 2r_1$, exact):** $\max(q, 2r_1) = 2r_1$ and $\max(q, 2r_2) = 2r_2$ exactly, giving
  $$x_{i,k} \le R + r_1 - 2q + \frac{\delta}{2} + e \quad (i \in \{2,3\}), \qquad x_{1,k} \le R + r_2 - 2q + \frac{\delta}{2} + e.$$
- **Region B ($q > 2r_1$, exact):** $\max(q, 2r_1) = q$ exactly, while $\max(q, 2r_2) \le 2r_2 + e$, giving
  $$x_{i,k} \le R - r_1 - q + \frac{\delta}{2} + e \quad (i \in \{2,3\}), \qquad x_{1,k} \le R + r_2 - 2q + \frac{\delta}{2} + 2e.$$

For any subset $\mathcal{F} \subseteq \{1,2,3\} \times \{2, \dots, K-1\}$, selective packing (`Packing.md:9-11`, `086/Bound.md:26-28`) gives the exact disjunction
$$q \le t - \sum_{(i,e') \in \mathcal{F}} m_{i,e'} + e \qquad \vee \qquad q \le R - h + \sum_{(i,e') \in \mathcal{F}} (e' - 1) m_{i,e'} + e.$$
For $\mathcal{F} = \emptyset$, since $R - h \le -\delta \le 0 \le t$, we directly have $q \le t + e$ (`rounds/085/Bound.md:24`).

### 4.2 Weak-$P$ All-Subsets Improvements (Same `086/Bound.md` Weak $P = 2R + \delta/2 - 3q$)

Even without sharpening `Projective.md:7` or keeping per-coordinate heights, relaxing the fixed chain `A, A+B1, A+B1+B2, A+B` to arbitrary subsets of $\{A_1, A_2, A_3, B_1, B_2, B_3\}$ (resp. $\{A_i, B_i, C_i\}$) strictly improves $28/45$:
- **Proposition C1 (freeing subsets of $\{A_i, B_i\}$):** A 10-leaf binary free-set decision tree with exact homogeneous Farkas duals (verified in `Packing.py`, Section 4.3) proves $71q \le 15h + 29(R+\delta) + 71e$, giving $q \le \frac{44}{71}H + O(E)$ at $\alpha = 1$ (sharp: attained by $A_i = 8/71, B_i = 10/71, C_i = 2/71, \mathrm{rem} = 10/71, m_1 = 1/71$).
- **Proposition C2 (freeing subsets of $\{A_i, B_i, C_i\}$):** A 15-leaf binary free-set decision tree with exact homogeneous Farkas duals (`Packing.py`, Section 4.3) proves $81q \le 18h + 32(R+\delta) + 81e$, giving $q \le \frac{50}{81}H + O(E)$ at $\alpha = 1$ (sharp: attained by $A = (8,8,10)/81, B = (12,12,12)/81, C = (4,4,0)/81, \mathrm{rem} = 10/81, m_1 = 1/81$).

### 4.3 Theorem A ($K = 5, k \in \{2, 3\}$, Exact Same 4 Prefixes as `rounds/086/Bound.md`)

**Theorem A (local conditional deduction, certified by 10 exact homogeneous Farkas identities in `Packing.py`, Section 4.1).** *Under the exact hypotheses and binning of `rounds/086/Bound.md:3-30` (using only $k \in \{2, 3\}$ and the exact same 4 prefixes $S_0 = A$, $S_1 = A + B_1$, $S_2 = A + B_1 + B_2$, $S_3 = A + B$), replacing the weakened bound $P = 2R + \delta/2 - 3q$ by the unweakened Region A/B bounds of `Projective.md:7` together with per-coordinate $h_i \le h$ yields universally for all $F$, all $h, R, \delta \ge 0$ with $R + \delta \le h$:*
$$13q \le 3h + 5R + \frac{3}{2}\delta + 13e.$$
*Consequently, for $h_2 \le H$ and $U \ge \varepsilon h_2$ ($\alpha = 1 - \varepsilon$), the exceptional count is at most $\exp(d(C_A(\alpha)H + O(E)))$ with*
$$C_A(\alpha) = \min\left(\frac{2\alpha}{3},\ \frac{3 + 5\alpha}{13}\right).$$

*Proof.* Along the nested chain $S_0 \subset S_1 \subset S_2 \subset S_3$, each region (A or B) splits into 5 exhaustive cases: Case 0 ($\mathrm{exc}_0$ holds), Cases $j \in \{1, 2, 3\}$ ($\mathrm{rad}_{j-1}$ and $\mathrm{exc}_j$ hold), and Case 4 ($\mathrm{rad}_3$ holds). In each of the 10 leaves, the exact non-negative rational combination of base and leaf inequalities listed below produces $(13q - 3h - 5R - \frac{3}{2}\delta) + \sum_v s_v x_v \le (\text{slack})\,e$ with every residual $s_v \ge 0$ (row indices refer to `Packing.py:_make_per_coord_base(5, (2,3), reg)`):

| Leaf | Exact positive Farkas dual multipliers `(inequality, weight)` | Exact slack |
|---|---|---|
| A-0 | `(R+d≤h, 5), (r1≤r2, 5), (r2≤r3, 4), (q≤r1+r2, 3), (P2,2, 2), (P3,2, 2), (exc0, 2)` | $9$ |
| A-1 | `(R+d≤h, 36/17), (r1≤r2, 18/17), (r2≤r3, 30/17), (h1,2,3≤h, 8/17 ea.), (P2,3,1;2, 8/17 ea.), (P2,3;3, 16/17 ea.), (P1,3, 2), (rad0, 32/17), (exc1, 9/17)` | $131/17$ |
| A-2 | `(R+d≤h, 20/13), (r1≤r2, 36/13), (r2≤r3, 22/13), (h1,2,3≤h, 8/13 ea.), (P2,3,1;2, 8/13 ea.), (P2,3, 2), (P3,3, 16/13), (rad1, 32/13), (exc2, 5/13)` | $103/13$ |
| A-3 | `(R+d≤h, 8/11), (r1≤r2, 26/11), (r2≤r3, 21/11), (q≤r1+r2, 7/11), (h1,2,3≤h, 9/11 ea.), (P2,3,1;2, 9/11 ea.), (P3,3, 2), (rad2, 36/11), (exc3, 2/11)` | $94/11$ |
| A-4 | `(r1≤r2, 2), (r2≤r3, 3), (q≤r1+r2, 3), (h1,2,3≤h, 1 ea.), (P2,3,1;2, 1 ea.), (rad3, 4)` | $10$ |
| B-0 | `(R+d≤h, 5), (r1≤r2, 1), (r2≤r3, 4), (q≤r1+r2, 7), (P2,2, 2), (P3,2, 2), (exc0, 2)` | $13$ |
| B-1 | `(R+d≤h, 3), (r2≤r3, 5/2), (q≤r1+r2, 3), (h2,3≤h, 1/2 ea.), (P2,3;2, 1/2 ea.), (P2,3;3, 1 ea.), (P1,3, 2), (rad0, 2), (exc1, 1)` | $13$ |
| B-2 | `(R+d≤h, 3), (r2≤r3, 5/2), (q≤r1+r2, 5), (h2,3≤h, 1/2 ea.), (P2,3;2, 1/2 ea.), (P2,3, 3), (P3,3, 1), (rad1, 2), (exc2, 1)` | $13$ |
| B-3 | `(R+d≤h, 2), (r2≤r3, 7/2), (q≤r1+r2, 13/2), (h1,2,3≤h, 1/2 ea.), (P2,3,1;2, 1/2 ea.), (P3,3, 2), (rad2, 2), (exc3, 1/2)` | $13$ |
| B-4 | `(r2≤r3, 3), (q≤r1+r2, 5), (h1,2,3≤h, 1 ea.), (P2,3,1;2, 1 ea.), (rad3, 4)` | $13$ |

Every leaf has slack $\le 13$ (accounting for the $2e$ slack on $P_{1,k}$ in Region B). Substituting $h \le H$ and $5R + \frac{3}{2}\delta \le 5(R+\delta) \le 5\alpha H$ completes the proof. $\square$

Theorem A completely eliminates `rounds/086/Bound.md`'s worse branch $(1+27\alpha)/45$, improving $\alpha = 1$ from $28/45 \approx 0.622222$ to **$8/13 \approx 0.615385$** with zero additional $k$ and zero additional free sets.

### 4.4 Theorem B ($K = 7, k \in \{2, 3, 5\}$, Optimal Selective Free-Set Decision Tree)

Because composite multiplicity $e = 6$ is already constrained by both $k = 2$ and $k = 3$ in `Projective.md:7`, adding $k = 5$ leaves $p = 7$ as the first unconstrained multiplicity ($K = 7$). Binning the $\le 32$ parameters $(h, h_i, r_i, t, \{m_{i,e}\}_{2 \le e \le 6}, x_{i,2}, x_{i,3}, x_{i,5})$ to unit accuracy yields at most $(3H+2)^{32} = \exp(O(\log(H+2)))$ bins; inside each bin the unfixed-norm and fixed-radical widths are $\le 45 = O(1)$, absorbed into $e = O(E)$ uniformly in $F$ and $d$.

**Theorem B (local conditional deduction, certified by a 55-leaf homogeneous Farkas decision tree in `Packing.py`, Section 4.2).** *In the setup of `rounds/086/Bound.md:3-12`, using `Projective.md:7` for $k \in \{2, 3, 5\}$ (Region A/B), per-coordinate heights $h_i \le h$, the empty-set bound $q \le t + e$ (`rounds/085/Packing.md:21`), and selective packing (`Packing.md:9-11`) over subsets $\mathcal{F} \subseteq \{1,2,3\} \times \{2,3,4,5\}$, every nonempty bin satisfies universally for all $F$, all $h, R, \delta \ge 0$ with $R + \delta \le h$:*
$$33q \le 3h + 17(R + \delta) + \frac{1027}{31}e.$$
*Consequently, for $h_2 \le H$ and $U \ge \varepsilon h_2$ ($\alpha = 1 - \varepsilon$), the exceptional count is at most $\exp(d(C_B(\alpha)H + O(E)))$ with*
$$C_B(\alpha) = \min\left(\frac{2\alpha}{3},\ \frac{3 + 17\alpha}{33}\right).$$

*Proof structure and verification.* The proof is an explicit finite binary decision tree stored verbatim in `Packing.py:THM_B_JSON`:
- **Region A ($q \le 2r_1$):** 8 leaves (max depth 5), exact max slack $507/25$ (all 8 Farkas duals strictly positive and homogeneous, verified entrywise over all 24 variables in `Packing.py`).
- **Region B ($q > 2r_1$):** 47 leaves (max depth 11), exact max slack $1027/31$ (accounting for the $2e$ slack on $P_{1,k}$; all 47 Farkas duals verified entrywise over all 24 variables in `Packing.py`).
- Every internal node branches on the exact logical disjunction $q \le t - \operatorname{rad}(\mathcal{F}) + e\ \vee\ q \le R - h + \operatorname{exc}(\mathcal{F}) + e$ for a single explicit subset $\mathcal{F} \subseteq \{1,2,3\} \times \{2,3,4,5\}$; multiplicity $e = 6$ never needs to be freed.
- Substituting $h \le H$ and $R + \delta \le \alpha H$ yields $33q \le (3 + 17\alpha)H + \frac{1027}{31}e$.

Theorem B strictly improves on `rounds/084/Norm.md` ($2\alpha/3$), `rounds/085/Bound.md` ($(2+44\alpha)/71$), `rounds/086/Bound.md`, and Theorem A on the **entire interval** $\alpha \in (3/5, 1]$ (verified on a rational grid in `Packing.py`), lowering the $\alpha = 1$ exponent from $28/45 \approx 0.622222$ to **$20/33 \approx 0.606061$** and extending the non-trivial saving threshold down from $\alpha > 9/11 \approx 0.8182$ to $\alpha > 3/5 = 0.6000$.

---

## 5. Exact Barriers for the Selective-Packing + Projective-Row Method

### 5.1 Universal All-$K$ Discrete-Block / Single-Prime Barrier: $q = 20/33$ at $\alpha = 1$

Consider the explicit 6-block profile with $h = R = 1, \delta = 0, q = 20/33$ (`Packing.py`, Section 5.1):
- Coordinate 1: $m_{1,3} = 15/99,\ m_{1,5} = 9/99$ ($r_1 = 8/33,\ h_1 = 90/99 < 1$).
- Coordinate 2: $m_{2,1} = 10/99,\ m_{2,3} = 15/99,\ m_{2,4} = 11/99$ ($r_2 = 12/33,\ h_2 = 1$).
- Coordinate 3: $m_{3,1} = 14/99,\ m_{3,3} = 15/99,\ m_{3,4} = 10/99$ ($r_3 = 13/33,\ h_3 = 1$).

Exact verification (`Packing.py:verify_profile_all_constraints_and_subsets`):
1. $r_1 \le r_2 \le r_3$, $R = 1 = h$, $q = 20/33 = r_1 + r_2$, and $2r_1 = 16/33 < q$ (Region B).
2. Unweakened `Projective.md:7` gives upper bound $R - r_1 - q = 5/33 = 15/99$ on $x_{2,k}, x_{3,k}$ and $R + r_2 - 2q = 5/33 = 15/99$ on $x_{1,k}$. Every $k \ge 2$ satisfies $x_{i,k} \le 15/99$ (checked for all $2 \le k \le 30$; zero for $k \ge 6$).
3. Total repeated radical is $t = 75/99 = 25/33$. For **every one of the $2^6 = 64$ subsets** $\mathcal{F}$ of the 6 repeated blocks:
   - $|\mathcal{F}| \le 1 \implies \operatorname{rad}(\mathcal{F}) \le 15/99 \implies t - \operatorname{rad}(\mathcal{F}) \ge 60/99 = 20/33 = q$.
   - $|\mathcal{F}| \ge 2 \implies \operatorname{exc}(\mathcal{F}) \ge \min(2\cdot 15 + 2\cdot 15,\ 2\cdot 15 + 3\cdot 10,\ \dots)/99 = 60/99 = 20/33 = q$.
4. **Partial-exponent and multiplicity-1 fixing cannot break $20/33$:** Fixing $\mathfrak{p}^a$ ($1 \le a < e$) pays the full radical $|\mathfrak{p}|$ in the divisor count while leaving excess $(e-a)|\mathfrak{p}| > 0$, strictly dominated by fixing $\mathfrak{p}^e$; fixing a multiplicity-1 prime of mass $w$ raises $t_{\mathrm{fix}} \to t_{\mathrm{fix}} + w$ while keeping $R - h + L$ unchanged, giving $\max(t_{\mathrm{fix}} + w, R - h + L) \ge \max(t_{\mathrm{fix}}, R - h + L)$.
5. **Indivisible-prime obstruction:** If each of the 6 blocks consists of a single prime ideal of normalized log norm $15/99, 15/99, 15/99, 11/99, 10/99, 9/99$, then prime-norm splitting cannot subdivide any block.

Hence **$q = 20/33$ is an exact universal barrier at $\alpha = 1$** for the entire `Packing.md` + `Energy.md` + `Projective.md` method across all cutoffs $K \ge 7$, proving Theorem B optimal at $\alpha = 1$ (**Negative Control NC-5b**).

### 5.2 Cutoff-Specific and Lower-Endpoint Barriers

- **Exact $k \in \{2, 3\}$ ($p = 5$) barrier at $\alpha = 1$: $q = 8/13$.** The profile $m_{1,4} = 2/13, m_{1,5} = 1/13$, $m_{i,1} = 1/26, m_{i,2} = 2/13, m_{i,3} = 2/13, m_{i,5} = 1/26$ ($i = 2, 3$) satisfies all constraints for $k \in \{2,3,4\}$ and survives all $2^5 = 32$ subsets of $\{2,3,4\}$ at $q = 8/13$, proving Theorem A sharp at $\alpha = 1$.
- **Prime-cutoff lower-endpoint barrier:** For any prime $p \ge 5$, setting $m_{i,1} = \frac{1}{2p+1}$ and $m_{i,p} = \frac{2}{2p+1}$ for $i = 1, 2, 3$ gives $h_i = 1$, $R = \frac{9}{2p+1} =: \alpha_p$, $t = \frac{6}{2p+1} = \frac{2}{3}\alpha_p$, and $x_{i,k} = 0$ for all $2 \le k < p$ (verified for $p \in \{5, 7, 11, 13, 17, 19, 23\}$ in `Packing.py`). For $p = 7$ ($\alpha_7 = 3/5, q = 2/5$), this proves that the slope $\frac{3 + 17\alpha}{33}$ of Theorem B cannot be steepened to $\frac{2 + 18\alpha}{33}$ (**Negative Control NC-5a**).

### 5.3 Continuous-Splitting Barriers (Hypothetical Fractional Prime Splitting)

Even if prime-power blocks could be split continuously ($0 \le f_e \le m_e$), the greedy optimal free set frees multiplicities in order $e = 2, 3, 4, \dots$, yielding the exact LP-dual optimum
$$\min_{0 \le f_e \le m_e} \max\left(t - \sum f_e,\ R - h + \sum (e-1)f_e\right) = \max_{c \ge 2} \frac{1}{c}\left(R - h + \sum_{2 \le e < c}(e-1)m_e + (c-1)\sum_{e \ge c} m_e\right).$$
- Under weak $P = 2R + \delta/2 - 3q$, the symmetric pure-$(2,3,4)$ profile $r_i = 1/3$, $m_{i,2} = 1/15, m_{i,3} = 1/5, m_{i,4} = 1/15$ attains **$q = 3/5$** (exact floor across all $k \ge 2$).
- Under sharp `Projective.md:7`, the symmetric pure-$(2,3,4)$ profile $r_i = 1/3$, $m_{i,2} = 1/12, m_{i,3} = 1/6, m_{i,4} = 1/12$ attains **$q = 7/12 \approx 0.583333$** (exact floor across all $k \ge 2$).

---

## 6. Exact Verification Matrix (`studies/Packing/Packing.py`)

`studies/Packing/Packing.py` is stdlib-only (`fractions`, `itertools`, `json`, `math`), uses zero floats (confirmed by AST inspection), and executes **8,741 exact checks** plus **7 deliberate mutated failing negative controls**, matching Sections 2–5 1-for-1:

| Section / Control | Verified property | Result |
|---|---|---|
| Section 1 (`Packing.py:73-188`) | Rational brackets ($\pi, e, \log 2, \sqrt{2}$), exact covolume$^2 = |\Delta_F|/4^{r_2}$ for $\mathbb{Q}(\sqrt{-5}), \mathbb{Q}(\sqrt[3]{2}), \mathbb{Q}(i,\sqrt{5})$, Minkowski cylinder ratios ($d \le 20$), class-number constant $M_F \le \sqrt{|\Delta_F|}$ ($d \le 40$), Euler local factors ($d \le 8$), composition/divisor bounds | `passed` |
| Section 2 (`Packing.py:220-520`) | Nonprincipal $\mathbb{Q}(\sqrt{-5})$ (190 pairs), equilateral tie $\mathbb{Q}(\omega)$, mixed cubic $\mathbb{Q}(\sqrt[3]{2})$ & CM quartic $\mathbb{Q}(i,\sqrt{5})$ with distinct place pairs, real/complex disk covers & isodiametric bound, contradiction margin $-23/10 < 0$, unit rank mod $k$th powers & mod-3 torsion exclusion | `passed` |
| Section 3 (`Packing.py:523-563`) | `086/Bound.md` crossovers ($61/63, 9/11$), Case-0 dominance, $q = 28/45$ exact witness, $\{A_1,A_2,B_1\}$ drop to $26/45$ | `passed` |
| Section 4 (`Packing.py:790-945`) | All 10 Farkas leaves of Theorem A ($13q \le 3h+5R+\frac{3}{2}\delta+13e$), all 55 Farkas leaves of Theorem B ($33q \le 3h+17(R+\delta)+\frac{1027}{31}e$), strict dominance over `084`/`085`/`086`/Thm A on $(3/5, 1]$, all 10+15 Farkas leaves of Weak-$P$ C1 ($44/71$) and C2 ($50/81$) | `passed` |
| Section 5 (`Packing.py:992-1077`) | All-$K$ discrete barrier $20/33$ (all $k \le 30$, all 64 subsets, partial-exponent dominance), $K=5$ barrier $8/13$, prime-cutoff endpoints $\alpha_p = 9/(2p+1)$ ($p = 5..23$), weak-$P$ extremizers ($44/71, 50/81$), continuous barriers ($3/5, 7/12$) | `passed` |
| NC-1 (`Packing.py:1086-1090`) | Mutating $d_v = 2 \to 1$ in Weil height over $\mathbb{Q}(\sqrt{-5})$ breaks $h_1 \le h$ ($64 \le 15/2$ fails) | rejected (`AssertionError`) |
| NC-2 (`Packing.py:1093-1099`) | Mutating complex disk cover to $3 e^L$ fails against isodiametric lower bound $4 e^{2L}$ at $L = 5$ | rejected (`AssertionError`) |
| NC-3 (`Packing.py:1102-1108`) | Mutating Minkowski covolume to $2^{+r_2}\sqrt{|\Delta_F|}$ at $r_2 = 2, c = 1$ breaks Minkowski's theorem | rejected (`AssertionError`) |
| NC-4 (`Packing.py:1111-1118`) | Non-distinct tie-breaking ($\operatorname{idx}_{\max}=\operatorname{idx}_{\min}=0$) on $1+\omega+\omega^2=0$ collapses $z_v \equiv 1$ | rejected (`AssertionError`) |
| NC-5a (`Packing.py:1123-1126`) | Over-claimed slope $33q \le 2h + 18(R+\delta)$ fails at $(\alpha=3/5, q=2/5)$ | rejected (`AssertionError`) |
| NC-5b (`Packing.py:1128-1131`) | Over-claimed $q \le 3/5$ at $\alpha = 1$ fails against universal $20/33$ discrete barrier | rejected (`AssertionError`) |
| NC-6 (`Packing.py:1134-1137`) | Claiming $q \le 8/13$ under weak $P$ and 4 prefixes fails against $28/45$ witness | rejected (`AssertionError`) |

**Scope disclaimer:** Both Theorem A ($8/13$) and Theorem B ($20/33$) still permit exponentially many exceptional triples ($\exp(c d H)$ with $c > 0$). They yield neither finiteness, nor a pointwise estimate for $U(P)$, nor a P0 exit (`rounds/086/Bound.md:39`, `rounds/088/Status.md:9`).
