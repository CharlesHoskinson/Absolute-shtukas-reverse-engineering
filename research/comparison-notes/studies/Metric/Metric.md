# Direct Archimedean Test, Target-in-Disguise Equivalence, IR64-vs-IR65 Integral Lattice Audit, and Round-092 Real Quadratic Stress-Test

- **Companion exact verifier**: `studies/Metric/Metric.py` (Python standard library only, zero floats, 7 suites, **701** exact positive checks, **126** static `assert` statements, **8/8** mutated negative controls caught by `AssertionError`)
- **Scope note**: Every deduction below is a **local conditional deduction** from named upstream inputs **H1–H6** (`Brox reconstruction`) or a direct exact **experiment** (`Metric.py`). Zero claims are promoted to unreviewed prose proof status, zero external $abc$ or squarefree-values conjectures are imported, and no P0 exit or independent P0 review is claimed.

---

## Main claim

1. **Direct archimedean test & target-in-disguise equivalence (Theorem 1, §§2–3):**
   - For a moving point $P = [x : 1] \in \mathbf{P}^1(F) \setminus \{0, 1, \infty\}$ with $K_{\mathbf{P}^1} + D_{\mathrm{marks}} \cong \mathcal{O}(1)$ (sup metric), $h(P) = \widehat{\deg}_F(T)$, $R = d^{-1}\log N(\Gamma)$, and $B_F = \delta_F + R$, the finite-place simultaneous trace minimum (`rounds/083/Minimum.md:5-15`, `rounds/083/Global.md:5-19`) satisfies $0 \le Z_{\min}(P; \{k_v\}) \le \mathcal{D}_{\mathrm{fin}}(P) \le B_F$ identically; any archimedean bridge $\mathcal{D}_{\mathrm{fin}}(P) \ge h(P) - o(h(P))$ directly implies the Vojta/$abc$ target $h(P) - B_F \le o(h(P))$ (`(T)`).
   - For the $q$-Witt archimedean comparison minima (`IR63`, `IR64`, `IR65`), on the explicit marked projective line family $u_n = 2^n$, $4^n + 1 = b_n^2 D_n$, $x_n = (u_n + \sqrt{u_n^2+1})^2$ (`rounds/090/Quadratic.md:7-40`, `Lift.md:5-23`, `Orders.md:5-21`), four statements are **strictly equivalent (`iff`)**:
     (i) Target `(T)` $h(P_n) - B_{F_n} \le o(h(P_n))$;
     (ii) Square-part / Granville–Wieferich $abc$ bound $\log b_n = o(n)$ (equivalently $\sum_{r \mid n,\, n/r\text{ odd}} \log W_r = o(n)$);
     (iii) Existence of IR64 scalar-extension maps at *any* levels $N_n$ with $\mathcal{L}(\psi_n) \le o(h(P_n))$ and primitive support weight $w_1 + w_2 \ge e^{-o(h(P_n))}$;
     (iv) Existence of IR65 rational-order maps at dyadic (or free) levels with $\mathcal{L}(\psi_n) \le o(h(P_n))$.
   - Hence the missing archimedean upper bound on $\mathcal{L}(\psi)$ (equivalently the missing finite-to-archimedean lower bound on $Z_{\min}$) is **literally the target `(T)` in disguise** along $\{P_n\}$; raising the $q$-Witt level $N$ cannot remove the $\log b_n$ obstruction.

2. **IR64 vs IR65 distinction & actual integral lattice verification (Theorems 2–3 & Proposition 4, §§4–6):**
   - **IR64** (`brox/2369d9ad/research/independent/66-qwitt-rank.md:185-270`) maps the $F$-line $T$ $F$-linearly into the scalar-extended trace dual $\mathscr{D}_N \otimes_{\mathbf{Z}} \mathcal{O}_F$ with $\ell^2$-sum metric over embeddings. Imposing $F$-equivariance (diagonal support) forces $|S_m| = 1$ and loses the **entire** discriminant term $\delta_F$.
   - **IR65** (`brox/472f66f8/research/independent/67-qwitt-planes.md:10-55, 251-300`) maps the homogeneous $q$-Witt lift $\mathscr{T}_{N,a}(T)$ linearly over the rational order $F \otimes_{\mathbf{Q}} \mathbf{Q}[q]/(q^N-1)$ into the unextended trace dual $\mathscr{D}_N$ under a single real Hilbert operator norm where Parseval $1/\sqrt{N}$ factors cancel. There is no diagonal obstruction, and all embeddings are acted on simultaneously.
   - Both the `rounds/090/Pairs.md:11-25` determinant-content formula $G(J, S)$ (verified on actual integral lattices $\Gamma \otimes \mathcal{O}_K$ and $\Gamma^* \otimes \mathcal{O}_K$ across quadratic fields including wild dyadic ramification AND the non-Galois wildly-ramified cubic $F = \mathbf{Q}(\sqrt[3]{2})$ inside the maximal order $\mathcal{O}_K$ of $K = \mathbf{Q}(\sqrt[3]{2}, \zeta_3)$) and the `rounds/090/{Quadratic,Lift,Family}.md` balanced/diagonal vectors and pure-top images $z_N \in \mathscr{D}_N$ ($N \in \{1, 2, 3, 4, 6\}$) are verified directly against actual integral lattices.

3. **Round-091/092 real quadratic stress-test with zero imported $abc$ (Theorem 5, §7):**
   - `rounds/091/Separation.md:5-9` equation `(1)` holds rigorously via planar lattice geometry ($\operatorname{covol}(\Lambda) \ge \frac{\sqrt{3}}{2}\lambda_1(\Lambda)^2$) combined with Bost/IR62 §4 slope descent and IR64 `(9)`.
   - On `rounds/092/Barrier.md:7-29` ($G = (36s^3 + 9s + 1)/2$, odd $s \ge 1$, $n = G^3$, $4(G^3+1) = 3(G+1)(1+3s^2)(12s^2+1)^2$, $\Gamma Q = (r)$, $r = \operatorname{rad}(2G)$, $\Gamma^* = Q/(r\sqrt{\Delta})$), **all three** dyadic ramification regimes occur across the first 500 odd parameters $s \in \{1, 3, \dots, 999\}$: **84** Type I ($D \equiv 1 \pmod 4$, $2$ unramified), **332** Type II ($D \equiv 2 \pmod 4$, $2$ ramified with $2 \mid D$), and **84** Type III ($D \equiv 3 \pmod 4$, $2$ ramified with $2 \nmid D$).
   - `Barrier.md:17-29`'s lower bound $\lambda_1(\Gamma^*)^2 \ge \min(A^2, D)/(8 r^2 \Delta) \ge 1/(847872 s^8)$ and IR64 full/dense-support obstruction $L_{\mathrm{IR64}} \ge \frac{1}{9} h + \frac{1}{2}\log\rho - O(1)$ hold **unconditionally for all odd $s \ge 1$ with zero imported $abc$** (and $L_{\mathrm{IR64}}(\rho=1) > 0$ on **500/500** tested odd parameters).
   - **Sharp IR64-vs-IR65 separation without $abc$:** In IR65 (`rounds/091/Reciprocal.md:26-30`), $J = P \Gamma^{-1}$ cancels every odd ramified prime in $Q$ (leaving dyadic index $[J : (r_0)] \in \{1, 2\}$), so $L_{\mathrm{IR65}} \in [h - R - \delta, h - R - \delta + \frac{1}{2}\log 2]$ is **strictly negative on 485/500** odd parameters (including concrete witnesses $s \in \{5, 7, 9, 11\}$ spanning Types II and III where $L_{\mathrm{IR64}} > +3$ while $L_{\mathrm{IR65}} < -0.3$), and **strictly positive on 15/500** parameters with large square factors in $G$ or $B_{\mathrm{poly}}$ (e.g. $s \in \{1, 3, 13, 15\}$).

### Explicit Discrepancy & Precision Flag Register (`D1`–`D6`)

| ID | Affected Source | Discrepancy / Precision Gap Found | Exact Verification / Impact |
|---|---|---|---|
| **D1** | `rounds/090/Family.md:8-12` vs `Lift.md:21` & `Quadratic.md` | **Signed-cost sign flip & threshold mismatch:** In `Family.md` ($A = 2^n$, $Y = 64A^2$, $m \in [Y, 2Y)$), $h = 3\log A + O(1)$, $R = \log(2m) = 2\log A + O(1) \approx \frac{2}{3}h$, and $\delta \in [\log A, 3\log A + O(1)]$. At generic certified points ($b = 1$, $D = u^2+1$), $B_F = R + \delta \approx \frac{5}{3} h \gg h$, so $h - R - \delta \approx -\frac{2}{3}h \to -\infty$. `Family.md` achieves bounded cost unconditionally by *inflating* $R \approx \frac{2}{3}h$, not in a small-radical $abc$ regime. Furthermore, `Lift.md:21`'s justification "$h - \delta - R \ge -\log 2$ forces $a = 1, m = N$" **fails verbatim** on `Family.md`; forcing $k = aN/m = 1$ there instead requires $B_F \le \frac{5}{3}h + O(1) < 2h \implies 2h - B_F \ge \frac{1}{3}h - O(1)$. | Confirmed at $A \in \{2, 4, 8, 16\}$ (`Metric.py` Suite 4): e.g. at $A = 16, m = 16385$, $b = 1$, $e^{2(h-R-\delta)} < 137455731201/36902496171878056450 \approx 3.72 \times 10^{-9} \ll 1$, while diagonal $e^{2(h-R)} > 256$. |
| **D2** | `rounds/090/Quadratic.md:32-34`, `rounds/090/Lift.md:5, 17`, `rounds/090/check.py:69-82` | **IR64 vs IR65 exact constant mismatch & split-only test gap:** On identical points and metric, IR64 at $N=1$ has optimal cost $h - R - \delta + \frac{1}{2}\log 2$ (from $\ell^2$-sum norm $\sqrt{2}/(2m\sqrt{D})$), whereas IR65 has optimal cost $h - R - \delta$ at $N=1$ (excess $0$) and $h - R - \delta + \log 2$ at dyadic $N = 2^j$ ($j \ge 1$, from $N O_N^* = (1-\zeta_2) O_N = 2 O_N$). Conflating the two breaks trace integrality in $\mathscr{D}_2$ (`NC2`). Also, `rounds/090/check.py:69-82` only checks `Pairs.md` on split rational Vandermonde models, never on ramified/wild integral lattices $\Gamma^* \otimes \mathcal{O}_K$ or trace duals $\mathscr{D}_N$. | Resolved in `Metric.py` Suites 1 & 2 (exact $p$-local SNF on wild quadratic and non-Galois cubic $\mathbf{Q}(\sqrt[3]{2})$ maximal order $\mathcal{O}_K$; exact $\mathscr{D}_N$ primitivity for $N \in \{1, 2, 3, 4, 6\}$; `NC2`). |
| **D3** | `rounds/090/Lift.md:11` vs `IR65 §9 (16)` (`67-qwitt-planes.md:281, 299-300`) | **Balanced unit-frame fragility:** `Lift.md:11` eliminates the $+\frac{1}{2}\delta_F$ weighted-Minkowski penalty of `IR65 (16)` strictly because $x = t^2$ with a **unit** $t \in \mathcal{O}_F^\times$ ($N(t) = -1$) satisfies $\|t e\|_{\sigma_1} = \|t e\|_{\sigma_2} = e^{-h}$ with zero error. On a non-unit point such as $x = 3 + \sqrt{5}$ ($N(x) = 4$) over $\mathbf{Q}(\sqrt{5})$, no unit $t \in \mathcal{O}_F^\times$ equalizes the archimedean norms (`NC6`), forcing fallback to `IR65 (16)`'s $+\frac{1}{2}\delta_F$ slack (degrading $\delta_F$ to $\frac{3}{2}\delta_F$). | Confirmed analytically and via `NC6` in `Metric.py`. |
| **D4** | `rounds/083/Minimum.md:5-15`, `Global.md:5-19` | **Finite-place minimum cap:** $Z_{\min}(P; \{k_v\}) \le \mathcal{D}_{\mathrm{fin}}(P) \le B_F$ identically, and $Z_{\min}$ loses up to $1 - G_{p,k}(1) = p(1 - p^{-2k})/(p^2-1)$ per prime (e.g. $1 \to 1/2$ at $p=2, k=1$ in $\mathbf{Q}(\sqrt{2})$; dyadic limit $x^2/3$ with sharp shortfall $4^{-k}/3$ at $x = 2^{-k}$). No finite-place lower bound can bypass `(T)` without an archimedean bridge already implying `(T)`. | Verified in `Metric.py` Suite 5 (12 $G_{p,k}$ checks + 5 dyadic checks). |
| **D5** | `rounds/092/Barrier.md:17-19` & `formal/OrdinaryBarrier.lean:1-33` | **Dyadic conservatism & Lean scope gap:** Writing $\alpha = (u + v\sqrt{D})/2$ with $A_{\mathrm{odd}} \ge A/2$ makes `Barrier.md:19`'s bound $\lambda_1(\Gamma^*)^2 \ge \min(A^2, D)/(8 r^2 \Delta)$ uniformly valid across all three dyadic types, yet conservative by a factor $\ge 4$ across all types and **$\ge 16$** (up to **$64$** when $2 \nmid A$ and $D \ge 4A^2$) whenever $2$ ramifies ($\Delta = 4D$, where $\mathcal{O}_F = \mathbf{Z}[\sqrt{D}]$ has no $1/2$ denominator). Meanwhile `formal/OrdinaryBarrier.lean:7-28` formalizes only the cubic identity, trace-metric identity, and linear log arithmetic—not $\Gamma^* = Q/(r\sqrt{\Delta})$, dyadic ramification, or `Separation.md (1)`. | Exact lattice enumeration across 500 odd $s$ (`Metric.py` Suite 6): exact ratio $\lambda_1^2 / \text{bound}$ is `16` on all 84 Type I cases, in `[16, 64]` on all 332 Type II cases, and in `[3016768/88511, 64]` on all 84 Type III cases. |
| **D6** | `rounds/092/Barrier.md:27-29` vs `rounds/091/Reciprocal.md:12, 26-30` | **Wrong metric if extrapolated to IR65:** `Barrier.md` unconditionally refutes uniformly sublinear full/dense-support **IR64** maps with zero imported $abc$ ($L_{\mathrm{IR64}} > 0$ on 500/500 odd $s$). Applying its $+\frac{1}{9}h$ obstruction to **IR65** fails directly: IR65 cancels $Q$ into $J = P\Gamma^{-1}$ and yields $L_{\mathrm{IR65}} < 0$ on **485/500** odd $s$ (e.g. $s \in \{5, 7, 9, 11\}$ across Types II and III; `NC8`), while remaining positive on the **15/500** powerful-$G$ / small-$C$ parameters (e.g. $s \in \{1, 3, 13, 15\}$). Thus `Barrier.md` cleanly rules out IR64 dense-support scalar extension on real quadratic fields without settling IR65 or `(T)`. | Confirmed across all 500 odd $s$ in `Metric.py` Suite 6 (`485` negative, `15` positive, `0` indeterminate) and `NC8`. |

---

## 1. Named Upstream Hypotheses (`Brox reconstruction`)

Every conditional proof below takes the following upstream $q$-Witt / Arakelov statements as explicit named inputs (none are claimed as independently proved here):

- **H1 (Finite-place simultaneous trace minimum — `rounds/083/Minimum.md:5-15, 25-36`, `Global.md:5-19, 27`):** For fixed finite places and layers $k_v \ge 1$, the infimum over finite extensions $L/F$ of the normalized finite trace contribution is $Z_{\min}(P; \{k_v\}) = d^{-1}\sum_{v<\infty} e_v f_v G_{p_v, k_v}(\ell_v / e_v) \log p_v$, where $G_{p,k}(x) = x - \frac{\min(x,1)}{p-1} + \sum_{d=1}^k w_d H_d(x)$ with $w_d = p^{-d}$ (for $d < k$) and $w_k = p^{1-k}/(p-1)$, $H_d(x) = \max(0, x - p^{-d}) - \max(0, x - p^{1-d})$ (re-expressed equivalently from `Minimum.md:10-12` and `Global.md:13-19`).
- **H2 (IR63 direct minima & reverse comparison — `brox/34f5e722/research/independent/65-qwitt-minimum.md:20, 26-27, 33-37, 254-271`):** The first Euclidean minimum of the ideal lattice $\mathscr{J}_N$ satisfies `(1)` $\lambda_1(\mathscr{J}_N) \ge \sqrt{d} e^R B_N$ with `(2)` $-\log B_N \le \frac{1}{2}\log\log(3 + \delta_F + R) + O(1)$, exact rational evaluation `(3)` $\lambda_1(\mathscr{J}_N) = g\prod_{p\mid\gcd(g,N)}\sqrt{1-1/p}$ over $F = \mathbf{Q}$, $\Gamma = (g)$, and trace-duality minimum `(12)` $\min_{0 \neq \psi : \mathscr{D}_N \to T\text{ integral}} \log\|\psi\|_\infty = -\widehat{\deg} T + \log \lambda_1(\mathscr{J}_N)$.
- **H3 (IR64 ordinary scalar extension, primitive projection & rank/support inequality — `brox/2369d9ad/research/independent/66-qwitt-rank.md:185-197, 240-270, 300-344`):** For an $E$-linear map $\psi : T_E \to \mathscr{D}_N \otimes_{\mathbf{Q}} E$, primitive projection `(9)` produces $\psi_0 : T_E \to \Gamma^* \otimes E$ with $\mathcal{L}(\psi_0) \le \mathcal{L}(\psi) + \frac{1}{2}\log(N/s)$ (equivalently $+\frac{1}{2}\log(1/\rho)$ for primitive weight fraction $\rho = s/N$), and Theorem 3 `(11)` yields $\widehat{\mu}(T) \le B_F + \frac{L}{k} + \frac{1}{2}\log N - \frac{1}{2k}\log\mathcal{B}$; applying this to the unmodified geometric plus line $T$ avoids double-charging $B_F$ (`66-qwitt-rank.md:344`).
- **H4 (IR65 rational-order homogeneous lift & comparison bounds — `brox/472f66f8/research/independent/67-qwitt-planes.md:10-55, 251-300`):** Theorem 1 constructs the locally free rank-$1$ $\mathscr{M}_N$-lattice $\mathscr{T}_{N,a}(C)$ in $\bigoplus_{m \mid N} C_F^{\otimes(aN/m)} \otimes \mathbf{Q}(\zeta_m)$. Theorem 3 `(15)`–`(16)` gives, for any rational-order-linear map $\psi : \mathscr{T}_{N,a}(C)_{\mathbf{Q}} \to \mathscr{D}_{N,\mathbf{Q}}$ nonzero at conductor $m \mid N$ with $k = aN/m$, the lower bound $\mathcal{L}(\psi) \ge k h_C - B_F$ and the weighted-Minkowski upper bound $\min \mathcal{L}(\psi) - (k h_C - B_F) \le \frac{1}{2}\delta_F + \log(N/m) + \omega(m)\log 2$.
- **H5 (Bost / IR62 §4 slope descent under ordinary scalar extension — cited at `rounds/091/Separation.md:5-9`):** For a Hermitian lattice $\Gamma^*$ over $\mathbf{Z}$ and any number field $E$, $\widehat{\mu}_{\max}(\Gamma^* \otimes_{\mathbf{Z}} \mathcal{O}_E) = \widehat{\mu}_{\max}(\Gamma^*)$, so every $E$-linear map $\psi_0 : T_E \to \Gamma^* \otimes E$ satisfies $\mathcal{L}(\psi_0) \ge \widehat{\deg}_E(T) - \widehat{\mu}_{\max}(\Gamma^*)$.
- **H6 (Trace-dual fractional ideal identity — `rounds/092/Dual.txt:25-36`):** Under the rational trace pairing $\langle x, y \rangle = \operatorname{Tr}_{F/\mathbf{Q}}(xy)$ on a number field $F$, the dual of any fractional ideal $I$ is $\mathfrak{D}_F^{-1} I^{-1}$.

---

## 2. Direct Archimedean Test for the New Minimum on $(\mathbf{P}^1, \{0, 1, \infty\})$

### 2.1. Geometric Setup & Vojta/$abc$ Target `(T)`

Let $F/\mathbf{Q}$ have degree $d = [F:\mathbf{Q}]$, log root discriminant $\delta_F = d^{-1}\log|\operatorname{disc} F|$, and $P = [x : 1] \in \mathbf{P}^1(F) \setminus \{0, 1, \infty\}$. Under $K_{\mathbf{P}^1} + D_{\mathrm{marks}} \cong \mathcal{O}_{\mathbf{P}^1}(1)$ equipped with the sup metric (`rounds/090/Quadratic.md:13`), the unmodified plus line $T := P^*\mathcal{O}_{\mathbf{P}^1}(1)$ has Arakelov degree
$$
h(P) := \widehat{\deg}_F(T) = \frac{1}{d}\sum_{v \in M_F} n_v \log\max(1, |x|_v).
$$
Let $\Gamma \subseteq \mathcal{O}_F$ be the reduced contact ideal of $P$ with $\{0, 1, \infty\}$ (local exponent $\epsilon_v = 1$ iff $v(x) > 0$, $v(x) < 0$, or $v(x-1) > 0$, else $0$), with truncated counting function $R := d^{-1}\log N(\Gamma)$ and base degree $B_F := \delta_F + R = \widehat{\deg}_F(\Gamma^*)$ where $\Gamma^* := \mathfrak{D}_F^{-1}\Gamma^{-1}$ (`H6`). The coefficient-one, field-uniform **Vojta/$abc$ target** is
$$
h(P) \le (1 + o(1)) B_F \quad\Longleftrightarrow\quad h(P) - B_F \le o(h(P)). \tag{T}
$$
Over $F = \mathbf{Q}$ with $x = a/c$, $1 - x = b/c$, $\gcd(a, b, c) = 1$, we have $\delta_{\mathbf{Q}} = 0$, $R = \log\operatorname{rad}(abc)$, and $h(P) = \log\max(|a|, |b|, |c|)$, so `(T)` is verbatim the $abc$ conjecture.

### 2.2. Archimedean Test of the Finite-Place Minimum (`rounds/083/Minimum.md`, `Global.md`)

**Proposition 1 (Finite-place cap & archimedean bridge — conditional on H1).**
Let $\ell_v \in [0, d_{F_v} + \epsilon_v]$ be the $\mathcal{O}_{F_v}$-length of the local logarithmic differential image at $v < \infty$, and put $\mathcal{D}_{\mathrm{fin}}(P) := d^{-1}\sum_{v < \infty} f_v \ell_v \log p_v$. Then:
1. For every prime $p$, layer $k \ge 1$, and $x \in \mathbf{Q}_{\ge 0}$, the function $G_{p,k}(x)$ of `rounds/083/Minimum.md:5-12` and `Global.md:13-19` satisfies $0 \le G_{p,k}(x) \le x$, is weakly increasing, convex, and $1$-Lipschitz, with maximal reduction at $x = 1$:
   $$
   1 - G_{p,k}(1) = \frac{p(1 - p^{-2k})}{p^2 - 1}.
   $$
   At $p = 2, k = 1$, $G_{2,1}(1) = 1/2$ (`Global.md:17`), and for every $k \ge 1$ the dyadic limit $G_{2,\infty}$ satisfies $G_{2,k}(2^{-k}) = 0$ (shortfall $4^{-k}/3$ below $x^2/3$), $G_{2,k}(2^{1-k}) - (2^{1-k})^2/3 = 2 \cdot 4^{-k}/3$, and on every dyadic interval $[s, 2s]$ ($s = 2^{-d}$, $1 \le d < k$), $G_{2,k}(x) = x^2/3 + (x-s)(2s-x)/3 + 2 \cdot 4^{-k}/3$ (`Global.md:19`).
2. Globally, for any choice of layers $\{k_v\}_{v < \infty}$,
   $$
   0 \le Z_{\min}(P; \{k_v\}) \le \mathcal{D}_{\mathrm{fin}}(P) \le \frac{1}{d}\sum_{v<\infty} f_v (d_{F_v} + \epsilon_v)\log p_v = \delta_F + R = B_F.
   $$
3. Consequently, any missing global/archimedean lower bound of the form
   $$
   \mathcal{D}_{\mathrm{fin}}(P) \ge h(P) - o(h(P)) \quad\text{(a fortiori } Z_{\min}(P; \{k_v\}) \ge h(P) - o(h(P))\text{)} \tag{M1}
   $$
   **immediately implies `(T)`** ($h(P) \le \mathcal{D}_{\mathrm{fin}}(P) + o(h) \le B_F + o(h)$). Even maximally saturating $\ell_v = d_{F_v} + \epsilon_v$ at every finite place never pushes $\mathcal{D}_{\mathrm{fin}}(P)$ above $B_F$ (**Flag D4**).

*Proof.* On each interval $[p^{-d}, p^{1-d}]$ ($1 \le d \le k$), $G_{p,k}$ is affine with slope $\frac{p-2}{p-1} + w_d$, which decreases strictly from $1$ on $[1, \infty)$ down to $0$ on $[0, p^{-k}]$ (`Global.md:13`), proving convexity, weak monotonicity, $1$-Lipschitzness, and $0 \le G_{p,k}(x) \le x$. Summing the slopes over $[p^{-d}, p^{1-d}]$ gives
$$
1 - G_{p,k}(1) = \frac{1}{p-1} - \sum_{d=1}^{k-1} p^{-d}\big(p^{1-d} - p^{-d}\big) - \frac{p^{1-k}}{p-1}\big(p^{1-k} - p^{-k}\big) = \frac{p(1 - p^{-2k})}{p^2 - 1}.
$$
Substituting $G_{p,k}(\ell_v / e_v) \le \ell_v / e_v$ into $Z_{\min}$ gives $Z_{\min} \le \mathcal{D}_{\mathrm{fin}}$, and $\ell_v \le d_{F_v} + \epsilon_v$ gives $\mathcal{D}_{\mathrm{fin}} \le \delta_F + R = B_F$. Direct evaluation at $p=2$ gives the stated dyadic identities (verified identically in `Metric.py` Suite 5 across 12 $(p, k)$ pairs and 5 dyadic depths). $\square$

### 2.3. Archimedean Test of the $q$-Witt Direct Line Minima (`IR63`, `IR64`, `IR65`)

There are three direct archimedean comparison problems between $T$ and $\mathscr{D}_N$:

1. **Reverse comparison $\psi : \mathscr{D}_N \to T$ (`H2`, `IR63 (1)-(3), (12)`):**
   $\min_{0 \neq \psi\text{ integral}} \log\|\psi\|_\infty = -h(P) + \log\lambda_1(\mathscr{J}_N) \ge -h(P) + R + \frac{1}{2}\log d - \frac{1}{2}\log\log(3 + \delta_F + R) - O(1)$. Over $F = \mathbf{Q}$, $\Gamma = (g)$, $\lambda_1(\mathscr{J}_N)^2 = g^2\prod_{p\mid\gcd(g,N)}(1 - 1/p)$ (verified by direct exact lattice enumeration in `Metric.py` Suite 5 across 9 $(N, g)$ pairs). Because unrestricted minimization supplies a lower bound growing by at most $O(\log\log)$ with $N$ and depending on $P$ only through $-h(P)$ and $R$, deducing `(T)` requires an *independent* upper bound on $\log\|\psi\|_\infty$ for a specific relation-dependent map $\psi$.
2. **Forward IR64 comparison $\psi : T_F \to \mathscr{D}_N \otimes F$ (`H3`, `Pairs.md:39`):**
   Combining `IR64 (11)` with the `Pairs.md:15-25` forced finite index gives
   $$
   h(P) \le R + \mathcal{L}(\psi) - \frac{1}{2}\log\!\left(\frac{1}{N}\sum_{m\mid N}\varphi(m)\sum_{i\in S_m} e^{-2 D_i(S_m)}\right)
   = B_F + \mathcal{L}(\psi) - \frac{1}{2}\log\!\left(\frac{1}{N}\sum_{m\mid N}\varphi(m)\sum_{i\in S_m} e^{2(\delta_F - D_i(S_m))}\right).
   $$
3. **Forward IR65 comparison $\psi : \mathscr{T}_{N,a}(T)_{\mathbf{Q}} \to \mathscr{D}_{N,\mathbf{Q}}$ (`H4`, `IR65 (15)`):**
   For any rational-order-linear $\psi$ nonzero at conductor $m \mid N$ with weight $k = aN/m \ge 1$,
   $$
   k h(P) \le B_F + \mathcal{L}(\psi).
   $$

Thus the **missing archimedean bound** sufficient to imply `(T)` (at $k = 1$) is the existence of a nonzero comparison $\psi$ satisfying
$$
\mathcal{L}(\psi) \le o(h(P)) \qquad (\text{plus primitive weight } w_1 + w_2 \ge e^{-o(h(P))}\text{ in IR64}). \tag{M2}
$$

---

## 3. Equivalence (`iff`) with the Target in Disguise (`rounds/090/{Quadratic,Lift,Orders}.md`)

Consider the explicit moving family on $(\mathbf{P}^1, \{0, 1, \infty\})$ (`rounds/090/Quadratic.md:7-16`):
$$
u_n = 2^n,\qquad u_n^2 + 1 = 4^n + 1 = b_n^2 D_n\;\;(D_n\text{ squarefree}),\qquad F_n = \mathbf{Q}(\sqrt{D_n}),\qquad t_n = u_n + \sqrt{u_n^2+1},\qquad x_n = t_n^2.
$$

**Theorem 1 (4-way target-in-disguise equivalence — conditional on H3, H4, H6).**
For every $n \ge 1$, $D_n \equiv 1 \pmod 4$ ($D_1 = 5$ inert at $2$; $D_n \equiv 1 \pmod 8$ split at $2$ for $n \ge 2$), $|\operatorname{disc} F_n| = D_n$, $\delta_{F_n} = \frac{1}{2}\log D_n$, $x_n \in \mathcal{O}_{F_n}^\times$, $1 - x_n = -2 u_n t_n$ has norm $-2^{2n+2}$, the reduced contact ideal is $\Gamma = 2\mathcal{O}_{F_n}$ with $R = \log 2$, $h(P_n) = \log t_n = (n+1)\log 2 + O(4^{-n})$, and the exact target defect is
$$
h(P_n) - B_{F_n} = h(P_n) - \delta_{F_n} - R = \log b_n + \log\!\left(\frac{1 + u_n/\sqrt{u_n^2+1}}{2}\right) = \log b_n - O(4^{-n}).
$$
Consequently, along $\{P_n\}_{n \ge 1}$ the following four statements are **strictly equivalent (`iff`)**:
1. **(Vojta/$abc$ target `(T)`):** $h(P_n) - B_{F_n} \le o(h(P_n))$.
2. **(Square-part / Wieferich $abc$ bound — `Quadratic.md:38`, `Orders.md:5-19`):** $\log b_n = o(n)$, equivalently $\sum_{r \mid n,\, n/r\text{ odd}} \log W_r = o(n)$ where $W_r = \prod_{r_\ell = r} \ell^{\lfloor v_\ell(2^{\ell-1}-1)/2\rfloor}$ and $r_\ell = \operatorname{ord}_\ell(4)/2$ for primes $\ell$ with even $\operatorname{ord}_\ell(4)$.
3. **(IR64 archimedean bound `(M2)` — `Quadratic.md:36-40`):** There exist levels $N_n \ge 1$ and IR64 maps $\psi_n : T_n \to \mathscr{D}_{N_n} \otimes F_n$ with $\mathcal{L}(\psi_n) \le o(h(P_n))$ and primitive support weight $w_1 + w_2 \ge e^{-o(h(P_n))}$.
4. **(IR65 archimedean bound `(M2)` — `Lift.md:5-21`):** There exist levels $N_n \ge 1$ (or prescribed dyadic levels $N_n = 2^{j_n}$), weights $a_n \ge 1$, and nonzero IR65 rational-order maps $\psi_n : \mathscr{T}_{N_n, a_n}(T_n)_{\mathbf{Q}} \to \mathscr{D}_{N_n, \mathbf{Q}}$ with $\mathcal{L}(\psi_n) \le o(h(P_n))$.

*Proof.*
- **(1) $\iff$ (2):** Immediate from $h(P_n) = (n+1)\log 2 + O(4^{-n})$ and $h(P_n) - B_{F_n} = \log b_n - O(4^{-n})$. By Lifting the Exponent (`Orders.md:10-15`), for any odd prime $\ell \mid 4^n + 1$, $\operatorname{ord}_\ell(4) = 2 r_\ell$ is even with $r_\ell \mid n$ and $n/r_\ell$ odd, and $v_\ell(4^n + 1) = v_\ell(4^{r_\ell} + 1) + v_\ell(n) = v_\ell(2^{\ell-1} - 1) + v_\ell(n)$ (since $\ell \nmid 4^{r_\ell} - 1$ and $2 r_\ell \mid \ell - 1$); hence $P_n \mid b_n \mid P_n \cdot \operatorname{oddpart}(n)$ where $P_n = \prod_{r \mid n,\, n/r\text{ odd}} W_r$. Since $\log\operatorname{oddpart}(n) \le \log n = o(n)$, $\log b_n = o(n) \iff \log P_n = o(n)$. (Notice the sharp Wieferich filter: $p = 1093$ has $\operatorname{ord}_{1093}(4) = 182 = 2 \cdot 91$ even, so $1093 \mid W_{91}$ and $1093^2 \mid 4^{91} + 1$; whereas $p = 3511$ has $\operatorname{ord}_{3511}(4) = 1755$ odd, so $3511 \nmid 4^n + 1$ for every $n \ge 1$!)
- **(3) $\implies$ (1):** By `Pairs.md:39` and `Quadratic.md:27, 40` (verified in Theorem 2 below), at quadratic degree $d = 2$ with $S_m$ of size $1$ ($D_i(S_m) = 0$) or $2$ ($D_i(S_m) = \delta_{F_n}$), the support inequality reads
  $$
  \frac{2(w_1 + w_2)}{D_n} \le w_1 + \frac{2 w_2}{D_n} \le e^{2(R + \mathcal{L}(\psi_n) - h(P_n))}.
  $$
  Taking $\frac{1}{2}\log$ yields $h(P_n) - R - \delta_{F_n} \le \mathcal{L}(\psi_n) - \frac{1}{2}\log(2(w_1 + w_2)) \le o(h(P_n))$.
- **(1) $\implies$ (3):** At $N_n = 1$, the saturated balanced vector $v_{\mathrm{bal}} = \frac{1}{2\sqrt{D_n}} \otimes 1 \in \Gamma^* \otimes \mathcal{O}_{F_n}$ (Theorem 3 below) achieves $w_1 = 0, w_2 = 1$ and exact cost $\mathcal{L} = h(P_n) - R - \delta_{F_n} + \frac{1}{2}\log 2 = \log b_n + \frac{1}{2}\log 2 - O(4^{-n}) = o(h(P_n))$.
- **(4) $\implies$ (1):** By `H4` (`IR65 (15)`), any nonzero $\psi_n$ at conductor $m_n \mid N_n$ with $k_n = a_n N_n / m_n \ge 1$ satisfies $\mathcal{L}(\psi_n) \ge k_n h(P_n) - B_{F_n} = (k_n - 1) h(P_n) + (h(P_n) - B_{F_n})$. Since $h(P_n) - B_{F_n} \ge -\log 2$ (as $b_n \ge 1$ and $1 + u_n/\sqrt{u_n^2+1} > 1$), if $k_n \ge 2$ then $\mathcal{L}(\psi_n) \ge h(P_n) - \log 2 \neq o(h(P_n))$ for large $n$. Thus $k_n = 1$ ($a_n = 1, m_n = N_n$), giving $h(P_n) - B_{F_n} \le \mathcal{L}(\psi_n) \le o(h(P_n))$.
- **(1) $\implies$ (4):** At $N_n = 1$ ($a_n = 1$), the pure-top IR65 map (Theorem 3) has exact cost $h(P_n) - B_{F_n} = o(h(P_n))$; at any dyadic level $N_n = 2^{j_n}$ ($j_n \ge 1$), it has exact cost $h(P_n) - B_{F_n} + \log 2 = o(h(P_n))$. $\square$

*Exact computational check (`Metric.py` Suite 3 & `NC1`):* Verified identically for $n = 1, \dots, 32$ (**32** checks + **2** Wieferich controls `1093` and `3511`), including $n = 5$ where $4^5 + 1 = 1025 = 5^2 \cdot 41$ ($b_5 = 5$, $P_5 = 1$, $D_5 = 41$) and `NC1` proves $e^{2 L_{\mathrm{bal}}} > 4097/82 > 2$, refuting any claim of $L_{\mathrm{bal}} \le \frac{1}{2}\log 2$ without controlling $b_n$.

---

## 4. Strict Structural Distinction: IR64 Ordinary Scalar Extension vs IR65 Rational-Order Source (`METRIC-INPUT.md`)

| Structural Axis | **IR64** (`66-qwitt-rank.md:185-270`, `Pairs.md`, `Quadratic.md`) | **IR65** (`67-qwitt-planes.md:10-55, 251-300`, `Lift.md`) |
|---|---|---|
| **Source lattice** | Hermitian line $T$ over $\mathcal{O}_E$ ($E = F$: $\mathbf{Z}$-rank $d$, $F$-rank $1$) | Homogeneous $q$-Witt lift $\mathscr{T}_{N,a}(T) \subset \bigoplus_{m \mid N} T_F^{\otimes(aN/m)} \otimes \mathbf{Q}(\zeta_m)$ ($\mathbf{Z}$-rank $dN$, locally free rank $1$ over $\mathscr{M}_N$) |
| **Target lattice** | Scalar-extended trace dual $\mathscr{D}_N \otimes_{\mathbf{Z}} \mathcal{O}_E$ ($\mathbf{Z}$-rank $d^2 N$ for $E = F$) | Unextended trace dual $\mathscr{D}_N$ ($\mathbf{Z}$-rank $dN$) |
| **Linearity class** | $E$-linear maps $\psi : T_E \to \mathscr{D}_N \otimes_{\mathbf{Q}} E$ | Linear over the rational order $F \otimes_{\mathbf{Q}} \mathbf{Q}[q]/(q^N-1)$ (acts simultaneously on all $(m, \sigma)$) |
| **Archimedean norm** | Normalized log sum $\frac{1}{[E:\mathbf{Q}]}\sum_{\nu : E \hookrightarrow \mathbf{C}}\log\|\psi\|_\nu$ ($\ell^2$-sum over embeddings of $F$ inside $\mathscr{D}_N \otimes E$) | Single real Hilbert operator norm $\log\|\psi\|_\infty = \sup_{(m,\sigma,\zeta)}$ (Parseval $1/\sqrt{N}$ cancels; $\sup$ over embeddings $\sigma$, not $\ell^2$-sum) |
| **Diagonal ($F$-equivariant) constraint** | **Fatal obstruction:** $(a \otimes 1)\psi = (1 \otimes a)\psi$ forces singleton support $|S_m| = 1$, $D_i(S_m) = 0$, losing the entire $\delta_F$ (cost $\ge h - R$) | **No diagonal obstruction:** rational-order multiplication uses a single scalar $\frac{1}{2m\sqrt{D}} \in \Gamma^*$ across all embeddings, retaining full $\delta_F$ |
| **Exact cost on `Quadratic.md` at $N=1$** | $h - R - \delta + \mathbf{\tfrac{1}{2}\log 2}$ (attained by $v_{\mathrm{bal}} = \frac{1}{2\sqrt{D}} \otimes 1$, norm $\sqrt{2}/(2\sqrt{D})$) | $h - R - \delta$ (exact excess **$0$**; operator norm $\max(|\pm\frac{1}{2\sqrt{D}}|) = \frac{1}{2\sqrt{D}}$) |
| **Exact cost at dyadic $N = 2^j$ ($j \ge 1, m = N$)** | $h - R - \delta + \frac{1}{2}\log 2$ (if $w_2 = 1$) | $h - R - \delta + \mathbf{\log 2}$ (exact excess $\beta(2^j) = \log 2$ from $N O_N^* = 2 O_N$) |
| **Behavior on ramified numerator $Q$ (`rounds/091`, `092`)** | **Obstructed:** planar shortest vector $\lambda_1(\Gamma^*)$ grows by $\sqrt{N(Q)}$, forcing $L_{\mathrm{IR64}} \ge \frac{1}{9} h + \frac{1}{2}\log\rho - O(1)$ on `Barrier.md` | **Cancels $Q$:** $F$-multiplication transfers $P$ into $J = P \Gamma^{-1}$ (rational up to index $\le 2$ at $2$), giving $L_{\mathrm{IR65}} < 0$ on 485/500 odd $s$ in `Barrier.md` |

---

## 5. Actual Integral Lattice Audit of `Pairs.md`, `Quadratic.md`, `Lift.md`, and `Family.md`

### 5.1. Proof and Integral Lattice Verification of `Pairs.md` $G(J, S)$ Beyond Split Models

Let $F/\mathbf{Q}$ have degree $d$, Galois closure $K/\mathbf{Q}$, embeddings $i \in \{1, \dots, d\} = \operatorname{Hom}(F, K)$, reduced ideal $\Gamma \subseteq \mathcal{O}_F$, $\Lambda = \Gamma \otimes_{\mathbf{Z}} \mathcal{O}_K \subset K^d$, and $\Lambda^* = \Gamma^* \otimes_{\mathbf{Z}} \mathcal{O}_K$ under the sum-of-coordinate-products pairing $\langle x, y \rangle = \sum_{i=1}^d x_i y_i$ (`rounds/090/Pairs.md:15`). For $i \neq j$, let $I_{ij} \subseteq \mathcal{O}_K$ be the difference ideal generated by $\{i(a) - j(a) : a \in \mathcal{O}_F\}$ with normalized log norm $\lambda_{ij} = [K:\mathbf{Q}]^{-1}\log N_{K/\mathbf{Q}}(I_{ij})$, and for $i \in S \subseteq \{1, \dots, d\}$ put $D_i(S) := \sum_{j \in S \setminus \{i\}} \lambda_{ij}$.

**Theorem 2 (`Pairs.md:11-25` integral determinant content — conditional on H6).**
For every nonempty $J \subseteq S \subseteq \{1, \dots, d\}$, let $\Lambda_S^* := \{z \in \Lambda^* : z_k = 0\text{ for } k \notin S\}$. Then the $\mathcal{O}_K$-index of $\mathrm{pr}_J(\Lambda_S^*)$ inside the unrestricted target $\prod_{i \in J} i(\Gamma^*)\mathcal{O}_K$ is the exact ideal
$$
\left[\prod_{i \in J} i(\Gamma^*)\mathcal{O}_K : \mathrm{pr}_J(\Lambda_S^*)\right]_{\mathcal{O}_K}
= \prod_{i \in J} \!\left(\frac{i(\mathfrak{D}_F)\mathcal{O}_K}{\prod_{j \in S \setminus \{i\}} I_{ij}}\right) \cdot \prod_{\{i, j\} \subset J} I_{ij},
$$
whose normalized log norm is $G(J, S) = \sum_{i \in J}(\delta_F - D_i(S)) + \sum_{\{i, j\} \subset J} \lambda_{ij}$ (`Pairs.md:21-25`).

*Proof.* Passing to the completion at each finite place $w$ of $K$ above $p$, $\mathcal{O}_{F,p} = \prod_{\mathfrak{p} \mid p} \mathcal{O}_{F_\mathfrak{p}}$ and each factor $\mathcal{O}_{F_\mathfrak{p}} = \mathbf{Z}_p[\alpha_\mathfrak{p}]$ is monogenic (with $\alpha_\mathfrak{p} = \zeta + \pi_\mathfrak{p}$ for a root of unity generating the residue field and a uniformizer $\pi_\mathfrak{p}$, covering wild ramification verbatim). Hence $\mathcal{O}_F \otimes_{\mathbf{Z}} \mathcal{O}_{K,w}$ is generated as an $\mathcal{O}_{K,w}$-module by Vandermonde evaluations of locally monogenic generators on each $\mathfrak{p}$-block, while cross-$\mathfrak{p}$ difference ideals are units in $\mathcal{O}_{K,w}$. For any subset $A \subseteq \{1, \dots, d\}$, the projection $\mathrm{pr}_A(\mathcal{O}_F \otimes \mathcal{O}_{K,w}) \subseteq \mathcal{O}_{K,w}^A$ therefore has $\mathcal{O}_{K,w}$-index $\prod_{\{i, j\} \subset A} I_{ij, w}$. Scaling by $\Gamma_w$ multiplies each coordinate $i$ by $i(\Gamma)\mathcal{O}_{K,w}$, leaving the index relative to $\prod_{i \in A} i(\Gamma)\mathcal{O}_{K,w}$ unchanged. By duality (`Pairs.md:21`), $\mathrm{pr}_J(\Lambda_S^*)^\vee = \ker\big(\mathrm{pr}_S(\Lambda) \twoheadrightarrow \mathrm{pr}_{S \setminus J}(\Lambda)\big)$, so
$$
\left[\prod_{i \in J} i(\Gamma^*)\mathcal{O}_K : \mathrm{pr}_J(\Lambda_S^*)\right]
= \left[\ker(\mathrm{pr}_S(\Lambda) \twoheadrightarrow \mathrm{pr}_{S \setminus J}(\Lambda)) : \prod_{i \in J} i(\Gamma)\mathcal{O}_K\right]^{-1} \cdot \prod_{i \in J} i(\mathfrak{D}_F)\mathcal{O}_K.
$$
By the exact sequence $0 \to \ker \to \mathrm{pr}_S(\Lambda) \to \mathrm{pr}_{S\setminus J}(\Lambda) \to 0$, the kernel index equals the ratio of indices $\big(\prod_{\{i,j\}\subset S} I_{ij}\big) / \big(\prod_{\{i,j\}\subset S\setminus J} I_{ij}\big) = \prod_{i \in J}\prod_{j \in S \setminus \{i\}} I_{ij} \cdot \big(\prod_{\{i,j\}\subset J} I_{ij}\big)^{-1}$. Substituting yields the claimed ideal and log norm $G(J, S)$. $\square$

*Exact non-split, ramified & wild integral lattice verification (`Metric.py` Suite 1):* Going strictly beyond `rounds/090/check.py:69-82` (Flag **D2**), `Metric.py` constructs actual integral $\mathbf{Z}$-bases and computes exact $p$-local Smith Normal Form indices over $\mathbf{Z}_p$:
- **Quadratic fields (20 exact checks):** $F = \mathbf{Q}(\sqrt{D})$ for $D \in \{5, 17, 41, 65\}$ (odd ramification) and $D \in \{2, 3, -1\}$ (wild dyadic ramification $p = 2$), with $\Gamma = (2m)\mathcal{O}_F$ ($m \in \{1, 3\}$), verifying exact $p$-local index of $\mathrm{pr}_J(\Lambda_S^*)$ for all nonempty $J \subseteq S \subseteq \{0, 1\}$.
- **Non-Galois wildly-ramified cubic $F = \mathbf{Q}(\sqrt[3]{2})$ (26 exact checks: 7 projection-index checks + all 19 nonempty pairs $J \subseteq S \subseteq \{0, 1, 2\}$):** Inside the exact maximal order $\mathcal{O}_K$ of $K = \mathbf{Q}(\sqrt[3]{2}, \zeta_3)$ ($\mathbf{Z}$-basis $[1, a, a^2, \omega, a\omega, b]$ with $b = (2 + 4a + 2a^2 + \omega + 2a\omega + a^2\omega)/3$, verified ring-closed with exact discriminant $\operatorname{disc}(\mathcal{O}_K) = -34992 = -2^4 \cdot 3^7$, where $\mathbf{Z}[a, \omega]$ has index $3$ inside $\mathcal{O}_K$!), `Metric.py` constructs the $18 \times 18$ integral lattice $\Lambda = \mathcal{O}_F \otimes_{\mathbf{Z}} \mathcal{O}_K$ and dual $\Lambda^* = \mathfrak{D}_F^{-1} \otimes_{\mathbf{Z}} \mathcal{O}_K$ and verifies exact $p$-local determinant valuations at $p \in \{2, 3, 5\}$ against $I_{ij}$ ($v_2(N(I_{ij})) = 2$, $v_3(N(I_{ij})) = 3$) and $N_{K/\mathbf{Q}}(\mathfrak{D}_F) = 108^2 = 2^4 \cdot 3^6$ for **all 19** pairs $(J, S)$ with **0 discrepancies**.

### 5.2. Exact Saturation, Diagonal Obstruction, Balanced Frame & $\mathscr{D}_N$ Primitivity

Let $F = \mathbf{Q}(\sqrt{D})$ ($D \equiv 1 \pmod 4$ squarefree, $\omega = \frac{1+\sqrt{D}}{2}$, $\mathcal{O}_F = \mathbf{Z} \oplus \mathbf{Z}\omega$), $\Gamma = (2m)\mathcal{O}_F$ with $m \ge 1$ odd squarefree and $\gcd(D, 2m) = 1$. Then $\Gamma^* = \frac{1}{2m\sqrt{D}}\mathcal{O}_F$ has exact trace-dual $\mathbf{Z}$-basis $e_1^* = \frac{1}{2m\sqrt{D}}$ and $e_2^* = \frac{\omega}{2m\sqrt{D}}$ ($\operatorname{Tr}(2m e_1^*) = 0$, $\operatorname{Tr}(2m\omega e_1^*) = \operatorname{Tr}(2m e_2^*) = \operatorname{Tr}(2m\omega e_2^*) = 1$). Under $\Phi : \Gamma^* \otimes_{\mathbf{Z}} \mathcal{O}_F \hookrightarrow F \times F$, $a \otimes b \mapsto (a b, a' b)$:

**Theorem 3 (Integral lattice saturation & IR64-vs-IR65 exact norms — conditional on H3, H4, H6).**
1. **IR64 balanced vector (`Quadratic.md:32-34`, `Family.md:12`):** $v_{\mathrm{bal}} := e_1^* \otimes 1 \in \Gamma^* \otimes \mathcal{O}_F$ satisfies $\Phi(v_{\mathrm{bal}}) = \big(\frac{1}{2m\sqrt{D}}, -\frac{1}{2m\sqrt{D}}\big)$, is **saturated** ($\alpha v_{\mathrm{bal}} \in \Gamma^* \otimes \mathcal{O}_F \iff \alpha \in \mathcal{O}_F$), and has squared $\ell^2$-sum norm $\|v_{\mathrm{bal}}\|_\nu^2 = \frac{2}{4m^2 D} = \frac{1}{2m^2 D}$ at both embeddings $\nu$, yielding exact IR64 cost $h - R - \delta + \frac{1}{2}\log 2$.
2. **IR64 diagonal vector (`Quadratic.md:30`, `Family.md:12`):** $v_{\mathrm{diag}} := e_1^* \otimes (-\omega') + e_2^* \otimes 1 \in \Gamma^* \otimes \mathcal{O}_F$ satisfies $\Phi(v_{\mathrm{diag}}) = \big(\frac{1}{2m}, 0\big)$, is **saturated** (its $e_2^*$-coordinate is $1$), and has squared norm $\|v_{\mathrm{diag}}\|_\nu^2 = \frac{1}{4m^2} = \frac{D}{2}\|v_{\mathrm{bal}}\|_\nu^2$, attaining exact diagonal cost $h - R$ (losing the full $\delta = \frac{1}{2}\log D$; verified via `NC3` and `NC4`).
3. **IR65 balanced unit frame & pure-top primitivity in $\mathscr{D}_N$ (`Lift.md:5-17`):** For $x = t^2$ with $t = u + \sqrt{u^2+1} \in \mathcal{O}_F^\times$ ($N(t) = -1$), $\|te\|_{\sigma_1} = \|te\|_{\sigma_2} = t^{-1} = e^{-h}$ identically. For any $N \ge 1$, the pure-top vector
   $$
   z_N := \frac{1}{2m\sqrt{D}} \prod_{p \mid N} (1 - \zeta_p) \in \Gamma^* \otimes_{\mathbf{Z}} (N O_N^*)
   $$
   lies in the exact trace dual $\mathscr{D}_N$ and is **primitive** ($\frac{1}{p} z_N \notin \mathscr{D}_N$ for every rational prime $p \mid N$; e.g. at $N = 2$, $z_2 = \frac{2}{2m\sqrt{D}}$, $\frac{1}{2}\operatorname{Tr}_F(z_2 \cdot 2m\omega) = 1 \in \mathbf{Z}$, whereas $\frac{1}{2} z_2$ gives pairing $\frac{1}{2} \notin \mathbf{Z}$, certified by `NC2`). Its Parseval-cancelled real Hilbert operator norm squared is exactly
   $$
   \|z_N\|_{\mathrm{IR65}}^2 = \frac{1}{4m^2 D}\prod_{p \mid N}\max_{1 \le i < p}|1 - \zeta_p^i|^2,
   $$
   giving exact rational multipliers $1, 4, 3, 4, 12$ at $N = 1, 2, 3, 4, 6$ (i.e. exact excess $0, \log 2, \frac{1}{2}\log 3, \log 2, \log 2 + \frac{1}{2}\log 3$, establishing **Flag D2**).

*Exact computational check (`Metric.py` Suite 2, `NC2`–`NC4`, `NC6`):* **5** exact $N = 1$ IR64-vs-IR65 checks + **23** direct $\mathscr{D}_N$ primitivity and operator-norm checks across $(D, m) \in \{(5,1), (17,1), (65,1), (41,1), (5,3)\}$ and $N \in \{1, 2, 3, 4, 6\}$, confirming exact $\frac{1}{2}\log 2$ and $\log 2$ discrepancies and non-unit frame failure (`NC6` at $x = 3 + \sqrt{5} \in \mathbf{Q}(\sqrt{5})$).

### 5.3. `Family.md` Counting, Uniqueness, and Flag D1 Sign-Flip

**Proposition 4 (`Family.md:8-29` & Flag D1).**
For $A = 2^n$ ($n \ge 1$), $Y = 64 A^2$, and odd squarefree $m \in [Y, 2Y)$, put $u = Am$, $u^2 + 1 = b^2 D$ ($D$ squarefree), $F = \mathbf{Q}(\sqrt{D})$, $x = (u + \sqrt{u^2+1})^2$.
1. The odd squarefree candidates $m \in [Y, 2Y)$ number at least $\frac{Y}{2} - \sum_{k \ge 1} \lfloor \frac{Y}{(2k+1)^2} \rfloor > \frac{Y}{4}$, while pairs $(m, D)$ with $D \le A^2$ number $< A^2$ because each squarefree $D \ge 2$ appears at most once for $u \in [AY, 2AY)$ (if $u_1 < u_2$ gave the same $D$, $\varepsilon = (u_2 + \sqrt{u_2^2+1})/(u_1 + \sqrt{u_1^2+1}) \in \mathbf{Z}[\sqrt{D}]^\times$ of norm $1$ would satisfy $1 < \varepsilon < 2$, contradicting $\varepsilon + \varepsilon^{-1} \in \mathbf{Z}_{\ge 3}$; dropping $[AY, 2AY)$ collides $u_1 = 1, u_2 = 7$ at $D = 2$, certified by `NC5`).
2. For every certified $m$ with $D > A^2$, the diagonal cost satisfies $h - R = \log A + O(u^{-2}) = \frac{1}{3}h + O(1)$, while the balanced cost satisfies $h - R - \delta \le \frac{1}{2}\log 2 + O(u^{-2})$ (and in IR65, $h - R - \delta \le 0$).
3. **Flag D1 (Sign-flip & threshold mismatch):** Because $R = \log(2m) = 2\log A + O(1) \approx \frac{2}{3}h$ and $\delta = \frac{1}{2}\log D \in [\log A, 3\log A + O(1)]$, whenever $b = 1$ (generic certified points), $B_F = R + \delta \approx \frac{5}{3}h$, so $h - R - \delta \approx -\frac{2}{3}h \to -\infty$. Consequently, `Lift.md:21`'s condition "$h - \delta - R \ge -\log 2$" fails on `Family.md`, where forcing $k = 1$ requires $2h - B_F \ge \log A + O(1) > 0$.

Exact witnesses verified in `Metric.py` Suite 4 (**4** intervals $A \in \{2, 4, 8, 16\}$):

| $A$ | $Y = 64A^2$ | Certified `good` | `bad` ($D \le A^2$) | Explicit $b = 1$ witness $(m, D)$ | Upper bound on $e^{2(h-R-\delta)}$ | Lower bound on $e^{2(h-R)}$ (diagonal) |
|---:|---:|---:|---:|---|---|---|
| $2$ | $256$ | $104$ | $0$ | $(257, 264197)$ | $< 528393 / 34899895306$ ($\approx 1.51 \times 10^{-5}$) | $> 4$ |
| $4$ | $1024$ | $415$ | $0$ | $(1027, 16875665)$ | $< 33751329 / 35598506539570$ ($\approx 9.48 \times 10^{-7}$) | $> 16$ |
| $8$ | $4096$ | $1660$ | $0$ | $(4097, 1074266177)$ | $< 2148532353 / 36063994311622786$ ($\approx 5.96 \times 10^{-8}$) | $> 64$ |
| $16$ | $16384$ | $6638$ | $0$ | $(16385, 68727865601)$ | $< 137455731201 / 36902496171878056450$ ($\approx 3.72 \times 10^{-9}$) | $> 256$ |

---

## 6. Stress-Test of `rounds/091/Separation.md` & `rounds/092/Barrier.md` (`SUPPORT-INPUT.md`, Zero Imported $abc$)

### 6.1. Planar Slope Bound (`rounds/091/Separation.md:5-9`)

**Lemma 5 (Planar lattice bound & IR64 full-support lower bound — conditional on H3, H5).**
For any rank-$2$ Euclidean lattice $\Lambda \subset \mathbf{R}^2$ with shortest vector length $\lambda = \lambda_1(\Lambda)$, $\operatorname{covol}(\Lambda) \ge \frac{\sqrt{3}}{2}\lambda^2$, hence $-\frac{1}{2}\log\operatorname{covol}(\Lambda) \le -\log\lambda + \frac{1}{2}\log(2/\sqrt{3})$. Applied to $\Lambda = \Gamma^*$ (sum-of-embeddings metric on a quadratic field $F$, $\operatorname{covol}(\Gamma^*) = e^{-2R-\delta}$), Bost/IR62 §4 slope descent (`H5`) yields $\widehat{\mu}_{\max}(\Gamma^* \otimes \mathcal{O}_E) = \widehat{\mu}_{\max}(\Gamma^*) \le -\log\lambda + \frac{1}{2}\log(2/\sqrt{3})$. Combining with `IR64 (9)` (`H3`), every ordinary scalar-extension map $\psi : T_E \to \mathscr{D}_N \otimes E$ with primitive weight fraction $\rho > 0$ satisfies
$$
\mathcal{L}(\psi) \ge h + \log\lambda_1(\Gamma^*) - \frac{1}{2}\log\!\left(\frac{2}{\sqrt{3}}\right) + \frac{1}{2}\log\rho. \tag{S1}
$$
*Proof.* Extend a primitive shortest vector $v_1 \in \Lambda$ ($\|v_1\| = \lambda$) to a $\mathbf{Z}$-basis $\{v_1, v_2\}$; shifting $v_2$ by an integer multiple of $v_1$ achieves $|\langle v_2, v_1 \rangle| \le \frac{1}{2}\lambda^2$, so the perpendicular height satisfies $h_\perp^2 = \|v_2\|^2 - \langle v_2, v_1\rangle^2/\lambda^2 \ge \lambda^2 - \frac{1}{4}\lambda^2 = \frac{3}{4}\lambda^2$, hence $\operatorname{covol}(\Lambda) = \lambda h_\perp \ge \frac{\sqrt{3}}{2}\lambda^2$. For a rank-$2$ lattice, $\widehat{\mu}_{\max}(\Lambda) = \max(-\log\lambda, -\frac{1}{2}\log\operatorname{covol}(\Lambda)) \le -\log\lambda + \frac{1}{2}\log(2/\sqrt{3})$. Applying `H5` and `H3` gives `(S1)`. $\square$

*(Exact check in `Metric.py` Suite 6: verified on all **63** imaginary quadratic parameters $n \in \{3, 5, \dots, 200\}$ of `rounds/091/Separation.md:13-22` with $n, n+2$ squarefree, confirming exact $\lambda_1(\Gamma^*)^2 = 2/(n \operatorname{rad}(b)^2 (n+2))$ vs covolume $e^{-2R-\delta}$ and IR65 cost $h - R - \delta$.)*

### 6.2. Complete Audit of the Real Quadratic Family (`rounds/092/Barrier.md:7-29`)

For every odd integer $s \ge 1$, set $G = (36 s^3 + 9 s + 1)/2 \in \mathbf{Z}_{>0}$, $n = G^3$, $x = (\sqrt{n} + \sqrt{n+1})^2$, $A = \operatorname{sf}(G)$, $C = \operatorname{sf}(G^3 + 1)$, $D = AC$, $F = \mathbf{Q}(\sqrt{D})$, $\Delta = \operatorname{disc}(F) \in \{D, 4D\}$, and $r = \operatorname{rad}(2G)$.

**Theorem 6 (Denominator, 3-type dyadic ramification, unconditional IR64 obstruction & IR65 separation — conditional on H3, H4, H5, H6; zero imported $abc$).**
1. **Exact polynomial factorization & denominator (`Barrier.md:7-15`):** Identically in $\mathbf{Z}[s]$ (no $abc$ or squarefree-values conjecture),
   $$
   4(G^3 + 1) = B_{\mathrm{poly}}(s) \cdot (12 s^2 + 1)^2, \qquad B_{\mathrm{poly}}(s) := 3(G + 1)(1 + 3s^2),
   $$
   giving $C = \operatorname{sf}(B_{\mathrm{poly}}(s)) \le B_{\mathrm{poly}}(s) \le 288 s^5$, $G \le 23 s^3$, $\gcd(A, C) = 1$, and $\operatorname{rad}(G)^2 \le G A$ (since $2 \le e + (e \bmod 2)$ for every prime exponent $e \ge 1$). Since $x \in \mathcal{O}_F^\times$ and $(x - 1)^2 \mathcal{O}_F = 4 G^3 \mathcal{O}_F$, the reduced contact ideal is $\Gamma = \operatorname{rad}((2G)\mathcal{O}_F)$. Letting $Q$ be the product of all ramified prime ideals over primes dividing $r = \operatorname{rad}(2G)$, we have $\Gamma Q = (r)$, $N(Q) = \gcd(r, \Delta)$, $N(\Gamma) = r^2 / N(Q)$, and $\Gamma^* = \mathfrak{D}_F^{-1}\Gamma^{-1} = Q / (r\sqrt{\Delta})$ (`H6`).
2. **All three dyadic ramification regimes occur:**
   - **Type I ($D \equiv 1 \pmod 4$, $\Delta = D$, $2$ unramified):** $v_2(G)$ even and $D \equiv 1 \pmod 4$; $N(Q) = A$ is odd; $Q = \{(u + v\sqrt{D})/2 : u \equiv v \pmod 2,\; A \mid u\}$.
   - **Type II ($D \equiv 2 \pmod 4$, $\Delta = 4D$, $2$ ramifies with $\mathfrak{p}_2 = (2, \sqrt{D})$):** occurs both when $v_2(G)$ is odd ($2 \mid A$, $N(Q) = A$) and when $2 \nmid G$ yet $v_2(G+1)$ is odd ($2 \mid C$, $N(Q) = 2A$); $Q = \{u_0 + v_0\sqrt{D} : N(Q) \mid u_0\}$.
   - **Type III ($D \equiv 3 \pmod 4$, $\Delta = 4D$, $2$ ramifies with $\mathfrak{p}_2 = (2, 1+\sqrt{D})$ despite $2 \nmid D$):** $2 \nmid G$, $2 \nmid D$, $N(Q) = 2A$; $Q = \{u_0 + v_0\sqrt{D} : A \mid u_0,\; u_0 \equiv v_0 \pmod 2\}$.
3. **Unconditional IR64 full-support lower bound & sharp dyadic conservatism (Flag D5):** Writing any $\alpha \in Q \setminus \{0\}$ as $(u + v\sqrt{D})/2$ with $u, v \in \mathbf{Z}$, every odd prime dividing $A$ divides $u$, so $A_{\mathrm{odd}} \mid u$ ($A_{\mathrm{odd}} \ge A/2$), yielding $\|\alpha\|_2^2 = (u^2 + D v^2)/2 \ge \min(A^2, D)/8$ uniformly across all three types, and hence (`Barrier.md:19`)
   $$
   \lambda_1(\Gamma^*)^2 \ge \frac{\min(A^2, D)}{8 r^2 \Delta} \ge \frac{1}{128 \operatorname{rad}(G)^2 \max(1, C/A)} \ge \frac{1}{847872 s^8}.
   $$
   Moreover, inspecting the exact parity and ring-of-integers structure of $Q$ shows:
   - Across all three types, $8 \min_{\alpha \in Q\setminus\{0\}} \|\alpha\|_2^2 \ge 4 \min(A^2, D)$ (factor $\ge 4$);
   - Whenever $2$ ramifies (Types II and III, $\Delta = 4D$), $\mathcal{O}_F = \mathbf{Z}[\sqrt{D}]$ gives $\|\alpha\|_2^2 = 2(u_0^2 + D v_0^2) \ge 2 \min(A^2, D)$, so $8 \min_{\alpha \in Q\setminus\{0\}} \|\alpha\|_2^2 \ge 16 \min(A^2, D)$ (conservative by a factor of **$16$ to $64$**, **Flag D5**).
   Substituting $\log\lambda_1(\Gamma^*) \ge -4\log s - \frac{1}{2}\log 847872$ and $h = \frac{9}{2}\log s + O(1)$ into `(S1)` gives, for every odd $s \ge 1$ and every IR64 map of primitive density $\rho > 0$,
   $$
   L_{\mathrm{IR64}} \ge \frac{1}{2}\log s + \frac{1}{2}\log\rho - O(1) = \frac{1}{9} h + \frac{1}{2}\log\rho - O(1).
   $$
4. **IR65 rational-order cancellation & sign separation (Flag D6):** In `rounds/091/Reciprocal.md:26-30`, $a = 4G^3$, $b = 1$, $P^2 = (4G^3)$, and $J = P \Gamma^{-1}$. At every odd prime $p \mid G$: if $p \nmid A$ then $v_p(G)$ is even so $v_p(P) = 3 v_p(G)/2 \in \mathbf{Z}$; if $p \mid A$ then $v_p(G)$ is odd so $v_{\mathfrak{p}}(P) - v_{\mathfrak{p}}(\Gamma) = 3 v_p(G) - 1$ is **even**, canceling $\mathfrak{p}$ completely into a rational ideal! At $p = 2$: in Type I, $v_2(G)$ is even so $J_2$ is rational ($j_{\mathrm{idx}} = [J : (r_0)] = 1$); in Types II and III, $v_{\mathfrak{p}_2}(P) - v_{\mathfrak{p}_2}(\Gamma) = 1 + 3 v_2(G)$, which is even iff $v_2(G)$ is odd ($j_{\mathrm{idx}} = 1$) and odd iff $v_2(G)$ is even ($j_{\mathrm{idx}} = 2$). Therefore `Reciprocal.md:30` produces an integral level-$1$ IR65 map with exact cost
   $$
   L_{\mathrm{IR65}} = h - R - \delta + \frac{1}{2}\log j_{\mathrm{idx}} \qquad (j_{\mathrm{idx}} \in \{1, 2\}),
   $$
   satisfying $4n \cdot j_{\mathrm{idx}} / (N(\Gamma)\Delta) < e^{2 L_{\mathrm{IR65}}} < (4n + 3) \cdot j_{\mathrm{idx}} / (N(\Gamma)\Delta)$ (since $4n < (\sqrt{n} + \sqrt{n+1})^2 < 4n + 3$). $\square$

### 6.3. Exact Computational Stress-Test Over 500 Odd Parameters (`Metric.py` Suite 6)

Across all **500** odd parameters $s \in \{1, 3, 5, \dots, 999\}$:
- **Dyadic ramification distribution:** Type I ($D \equiv 1 \pmod 4$) = **84**, Type II ($D \equiv 2 \pmod 4$) = **332**, Type III ($D \equiv 3 \pmod 4$) = **84** (total = 500).
- **Unconditional `Barrier.md` & IR64 positivity:** **500/500** satisfy $\lambda_1(\Gamma^*)^2 \ge \min(A^2, D)/(8 r^2 \Delta) \ge 1/(847872 s^8)$ and exact $e^{2 L_{\mathrm{IR64}}(\rho=1)} > \frac{6}{7} \cdot 4n \lambda_1^2 > 1$ (in fact $> 500$ for every odd $s \ge 3$).
- **Exact IR65 sign distribution (0 indeterminate cases):** **485/500** (97%) satisfy $e^{2 L_{\mathrm{IR65}}} < 1$ ($L_{\mathrm{IR65}} < 0$), while **15/500** (3%) satisfy $e^{2 L_{\mathrm{IR65}}} > 1$ ($L_{\mathrm{IR65}} > 0$, occurring at $s \in \{1, 3, 13, 15, 27, 53, 59, 141, 187, 209, \dots\}$ due to large square factors in $G$ or $B_{\mathrm{poly}}$).

Exact rational witnesses (`Metric.py` `BARRIER92_WITNESSES`, 1-for-1 match):

| $s$ | $G$ | $D \bmod 4$ | $v_2(G)$ | $N(Q)$ | $j_{\mathrm{idx}}$ | Exact $\frac{4n}{N(\Gamma)\Delta}$ ($\approx e^{2(h-R-\delta)}$) | Exact $e^{2 L_{\mathrm{IR65}}} \approx j_{\mathrm{idx}}\frac{4n}{N(\Gamma)\Delta}$ | Exact $4n \lambda_1(\Gamma^*)^2$ (IR64) | Exact $\lambda_1^2 / \text{Barrier mid}$ (D5) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $1$ | $23$ | $2$ (II) | $0$ | $46$ | $2$ | `23/4` ($5.75$) | `23/2` ($11.5 > 1$) | `23/2` ($11.5$) | `16` |
| $3$ | $500$ | $1$ (I) | $2$ | $5$ | $1$ | `5000000/1169` ($4277$) | `5000000/1169` ($4277 > 1$) | `50000000/1169` ($42770$) | `16` |
| $5$ | $2273$ | $2$ (II) | $0$ | $4546$ | $2$ | `2273/28804` ($0.0789$) | **`2273/14402` ($0.1578 < 1$)** | **`5166529/7201` ($717.5 \gg 1$)** | `64` |
| $7$ | $6206$ | $2$ (II) | $1$ | $6206$ | $1$ | `6206/76553` ($0.0811$) | **`6206/76553` ($0.0811 < 1$)** | **`77028872/76553` ($1006 \gg 1$)** | `16` |
| $9$ | $13163$ | $3$ (III) | $0$ | $26326$ | $2$ | `13163/133834` ($0.0984$) | **`13163/66917` ($0.1967 < 1$)** | **`346529138/66917` ($5178 \gg 1$)** | `64` |
| $11$ | $24008$ | $2$ (II) | $3$ | $6002$ | $1$ | `384128/728273` ($0.5275$) | **`384128/728273` ($0.5275 < 1$)** | **`4611072512/728273` ($6332 \gg 1$)** | `16` |
| $13$ | $39605$ | $2$ (II) | $0$ | $10$ | $2$ | `313711205/3353308` ($93.55$) | `313711205/1676654` ($187.1 > 1$) | `1568556025/838327` ($1871$) | `64` |
| $15$ | $60818$ | $2$ (II) | $1$ | $60818$ | $1$ | `60818/20273` ($3.000$) | `60818/20273` ($3.000 > 1$) | `121636` ($121636$) | `16` |

---

## 7. Exact Summary Counts & Eight Mutated Failing Negative Controls (`NC1`–`NC8`)

All **701** positive exact checks (126 static `assert` statements, zero floats, stdlib-only) and **8/8** negative controls in `studies/Metric/Metric.py` match this document 1-for-1:

- **Suite 1 (`Pairs.md` actual integral lattices):** `pairs_quad_checks=20`, `pairs_cubic_prA_checks=7`, `pairs_cubic_GJS_checks=19`.
- **Suite 2 (IR64 vs IR65 & $\mathscr{D}_N$ primitivity):** `ir64_vs_ir65_N1_checks=5`, `ir65_DN_primitivity_checks=23`.
- **Suite 3 (`Quadratic.md` + `Orders.md` target-in-disguise):** `quadratic_orders_checks=32`, `wieferich_controls=2`.
- **Suite 4 (`Family.md` counting & D1 sign-flip):** `family_interval_checks=4`.
- **Suite 5 (`IR63` minimum & `rounds/083` $G_{p,k}$):** `ir63_direct_min_checks=9`, `rounds083_Gpk_checks=12`, `rounds083_dyadic_checks=5`.
- **Suite 6 (`Separation.md` & `Barrier.md`):** `separation_imag_quad_checks=63`, `barrier92_odd_s_checks=500` (`Type I = 84`, `Type II = 332`, `Type III = 84`; `IR65 neg = 485`, `IR65 pos = 15`; `IR64 pos = 500`).
- **Suite 7 (Deliberate mutated failing negative controls — 8/8 `[CAUGHT]`):**
  1. `NC1_circular_target_disguise_b5`: Claiming $L_{\mathrm{bal}} \le \frac{1}{2}\log 2$ on `Quadratic.md` without bounding $b_n$ fails at $n = 5$ ($b_5 = 5$, $e^{2 L_{\mathrm{bal}}} > 4097/82 > 2$).
  2. `NC2_conflate_IR64_IR65_N2_integrality`: Placing $(0, \frac{1}{2\sqrt{5}})$ (half of $z_2$) into $\mathscr{D}_2$ fails trace integrality against $\mathscr{J}_2$ (pairing $= 1/2 \notin \mathbf{Z}$).
  3. `NC3_diagonal_claims_discriminant_saving`: Comparing diagonal vector $v_{\mathrm{diag}}$ against the balanced bound at $D = 5$ fails ($\frac{1}{4} > \frac{1}{10}$, losing $\delta$).
  4. `NC4_unsaturated_half_v_bal`: Halving $v_{\mathrm{bal}}$ yields coordinate $1/2 \notin \mathcal{O}_F$, failing saturation in $\Gamma^* \otimes \mathcal{O}_F$.
  5. `NC5_family_drop_interval_uniqueness`: Dropping $[AY, 2AY)$ collides $u_1 = 1, u_2 = 7$ on the same $D = 2$ ($1^2+1 = 2$, $7^2+1 = 2 \cdot 5^2$, `rounds/090/check.py:99`).
  6. `NC6_nonunit_point_breaks_unit_frame`: On non-unit $x = 3 + \sqrt{5} \in \mathbf{Q}(\sqrt{5})$ ($N(x) = 4$), no unit $t \in \mathcal{O}_F^\times$ balances $\|te\|_{\sigma_1} = \|te\|_{\sigma_2}$ (**D3**).
  7. `NC7_barrier92_wrong_sign_and_drop_Q`: Mutating $(12s^2+1)^2 \to (12s^2-1)^2$ breaks `Barrier.md:9` at $s = 5$ (`rounds/092/check.py:25`), and omitting $Q$ from $\Gamma^* = Q/(r\sqrt{\Delta})$ drops $\lambda_1^2$ by exact factor $N(Q)^2 = 20666116$ and forces $4n \lambda_{\mathrm{wrong}}^2 < 1$, falsely erasing the IR64 obstruction.
  8. `NC8_barrier92_ir64_bound_fails_on_ir65`: Applying `Barrier.md:27`'s IR64 lower bound to IR65 fails at Type III witness $s = 9$ ($D \equiv 3 \pmod 4$, $e^{2 L_{\mathrm{IR65}}} < 9122726086991 / 46377380655092 < 1$, i.e. $L_{\mathrm{IR65}} < 0$, **D6**).
